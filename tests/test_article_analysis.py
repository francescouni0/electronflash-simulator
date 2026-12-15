"""Dose geometry, explicit ROI sampling and article normalization conventions."""
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
import SimpleITK as sitk

from minibeam.io.article_dose import read_3ddose, read_dose, align_dose
from minibeam.analysis.article_metrics import normalize_d95, apply_dmf, evaluate_plan, dose_at_volume
from minibeam.analysis.article_profiles import sample_beam, distal_range
from minibeam.analysis.article import run


def write_image(path, values, origin=(-4., -4., -3.)):
    image = sitk.GetImageFromArray(np.asarray(values, dtype=np.float32))
    image.SetOrigin(origin)
    sitk.WriteImage(image, str(path))
    return image


class DoseInputTests(unittest.TestCase):
    def test_3ddose_nonsquare_and_explicit_coordinate_transform(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"dose.3ddose"
            path.write_text("2 3 1\n0 .1 .2\n0 .2 .4 .6\n1 1.3\n1 2 3 4 5 6\n.1 .2 .3 .4 .5 .6\n")
            image, error, meta = read_3ddose(path)
            self.assertEqual(image.GetSize(), (2, 3, 1))
            np.testing.assert_allclose(image.GetSpacing(), (1., 2., 3.))
            np.testing.assert_allclose(image.GetOrigin(), (.5, 1., 11.5))
            np.testing.assert_array_equal(sitk.GetArrayFromImage(image), [[[1, 2], [3, 4], [5, 6]]])
            self.assertEqual(error.shape, (1, 3, 2))
            with self.assertRaisesRegex(ValueError, "registration"):
                read_dose(str(path))
            matrix = np.eye(4); matrix[:3, 3] = [1, 2, 3]
            moved = read_dose(dict(path=str(path), source_to_reference_mm=matrix.tolist()))
            np.testing.assert_allclose(moved.GetOrigin(), (1.5, 3., 14.5))
            mirrored = read_dose(dict(path=str(path), coordinate_system="RAS"))
            np.testing.assert_allclose(mirrored.GetOrigin(), (-.5, -1., 11.5))
            self.assertEqual(meta["array_order"], "zyx; x fastest")
            path.write_text("2 1 1\n0 .1 .4\n0 .1\n0 .1\n1 2\n")
            with self.assertRaisesRegex(ValueError, "Nonuniform"):
                read_3ddose(path)

    def test_missing_body_coverage_is_rejected(self):
        source = sitk.Image([2, 2, 2], sitk.sitkFloat32)
        reference = sitk.Image([3, 3, 3], sitk.sitkFloat32)
        with self.assertRaisesRegex(ValueError, "coverage"):
            align_dose(source, reference, np.ones((3, 3, 3), dtype=bool))

    def test_oblique_image_physical_sampling_and_annulus(self):
        zz, yy, xx = np.indices((9, 9, 9))
        values = 50+(4-yy)+zz
        image = sitk.GetImageFromArray(values.astype(float))
        image.SetOrigin((4., -4., 0.))
        image.SetDirection((0., -1., 0., 1., 0., 0., 0., 0., 1.))
        settings = dict(origin_mm=[0, 0, 1], direction=[0, 0, 1], u_direction=[1, 0, 0],
                        depth_range_mm=[0, 2], depth_step_mm=1, sampling_step_mm=1,
                        pdd_roi=dict(shape="annulus", inner_radius_mm=.5, outer_radius_mm=1.1),
                        profile_depths_mm=[1], profile_range_mm=[-2, 2], profile_band_mm=0)
        result = sample_beam(image, settings, [[-4, -4, 0], [4, 4, 8]])
        np.testing.assert_allclose(result["dose_Gy"], [51, 52, 53])
        np.testing.assert_allclose(result["profiles"][0]["dose_Gy"], [50, 51, 52, 53, 54])
        self.assertEqual(result["pdd_sample_count"], 4)
        settings["depth_range_mm"] = [0, 20]
        with self.assertRaises(ValueError):
            sample_beam(image, settings)


class PlanTests(unittest.TestCase):
    def test_normalization_quantiles_and_dmf_excludes_ptv(self):
        dose = np.array([[[2., 10., 30., 20.]]], dtype=np.float32)
        ptv = np.array([[[False, False, True, False]]])
        normalized, factor = normalize_d95(dose, ptv, 27.)
        self.assertAlmostEqual(factor, .9)
        self.assertAlmostEqual(dose_at_volume(normalized[ptv], 95), 27.)
        adjusted, selected = apply_dmf(dose, ptv, np.ones_like(ptv), 1.5, .2)
        np.testing.assert_allclose(adjusted, [[[2, 10/1.5, 30, 20/1.5]]])
        self.assertFalse(selected[0, 0, 2])
        with self.assertRaises(ValueError):
            normalize_d95(np.zeros_like(dose), ptv, 27.)
        self.assertAlmostEqual(distal_range([0, 1, 2, 3], [1, 2, 1, 0], .9), 1.2)

    def test_full_article_runner_keeps_modes_and_feasibility_explicit(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            shape = (7, 9, 8)
            zz, yy, xx = np.indices(shape)
            body = np.ones(shape)
            ptv = np.zeros(shape); ptv[2:5, 3:6, 3:6] = 1
            for name, data in (("ct", -100*body), ("body", body), ("ptv", ptv),
                               ("brain", body-ptv), ("reference", 27*body),
                               ("a", xx+1), ("b", 9-xx)):
                write_image(root/f"{name}.mha", data)
            config = dict(mode="article", reference_image="ct.mha", reference_dose="reference.mha",
                structures={"Body": "body.mha", "PTV": "ptv.mha", "brain": dict(path="brain.mha", organ_type="brain")},
                analysis_roi_mm=[[-4.5, -4.5, -3.5], [3.5, 4.5, 3.5]],
                fields=[dict(name="a", dose="a.mha"), dict(name="b", dose="b.mha")],
                export_details=[], export_dose_maps=[], prescription_Gy=27, irradiation_duration_s=.2)
            result = run(config, root, root/"output")
            self.assertEqual(len(result["plans"]), 20)  # reference + 2 fields + 17 mixtures
            pair = next(p for p in result["plans"] if p["name"] == "pair_a_b_50_50")
            self.assertAlmostEqual(pair["physical"]["structures"]["PTV"]["D95_Gy"], 27., places=4)
            self.assertEqual(pair["physical"]["HI_fraction"], pair["physical"]["HI_percent"]/100)
            self.assertTrue(pair["one_pulse_per_field_feasible"])
            self.assertEqual(len(pair["dmf"]), 13)
            np.testing.assert_allclose([d["metrics"]["PTV_score"] for d in pair["dmf"]], pair["physical"]["PTV_score"])
            self.assertTrue((root/"output"/"structure_metrics.csv").is_file())
            self.assertEqual(json.loads((root/"output"/"inputs.json").read_text())["configuration"]["analysis_roi_mm"], config["analysis_roi_mm"])
            config.pop("irradiation_duration_s")
            result = run(config, root, root/"no-timing")
            self.assertFalse(result["plans"][1]["dmf"])
            self.assertIn("duration", result["plans"][1]["dmf_status"])
            with self.assertRaises(FileExistsError):
                run(config, root, root/"output")

    def test_experimental_water_calibration_and_commissioning_exports(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            values = np.broadcast_to(np.array([1., 2., 3., 2., 1.])[:, None, None], (5, 5, 7)).copy()
            image = write_image(root/"water.mha", values, (-3., -2., .5))
            settings = dict(name="water", origin_mm=[0, 0, .5], direction=[0, 0, 1], u_direction=[1, 0, 0],
                            depth_range_mm=[0, 4], depth_step_mm=1, sampling_step_mm=1,
                            pdd_roi=dict(shape="disk", radius_mm=.2), profile_depths_mm=[2], profile_range_mm=[-2, 2])
            config = dict(mode="commissioning", reference_image="water.mha",
                          analysis_roi_mm=[[-3.5, -2.5, 0], [3.5, 2.5, 5]],
                          fields=[dict(name="water", dose="water.mha")], beam_samples=[settings],
                          export_dose_maps=["water"])
            result = run(config, root, root/"water-out")
            sampled = result["plans"][0]["sampling"]["water"]
            self.assertAlmostEqual(sampled["R90_mm"], 2.3)
            self.assertTrue((root/"water-out"/"water"/"physical_dose_Gy.mhd").is_file())
            self.assertTrue((root/"water-out"/"water"/"water_pdd.csv").is_file())
            # Use the same registered grid to isolate the measured-pulse normalization.
            write_image(root/"body.mha", np.ones(values.shape), image.GetOrigin())
            write_image(root/"ptv.mha", np.ones(values.shape), image.GetOrigin())
            config.update(mode="experimental", structures={"Body":"body.mha", "PTV":"ptv.mha"},
                          export_details=[], export_dose_maps=[],
                          experimental=dict(water_reference="water.mha", water_roi=settings,
                                            measured_Gy_per_pulse=1.01, pulses=10))
            result = run(config, root, root/"experiment")
            self.assertAlmostEqual(result["normalization"]["water"]["factor"], 10.1/3)
            self.assertAlmostEqual(result["plans"][0]["physical"]["structures"]["PTV"]["Dmax_Gy"], 10.1, places=5)


if __name__ == "__main__":
    unittest.main()
