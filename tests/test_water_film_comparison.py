"""The water notebook compares its existing depth profiles and preserves their provenance."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
import csv

import numpy as np
import SimpleITK as sitk

from minibeam.analysis.water_box import analyze


ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(importlib.util.find_spec("IPython"), "Requires notebook dependencies")
class WaterFilmComparisonTests(unittest.TestCase):
    def test_selected_depths_match_water_profiles_and_export_film_provenance(self):
        from notebooks._common import provenance, require_film_profile, save_json
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        import matplotlib.pyplot as plt

        notebook = json.loads((ROOT/"notebooks/water_box_analysis.ipynb").read_text())
        cell = next("".join(c["source"]) for c in notebook["cells"]
                    if c["cell_type"] == "code" and "film_comparisons = []" in "".join(c["source"]))
        values = np.arange(4.)[:, None, None]*100 + np.arange(3.)[None, :, None]*10 + np.arange(5.)[None, None, :]+1
        image = sitk.GetImageFromArray(values)
        image.SetSpacing((1., 2., 3.))
        result = analyze(image, (1.5, 8.), (-2.5, 2.5), (-1., 2.), (-.5, .5), (-1., 1.))

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            dose_path, run_path, film_path = root/"dose.mhd", root/"run.json", root/"profile.csv"
            sitk.WriteImage(image, str(dose_path))
            run_path.write_text(json.dumps(dict(kind="water_box", status="complete")))
            np.savetxt(film_path, np.column_stack([result["x_mm"], result["profiles_Gy"][0]]),
                       delimiter=",", header="position_mm,dose_Gy", comments="")
            (root/"film.json").write_text(json.dumps(dict(straightening=dict(rotation_deg=0.),
                band_mm=3., scan_averaging=dict(before_count=3, after_count=3))))
            output = root/"analysis"
            output.mkdir()
            figures = []
            def show_plot(figure, name):
                FigureCanvasAgg(figure).draw()
                figure.savefig(output/name)
                figures.append(name)
                plt.close(figure)

            namespace = dict(COMPARE_WITH_FILM=True, FILM_PROFILE_CSV=film_path, FILM_SHIFT_MM=0.,
                FILM_SHIFT_SEARCH_MM=0., Path=Path, json=json, np=np, plt=plt, image=image,
                result=result, x=result["x_mm"], X_ROI_MM=(-2.5, 2.5), Y_ROI_MM=(-1., 2.),
                output=output, run_path=run_path, dose_path=dose_path, settings={},
                geometry={"pitch_mm": None},
                PEAK_HALF_WIDTH_MM=0., VALLEY_HALF_WIDTH_MM=.2, csv=csv,
                ROOT=root, require_film_profile=require_film_profile, save_json=save_json, provenance=provenance,
                show_table=lambda rows: None, show_plot=show_plot)
            exec(compile(cell, "water_box_analysis.ipynb:film-comparison", "exec"), namespace)
            reports = namespace["film_comparisons"]
            self.assertEqual([r["sampled_depth_mm"] for r in reports], [1.5, 8.])
            self.assertEqual(reports[1]["depth_sampling"]["method"], "linear interpolation")
            self.assertEqual(reports[1]["depth_sampling"]["source_indices"], [2, 3])
            np.testing.assert_allclose(reports[1]["depth_sampling"]["weights"], [5/6, 1/6])
            self.assertLess(reports[0]["comparison"]["rmse"], 1e-10)
            self.assertGreater(reports[1]["comparison"]["rmse"], 0.)
            self.assertEqual(len(figures), 2)
            for r in reports:
                self.assertEqual(r["simulation_y_roi_mm"], [-1., 2.])
                self.assertTrue(r["comparison"]["normalize"])
                self.assertFalse(r["comparison"]["extrapolation"])
                self.assertIn("simulation_mean_normalized", r["mean_dose"])
                self.assertIsNone(r["pvdr"]["film"]["pvdr_point"])
            exported = np.loadtxt(output/"film_comparison_01_depth_1.5mm.csv", delimiter=",", skiprows=1)
            np.testing.assert_allclose(exported[:, 1], result["profiles_Gy"][0]/result["profiles_Gy"][0].max())
            np.testing.assert_allclose(exported[:, 3], 100*(exported[:, 1]-exported[:, 2]))
            inputs = json.loads((output/"inputs.json").read_text())
            names = {Path(r["path"]).name for r in inputs["inputs"]}
            self.assertEqual(names, {"run.json", "dose.mhd", "dose.raw", "profile.csv", "film.json"})
            self.assertEqual(inputs["parameters"]["film_comparison"]["profile"], str(film_path))
            self.assertTrue((output/"film_dose_pvdr_summary.csv").is_file())
            self.assertFalse(list(output.glob("*_dose_Gy.csv")))

            # A disabled optional section must work without any film inputs.
            exec(compile(cell, "water_box_analysis.ipynb:film-off", "exec"), {"COMPARE_WITH_FILM": False})

    def test_missing_profile_lists_available_scan_sets_without_substituting(self):
        from notebooks._common import require_film_profile

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            existing = root/"runs/film-dose/gaf1/profile.csv"
            existing.parent.mkdir(parents=True)
            existing.write_text("position_mm,dose_Gy\n0,1\n1,2\n2,1\n")
            self.assertEqual(require_film_profile("runs/film-dose/gaf1/profile.csv", root), existing)
            missing = root/"runs/film-191026/gaf1/profile.csv"
            with self.assertRaises(FileNotFoundError) as error:
                require_film_profile(missing, root)
            message = str(error.exception)
            self.assertIn("scripts/prepare_film.py", message)
            self.assertIn("runs/film-dose/gaf1/profile.csv", message)
            self.assertIn("Parameters cell", message)
            self.assertFalse(missing.exists())


if __name__ == "__main__":
    unittest.main()
