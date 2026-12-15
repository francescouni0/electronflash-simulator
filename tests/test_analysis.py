import tempfile
import unittest
from pathlib import Path
import numpy as np
import SimpleITK as sitk
import tifffile
from minibeam.io.source import events_per_worker
from minibeam.analysis.comparison import compare, load_profile
from minibeam.analysis.film import Calibration, read_red
from minibeam.analysis.metrics import measure
from minibeam.analysis.profiles import extract


class GeometryTests(unittest.TestCase):
    def test_total_histories(self):
        self.assertEqual(events_per_worker(120, 4), 30)
        with self.assertRaises(ValueError):
            events_per_worker(121, 4)

    def test_anisotropic_depth_and_centering(self):
        array = np.zeros((4, 3, 5))
        for k in range(4):
            array[k] = k + np.arange(5)[None, :]
        image = sitk.GetImageFromArray(array)
        image.SetSpacing((.2, .7, 2.))
        x, y, meta = extract(image, depth_mm=3., band_mm=2.)
        np.testing.assert_allclose(x, [-.4, -.2, 0, .2, .4])
        np.testing.assert_allclose(y, 1+np.arange(5))
        self.assertEqual(meta["sampled_depth_mm"], 3.)
        _, rev, _ = extract(image, entry="end", depth_mm=3., band_mm=2.)
        np.testing.assert_allclose(rev, 2+np.arange(5))
        with self.assertRaises(ValueError):
            extract(image, depth_mm=9.)


class FilmTests(unittest.TestCase):
    def test_known_calibration_and_invalid_od(self):
        cal = Calibration()
        before = np.array([100., 100., 0., 100.])
        after = np.array([10., 200., 10., 100.])
        dose, od = cal.dose(before, after)
        self.assertAlmostEqual(dose[0], cal.a + cal.b)
        self.assertTrue(np.isnan(dose[1:3]).all())
        self.assertEqual(dose[3], 0)

    def test_rgb_red_channel_and_dpi(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/"scan.tif"
            arr = np.zeros((3, 4, 3), dtype=np.uint16)
            arr[..., 0], arr[..., 2] = 123, 456
            tifffile.imwrite(p, arr, photometric="rgb", resolution=(254, 254), resolutionunit="INCH")
            red, spacing = read_red(p)
            np.testing.assert_equal(red, 123)
            np.testing.assert_allclose(spacing, [.1, .1])


class ComparisonTests(unittest.TestCase):
    def test_shift_sign_and_fixed_support(self):
        x = np.linspace(-5, 5, 501)
        y = .1 + np.exp(-x*x / .3)
        _, _, _, report = compare((x, y), (x+.35, y), (-3, 3), max_shift_mm=.5)
        self.assertAlmostEqual(report["shift_mm"], -.35, places=2)
        self.assertLess(report["rmse"], .05)
        self.assertFalse(report["extrapolation"])

    def test_no_overlap_rejected(self):
        x = np.arange(10.)
        with self.assertRaises(ValueError):
            compare((x, x+1), (x+100, x+1), (0, 9))

    def test_nonfinite_and_duplicate_profiles_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/"profile.csv"
            for content in ["x,y\n0,1\n1,nan\n2,1\n", "x,y\n0,1\n0,2\n2,1\n"]:
                p.write_text(content)
                with self.assertRaises(ValueError):
                    load_profile(p)

    def test_gaussian_width_pitch_and_pvdr(self):
        x = np.linspace(-5, 5, 2001)
        sigma = .15
        y = .1 + sum(np.exp(-(x-c)**2/(2*sigma**2)) for c in [-3., 0., 3.])
        report = measure(x, y, 3., valley_window_mm=.1)
        self.assertEqual(report["peak_count"], 3)
        self.assertAlmostEqual(report["pitch_mean_mm"], 3.)
        self.assertAlmostEqual(report["pvdr_point"], 11., places=3)
        np.testing.assert_allclose(report["fwhm_above_local_baseline_mm"],
                                   2*np.sqrt(2*np.log(2))*sigma, atol=.001)


if __name__ == "__main__":
    unittest.main()
