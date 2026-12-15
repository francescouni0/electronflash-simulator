"""Repeated scans must be averaged before the nonlinear calibration."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import tifffile

from minibeam.analysis.film import Calibration, average_scans
from minibeam.analysis.film_preparation import prepare_film


ROOT = Path(__file__).resolve().parents[1]


def write_scan(path, red, shape=(41, 61)):
    image = np.zeros((*shape, 3), dtype=np.uint16)
    image[..., 0] = red
    image[..., 1:] = 1000
    tifffile.imwrite(path, image, photometric="rgb", resolution=(254, 254), resolutionunit="INCH")


class FilmPreparationTests(unittest.TestCase):
    def test_mean_of_three_red_scans_is_calibrated_once(self):
        before_values = [48000, 49000, 50002]
        after_values = [30000, 36000, 42001]
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            before, after = root/"before", root/"191026"
            before.mkdir()
            after.mkdir()
            for repeat, (pre, post) in enumerate(zip(before_values, after_values), 1):
                write_scan(before/f"Gaf1_{repeat:03d}.tif", pre)
                write_scan(after/f"Gaf1_{repeat:03d}.tif", post)
            # Similar identifiers must not contaminate this film's mean.
            write_scan(after/"Gaf10_001.tif", 1000)
            mean, spacing, paths = average_scans(after, "gaf1")
            np.testing.assert_allclose(mean, np.mean(after_values))
            self.assertEqual(len(paths), 3)
            np.testing.assert_allclose(spacing, (.1, .1))
            self.assertTrue(np.issubdtype(mean.dtype, np.floating))

            output = root/"prepared"
            report = prepare_film(before, after, "gaf1", ROOT/"configs/film_calibration.json", output,
                                  lateral="x", band_mm=1., profile_roi_mm=(-2., 2.), straighten_angle_deg=0.)
            calibration = Calibration()
            expected, expected_od = calibration.dose(np.array(np.mean(before_values)), np.array(np.mean(after_values)))
            np.testing.assert_allclose(np.load(output/"netOD.npy"), expected_od)
            np.testing.assert_allclose(np.load(output/"dose_Gy.npy"), expected)
            profile = np.loadtxt(output/"profile.csv", delimiter=",", skiprows=1)
            np.testing.assert_allclose(profile[:, 1], expected)
            wrong_order = calibration.dose(np.array(before_values), np.array(after_values))[0].mean()
            self.assertGreater(abs(float(expected)-wrong_order), .05)
            saved = json.loads((output/"film.json").read_text())["scan_averaging"]
            self.assertEqual((saved["before_count"], saved["after_count"]), (3, 3))
            self.assertEqual(saved, report["scan_averaging"])
            self.assertEqual([Path(p).name for p in saved["after_scans"]],
                             ["Gaf1_001.tif", "Gaf1_002.tif", "Gaf1_003.tif"])

    def test_incomplete_or_incompatible_repeat_sets_are_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            for repeat in (1, 2):
                write_scan(root/f"Gaf1_{repeat:03d}.tif", 30000)
            with self.assertRaisesRegex(ValueError, "at least three"):
                average_scans(root, "gaf1")
            write_scan(root/"Gaf1_003.tif", 30000, shape=(42, 61))
            with self.assertRaisesRegex(ValueError, "incompatible geometry"):
                average_scans(root, "gaf1")


if __name__ == "__main__":
    unittest.main()
