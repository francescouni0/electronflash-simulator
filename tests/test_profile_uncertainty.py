"""Check propagation with physical depth and band weights."""
import unittest
import numpy as np
import SimpleITK as sitk

from minibeam.analysis.uncertainty import slab_profile


class ProfileUncertaintyTests(unittest.TestCase):
    def images(self):
        dose = sitk.GetImageFromArray(np.full((2, 3, 4), 10.))
        relative = sitk.GetImageFromArray(np.full((2, 3, 4), .2))
        return dose, relative

    def test_partial_depth_weights_and_band(self):
        dose, relative = self.images()
        x, profile, independent, upper, report = slab_profile(
            dose, relative, band_mm=2., depth_range_mm=(.5, 2.))
        # Depth weights 1/3, 2/3; three y voxels with weight 1/3 each.
        np.testing.assert_allclose(profile, 10.)
        np.testing.assert_allclose(independent, 2*np.sqrt(5/27))
        np.testing.assert_allclose(upper, 2.)
        self.assertTrue(report['missing_covariance'])
        np.testing.assert_allclose(x, [-1.5, -.5, .5, 1.5])

    def test_single_voxel_band_and_full_band(self):
        dose, relative = self.images()
        for band, count in ((.5, 1), (0., 3)):
            _, _, independent, upper, _ = slab_profile(dose, relative, band_mm=band)
            np.testing.assert_allclose(independent, 2/np.sqrt(2*count))
            np.testing.assert_allclose(upper, 2.)

    def test_mismatched_geometry_and_invalid_errors(self):
        dose, relative = self.images()
        relative.SetOrigin((1., 0., 0.))
        with self.assertRaisesRegex(ValueError, 'share size'):
            slab_profile(dose, relative)
        dose, relative = self.images()
        relative[0, 0, 0] = float('nan')
        with self.assertRaisesRegex(ValueError, 'Invalid uncertainty'):
            slab_profile(dose, relative)

    def test_zero_dose_ignores_undefined_relative_error(self):
        dose, relative = self.images()
        dose[0, 1, 0] = 0.
        relative[0, 1, 0] = float('nan')
        _, _, independent, upper, _ = slab_profile(dose, relative)
        self.assertTrue(np.isfinite(independent).all())
        self.assertTrue(np.isfinite(upper).all())


if __name__ == '__main__':
    unittest.main()
