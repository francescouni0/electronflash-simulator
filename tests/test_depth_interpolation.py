"""Raw dose interpolation must feed profiles, maps and provenance consistently."""
import json
import unittest
import numpy as np
import SimpleITK as sitk

from minibeam.analysis.water_box import analyze, overview_maps, plot_depth_maps, plot_overview


class DepthInterpolationTests(unittest.TestCase):
    options = dict(x_roi_mm=(-2.5, 2.5), y_roi_mm=(-.5, .5),
                   axis_x_roi_mm=(-.5, .5), axis_y_roi_mm=(-.5, .5))

    def image(self, dose):
        image = sitk.GetImageFromArray(dose)
        image.SetSpacing((1., 1., .5))
        return image

    def test_two_mm_averages_raw_slices_three_and_four_for_all_views(self):
        dose = np.ones((6, 3, 5))
        dose[3] = [1., 5., 100., 5., 1.]
        dose[4] = [1., 10., 0., 10., 1.]
        image = self.image(dose)
        result = analyze(image, 2., **self.options)
        expected = (dose[3]+dose[4])/2
        np.testing.assert_allclose(result["profiles_Gy"][0], expected[1])
        np.testing.assert_allclose(result["maps_Gy"][0], expected[1:2])
        sample = result["depth_samples"][0]
        self.assertEqual(sample["source_indices"], [3, 4])
        self.assertEqual(sample["source_centers_mm"], [1.75, 2.25])
        self.assertEqual(sample["weights"], [.5, .5])
        self.assertEqual(sample["label"], "Interpolated at 2 mm")
        self.assertEqual(result["depth_indices"], [None])
        np.testing.assert_allclose(overview_maps(image, sample, (-.5, .5), (-.5, .5))["xy_Gy"], expected)
        figures = [plot_depth_maps(image, result, (-2.5, 2.5), (-.5, .5), (-.5, .5), (-.5, .5)),
                   plot_overview(image, result, (-2.5, 2.5), (-.5, .5), (-.5, .5), (-.5, .5))]
        for figure in figures:
            np.testing.assert_allclose(figure.axes[0].images[0].get_array(), expected)
            self.assertIn("Interpolated at 2 mm", figure.axes[0].get_title())
        json.dumps(sample, allow_nan=False)

    def test_exact_centres_preserve_slices_and_arbitrary_depths_recover_linear_gradient(self):
        z = (np.arange(6)+.5)*.5
        xy = np.arange(15.).reshape(3, 5)
        image = self.image(2*z[:, None, None]+xy)
        result = analyze(image, (.25, 1.9, 2.75), **self.options)
        for depth, profile in zip((.25, 1.9, 2.75), result["profiles_Gy"]):
            np.testing.assert_allclose(profile, 2*depth+xy[1])
        self.assertEqual(result["depth_samples"][0]["source_indices"], [0])
        self.assertEqual(result["depth_samples"][0]["weights"], [1.])
        self.assertEqual(result["depth_samples"][2]["source_indices"], [5])
        np.testing.assert_allclose(result["depth_samples"][1]["weights"], [.7, .3])
        exact = analyze(image, 0., **self.options, slice_index=3)
        np.testing.assert_allclose(exact["profiles_Gy"][0], 2*1.75+xy[1])
        self.assertEqual(exact["depth_indices"], [3])

    def test_depth_extrapolation_and_borrowing_slices_outside_roi_are_rejected(self):
        image = self.image(np.ones((6, 3, 5)))
        for target in (0., .1, 2.9, 3.):
            with self.assertRaisesRegex(ValueError, "extrapolation"):
                analyze(image, target, **self.options)
        with self.assertRaisesRegex(ValueError, "extrapolation"):
            analyze(image, 2., **self.options, depth_roi_mm=(2., 3.))


if __name__ == "__main__":
    unittest.main()
