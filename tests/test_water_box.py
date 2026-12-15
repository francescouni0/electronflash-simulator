"""Physical ROI means and requested depths on an anisotropic water grid."""
import unittest
import numpy as np
import SimpleITK as sitk
from pathlib import Path
import json
import tempfile
from minibeam.analysis.water_box import analyze, overview_maps, plot_depth_maps, plot_overview, plot_setup
from minibeam.simulation.water_geometry import preview_setup
from minibeam.gui.commands import SIMULATIONS, defaults, workflow_for


class WaterAnalysisTests(unittest.TestCase):
    def test_single_slice_overrides_depth_list_and_scalar_depth_is_supported(self):
        values = np.arange(4.)[:, None, None]*100 + np.arange(3.)[None, :, None]*10 + np.arange(5.)[None, None, :]
        image = sitk.GetImageFromArray(values)
        image.SetSpacing((1., 2., 3.))
        options = dict(x_roi_mm=(-2.5, 2.5), y_roi_mm=(-1., 2.),
                       axis_x_roi_mm=(-.5, .5), axis_y_roi_mm=(-1., 1.))
        single = analyze(image, (1., 4., 10.), **options, slice_index=2)
        self.assertEqual(single["depth_indices"], [2])
        self.assertEqual(single["sampled_depths_mm"], [7.5])
        self.assertEqual(single["profiles_Gy"].shape, (1, 5))
        self.assertEqual(single["maps_Gy"].shape[0], 1)
        np.testing.assert_allclose(single["profiles_Gy"][0], np.arange(5.)+200+40/3)
        exact = analyze(image, 7.5, **options)
        np.testing.assert_allclose(single["profiles_Gy"], exact["profiles_Gy"])
        interpolated = analyze(image, 8., **options)
        np.testing.assert_allclose(interpolated["profiles_Gy"], single["profiles_Gy"]+100/6)
        for index in (-1, 4, True, 1.2):
            with self.assertRaises(ValueError):
                analyze(image, 1., **options, slice_index=index)
        with self.assertRaises(ValueError):
            analyze(image, 1., **options, slice_index=2, depth_roi_mm=(0., 3.))

    def test_overview_keeps_whole_box_and_uses_labelled_band_means(self):
        values = np.arange(4.)[:, None, None]*100 + np.arange(3.)[None, :, None]*10 + np.arange(5.)[None, None, :]
        image = sitk.GetImageFromArray(values)
        image.SetSpacing((1., 2., 3.))
        result = analyze(image, (1.5, 8.), (-1.5, 1.5), (-1., 2.), (-.5, .5), (-1., 1.))
        overview = overview_maps(image, 0, (-1., 2.), (-.5, .5))
        self.assertEqual(overview["xy_Gy"].shape, (3, 5))
        np.testing.assert_allclose(overview["xz_Gy"][0], np.arange(5.)+40/3)
        np.testing.assert_allclose(overview["yz_Gy"][0], np.arange(3.)*10+2)
        np.testing.assert_allclose(result["field_depth_dose_Gy"], np.arange(4.)*100+2+40/3)
        maps = plot_depth_maps(image, result, (-1.5, 1.5), (-1., 2.), (-.5, .5), (-1., 1.))
        self.assertEqual(maps.axes[0].get_xlim(), (-2.5, 2.5))
        self.assertEqual(maps.axes[0].get_ylim(), (-3., 3.))
        self.assertEqual(float(maps.axes[0].get_aspect()), 1.)
        volume = plot_overview(image, result, (-1.5, 1.5), (-1., 2.), (-.5, .5), (-1., 1.))
        self.assertEqual(volume.axes[1].get_ylim(), (12., 0.))

    def test_water_and_thin_slab_use_explicit_dimensions(self):
        root=Path(__file__).resolve().parents[1]
        water=preview_setup(defaults(SIMULATIONS['water-box']),root)
        slab=preview_setup(dict(defaults(SIMULATIONS['water-box']),**{'water-size-mm':'100 100 .5','dose-spacing-mm':'1.25 1.25 .1'}),root)
        self.assertEqual(water['geometry']['phantom_size_mm'],[100.,100.,100.])
        self.assertEqual(water['geometry']['dose_grid_size'],[80,80,80])
        self.assertEqual(slab['geometry']['dose_grid_size'],[80,80,5])
        for report in (water,slab):
            g=report['geometry'];self.assertAlmostEqual(g['phantom_z_mm']-g['phantom_size_mm'][2]/2,g['final_collimator_exit_mm'][2]+1.)
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        FigureCanvasAgg(plot_setup(water)).draw()

    def test_replay_preview_inherits_pattern_without_adding_tungsten_twice(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'phase_space.root';path.touch()
            upstream=preview_setup(defaults(workflow_for('beam','exit-disc',field_mode='template',pattern='slits23_1_1')),folder)
            upstream.update(status='complete',actual_events=1,source={})
            (path.parent/'run.json').write_text(json.dumps(upstream))
            values=dict(defaults(workflow_for('water-box','phase-space')),**{'phase-space':str(path)})
            report=preview_setup(values,folder)
            self.assertFalse(report['components']['collimator_present'])
            self.assertTrue(report['components']['inherited_beam_components']['collimator_present'])
            self.assertEqual(report['geometry']['slits'],23)
            self.assertEqual(report['geometry']['phantom_size_mm'],[100.,100.,100.])

    def test_roi_means_and_depth_selection(self):
        values = np.arange(4.)[:, None, None]*100 + np.arange(3.)[None, :, None]*10 + np.arange(5.)[None, None, :]
        image = sitk.GetImageFromArray(values)
        image.SetSpacing((1., 2., 3.))
        result = analyze(image, (1.5, 8.), (-2.5, 2.5), (-1., 2.), (-.5, .5), (-1., 1.))
        np.testing.assert_allclose(result["profiles_Gy"][0], np.arange(5.) + 40/3)
        np.testing.assert_allclose(result["depth_dose_Gy"], np.arange(4.)*100+12)
        self.assertEqual(result["sampled_depths_mm"], [1.5, 8.])
        # Both contributing slice centres must stay inside the depth ROI.
        cropped = analyze(image, (6.,), (-2.5, 2.5), (-1., 2.), (-.5, .5), (-1., 1.), (3., 9.))
        self.assertEqual(cropped["depth_samples"][0]["source_indices"], [1, 2])
        self.assertEqual(cropped["depth_samples"][0]["weights"], [.5, .5])
        with self.assertRaisesRegex(ValueError, "extrapolation"):
            analyze(image, (3.,), (-2.5, 2.5), (-1., 2.), (-.5, .5), (-1., 1.), (3., 9.))
        for changes in ({"depths_mm": (13.,)}, {"x_roi_mm": (-3., 3.)},
                        {"y_roi_mm": (0., 0.)}, {"axis_x_roi_mm": (-4., 1.)}):
            options = dict(depths_mm=(1.5,), x_roi_mm=(-2.5, 2.5), y_roi_mm=(-1., 2.),
                           axis_x_roi_mm=(-.5, .5), axis_y_roi_mm=(-1., 1.))
            with self.assertRaises(ValueError):
                analyze(image, **dict(options, **changes))
