"""Compatibility and geometry constraints for interchangeable lab components."""
import unittest
from dataclasses import replace
from unittest.mock import patch
from minibeam.simulation.setups import resolve_setup, PATTERNS


class SetupTests(unittest.TestCase):
    def test_custom_water_preserves_entrance_and_exact_voxels(self):
        original = resolve_setup("film17")[0]
        custom = resolve_setup("film17", water_size_mm=(80., 60., 100.),
                               dose_spacing_mm=(.2, .5, 1.))[0]
        self.assertEqual(custom.phantom_size_mm, (80., 60., 100.))
        self.assertAlmostEqual(custom.phantom_z_mm - 50., original.phantom_z_mm - .25)
        self.assertEqual(resolve_setup("film17")[0], original)
        for size, spacing in (((1., 1.), (.1, .1, .1)),
                              ((1., 1., -1.), (.1, .1, .1)),
                              ((1., 1., 1.), (.3, .1, .1)),
                              ((1., 1., 1.), (.1, float("nan"), .1))):
            with self.assertRaises(ValueError):
                resolve_setup("film17", water_size_mm=size, dose_spacing_mm=spacing)

    def test_experiment_target_geometry(self):
        for case, radius, count, pitch, block, phantom in (
            ("film17", 35., 17, 3.1, (80., 80., 5.), (100., 100., .5)),
            ("mouse5", 5., 5, 2., (50., 50., 5.), (50., 50., 2.)),
        ):
            experiment, _, applicator, _, pattern = resolve_setup(case)
            self.assertEqual((applicator.radius_mm, pattern.count, pattern.pitch_mm),
                             (radius, count, pitch))
            self.assertEqual(pattern.block_size_mm, block)
            self.assertEqual(experiment.phantom_size_mm, phantom)
            self.assertEqual((applicator.exit_z_mm, pattern.center_z_mm,
                              experiment.phase_z_mm, experiment.phantom_z_mm),
                             (42.5, 48.9, 51.5, 51.85 if case == "film17" else 52.6))

    def test_components_can_change_independently(self):
        original = resolve_setup("film17")
        changed = resolve_setup("film17", applicator="disc40")
        self.assertEqual(changed[0], original[0])
        self.assertEqual(changed[4], original[4])
        self.assertEqual(changed[2].radius_mm, 20.)
        changed = resolve_setup("film17", pattern="slits5", source_radius_mm=23.)
        self.assertEqual(changed[0], original[0])
        self.assertEqual(changed[2].radius_mm, 23.)
        self.assertEqual(changed[4].count, 5)
        self.assertEqual(resolve_setup("film17")[2].radius_mm, 35.)

    def test_invalid_exit_disc_is_rejected(self):
        for radius in (0., -1., float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                resolve_setup("film17", source_radius_mm=radius)

    def test_overlapping_or_uncontained_geometry_is_rejected(self):
        original = PATTERNS["slits5"]
        for invalid in (replace(original, width_mm=3.),
                        replace(original, count=100),
                        replace(original, center_z_mm=51.)):
            with patch.dict(PATTERNS, slits5=invalid):
                with self.assertRaises(ValueError):
                    resolve_setup("mouse5")
