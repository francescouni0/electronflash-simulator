"""Replay-all must preserve every particle with a compatible worker count."""
from types import ModuleType, SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk

from minibeam.simulation.phase_space_source import replay_execution, add_particle_source
from simulations import ct


class ReplayExecutionTests(unittest.TestCase):
    def test_all_records_choose_largest_compatible_count_and_disjoint_ranges(self):
        for available, requested, expected in ((12, 5, 4), (14, 5, 2), (13, 5, 1), (3, 5, 3), (15, 5, 5)):
            with self.subTest(available=available):
                execution = replay_execution(None, requested, available)
                self.assertEqual(execution, dict(events=available, threads=expected, requested_threads=requested))
                source = SimpleNamespace()
                sim = SimpleNamespace(add_source=lambda *args: source)
                add_particle_source(sim, 'fixture.root', available, expected)
                starts = source.entry_start if expected > 1 else [source.entry_start]
                covered = [entry for start in starts for entry in range(start, start+source.n)]
                self.assertEqual(covered, list(range(available)))

    def test_explicit_counts_stay_strict_and_recycling_remains_disabled(self):
        self.assertEqual(replay_execution(10, 5, 14)['threads'], 5)
        for events, threads, available in ((12, 5, 14), (16, 4, 14), (None, 0, 14), (None, 2, 0)):
            with self.assertRaises(ValueError):
                replay_execution(events, threads, available)

    def test_ct_builder_resolves_threads_before_transport_initialization(self):
        # Stop at positioning: this regression exercises the failing build path
        # without importing Geant4, reading production input or running transport.
        import argparse
        parser = argparse.ArgumentParser()
        ct.add_arguments(parser)
        args = parser.parse_args(['--ct', 'fixture.mhd', '--phase-space', 'fixture.root',
                                  '--output', 'unused', '--threads', '5', '--ct-positioning', 'patient',
                                  '--body-mask', 'body.mhd', '--target-mask', 'target.mhd'])
        image = sitk.GetImageFromArray(np.zeros((3, 3, 3), dtype=np.int16))
        gate, geometry, materials = (ModuleType(name) for name in ('opengate', 'opengate.geometry', 'opengate.geometry.materials'))
        materials.HounsfieldUnit_to_material = lambda *a: None
        upstream = dict(status='complete', kind='beam_phase_space', source={})
        with patch.dict('sys.modules', {'opengate': gate, 'opengate.geometry': geometry, 'opengate.geometry.materials': materials}), \
             patch('minibeam.simulation.ct_preparation.load_cached_ct',
                   return_value=(image, {}, 'native-test-hash', {'key':'test-native-key'})), \
             patch.object(ct, 'input_metadata', return_value=(upstream, 'post-collimator')), \
             patch.object(ct, 'phase_geometry', return_value=dict(forward_entries=14, z_max=1.)), \
             patch.object(sitk, 'ReadImage', return_value=image), \
             patch.object(ct, 'patient_placement', side_effect=RuntimeError('stopped before transport')):
            with self.assertRaisesRegex(RuntimeError, 'stopped before transport'):
                ct.build(args)
        self.assertEqual(args.events, 14)
        self.assertEqual(args.threads, 2)


if __name__ == '__main__':
    unittest.main()
