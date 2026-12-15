import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import numpy as np
import uproot

from minibeam.io.source import DEFAULT_SPECTRUM, load_spectrum
from minibeam.sources import add_archived_gate_source, add_exit_disc, add_full_beamline, add_phase_space
from simulations.ct import DIRECTIONS, get_ct_rotation


class SourceTests(unittest.TestCase):
    def test_spectrum_normalization(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "spectrum.csv"
            path.write_text("energy_MeV,weight\n1,1\n2,3\n")
            energy, weight = load_spectrum(path)
            np.testing.assert_allclose(energy, [1, 2])
            np.testing.assert_allclose(weight, [.25, .75])

    def test_nonphysical_spectra_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "spectrum.csv"
            for rows in ("1,1\n2,-1\n", "2,1\n1,1\n", "1,0\n2,0\n", "1,1\n2,nan\n"):
                path.write_text("energy_MeV,weight\n" + rows)
                with self.assertRaises(ValueError):
                    load_spectrum(path)

    def test_all_physical_beam_directions(self):
        native = np.diag([-1., -1., 1.])
        for key, direction in DIRECTIONS.items():
            rotation = get_ct_rotation(key, native)
            np.testing.assert_allclose(native @ rotation.T @ [0, 0, 1], direction)
            self.assertAlmostEqual(np.linalg.det(rotation), 1.)

    @patch('minibeam.simulation.electronflash.add_exit_source')
    def test_public_exit_disc_uses_bundled_spectrum_and_total_event_count(self, build):
        sim = SimpleNamespace(number_of_threads=4)
        self.assertIs(add_exit_disc(sim, diameter_mm=22, events=120, exit_z_mm=5, name='disc'), build.return_value)
        args, kwargs = build.call_args
        self.assertIs(args[0], sim)
        self.assertEqual((args[1].radius_mm, args[1].exit_z_mm), (11., 5.))
        self.assertEqual(args[2:], (DEFAULT_SPECTRUM, 30, 'e-'))
        self.assertEqual(kwargs, {'name': 'disc'})
        with self.assertRaisesRegex(ValueError, 'divisible'):
            add_exit_disc(sim, events=121)
        with self.assertRaisesRegex(ValueError, 'diameter'):
            add_exit_disc(sim, diameter_mm=-1)
        build.assert_called_once()

    @patch('minibeam.simulation.egs_machine.build_machine', return_value={'air_material': 'EGS_AIR521ICRU'})
    def test_public_full_beamline_returns_native_source_and_sets_its_air(self, build):
        sim = SimpleNamespace(number_of_threads=2, source_manager=Mock(), world=SimpleNamespace(material='G4_Galactic'))
        source = add_full_beamline(sim, events=32, applicator_mm=30, material_profile='archive', name='head')
        self.assertEqual(build.call_args.kwargs['events_per_thread'], 16)
        self.assertEqual(build.call_args.kwargs['applicator_mm'], 30)
        self.assertEqual(build.call_args.kwargs['teca_profile'], 'archive')
        sim.source_manager.get_source.assert_called_once_with('head_source')
        self.assertIs(source, sim.source_manager.get_source.return_value)
        self.assertEqual(sim.world.material, 'EGS_AIR521ICRU')

    @patch('minibeam.simulation.electronflash.add_discrete_disc')
    def test_archived_gate_source_uses_original_disc_and_spectrum(self, build):
        sim = SimpleNamespace(number_of_threads=2)
        self.assertIs(add_archived_gate_source(sim, events=10, z_mm=-25), build.return_value)
        args = build.call_args.args
        self.assertEqual((args[1].radius_mm, args[1].exit_z_mm), (3., -25))
        self.assertEqual(args[4:], (5, 'e-'))
        self.assertAlmostEqual(args[2][0], .1)
        self.assertAlmostEqual(args[3][0], .010140)

    def test_public_replay_prepares_forward_records_with_disjoint_worker_offsets(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary).resolve()  # Resolved: on macOS /var links to /private/var.
            path = root / 'phase_space.root'
            columns = {f'Pre{group}_{axis}': np.zeros(6) for group in ('Position', 'Direction') for axis in 'XYZ'}
            columns.update(PreDirection_Z=np.array([1, -1, 1, 1, -1, 1.]),
                           KineticEnergy=np.full(6, 9.), Weight=np.arange(1, 7, dtype=float),
                           PDGCode=np.full(6, 11, dtype=np.int32))
            with uproot.recreate(path) as output:
                tree = output.mktree('PhaseSpace', {key: values.dtype for key, values in columns.items()})
                tree.extend(columns)
            native_source = SimpleNamespace()
            sim = SimpleNamespace(number_of_threads=2, output_dir=root / 'run',
                                  add_source=Mock(return_value=native_source))
            with patch.dict('os.environ', EFSIM_PHASE_SPACE_CACHE=str(root / 'cache')):
                self.assertIs(add_phase_space(sim, path, name='incident'), native_source)
                self.assertEqual(native_source.n, 2)
                self.assertEqual(native_source.entry_start, [0, 2])
                self.assertEqual(Path(native_source.phsp_file), sim.output_dir / 'incident_incident.root')
                with open(native_source.phsp_file, 'rb') as stream, uproot.open(stream) as file:
                    np.testing.assert_array_equal(file['PhaseSpace']['Weight'].array(library='np'), [1, 3, 4, 6])
                with self.assertRaisesRegex(ValueError, 'only 4'):
                    add_phase_space(sim, path, events=6, name='unsupported')
                (root / 'run.json').write_text(json.dumps({'status': 'complete', 'kind': 'water_box'}))
                with self.assertRaisesRegex(ValueError, 'target-free'):
                    add_phase_space(sim, path, name='target-influenced')
            sim.add_source.assert_called_once_with('PhaseSpaceSource', 'incident')
