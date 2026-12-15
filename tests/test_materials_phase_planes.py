"""User-facing material, bore and recording configuration without transport."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import uproot

from minibeam.analysis.phase_space import export_forward
from minibeam.analysis.water_box import plot_setup
from minibeam.gui.commands import SIMULATIONS, build_command, defaults
from minibeam.gui.ct_viewer import preview_beam
from minibeam.simulation.egs_machine import load_machine
from minibeam.simulation.native_jobs import check_outputs
from minibeam.simulation.phase_space_source import input_metadata, phase_plane_metadata
from minibeam.simulation.workflow import (
    add_phase_planes, arguments, build, normalize, preview, saved_metadata, validate,
)


class Model:
    def __init__(self):
        self.world = SimpleNamespace(size=[1000.] * 3, material='G4_AIR')
        self.volumes = {}
        self.actors = {}
        self.parallel_worlds = []
        self.physics_manager = SimpleNamespace(set_production_cut=lambda *args: None)

    def add_parallel_world(self, name):
        self.parallel_worlds.append(name)

    def add_volume(self, kind, name):
        volume = SimpleNamespace(name=name, kind=kind)
        self.volumes[name] = volume
        return volume

    def add_actor(self, kind, name):
        actor = SimpleNamespace(name=name, kind=kind, dose=SimpleNamespace(), edep_uncertainty=SimpleNamespace())
        self.actors[name] = actor
        return actor


class ConfigurableGeometryTests(unittest.TestCase):
    def test_bore_preserves_terminal_wall_and_changes_only_applicator_material(self):
        original = load_machine(70)
        changed = load_machine(70, applicator_bore_mm=64, applicator_material='aluminum')
        self.assertEqual(changed['applicator_geometry']['inner_diameter_mm'], 64.)
        self.assertEqual(changed['applicator_geometry']['wall_thickness_mm'], 5.)
        self.assertEqual(changed['layers'][-1]['upper_radii_mm'], [0., 32., 37., 500.])
        self.assertEqual(changed['layers'][-1]['regions'][1]['material'], 'G4_Al')
        self.assertEqual(changed['layers'][0], original['layers'][0])
        app = changed['components'][-1]['name']
        taper = next(layer for layer in changed['layers'] if layer['component'] == app)
        self.assertEqual(taper['lower_radii_mm'][1], 40.)
        self.assertEqual(taper['upper_radii_mm'][1], 32.)
        with self.assertRaisesRegex(ValueError, 'envelope'):
            load_machine(70, applicator_bore_mm=1000.)

    def test_checkbox_enables_numbered_planes_and_keeps_the_final_recording(self):
        form = SIMULATIONS['beam']
        values = dict(defaults(form), **{'phase-space-planes-mm': '-20 8 15'})
        self.assertNotIn('--phase-space-planes-mm', build_command(form, values, Path.cwd(), check_paths=False))
        values.update({'extra-phase-planes': '1', 'field-mode': 'template', 'pattern': 'slits17'})
        command = build_command(form, values, Path.cwd(), check_paths=False)
        pos = command.index('--phase-space-planes-mm')
        self.assertEqual(command[pos + 1:pos + 4], ['-20', '8', '15'])
        report = preview(values, Path.cwd())
        planes = report['geometry']['phase_space_planes']
        self.assertEqual([p['filename'] for p in planes], [
            'phase_space.root', 'phase_space_01.root', 'phase_space_02.root', 'phase_space_03.root'])
        self.assertEqual([p['stage'] for p in planes], ['post-collimator', 'diagnostic', 'post-collimator', 'post-collimator'])
        sim = Model()
        add_phase_planes(sim, planes, 1002.)
        self.assertEqual(sim.volumes['phase_plane_01'].kind, 'Tubs')
        self.assertEqual(sim.volumes['phase_plane_01'].mother, planes[1]['mother'])
        self.assertEqual(sim.volumes['phase_plane_02'].translation, [0., 0., 8.])
        self.assertEqual(sim.actors['PhaseSpace03'].output_filename, 'phase_space_03.root')
        for bad in ('2', '8 8'):
            with self.assertRaises(ValueError):
                preview(dict(values, **{'phase-space-planes-mm': bad}), Path.cwd())

    def test_side_planes_are_downstream_diagnostics_with_separate_worlds(self):
        form = SIMULATIONS['beam']
        values = {**defaults(form), 'extra-phase-planes': '1'}
        with self.assertRaisesRegex(ValueError, 'at least one'):
            build_command(form, values, Path.cwd(), check_paths=False)
        values.update({'phase-space-x-planes-mm': '-80 80', 'phase-space-y-planes-mm': '80'})
        command = build_command(form, values, Path.cwd(), check_paths=False)
        self.assertNotIn('--phase-space-planes-mm', command)
        self.assertIn('--phase-space-x-planes-mm', command)
        self.assertIn('--phase-space-y-planes-mm', command)
        report = preview(values, Path.cwd())
        planes = report['geometry']['phase_space_planes']
        self.assertEqual([(p['axis'], p['position_mm']) for p in planes[1:]], [('x', -80.), ('x', 80.), ('y', 80.)])
        self.assertTrue(all(p['stage'] == 'diagnostic' for p in planes[1:]))
        sim = Model()
        add_phase_planes(sim, planes, 1002.)
        self.assertEqual(sim.parallel_worlds, ['phase_space_x_world', 'phase_space_y_world'])
        for index, dimension in ((1, 0), (2, 0), (3, 1)):
            volume = sim.volumes[f'phase_plane_{index:02}']
            plane = planes[index]
            self.assertEqual(volume.size[dimension], .001)
            self.assertEqual(volume.translation[dimension], plane['position_mm'])
            self.assertAlmostEqual(volume.translation[2] - volume.size[2] / 2, plane['z_start_mm'])
            self.assertEqual(sim.actors[plane['actor']].steps_to_store, 'entering')
        front = plot_setup(report).axes[2]
        self.assertTrue({'X side planes', 'Y side planes'} <= set(front.get_legend_handles_labels()[1]))
        with self.assertRaisesRegex(ValueError, 'X planes must be separated'):
            preview({**values, 'phase-space-x-planes-mm': '80 80'}, Path.cwd())
        with self.assertRaisesRegex(ValueError, 'only to Save phase space'):
            preview({**values, 'target': 'water'}, Path.cwd())

    def test_saved_plane_preserves_selected_geometry_and_forward_export(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata = preview({'target': 'beam', 'applicator-bore-mm': '66',
                                'phase-space-planes-mm': '-20 8'}, root)
            metadata['status'] = 'complete'
            (root/'run.json').write_text(json.dumps(metadata))
            (root/'stats.json').write_text(json.dumps({'events': {'value': 1}}))
            planes = metadata['geometry']['phase_space_planes']
            for plane in planes:
                path = root / plane['filename']
                columns = {f'PrePosition_{axis}': np.array([plane['z_mm'] if axis == 'Z' else 0.])
                           for axis in 'XYZ'}
                columns.update({f'PreDirection_{axis}': np.array([float(axis == 'Z')]) for axis in 'XYZ'})
                columns.update(KineticEnergy=np.array([8.]), Weight=np.array([1.]), PDGCode=np.array([11]))
                with uproot.recreate(path) as stream:
                    stream.mktree(plane['actor'], {key: value.dtype for key, value in columns.items()})
                    stream[plane['actor']].extend(columns)
            self.assertEqual(check_outputs(root, metadata), 1)
            diagnostic, downstream = (root / p['filename'] for p in planes[1:])
            with self.assertRaisesRegex(ValueError, 'diagnostic'):
                saved_metadata(diagnostic)
            with patch.dict('os.environ', EFSIM_PHASE_SPACE_CACHE=str(root / 'cache')):
                copied = root/'forward.root'
                export_forward(downstream, copied)
            upstream, stage = input_metadata(copied)
            self.assertEqual(stage, 'post-collimator')
            self.assertEqual(phase_plane_metadata(copied, upstream)['z_mm'], 8.)
            self.assertEqual(preview_beam({'source-model':'phase-space', 'phase-space':str(copied)}, root),
                             (66., 8.0005, True))
            diagnostic.unlink()
            with self.assertRaises(FileNotFoundError):
                check_outputs(root, metadata)

    def test_box_material_reaches_geometry_and_records_dose_to_material(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp)
            form = SIMULATIONS['water-box']
            values = dict(defaults(form), **{'source-model': 'exit-disc', 'target-material': 'pmma',
                                            'output': str(output)})
            command = build_command(form, values, Path.cwd(), check_paths=False)
            parser = argparse.ArgumentParser()
            arguments(parser)
            args = normalize(parser.parse_args(command[2:]))
            fake_gate = SimpleNamespace(Simulation=Model)
            with patch.dict('sys.modules', opengate=fake_gate):
                with patch('minibeam.simulation.electronflash.add_exit_source'):
                    sim, _, report = build(args)
            self.assertEqual(sim.volumes['phantom'].material, 'G4_PLEXIGLASS')
            self.assertEqual(sim.actors['phantom_dose'].score_in, 'material')
            self.assertEqual(report['target_material']['id'], 'pmma')
            self.assertIn('Gy to PMMA', report['dose_units'])
            args.target = 'beam'
            with self.assertRaisesRegex(ValueError, 'homogeneous box'):
                validate(args)
