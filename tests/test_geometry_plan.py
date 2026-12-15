import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from minibeam.analysis import analytical_dose
from minibeam.gui.analytical_dose import ANALYTICAL
from minibeam.gui.commands import SIMULATIONS, build_command
from minibeam.gui.geometry_plan import check_replay_aperture, read_plan, save_plan, transfer_geometry
from minibeam.io.structures import structure_definitions
from minibeam.simulation import workflow


REPO = Path(__file__).resolve().parents[1]


class GeometryPlanTests(unittest.TestCase):
    def test_monte_carlo_report_to_analytical_water_and_back(self):
        values = {'target': 'water', 'source-model': 'exit-disc', 'applicator-mm': '70',
                  'field-mode': 'template', 'pattern': 'slits17', 'collimator-angle-deg': '23',
                  'water-size-mm': '20 24 20', 'dose-spacing-mm': '1 2 1',
                  'beam-direction': '+z', 'beam-vector': '.1 -.2 1', 'beam-target-mm': '1 -2 8'}
        mc = workflow.preview(values, REPO)
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            report = folder / 'run.json'
            report.write_text(json.dumps(mc))
            task, engine, planned = read_plan(report, REPO)
            dest, notes = transfer_geometry(task, engine, planned, True)
            self.assertEqual(notes, [])
            output = folder / 'analytical'
            command = build_command(ANALYTICAL[task], dict(dest, output=output), REPO)
            parser = argparse.ArgumentParser()
            analytical_dose.add_arguments(parser)
            analytical_dose.main(parser.parse_args(command[4:]))
            task, engine, planned = read_plan(output, REPO)
            dest, notes = transfer_geometry(task, engine, planned, False)
            self.assertEqual(notes, [])
            cmd = build_command(SIMULATIONS[task], dest, REPO, check_paths=False)
            parser = argparse.ArgumentParser()
            workflow.arguments(parser)
            args = workflow.normalize(parser.parse_args(cmd[2:]))
            self.assertEqual(args.pattern, 'slits17')
            self.assertEqual(args.collimator_angle_deg, 23)
            self.assertEqual(args.beam_target_mm, [1, -2, 8])
            self.assertEqual(args.water_size_mm, [20, 24, 20])
            self.assertEqual(args.dose_spacing_mm, [1, 2, 1])
            np.testing.assert_allclose(args.beam_vector, mc['water_placement']['beam_native_physical_direction'])

    def test_ct_plan_and_legacy_report_keep_mask_roles_and_aperture(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp).resolve()  # Resolved: on macOS /var links to /private/var.
            for name in ('ct.mha', 'body.mha', 'lesion.mha'):
                (folder / name).touch()
            values = {'ct': 'ct.mha', 'body-mask': 'body.mha', 'target-mask': 'lesion.mha',
                      'beam-direction': '+y', 'beam-target-mm': '11 12 13', 'field-mode': 'jaws',
                      'applicator-mm': '30', 'jaw-positions-mm': '-4 8 -6 5', 'collimator-angle-deg': '17',
                      'spacing-mm': '1 2 2', 'output': 'old-run', 'events': '99'}
            file = folder/'geometry.json'
            save_plan(file, 'ct', True, values, folder)
            task, engine, planned = read_plan(file, folder)
            self.assertNotIn('output', planned)
            self.assertNotIn('events', planned)
            dest, notes = transfer_geometry(task, engine, planned, False)
            self.assertEqual(dest['source-model'], 'phase-space')
            self.assertTrue(any('matching' in note for note in notes))
            self.assertEqual(dest['dose-spacing-mm'], '1 2 2')

            report = folder/'run.json'
            components = {'source_model': 'full-machine', 'applicator_mm': 30, 'field_mode': 'jaws',
                          'collimator_settings': {'rotation_deg': 17., 'jaws': {'positions_mm': [-4, 8, -6, 5]}}}
            phase = folder/'beam'/'phase_space.root'
            phase.parent.mkdir()
            phase.touch()
            (phase.parent/'run.json').write_text(json.dumps(dict(kind='beam_phase_space', status='complete', components=components)))
            report.write_text(json.dumps(dict(kind='ct_replay', status='complete', ct={'path': 'ct.mha'},
                phase_space={'path': 'beam/phase_space.root'}, beam_components=components,
                beam_placement={'beam_target_mm': [11, 12, 13], 'beam_direction': '+y',
                                'body_mask': {'path': 'body.mha'}, 'target_mask': {'path': 'lesion.mha'}},
                dose_spacing_mm=[1, 2, 2],
                structures=[{'name': 'Body', 'mask': {'path': 'body.mha'}},
                            {'name': 'Lesion', 'mask': {'path': 'lesion.mha'}}])))
            check_replay_aperture(phase, dest)
            with self.assertRaisesRegex(ValueError, 'does not match'):
                check_replay_aperture(phase, dict(dest, **{'collimator-angle-deg': '0'}))
            task, engine, planned = read_plan(report, REPO)
            dest, _ = transfer_geometry(task, engine, planned, True)
            self.assertEqual(dest['target-mask'], str(folder/'lesion.mha'))
            self.assertEqual(dest['jaw-positions-mm'], '-4 8 -6 5')
            self.assertEqual([entry['name'] for entry in structure_definitions(dest['structures'])], ['Body', 'Lesion'])

    def test_nonwater_box_requires_notice_and_multifield_requires_field(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            path = folder/'run.json'
            path.write_text(json.dumps(dict(kind='multi_field')))
            with self.assertRaisesRegex(ValueError, 'individual field'):
                read_plan(path, REPO)
            path.write_text(json.dumps(dict(kind='water_box', target_material={'id': 'air'},
                geometry={'phantom_size_mm': [20, 20, 20], 'dose_spacing_mm': [1, 1, 1]})))
            task, engine, values = read_plan(path, REPO)
            _, notes = transfer_geometry(task, engine, values, True)
            self.assertTrue(any('uses water' in message for message in notes))
