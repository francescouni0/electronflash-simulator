"""Public geometry helpers. Set EFSIM_NATIVE_INTEGRATION=1 for real Gate checks."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from zipfile import ZipFile

import numpy as np

from minibeam.geometry import Frame, add_applicator, add_collimator, add_head, add_reference_applicator
from minibeam.simulation.egs_machine import APPLICATORS_MM, load_machine
from scripts.export_geometry_kit import export_kit


class GeometryTests(unittest.TestCase):
    def test_kit_runs_without_installed_simulator_or_patient_data(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / 'kit.zip'
            export_kit(path)
            with ZipFile(path) as archive:
                self.assertIsNone(archive.testzip())
                archive.extractall(work)
            root = Path(work) / 'electronflash-geometry'
            self.assertEqual({p.name for p in root.iterdir()}, {'src', 'README.md', 'EGS', 'SHA256SUMS'})
            self.assertFalse((root/'src/minibeam/gui').exists())
            for record in (root/'SHA256SUMS').read_text().splitlines():
                digest, name = record.split('  ', 1)
                self.assertEqual(digest, hashlib.sha256((root/name).read_bytes()).hexdigest())
            # Ignore installed copies and verify where the archive resolves its inputs.
            subprocess.run([sys.executable, '-I', '-c', '''
from pathlib import Path
import sys
sys.path.insert(0, str(Path('src').resolve()))
from minibeam.geometry import add_head
from minibeam.simulation.egs_machine import REFERENCE, load_machine, materials_from_pegs
assert REFERENCE == Path('EGS').resolve()
assert 'minibeam.io.runs' not in sys.modules
assert 'minibeam.simulation.workflow' not in sys.modules
assert 'AIR521ICRU' in materials_from_pegs()
assert load_machine(70)['applicator_mm'] == 70
'''], cwd=root, check=True)
            with self.assertRaises(FileExistsError):
                export_kit(path)

    def test_attachment_coordinates_and_validation(self):
        rotation = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
        mount = Frame([11, 12, 13], rotation)
        np.testing.assert_equal(mount.shifted([0, 0, 20]).point([3, 5, 0]), [31, 15, 18])
        for bad in (np.diag([-1, 1, 1]), np.eye(3) * 2, np.eye(2)):
            with self.assertRaises(ValueError):
                Frame(rotation=bad)
        with self.assertRaises(ValueError):
            Frame([0, np.nan, 0])

    def test_reference_head_is_independent_of_applicator(self):
        def upstream(diameter, energy):
            model = load_machine(diameter, energy)
            layers = [layer for layer in model['layers']
                      if layer['component'] != model['components'][-1]['name']]
            self.assertAlmostEqual(layers[-1]['z_max_mm'], model['head_end_z_mm'])
            return model['components'][:-1], layers

        for diameter in APPLICATORS_MM:
            for energy in (7, 9):
                self.assertEqual(upstream(diameter, energy), upstream(30, 9))

    def test_reject_invalid_geometry_before_touching_simulation(self):
        valid = dict(attach_to=Frame(), inner_diameter_mm=20, wall_thickness_mm=2, length_mm=20)
        for override in (dict(inner_diameter_mm=0), dict(wall_thickness_mm=-1), dict(length_mm=np.nan),
                         dict(tilt_deg=90), dict(bevel_deg=-90), dict(azimuth_deg=np.inf),
                         dict(tilt_deg=45, bevel_deg=45)):
            with self.subTest(override=override), self.assertRaises(ValueError):
                add_applicator(None, **{**valid, **override})


@unittest.skipUnless(os.environ.get('EFSIM_NATIVE_INTEGRATION') == '1', 'opt-in native geometry')
class NativeGeometryTests(unittest.TestCase):
    def test_split_and_original_reference_geometry_agree(self):
        import opengate as gate
        from minibeam.sources import add_full_beamline

        for diameter in APPLICATORS_MM:
            with self.subTest(diameter=diameter):
                split, whole = gate.Simulation(), gate.Simulation()
                head = add_head(split, exit_z_mm=-7)
                app = add_reference_applicator(split, head=head, applicator_mm=diameter)
                source = add_full_beamline(whole, applicator_mm=diameter, exit_z_mm=app.exit.origin_mm[2])
                np.testing.assert_allclose(head.source.position.translation, source.position.translation)
                np.testing.assert_equal(head.source.energy.spectrum_weights, source.energy.spectrum_weights)
                self.assertEqual(split.world.material, whole.world.material)
                self.assertAlmostEqual(app.bore.volume.translation[2] + app.bore.volume.dz, app.exit.origin_mm[2])
                self.assertAlmostEqual(app.bore.radius_mm, diameter / 2)

                def regions(sim):
                    return [v for v in sim.volume_manager.volumes.values() if '_region_' in v.name]

                self.assertEqual(len(split.volume_manager.volumes), len(whole.volume_manager.volumes))
                for a, b in zip(regions(split), regions(whole), strict=True):
                    self.assertEqual(a.material, b.material)
                    for key in ('rmin1', 'rmax1', 'rmin2', 'rmax2', 'dz', 'translation'):
                        np.testing.assert_allclose(getattr(a, key), getattr(b, key), atol=1e-10)

    def test_bevel_and_tilt_use_distinct_planes_and_preserve_the_head(self):
        import opengate as gate

        sim = gate.Simulation()
        sim.world.material = 'G4_Galactic'
        head = add_head(sim, events=None, use_beamline_air=False)
        self.assertIsNone(head.source)
        self.assertFalse(sim.source_manager.sources)
        self.assertEqual(sim.world.material, 'G4_Galactic')
        app = add_applicator(sim, attach_to=head.exit, inner_diameter_mm=40, length_mm=80,
                             wall_thickness_mm=4, tilt_deg=30, azimuth_deg=90, bevel_deg=15)
        np.testing.assert_allclose(app.exit.origin_mm, [0, 40, 40 * np.sqrt(3)], atol=1e-9)
        np.testing.assert_allclose(app.exit.rotation[:, 2], [0, 1/np.sqrt(2), 1/np.sqrt(2)], atol=1e-9)
        # Sample the actual Geant4 solids in world coordinates. Reversing a
        # Boolean rotation can pass axis/centre tests while cutting the wrong face.
        for volume in app.volumes:
            volume.construct_solid()
            points = [volume.g4_solid.GetPointOnSurface() for _ in range(1000)]
            world = np.array([[p[i] for i in range(3)] for p in points]) @ volume.rotation.T + volume.translation
            end = (world - app.exit.origin_mm) @ app.exit.rotation[:, 2]
            self.assertAlmostEqual(world[:, 2].min(), 0., places=6)
            self.assertAlmostEqual(end.max(), 0., places=6)

    def test_insert_uses_bore_coordinates_and_rejects_bad_placements(self):
        import opengate as gate

        sim = gate.Simulation()
        app = add_applicator(sim, attach_to=Frame(), inner_diameter_mm=20, length_mm=50,
                             wall_thickness_mm=1, tilt_deg=30, bevel_deg=-20)
        def insert(name, z, width=8):
            box = gate.geometry.volumes.BoxVolume(name=name)
            box.size = [width, 8, 2]
            return add_collimator(sim, parent=app.bore, geometry=box, position_from_exit_mm=z, rotation_deg=90)

        first = insert('first', -10)
        self.assertEqual(first.mother, app.bore.volume.name)
        np.testing.assert_allclose(first.translation, [0, 0, 15])
        np.testing.assert_allclose(first.rotation[:, 0], [0, 1, 0], atol=1e-10)
        for z, width in ((-49, 8), (-2, 8), (-20, 19), (-11, 8), (np.inf, 8)):
            with self.assertRaises(ValueError):
                insert('bad', z, width)
            self.assertNotIn('bad', sim.volume_manager.volumes)
        insert('second', -25)
        with self.assertRaises(ValueError):
            add_collimator(sim, parent=app.bore, geometry=first, position_from_exit_mm=-35)

    def test_independent_example_transports_and_exports_native_geometry(self):
        from opengate.managers import create_sim_from_json

        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / 'kit.zip'
            export_kit(path)
            with ZipFile(path) as archive:
                archive.extractall(work)
            copied = Path(work) / 'electronflash-geometry/src/geometry_example.py'
            for design in ('angled', 'custom', 'reference'):
                with self.subTest(design=design):
                    out = Path(work) / design
                    result = subprocess.run([sys.executable, str(copied), '--design', design, '--output',
                                             str(out), '--events', '50'], cwd=work, text=True,
                                            env={k: v for k, v in os.environ.items() if k != 'PYTHONPATH'},
                                            capture_output=True, timeout=90)
                    self.assertEqual(result.returncode, 0, result.stdout[-2000:] + result.stderr[-2000:])
                    self.assertEqual(json.loads((out/'stats.json').read_text())['events']['value'], 50)
                    restored = create_sim_from_json(out/'simulation.json')
                    self.assertTrue(restored.check_volumes_overlap)
                    insert = restored.volume_manager.get_volume('my_insert')
                    self.assertEqual(insert.operation, 'subtract')
                    self.assertTrue(insert.mother.startswith('applicator_'))
                    self.assertEqual(insert.material, 'G4_W')
