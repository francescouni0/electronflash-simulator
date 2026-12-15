"""Mouse geometry and GUI/transport agreement without running Geant4."""
import argparse
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk

from minibeam.analysis.ct_validation import aligned_dose, line_profile, plot_geometry
from minibeam.gui.commands import SIMULATIONS, workflow_for, defaults, build_command
from minibeam.gui.ct_viewer import preview_beam
from minibeam.simulation.ct_geometry import DIRECTIONS, placement
from minibeam.simulation.phase_space_source import add_particle_source, input_metadata
from minibeam.simulation.setups import resolve_setup
from minibeam.io.runs import ct_run_folder
from simulations import slab, ct

ROOT = Path(__file__).resolve().parents[1]


def ct_image():
    image = sitk.Image([21, 19, 17], sitk.sitkFloat32)
    image.SetSpacing([.4, .6, .8])
    image.SetOrigin([12., -8., 50.])
    # Signed and oblique axes expose transformations that an identity CT hides.
    angle = .3
    image.SetDirection([-np.cos(angle), np.sin(angle), 0.,
                        -np.sin(angle), -np.cos(angle), 0., 0., 0., 1.])
    return image


class MouseGeometryTests(unittest.TestCase):
    def test_open_field_builder_omits_tungsten_and_target_when_requested(self):
        class Simulation:
            def __init__(self):
                self.world = SimpleNamespace()
                self.volumes = {}
                self.actors = {}
                self.cuts = []
                self.physics_manager = SimpleNamespace(set_production_cut=lambda *cut: self.cuts.append(cut))

            def add_volume(self, kind, name):
                volume = SimpleNamespace(name=name)
                self.volumes[name] = volume
                return volume

            def add_source(self, *args):
                return SimpleNamespace(energy=SimpleNamespace(), position=SimpleNamespace(), direction=SimpleNamespace())

            def add_actor(self, kind, name):
                actor = SimpleNamespace(dose=SimpleNamespace(), edep_uncertainty=SimpleNamespace())
                self.actors[name] = actor
                return actor

        gate = SimpleNamespace(Simulation=Simulation, g4_units=SimpleNamespace(mm=1., MeV=1.))
        for phase_only in (True, False):
            with self.subTest(phase_only=phase_only), tempfile.TemporaryDirectory() as folder, \
                 patch.dict("sys.modules", opengate=gate):
                args = SimpleNamespace(source_model="exit-disc", case="mouse10", applicator=None, pattern=None, events=100,
                                       threads=2, seed=1, output=Path(folder), particle="e-",
                                       spectrum=None, physics="livermore", phase_space_only=phase_only)
                sim, _, metadata = slab.build(args)
                self.assertNotIn("collimator", sim.volumes)
                self.assertEqual("phantom" in sim.volumes, not phase_only)
                self.assertEqual("phantom_dose" in sim.actors, not phase_only)
                self.assertFalse(metadata["components"]["collimator_present"])
                self.assertEqual(metadata["geometry"]["source_radius_mm"], 5.)
                self.assertEqual("phase_plane" in sim.volumes,phase_only)
                if phase_only:self.assertAlmostEqual(sim.volumes["phase_plane"].translation[2], .002)
                self.assertEqual([cut[0] for cut in sim.cuts], ["world"] if phase_only else ["world", "phantom"])

    def test_open_preset_keeps_legacy_slits(self):
        experiment, app, source, pattern, block = resolve_setup("mouse10")
        self.assertEqual((app, source.radius_mm, pattern, block), ("disc10", 5., "open", None))
        self.assertEqual(resolve_setup("mouse5")[4].count, 5)
        self.assertEqual(resolve_setup("film17")[4].count, 17)

    def test_anatomical_aim_maps_to_beam_axis_for_all_directions(self):
        image = ct_image()
        target = image.TransformContinuousIndexToPhysicalPoint([6., 11., 5.])
        center = np.asarray(image.TransformContinuousIndexToPhysicalPoint([10., 9., 8.]))
        native_direction = np.asarray(image.GetDirection()).reshape(3, 3)
        for direction, beam in DIRECTIONS.items():
            with self.subTest(direction=direction):
                plan = placement(image, direction, target, phase_z_mm=42.605, clearance_mm=2.)
                rotation = np.asarray(plan["ct_rotation"])
                target_world = np.asarray(plan["ct_center_mm"]) + rotation @ native_direction.T @ (np.asarray(target)-center)
                np.testing.assert_allclose(target_world[:2], 0., atol=1e-12)
                np.testing.assert_allclose(rotation @ native_direction.T @ beam, [0, 0, 1], atol=1e-12)
                self.assertAlmostEqual(plan["ct_world_bounds_mm"][0][2], 44.605)
                np.testing.assert_allclose(plan["target_index_xyz"], [6, 11, 5])

    def test_invalid_target_and_conflicting_placement(self):
        image = ct_image()
        target = image.TransformIndexToPhysicalPoint([4, 5, 6])
        for changes in ({"target_mm": [0, 0, 0]}, {"clearance_mm": 0},
                        {"target_mm": target, "center_mm": [0, 0, 100]}):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                placement(image, **changes)

    def test_preview_uses_source_radius_and_shared_coordinates(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'phase_space.root';path.touch()
            (path.parent/'run.json').write_text(json.dumps(dict(kind='beam_phase_space',status='complete',
                geometry=dict(phase_plane_z_mm=.002,phase_plane_thickness_mm=.001),
                components=dict(applicator_settings=dict(radius_mm=5.,exit_z_mm=0.)))))
            values=dict(defaults(SIMULATIONS['mouse']),**{'phase-space':str(path)})
            diameter,z,known=preview_beam(values,ROOT)
            self.assertEqual((diameter,known),(10.,True));self.assertAlmostEqual(z,.0025)
            plan=placement(ct_image(),phase_z_mm=z)
            figure,axes=plot_geometry(ct_image(),plan,diameter)
            self.assertEqual(len(axes),3)
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            FigureCanvasAgg(figure).draw()

    def test_profiles_follow_physical_lines_on_an_oblique_image(self):
        image = ct_image()
        grid = np.indices(tuple(reversed(image.GetSize())))
        dose = sitk.GetImageFromArray((grid[2] + 2*grid[1] + 3*grid[0]).astype(np.float32))
        dose.CopyInformation(image)
        target = image.TransformContinuousIndexToPhysicalPoint([10., 9., 8.])
        for axis in range(3):
            direction = np.asarray(image.GetDirection()).reshape(3, 3)[:, axis]
            distance, value = line_profile(dose, target, direction)
            expected = 10 + 2*9 + 3*8 + distance/image.GetSpacing()[axis]*(axis+1)
            np.testing.assert_allclose(value, expected, atol=1e-5)
        shifted = sitk.Image(dose)
        shifted.SetOrigin([0., 0., 0.])
        with self.assertRaises(ValueError):
            aligned_dose(image, shifted)


class MouseCommandTests(unittest.TestCase):
    def test_ct_notebooks_accept_workflow_root_and_standalone_run(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder).resolve()  # Resolved: on macOS /var links to /private/var.
            (root / "mouse-placement.json").write_text("{}")
            (root / "beam").mkdir()
            (root / "beam/run.json").write_text('{"kind": "beam_phase_space"}')
            with self.assertRaises(FileNotFoundError):
                ct_run_folder(root)
            (root / "ct").mkdir()
            (root / "ct/run.json").write_text('{"kind": "ct_replay"}')
            self.assertEqual(ct_run_folder(root), root / "ct")
            self.assertEqual(ct_run_folder(root / "ct"), root / "ct")
            standalone = root / "standalone"
            standalone.mkdir()
            (standalone / "run.json").write_text('{"kind": "ct_replay"}')
            self.assertEqual(ct_run_folder(standalone), standalone)

    def test_switching_sources_preserves_placement_and_restores_disc(self):
        from minibeam.gui.app import WorkflowForm
        values=dict(defaults(SIMULATIONS['water-box']),**{'beam-target-mm':'1 2 3','output':'runs/custom','pattern':'open','applicator-mm':'10'})
        form=SimpleNamespace(key='water-box',saved={},variables={},values=lambda:dict(values),remember=lambda:None,last_generated_model='full-machine')
        def render(updated):values.clear();values.update(updated)
        form.render=render
        for new in ('exit-disc','full-machine','exit-disc'):
            WorkflowForm.select_choice(form,'source-model',new)
            self.assertEqual(values['output'],'runs/custom');self.assertEqual(values['beam-target-mm'],'1 2 3')
            self.assertEqual(values['pattern'],'open');self.assertEqual(values['applicator-mm'],'10')
        self.assertEqual(form.last_generated_model,'exit-disc')

    def test_tasks_and_conditional_fields(self):
        self.assertEqual(set(SIMULATIONS),{'beam','water-box','ct','mouse','egg'})
        full=defaults(workflow_for('beam','full-machine'));self.assertNotIn('source-radius-mm',full);self.assertNotIn('spectrum',full)
        for task in ('ct','mouse','egg'):
            replay=defaults(SIMULATIONS[task]);self.assertEqual(replay['source-model'],'phase-space')
            self.assertNotIn('applicator-mm',replay);self.assertNotIn('pattern',replay)
        self.assertEqual(defaults(SIMULATIONS['ct'])['ct-positioning'],'patient')
        self.assertEqual(defaults(SIMULATIONS['mouse'])['ct-positioning'],'mouse')

    def test_all_source_task_commands_parse_without_transport(self):
        from minibeam.simulation.workflow import arguments,normalize,validate
        for task in SIMULATIONS:
            for source in ('exit-disc','full-machine','phase-space'):
                if task=='beam' and source=='phase-space':continue
                with self.subTest(task=task,source=source):
                    workflow=workflow_for(task,source);values=defaults(workflow)
                    if values['source-model']=='phase-space':values['phase-space']='incident.root'
                    if task in ('ct','mouse','egg'):values.update(ct='ct.mhd',**{'body-mask':'body.mhd','target-mask':'target.mhd'})
                    command=build_command(workflow,values,ROOT,check_paths=False)
                    parser=argparse.ArgumentParser();arguments(parser);args=normalize(parser.parse_args(command[2:]));validate(args)
                    self.assertEqual(args.source_model,values['source-model'])

    def test_ct_requires_saved_phase_space_even_when_generator_is_requested(self):
        for source in ('full-machine','exit-disc'):
            workflow=workflow_for('ct',source)
            self.assertEqual(defaults(workflow)['source-model'],'phase-space')
            with self.assertRaisesRegex(ValueError,'Saved phase space'):
                build_command(workflow,defaults(workflow),ROOT,check_paths=False)

    def test_all_beam_directions_survive_gui_and_ct_runner_parsing(self):
        from minibeam.simulation.workflow import arguments,normalize
        for task in ('ct','mouse','egg'):
            for direction in DIRECTIONS:
                with self.subTest(task=task,direction=direction):
                    workflow=SIMULATIONS[task];values=dict(defaults(workflow),ct='ct.mhd',**{'body-mask':'body.mhd','target-mask':'target.mhd',
                        'phase-space':'incident.root','beam-direction':direction,'beam-target-mm':'1 -2 3'})
                    command=build_command(workflow,values,ROOT,check_paths=False)
                    parser=argparse.ArgumentParser();arguments(parser);args=normalize(parser.parse_args(command[2:]))
                    self.assertEqual(args.beam_direction,direction);self.assertEqual(args.beam_target_mm,[1,-2,3])

    def test_export_sidecar_keeps_original_provenance(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "incident.root"
            path.touch()
            (path.parent / "run.json").write_text(json.dumps({"kind": "ct_replay"}))
            path.with_suffix(".json").write_text(json.dumps({"upstream_run": {"kind": "beam_phase_space"},
                                                            "phase_space_stage": "post-collimator"}))
            upstream, stage = input_metadata(path)
            self.assertEqual(upstream["kind"], "beam_phase_space")
            self.assertEqual(stage, "post-collimator")

    def test_replay_workers_have_disjoint_ranges(self):
        sim = SimpleNamespace(add_source=lambda *args: SimpleNamespace())
        source = add_particle_source(sim, "incident.root", 120, 3, 10000)
        self.assertEqual(source.entry_start, [0, 40, 80])
        self.assertEqual(source.n, 40)
        self.assertEqual(source.batch_size, 40)
