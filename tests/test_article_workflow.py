"""GUI/CLI parity, physical beam transforms and explicit calibrated-density policies."""
import argparse
from pathlib import Path
import unittest
import numpy as np
import SimpleITK as sitk
from minibeam.gui.commands import workflow_for, defaults, build_command
from minibeam.gui.ct_viewer import CTViewer
from minibeam.simulation.workflow import arguments, normalize, validate, preview
from minibeam.simulation.ct_geometry import placement, angular_direction
from minibeam.simulation.ct_calibration import ge_density
from minibeam.simulation.phase_space_source import require_target_free

ROOT=Path(__file__).resolve().parents[1]

class ArticleWorkflowTests(unittest.TestCase):
    def test_gui_commands_parse_for_both_sources_and_all_targets(self):
        for source in ('full-machine','exit-disc','phase-space'):
            for target in ('beam','water','ct'):
                if source=='phase-space' and target=='beam':continue
                with self.subTest(source=source,target=target):
                    workflow=workflow_for('article',source,target=target)
                    values=defaults(workflow)
                    if source=='phase-space' or target=='ct':values['phase-space']='saved.root'
                    if target=='ct':values.update(ct='ct.mhd',**{'body-mask':'body.mhd','target-mask':'target.mhd','beam-vector':'0.2 0.3 1'})
                    command=build_command(workflow,values,ROOT,check_paths=False)
                    parser=argparse.ArgumentParser();arguments(parser)
                    args=normalize(parser.parse_args(command[2:]));validate(args)
                    self.assertEqual((args.source_model,args.target),('phase-space' if target=='ct' else source,target))
                    self.assertEqual(command[1],str(ROOT/'simulations/electronflash.py'))
        workflow=workflow_for('water-box',field_mode='jaws')
        for bad in ('5 -5 -5 5','nan 5 -5 5'):
            with self.assertRaises(ValueError):
                build_command(workflow,dict(defaults(workflow),**{'jaw-positions-mm':bad}),ROOT,check_paths=False)

    def test_oblique_incidence_keeps_aim_and_outputs_native_physical_direction(self):
        image=sitk.Image([11,13,15],sitk.sitkFloat32)
        image.SetSpacing((.5,.75,1.25));image.SetOrigin((-2,-3,1))
        image.SetDirection((0,-1,0,1,0,0,0,0,1))
        aim=image.TransformIndexToPhysicalPoint((3,6,8))
        vector=angular_direction(65,35)
        plan=placement(image,target_mm=aim,phase_z_mm=7,clearance_mm=1,beam_vector=vector)
        native=np.asarray(image.GetDirection()).reshape(3,3)
        rotation=np.asarray(plan['ct_rotation'])
        np.testing.assert_allclose(rotation@native.T@vector,[0,0,1],atol=1e-12)
        center=np.array(image.TransformContinuousIndexToPhysicalPoint([5,6,7]))
        world=np.asarray(plan['ct_center_mm'])+rotation@native.T@(np.asarray(aim)-center)
        np.testing.assert_allclose(world[:2],0,atol=1e-12)
        self.assertAlmostEqual(np.linalg.det(rotation),1)
        np.testing.assert_allclose(CTViewer.direction_override({'gantry-angle-deg':'65','couch-angle-deg':'35'}),vector)

    def test_density_uses_mass_column_and_declared_extrapolation(self):
        np.testing.assert_allclose(ge_density([-1000,-811,-1,47,1343]),[.001,.2,1,1.06,1.82])
        self.assertEqual(float(ge_density(-1024)),.001)
        self.assertGreater(float(ge_density(2000)),1.82)
        with self.assertRaises(ValueError):ge_density(float('nan'))

    def test_target_influence_cannot_be_hidden_by_intermediate_replay(self):
        require_target_free({'kind':'beam_phase_space'})
        for kind in ('slab','water_box','ct_replay'):
            with self.assertRaisesRegex(ValueError,'target-free'):
                require_target_free({'kind':'beam_phase_space','source':{'upstream_run':{'kind':kind}}})

    def test_jaw_preview_uses_independent_faces(self):
        values=defaults(workflow_for('water-box',field_mode='jaws'))
        values['jaw-positions-mm']='-4 6 -7 8'
        report=preview(values,ROOT)
        self.assertEqual(report['components']['jaw_settings']['positions_mm'],[-4,6,-7,8])
        self.assertEqual(report['geometry']['dose_grid_size'],[80,80,80])
