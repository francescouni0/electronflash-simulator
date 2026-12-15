"""Transport coarsening must preserve physical coordinates and dose-grid placement."""
from pathlib import Path
import unittest
import argparse
import tempfile
from types import ModuleType, SimpleNamespace
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk

from minibeam.simulation.ct_resources import grid_geometry, transport_image, unmapped_voxels, score_grid, calculation_zone
from minibeam.gui.commands import build_command, defaults, workflow_for

ROOT = Path(__file__).resolve().parents[1]


class CTResourcesTests(unittest.TestCase):
    def test_calculation_zone_preserves_native_coordinates_and_rounds_outward(self):
        image=self.image()
        body=sitk.Image(image.GetSize(),sitk.sitkUInt8);body.CopyInformation(image)
        body[2:10,2:9,1:8]=1
        cropped,zone=calculation_zone(image,'body',body=body,margin_mm=0)
        self.assertEqual(zone['index_xyz'],[2,2,1])
        self.assertEqual(cropped.GetSize(),(8,7,7))
        for index in ([0.,0.,0.],[3.,2.,1.]):
            np.testing.assert_allclose(cropped.TransformContinuousIndexToPhysicalPoint(index),
                image.TransformContinuousIndexToPhysicalPoint((np.array(index)+[2,2,1]).tolist()))
        self.assertLess(zone['voxels'],zone['native_voxels'])
        full,report=calculation_zone(image)
        self.assertIs(full,image);self.assertFalse(report['cropped'])
        fake,preview=calculation_zone(image,'body',body=body,margin_mm=0,extract=False)
        self.assertIs(fake,image);self.assertEqual(zone,preview)
        with self.assertRaisesRegex(ValueError,'Body mask'):
            calculation_zone(image,'body')
        with self.assertRaises(ValueError):calculation_zone(image,'box',[0,1,0,1,0,1])
        aligned=sitk.Image([10,10,10],sitk.sitkUInt8)
        cropped,report=calculation_zone(aligned,'box',[1.2,3.2,2.5,5.5,.5,4.5])
        self.assertEqual(report['index_xyz'],[1,3,1])
        self.assertEqual(report['size_xyz'],[3,3,4])
        with self.assertRaises(ValueError):calculation_zone(aligned,'box',[1,0,1,2,1,2])

    def image(self):
        image = sitk.GetImageFromArray(np.full((9,11,13), 123.5, dtype=np.float32))
        image.SetSpacing((.2,.3,.7))
        image.SetOrigin((31.,-12.,7.))
        image.SetDirection((0.,-1.,0.,1.,0.,0.,0.,0.,1.))
        return image

    def test_transport_preserves_outer_faces_center_and_hu_for_oblique_image(self):
        native = self.image()
        before = sitk.GetArrayFromImage(native)
        coarsened, report = transport_image(native, (.6,.8,1.4))
        self.assertTrue(report['resampled'])
        self.assertLess(report['voxels'], np.prod(native.GetSize()))
        for fraction in ((0,0,0),(.5,.5,.5),(1,1,1),(0,1,0),(1,0,1)):
            def point(image):
                index = (np.asarray(image.GetSize())*fraction-.5).tolist()
                return image.TransformContinuousIndexToPhysicalPoint(index)
            np.testing.assert_allclose(point(native),point(coarsened),atol=1e-10)
        np.testing.assert_allclose(sitk.GetArrayFromImage(coarsened), 123.5)
        np.testing.assert_array_equal(sitk.GetArrayFromImage(native), before)
        self.assertEqual(coarsened.GetDirection(), native.GetDirection())

    def test_native_and_finer_requests_do_not_resample(self):
        image = self.image()
        for request in (None, (.01,.01,.01), image.GetSpacing()):
            same, report = transport_image(image, request)
            self.assertIs(same, image)
            self.assertFalse(report['resampled'])
        for request in ((0,1,1), (1,1), (np.nan,1,1)):
            with self.assertRaises(ValueError):
                grid_geometry(image,request)

    def test_material_check_matches_old_half_open_interval_check(self):
        values = np.array([-1001,-1000,-999,-501,-500,0,99,100,999,1000,3000,np.nan,np.inf],dtype=np.float32)
        image = sitk.GetImageFromArray(values.reshape(1,1,-1))
        intervals = [[-1000,-500,'air'],[-500,0,'lung'],[100,1000,'water'],[1000,3000,'bone']]
        mapped = np.zeros(values.shape,dtype=bool)
        for lo,hi,_ in intervals:
            mapped |= (values>=lo)&(values<hi)
        self.assertEqual(unmapped_voxels(image, intervals), np.count_nonzero(~mapped))
        for invalid in ([], [[0,2,'A'],[1,3,'B']], [[2,1,'A']]):
            with self.assertRaises(ValueError):
                unmapped_voxels(image,invalid)

    def test_scoring_grid_stays_independent_of_transport_resolution(self):
        image = self.image()
        bounds = [2,3,1,5,6,7]
        grid = score_grid(image, (.4,.6,1.4), bounds)
        # Its local centre plus the native image centre recovers the ROI centre.
        centre = image.TransformContinuousIndexToPhysicalPoint(((np.asarray(image.GetSize())-1)/2).tolist())
        rotation = np.asarray(image.GetDirection()).reshape(3,3)
        physical = np.asarray(centre)+rotation@grid['translation_mm']
        expected = image.TransformContinuousIndexToPhysicalPoint((np.asarray(bounds[:3])+(np.asarray(bounds[3:])-1)/2).tolist())
        np.testing.assert_allclose(physical, expected)
        coarsened,_ = transport_image(image,(.8,.9,2.1))
        whole = score_grid(image,(.5,.5,1.))
        coarse_whole = score_grid(coarsened,(.5,.5,1.))
        self.assertEqual(whole['size_xyz'],coarse_whole['size_xyz'])
        np.testing.assert_allclose(whole['spacing_mm'],coarse_whole['spacing_mm'])

    def test_builder_coarsens_transport_without_moving_dose_or_beam(self):
        from simulations import ct
        class Simulation:
            def __init__(self):
                self.world = SimpleNamespace()
                self.physics_manager = SimpleNamespace(set_production_cut=lambda *a: None)
                self.volumes, self.actors = {}, {}
            def add_volume(self, kind, name):
                self.volumes[name] = SimpleNamespace()
                return self.volumes[name]
            def add_actor(self, kind, name):
                self.actors[name] = SimpleNamespace(dose=SimpleNamespace(),edep_uncertainty=SimpleNamespace())
                return self.actors[name]
            def add_source(self, kind, name):
                return SimpleNamespace()
        gate = ModuleType('opengate')
        gate.Simulation = Simulation
        gate.g4_units = SimpleNamespace(mm=1.,g_cm3=1.)
        gate.__file__ = '/tmp/mock-gate/__init__.py'
        geometry = ModuleType('opengate.geometry')
        materials = ModuleType('opengate.geometry.materials')
        materials.HounsfieldUnit_to_material = lambda *a: ([[-1000,3001,'water']],None)
        phase = dict(forward_entries=8,z_max=1.,bounds_min_mm=[0,0,0],bounds_max_mm=[0,0,1])
        upstream = dict(status='complete',kind='beam_phase_space',actual_events=10,
                        physics=dict(name='standard',world_cut_mm=.1,phantom_cut_mm=.01))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gate.__file__ = str(root/'gate/__init__.py')
            tables = root/'gate/data'; tables.mkdir(parents=True)
            for name in ('Schneider2000MaterialsTable.txt','Schneider2000DensitiesTable.txt'):
                (tables/name).write_text('mock table')
            image = self.image()
            ct_path = root/'ct.mha'
            sitk.WriteImage(image,str(ct_path))
            body=sitk.Image(image.GetSize(),sitk.sitkUInt8);body.CopyInformation(image)
            body[2:10,2:9,1:8]=1
            body_path=root/'body.mha';sitk.WriteImage(body,str(body_path))
            phase_path = root/'phase_space.root'
            phase_path.touch()
            before = ct_path.read_bytes()
            parser = argparse.ArgumentParser()
            ct.add_arguments(parser)
            results = []
            with patch.dict('sys.modules',{'opengate':gate,'opengate.geometry':geometry,'opengate.geometry.materials':materials}), \
                 patch.object(ct,'phase_geometry',return_value=phase), \
                 patch.object(ct,'input_metadata',return_value=(upstream,'post-collimator')), \
                 patch('minibeam.io.phase_space_cache.prepare_forward'), \
                 patch.dict('os.environ', {'EFSIM_CT_CACHE':str(root/'cache')}):
                for name,extra in (('native',[]),('coarse',['--ct-voxel-mm','.6','.8','1.4']),
                    ('zone',['--ct-region','body','--body-mask',str(body_path),'--ct-region-margin-mm','0'])):
                    args = parser.parse_args(['--ct',str(ct_path),'--phase-space',str(phase_path),
                        '--output',str(root/name),'--events','8','--ct-calibration','schneider',
                        '--dose-spacing-mm','.5',*extra])
                    sim,_,report = ct.build(args)
                    results.append((sim,report))
            native,coarse = results[:2]
            zoned=results[2]
            self.assertLess(zoned[1]['ct_transport']['voxels'],native[1]['ct_transport']['voxels'])
            zone_image=sitk.ReadImage(zoned[0].volumes['ct'].image)
            target=native[1]['beam_placement']['beam_target_mm']
            def world_position(volume,report):
                native_center=np.asarray(volume.TransformContinuousIndexToPhysicalPoint(((np.asarray(volume.GetSize())-1)/2).tolist()))
                basis=np.asarray(report['ct_rotation'])@np.asarray(volume.GetDirection()).reshape(3,3).T
                point=np.asarray(target)
                frame=report.get('ct_output_frame')
                if frame and np.allclose(volume.GetDirection(),np.eye(3).ravel()):
                    origin=np.asarray(frame['origin_mm']);direction=np.asarray(frame['direction']).reshape(3,3)
                    point=origin+direction.T@(point-origin)
                return np.asarray(report['ct_center_mm'])+basis@(point-native_center)
            np.testing.assert_allclose(world_position(image,native[1]),world_position(zone_image,zoned[1]),atol=1e-9)
            self.assertLess(coarse[1]['ct_transport']['voxels'],native[1]['ct_transport']['voxels'])
            self.assertEqual(native[1]['ct']['voxel_sha256'],coarse[1]['ct']['voxel_sha256'])
            for key in ('ct_center_mm','ct_rotation','ct_world_bounds_mm','dose_size_xyz','dose_spacing_mm'):
                np.testing.assert_allclose(native[1][key],coarse[1][key])
            np.testing.assert_allclose(native[0].actors['ct_dose'].translation,coarse[0].actors['ct_dose'].translation)
            prepared = sitk.ReadImage(coarse[0].volumes['ct'].image)
            self.assertEqual(list(prepared.GetSize()),coarse[1]['ct_transport']['size_xyz'])
            self.assertEqual(ct_path.read_bytes(),before)

    def test_transport_spacing_is_available_in_all_ct_gui_commands(self):
        for task in ('ct','mouse','egg'):
            workflow = workflow_for(task)
            values = dict(defaults(workflow), **{'phase-space':'fixture.root','ct':'fixture.mhd',
                'body-mask':'body.mhd','target-mask':'target.mhd','ct-voxel-mm':'.2 .3 .7'})
            command = build_command(workflow,values,ROOT,check_paths=False)
            start = command.index('--ct-voxel-mm')+1
            self.assertEqual(command[start:start+3],['0.2','0.3','0.7'])
            for invalid in ('0 1 1','nan 1 1','1 1'):
                with self.assertRaises(ValueError):
                    build_command(workflow,dict(values,**{'ct-voxel-mm':invalid}),ROOT,check_paths=False)
            boxed=dict(values,**{'ct-region':'box','ct-region-mm':'-10 10 -20 20 -30 30'})
            command=build_command(workflow,boxed,ROOT,check_paths=False)
            start=command.index('--ct-region-mm')+1
            self.assertEqual(command[start:start+6],['-10','10','-20','20','-30','30'])
            for invalid in ('1 0 -20 20 -30 30','nan 10 -20 20 -30 30','1 2 3'):
                with self.assertRaises(ValueError):
                    build_command(workflow,dict(boxed,**{'ct-region-mm':invalid}),ROOT,check_paths=False)
