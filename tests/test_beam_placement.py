"""Native water placement and legacy intact-assembly translations."""
import argparse
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace as Object
import unittest
from unittest.mock import patch
import numpy as np
import SimpleITK as sitk
from minibeam.gui.commands import build_command,defaults,workflow_for
from minibeam.simulation import beam_placement
from minibeam.simulation.workflow import preview,arguments,normalize
from minibeam.simulation.water_placement import placement,native_dose
from minibeam.simulation.ct_geometry import DIRECTIONS

ROOT=Path(__file__).resolve().parents[1]


class BeamPlacementTests(unittest.TestCase):
    def test_gui_passes_signed_native_isocentre_and_angles(self):
        for model in ('exit-disc','full-machine','phase-space'):
            workflow=workflow_for('water-box',model)
            values=dict(defaults(workflow),**{'beam-target-mm':'1e-3, -2e1, 10','gantry-angle-deg':'65','couch-angle-deg':'35'})
            if model=='phase-space':values['phase-space']='beam.root'
            command=build_command(workflow,values,ROOT,check_paths=False)
            index=command.index('--beam-target-mm')+1
            self.assertEqual(command[index:index+3],['0.001','-20','10'])
            parser=argparse.ArgumentParser();arguments(parser);args=normalize(parser.parse_args(command[2:]))
            self.assertEqual(args.beam_target_mm,[.001,-20,10]);self.assertEqual(args.gantry_angle_deg,65)

    def test_native_rotation_preserves_beam_axis_and_inverse_dose_grid(self):
        for direction,vector in DIRECTIONS.items():
            with self.subTest(direction=direction):
                plan=placement([20,40,60],direction,None,[1,2,30],0.,1.)
                rotation=np.asarray(plan['native_to_world_rotation']);centre=np.asarray(plan['native_center_mm'])
                np.testing.assert_allclose(rotation@vector,[0,0,1],atol=1e-12)
                target=np.asarray(plan['water_center_world_mm'])+rotation@(np.asarray(plan['native_target_mm'])-centre)
                np.testing.assert_allclose(target[:2],0,atol=1e-12)
                native=sitk.Image([10,20,30],sitk.sitkFloat64);native.SetSpacing([2,2,2]);native.SetOrigin([-9,-19,1])
                world=sitk.Image(native);world.SetOrigin((np.asarray(plan['water_center_world_mm'])+rotation@(np.asarray(native.GetOrigin())-centre)).tolist());world.SetDirection(rotation.ravel().tolist())
                restored=native_dose(world,{'water_placement':plan})
                np.testing.assert_allclose(restored.GetOrigin(),native.GetOrigin(),atol=1e-12)
                np.testing.assert_allclose(restored.GetDirection(),native.GetDirection(),atol=1e-12)

    def test_legacy_translation_moves_assembly_but_not_water_or_daughters(self):
        for model in ('exit-disc','full-machine','phase-space'):
            report=preview(defaults(workflow_for('water-box','exit-disc')),ROOT);report['components']['source_model']=model;report['source']={}
            g=report['geometry'];entrance=g['phantom_z_mm']-g['phantom_size_mm'][2]/2
            source=Object(position=Object(translation=[0.,0.,0.]),energy=[7.,8.],weights=[1.,2.],translate_position=False)
            volumes={name:Object(name=name,mother=mother,translation=list(position)) for name,mother,position in (
                ('world',None,(0,0,0)),('phantom','world',(0,0,51)),('phase_plane','world',(0,0,.002)),('head','world',(0,0,-500)),('daughter','head',(0,0,1)))}
            sim=Object(volume_manager=Object(volumes=volumes),source_manager=Object(sources={'beam':source}),world=Object(size=[4000.,4000.,4000.]))
            before={name:v.translation[:] for name,v in volumes.items()}
            with patch.dict('sys.modules',opengate=Object(g4_units=Object(mm=1.))):beam_placement.apply(sim,report,(10,-5,-20))
            delta=report['beam_placement']['translation_mm']
            for name in ('world','phantom','daughter'):self.assertEqual(volumes[name].translation,before[name])
            for name in ('head','phase_plane'):np.testing.assert_allclose(volumes[name].translation,np.asarray(before[name])+delta)
            np.testing.assert_allclose(g['beam_reference_position_mm'],[10,-5,entrance-20])
            self.assertEqual(source.translate_position,model=='phase-space');self.assertEqual(source.weights,[1,2])

    def test_invalid_legacy_start_and_target_influence_are_rejected(self):
        report=preview(defaults(workflow_for('water-box','exit-disc',field_mode='template',pattern='slits17')),ROOT)
        for start in ((0,0,0),(0,0,1),(0,0,-1),(0,0),(0,0,float('nan'))):
            with self.assertRaises(ValueError):beam_placement.placement(report,start)
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'phase_space.root';path.touch()
            (path.parent/'run.json').write_text(json.dumps(dict(kind='water_box',status='complete')))
            values=dict(defaults(workflow_for('water-box','phase-space')),**{'phase-space':str(path)})
            with self.assertRaisesRegex(ValueError,'target-free'):preview(values,ROOT)


if __name__=='__main__':unittest.main()
