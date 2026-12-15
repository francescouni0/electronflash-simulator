"""Direct preclinical disc selection and physical CT positioning contracts."""
import argparse
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np
import SimpleITK as sitk

from minibeam.gui.commands import SIMULATIONS, defaults, selected_workflow, build_command, workflow_for
from minibeam.gui.ct_viewer import preview_beam
from minibeam.simulation.workflow import arguments, normalize, validate, preview
from minibeam.simulation.phase_space_source import require_target_free


class DirectCTTests(unittest.TestCase):
    def test_preclinical_disc_selection_needs_no_root_and_defaults_to_one_cm(self):
        for task in ('mouse','egg'):
            workflow=SIMULATIONS[task]
            values={**defaults(workflow),'beam-input':'exit-disc'}
            direct=selected_workflow(workflow,values,Path.cwd())
            selected=defaults(direct)
            self.assertEqual(selected['source-model'],'exit-disc')
            self.assertEqual(selected['applicator-mm'],'10')
            self.assertNotIn('phase-space',selected)
            selected.update(ct='ct.mha',**{'body-mask':'body.mha','target-mask':'target.mha'})
            command=build_command(direct,selected,Path.cwd(),check_paths=False)
            parser=argparse.ArgumentParser();arguments(parser)
            args=normalize(parser.parse_args(command[2:]))
            self.assertEqual((args.source_model,args.target,args.field_mode),('exit-disc','ct','open'))
            self.assertNotIn('--phase-space',command)
            self.assertEqual(preview_beam(selected,Path.cwd()),(10.,0.,True))

    def test_direct_ct_preview_uses_disc_plane_and_selected_native_direction(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            image=sitk.GetImageFromArray(np.zeros((9,9,9),dtype=np.int16));image.SetOrigin([-4,-4,-4])
            mask=sitk.GetImageFromArray(np.ones((9,9,9),dtype=np.uint8));mask.CopyInformation(image)
            sitk.WriteImage(image,str(root/'ct.mha'));sitk.WriteImage(mask,str(root/'body.mha'))
            for direction in ('+y','-x'):
                report=preview({'source-model':'exit-disc','target':'ct','applicator-mm':'10',
                    'ct':str(root/'ct.mha'),'body-mask':str(root/'body.mha'),
                    'beam-direction':direction,'beam-target-mm':'1 0 -1','clearance-mm':'2'},root)
                self.assertEqual(report['kind'],'ct_direct')
                plan=report['beam_placement']
                self.assertEqual(plan['phase_z_mm'],0.)
                self.assertAlmostEqual(plan['clearance_mm'],2.)
                self.assertEqual(plan['beam_target_mm'],[1.,0.,-1.])
                self.assertEqual(report['geometry']['source_radius_mm'],5.)
            for mode in ('jaws','template'):
                report=preview({'source-model':'exit-disc','target':'ct','applicator-mm':'10',
                    'ct':str(root/'ct.mha'),'body-mask':str(root/'body.mha'),
                    'field-mode':mode,'pattern':'slits5' if mode=='template' else 'open',
                    'jaw-positions-mm':'-2 2 -1 1','collimator-gap-mm':'3','collimator-angle-deg':'20',
                    'clearance-mm':'2'},root)
                last=report['components']['collimator_settings']['downstream_z_mm']
                plan=report['beam_placement']
                self.assertEqual(plan['phase_z_mm'],last)
                self.assertAlmostEqual(plan['ct_world_bounds_mm'][0][2],last+2.)
                self.assertEqual(plan['collimator_angle_deg'],20.)
                self.assertIn('jaw_positions_mm' if mode=='jaws' else 'slit_pattern',plan)
                from minibeam.analysis.ct_validation import plot_geometry
                from matplotlib.backends.backend_agg import FigureCanvasAgg
                figure,_=plot_geometry(image,plan,10.)
                FigureCanvasAgg(figure).draw()

    def test_direct_ct_has_jaws_template_and_disc_controls(self):
        for mode in ('open','jaws','template'):
            workflow=workflow_for('mouse','exit-disc',field_mode=mode)
            values=defaults(workflow)
            self.assertEqual(values['field-mode'],mode)
            self.assertIn('source-radius-mm',values)
            self.assertIn('spectrum',values)
            self.assertIn('particle',values)
            if mode=='jaws':
                self.assertIn('jaw-positions-mm',values)
                self.assertIn('jaw-thickness-mm',values)
            if mode=='template':self.assertEqual(values['pattern'],'slits5')
            diameter,plane,known=preview_beam(values,Path.cwd())
            self.assertEqual(diameter,10.)
            self.assertTrue(known)
            self.assertGreater(plane,0.) if mode!='open' else self.assertEqual(plane,0.)

    def test_direct_ct_rejects_full_machine_and_target_influenced_replay(self):
        parser=argparse.ArgumentParser();arguments(parser)
        args=normalize(parser.parse_args(['--target','ct','--ct','ct.mha','--body-mask','body.mha','--output','unused','--source-model','full-machine']))
        with self.assertRaises(ValueError):validate(args)
        with self.assertRaisesRegex(ValueError,'target-free'):
            require_target_free({'kind':'ct_direct'})

    def test_direct_ct_prescription_uses_ct_dose_and_retains_raw_pixels(self):
        from minibeam.io.runs import run_simulation
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            pixels = np.full((2,2,2),4.); pixels[:,:,0] = 100.
            sitk.WriteImage(sitk.GetImageFromArray(pixels),str(root/'ct_dose.mhd'))
            sitk.WriteImage(sitk.GetImageFromArray((pixels<100).astype(np.uint8)),str(root/'body.mha'))
            original=(root/'ct_dose.raw').read_bytes()
            (root/'stats.json').write_text(json.dumps({'events':{'value':1}}))
            report={'kind':'ct_direct','run':{'events':1},
                'body_scoring_crop':{'mask':{'path':str(root/'body.mha')}},
                'prescription_request':{'dose_gy':2.,'isodose_percent':90.,'reference':'dmax'}}
            run_simulation(SimpleNamespace(run=lambda **kwargs:None),report,root)
            self.assertEqual(report['prescription']['dose_filename'],'ct_dose.mhd')
            self.assertAlmostEqual(report['prescription']['prescribed_dmax_gy'],2/.9)
            self.assertEqual(report['prescription']['saved_dose_maximum'],4.)
            self.assertEqual(report['prescription']['normalization_region'],'Body')
            self.assertEqual((root/'ct_dose.raw').read_bytes(),original)


if __name__=='__main__':unittest.main()
