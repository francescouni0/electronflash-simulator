"""Reject padded patient CT/collimator overlap before preparing native jobs."""
import argparse
from copy import deepcopy
from pathlib import Path
import tempfile
from types import ModuleType
import unittest
from unittest.mock import Mock,patch

import numpy as np
import SimpleITK as sitk
import scipy.ndimage  # Load numerical extensions before the sys.modules fixture.

from minibeam.simulation.ct_geometry import patient_placement,check_collimator_ct_clearance
from minibeam.simulation.collimation import settings
from minibeam.simulation.workflow import arguments,normalize,validate
from simulations import ct


class CTCollimatorClearanceTests(unittest.TestCase):
    def fixture(self):
        image=sitk.GetImageFromArray(np.full((9,9,9),-1000,dtype=np.int16))
        image.SetOrigin([-4.,-4.,-4.])
        values=np.zeros((9,9,9),dtype=np.uint8);values[3:6,3:6,3:6]=1
        body=sitk.GetImageFromArray(values);body.CopyInformation(image)
        values=np.zeros_like(values);values[4,4,4]=1
        target=sitk.GetImageFromArray(values);target.CopyInformation(image)
        return image,body,target

    def test_body_gap_can_leave_image_box_inside_physical_collimator(self):
        image,body,target=self.fixture()
        for mode,pattern in [('jaws','open'),('template','slits5')]:
            coll=settings(10,mode,pattern,gap_mm=2.,angle_deg=15.)
            plan=patient_placement(image,body,target,'+y',None,coll['downstream_z_mm'],1.)
            original=deepcopy(plan)
            with self.assertRaisesRegex(ValueError,'Body-entry clearance must be at least 3.001'):
                check_collimator_ct_clearance(plan,coll)
            self.assertEqual(plan,original)
            plan=patient_placement(image,body,target,'+y',None,coll['downstream_z_mm'],4.)
            self.assertAlmostEqual(check_collimator_ct_clearance(plan,coll),1.,places=5)
        # A direct source has no sibling collimator geometry in open mode.
        self.assertIsNone(check_collimator_ct_clearance(original,settings(10,'open')))

    def test_actual_calculation_zone_is_checked_before_gate_construction(self):
        image,body,target=self.fixture()
        gate,geometry,materials=(ModuleType(name) for name in ('opengate','opengate.geometry','opengate.geometry.materials'))
        gate.Simulation=Mock(side_effect=RuntimeError('reached simulation construction'))
        materials.HounsfieldUnit_to_material=Mock()
        modules={'opengate':gate,'opengate.geometry':geometry,'opengate.geometry.materials':materials}
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            gate.__file__ = str(root/'gate/__init__.py')
            tables = root/'gate/data'; tables.mkdir(parents=True)
            for name in ('Schneider2000MaterialsTable.txt','Schneider2000DensitiesTable.txt'):
                (tables/name).write_text('mock table')
            for name,value in [('ct',image),('body',body),('target',target)]:
                sitk.WriteImage(value,str(root/f'{name}.mha'))
            parser=argparse.ArgumentParser();arguments(parser)
            tokens=['--output',str(root/'result'),'--source-model','exit-disc','--target','ct',
                    '--ct',str(root/'ct.mha'),'--body-mask',str(root/'body.mha'),
                    '--target-mask',str(root/'target.mha'),'--ct-positioning','patient',
                    '--applicator-mm','10','--field-mode','template','--pattern','slits5',
                    '--collimator-gap-mm','2','--clearance-mm','1','--ct-region','full',
                    '--events','20','--threads','2','--jobs','2']
            args=normalize(parser.parse_args(tokens));validate(args)
            with patch.dict('sys.modules',modules), patch.dict('os.environ', {'EFSIM_CT_CACHE':str(root/'cache')}):
                with self.assertRaisesRegex(ValueError,'direct-disc collimator/guard'):
                    ct.build(args)
                gate.Simulation.assert_not_called()
                self.assertFalse((root/'result').exists())
                # An explicitly selected Body bounding-box zone removes only
                # padding here. It must be checked after crop, without shifting
                # anatomy or inventing a larger Body clearance.
                args.ct_region='body';args.ct_region_margin_mm=0.
                with self.assertRaisesRegex(RuntimeError,'reached simulation construction'):
                    ct.build(args)
                gate.Simulation.assert_called_once()


if __name__=='__main__':unittest.main()
