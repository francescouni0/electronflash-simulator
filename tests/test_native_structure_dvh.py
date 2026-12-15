"""Fine anatomy must survive coarse scored dose without invented coverage."""
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np
import SimpleITK as sitk
from matplotlib.backends.backend_agg import FigureCanvasAgg

from minibeam.analysis.dose_view import DoseResult,plot_slices,resample,sample_structure


class NativeStructureDVHTests(unittest.TestCase):
    def test_body_display_clipping_and_reference_do_not_change_dose_or_dvhs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pixels = np.ones((3, 3, 3), dtype=np.float32)
            pixels[:, :, 0] = 100.
            dose = sitk.GetImageFromArray(pixels)
            body = sitk.GetImageFromArray((pixels < 100).astype(np.uint8))
            sitk.WriteImage(dose, str(root/'ct_dose.mha'))
            sitk.WriteImage(body, str(root/'body.mha'))
            result = DoseResult(root/'ct_dose.mha', root)
            result.load_structures(entries=[dict(name='BODY', path='body.mha')])
            self.assertEqual(result.default_reference, 'BODY Dmax (native linear)')
            self.assertEqual(result.normalization_references()[result.default_reference], 1.)
            self.assertNotIn('Global scored Dmax (includes air)', result.normalization_references())
            self.assertEqual(result.maximum, 100.)
            from minibeam.gui.dose_viewer import DoseViewer
            class Value:
                def __init__(self, value): self.value = value
                def get(self): return self.value
                def set(self, value): self.value = value
            viewer = SimpleNamespace(scaling='relative-rx', rx=dict(dose_gy=2., saved_value=.9, label='Target mean dose'),
                                     data=result, calibration=dict(status='relative', reason='no calibration'),
                                     delivery_note=Value(''), abs_pulses=Value('1'))
            viewer.current_scale = lambda: DoseViewer.current_scale(viewer)
            viewer.delivery_text = lambda scale, details: DoseViewer.delivery_text(viewer, scale, details)
            factor, units = DoseViewer.dose_scaling(viewer)
            self.assertAlmostEqual(factor, 2./.9)
            self.assertIn('not a delivery', units)
            self.assertIn('Body maximum', viewer.delivery_note.get())
            records = result.dvhs()
            clipped = plot_slices(result, [1, 1, 1], reference=1.)
            shown = plot_slices(result, [1, 1, 1], reference=1., clip_to_body=False)
            FigureCanvasAgg(clipped).draw(); FigureCanvasAgg(shown).draw()
            self.assertTrue(np.ma.getmaskarray(clipped.axes[0].images[0].get_array())[:, 0].all())
            self.assertFalse(np.ma.getmaskarray(shown.axes[0].images[0].get_array()).any())
            np.testing.assert_array_equal(result.dose, pixels)
            self.assertEqual(result.dvhs()[0]['mean'], records[0]['mean'])
            default_plot = plot_slices(result, [1, 1, 1])
            self.assertAlmostEqual(default_plot.axes[0].images[0].norm.vmax, 110.)
            # A missing Body mask leaves the full dose visible and the reference global.
            result.structures = []
            self.assertEqual(result.default_reference, 'Global scored Dmax (includes air)')
            self.assertIsNone(result.body)

    def test_small_structure_with_no_dose_centres_gets_native_volume_and_dvh(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            z,y,x=np.meshgrid([2.,6.],[2.,6.],[2.,6.],indexing='ij')
            dose=sitk.GetImageFromArray(2*x+3*y+4*z+5);dose.SetSpacing([4.,4.,4.]);dose.SetOrigin([2.,2.,2.])
            ct=sitk.GetImageFromArray(np.zeros((8,8,8),dtype=np.int16));ct.SetOrigin([.5,.5,.5])
            pixels=np.zeros((8,8,8),dtype=np.uint8);pixels[3,3,3]=1
            mask=sitk.GetImageFromArray(pixels);mask.CopyInformation(ct)
            for name,image in [('ct_dose',dose),('ct',ct),('mask',mask)]:sitk.WriteImage(image,str(root/f'{name}.mha'))
            (root/'run.json').write_text(json.dumps(dict(status='complete',ct={'path':str(root/'ct.mha')},
                structures=[dict(name='Tumor',mask={'path':str(root/'mask.mha')},color='red')],dose_units='Gy')))
            before={p.name:p.read_bytes() for p in root.iterdir()}
            result=DoseResult(root/'ct_dose.mha',root)
            entry=result.structures[0]
            self.assertEqual(entry['dose_grid_voxels'],0)
            self.assertEqual(entry['native_voxel_count'],1)
            self.assertEqual(entry['status'],'Covered')
            record=result.dvhs(['Tumor'])[0]
            self.assertAlmostEqual(record['volume_cc'],.001)
            self.assertAlmostEqual(record['mean'],36.5)
            self.assertAlmostEqual(record['D95'],36.5)
            self.assertEqual(record['interpolation'],'linear')
            self.assertIn('smaller than one',record['quality_note'])
            self.assertAlmostEqual(result.dvhs(['Tumor'],interpolation='nearest')[0]['mean'],23.)
            legacy=result.dvhs(['Tumor'],sampling='dose')[0]
            self.assertNotIn('curve',legacy)
            self.assertEqual(legacy['status'],'No structure voxels on dose grid')
            self.assertEqual(result.display_image.GetSize(),ct.GetSize())
            figure=plot_slices(result,[3,3,3]);FigureCanvasAgg(figure).draw()
            self.assertEqual(figure.axes[0].images[0].get_array().shape,(8,8))
            self.assertEqual(figure.axes[0].images[1].get_array().shape,(8,8))
            for name,data in before.items():self.assertEqual((root/name).read_bytes(),data)

    def test_plane_sampling_matches_physical_sitk_for_oblique_anisotropic_masks(self):
        dose=sitk.GetImageFromArray(np.arange(64,dtype=np.float64).reshape(4,4,4))
        dose.SetSpacing([2.,3.,4.]);dose.SetOrigin([10.,20.,30.])
        dose.SetDirection([0.,-1.,0.,1.,0.,0.,0.,0.,1.])
        mask=sitk.GetImageFromArray(np.ones((5,7,9),dtype=np.uint8))
        mask.SetSpacing([.7,1.1,1.3]);mask.SetOrigin([8.1,18.2,27.2])
        for method in ('linear','nearest'):
            values,count=sample_structure(dose,mask,method)
            expected=resample(dose,mask,background=float('nan')) if method=='linear' else sitk.Resample(
                dose,mask,sitk.Transform(),sitk.sitkNearestNeighbor,float('nan'),sitk.sitkFloat32)
            reference=sitk.GetArrayViewFromImage(expected).ravel();reference=reference[np.isfinite(reference)]
            self.assertEqual(count,int(np.prod(mask.GetSize())))
            self.assertLess(values.size,count)
            np.testing.assert_allclose(values,reference,atol=1e-5)


if __name__=='__main__':unittest.main()
