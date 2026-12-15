"""Mango import changes geometry only after an explicit recentering confirmation."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
import SimpleITK as sitk

from scripts.prepare_mouse import align_mango_roi,mirror_tumor_left_right


class MangoImportTests(unittest.TestCase):
    def test_left_right_mirror_preserves_geometry_volume_and_yz(self):
        image=sitk.Image([8,6,7],sitk.sitkUInt8)
        image.SetOrigin((-3.,-2.,10.));image.SetSpacing((.4,.3,.2))
        image[1:3,2:4,3:5]=1
        before=sitk.GetArrayFromImage(image)
        mirrored,report=mirror_tumor_left_right(image)
        for attribute in ('GetSize','GetSpacing','GetOrigin','GetDirection'):
            self.assertEqual(getattr(mirrored,attribute)(),getattr(image,attribute)())
        np.testing.assert_array_equal(sitk.GetArrayViewFromImage(mirrored),before[:,:,::-1])
        np.testing.assert_array_equal(sitk.GetArrayViewFromImage(image),before)
        self.assertEqual(np.count_nonzero(before),np.count_nonzero(sitk.GetArrayViewFromImage(mirrored)))
        stats=sitk.LabelShapeStatisticsImageFilter();stats.Execute(image);old=np.array(stats.GetCentroid(1))
        stats.Execute(mirrored);new=np.array(stats.GetCentroid(1))
        np.testing.assert_allclose(new,[2*report['plane_x_mm']-old[0],*old[1:]])
        restored,_=mirror_tumor_left_right(mirrored)
        np.testing.assert_array_equal(sitk.GetArrayViewFromImage(restored),before)
        image.SetDirection((0,-1,0,1,0,0,0,0,1))
        with self.assertRaisesRegex(ValueError,'physical left-right'):mirror_tumor_left_right(image)

    def test_confirmed_origin_restoration_preserves_labels_and_rejects_other_grids(self):
        reference=sitk.Image([5,6,7],sitk.sitkUInt8)
        reference.SetSpacing((.2,.3,.4));reference.SetOrigin((1,2,3))
        roi=sitk.Image(reference);roi.SetOrigin((-1,-2,-3));roi[2,3,4]=1
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'roi.nii.gz';sitk.WriteImage(roi,str(path))
            with self.assertRaisesRegex(ValueError,'origin differs'):
                align_mango_roi(path,reference)
            restored,alignment=align_mango_roi(path,reference,True)
            self.assertEqual(restored.GetOrigin(),reference.GetOrigin())
            np.testing.assert_array_equal(sitk.GetArrayViewFromImage(restored),sitk.GetArrayViewFromImage(roi))
            np.testing.assert_allclose(alignment['translation_mm'],[2,4,6])
            roi.SetSpacing((.4,.3,.4));sitk.WriteImage(roi,str(path))
            with self.assertRaisesRegex(ValueError,'spacing and direction'):
                align_mango_roi(path,reference,True)
            empty=sitk.Image(reference);sitk.WriteImage(empty,str(path))
            with self.assertRaisesRegex(ValueError,'nonempty binary'):
                align_mango_roi(path,reference,True)
