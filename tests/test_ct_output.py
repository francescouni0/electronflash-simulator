"""Affine restoration changes CT dose headers, never voxel values."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
import SimpleITK as sitk

from minibeam.simulation.ct_output import restore_native_coordinates


class CTOutputTests(unittest.TestCase):
    def test_oriented_native_coordinates_preserve_pixels_and_local_grid(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            image=sitk.GetImageFromArray(np.arange(24,dtype=np.float64).reshape(2,3,4))
            image.SetSpacing([.7,.9,1.1]);image.SetOrigin([2.,3.,4.])
            sitk.WriteImage(image,str(root/'ct_dose.mhd'))
            raw=(root/'ct_dose.raw').read_bytes()
            # The prepared Gate CT image is an input and must stay identity.
            sitk.WriteImage(image,str(root/'calibrated_ct.mhd'))
            angle=np.radians(30);direction=np.array([[np.cos(angle),-np.sin(angle),0.],
                [np.sin(angle),np.cos(angle),0.],[0.,0.,1.]])
            origin=np.array([-1.,2.,3.])
            restore_native_coordinates({'ct_output_frame':dict(origin_mm=origin.tolist(),direction=direction.ravel().tolist())},root)
            restored=sitk.ReadImage(str(root/'ct_dose.mhd'))
            np.testing.assert_allclose(restored.GetDirection(),direction.ravel())
            point=image.TransformContinuousIndexToPhysicalPoint([1.5,1.,.5])
            np.testing.assert_allclose(restored.TransformContinuousIndexToPhysicalPoint([1.5,1.,.5]),origin+direction@(np.asarray(point)-origin))
            self.assertEqual(raw,(root/'ct_dose.raw').read_bytes())
            np.testing.assert_allclose(sitk.ReadImage(str(root/'calibrated_ct.mhd')).GetDirection(),np.eye(3).ravel())


if __name__=='__main__':unittest.main()
