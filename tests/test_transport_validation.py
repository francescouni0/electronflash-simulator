import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
import SimpleITK as sitk
from minibeam.analysis.transport_validation import normalization_factor, contract_differences, validate_case, gamma_1d


class TransportValidationTests(unittest.TestCase):
    def test_histories_and_replay_selection_control_normalization(self):
        self.assertAlmostEqual(normalization_factor(dict(normalization="accumulated"),dict(actual_events=1000)),.001)
        self.assertEqual(normalization_factor(dict(normalization="per_original_primary")),1)
        source=dict(model="saved phase-space replay", original_source_histories=1000,
                    available_forward_records=50,replayed_records=50,replay_all_forward_records=True)
        run=dict(kind="water_box",source=source,actual_events=50)
        self.assertAlmostEqual(normalization_factor(dict(normalization="accumulated"),run),.001)
        source["replayed_records"]=10
        with self.assertRaisesRegex(ValueError,"subset"):
            normalization_factor(dict(normalization="accumulated"),run)
        with self.assertRaises(ValueError):normalization_factor(dict(normalization="accumulated"))

    def test_mismatched_experiments_cannot_pass(self):
        self.assertEqual(contract_differences(dict(size=[1.,2.]),dict(size=[1.,3.])),["size[1]"])
        contract=dict(geometry=dict(size_mm=[5,5,5]),materials="water",source_distribution="shared particles",scoring="1 mm",coordinates="LPS")
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/"dose.mha"
            image=sitk.GetImageFromArray(np.ones((5,5,5),dtype=np.float32));sitk.WriteImage(image,str(path))
            spec=dict(dose=str(path),normalization="per_original_primary",contract=contract)
            case=dict(name="water",family="broad",gate=spec,egs=spec,analysis_roi_mm=[[0,0,0],[4,4,4]])
            report=validate_case(case)
            self.assertEqual(report["status"],"unvalidated")
            self.assertEqual(report["dose_comparison"]["rmse_Gy_per_primary"],0)
            other=dict(contract);other["materials"]="bone"
            case["egs"]=dict(spec,contract=other)
            self.assertEqual(validate_case(case)["status"],"not_comparable")
            case["egs"]=dict(spec,dose=str(Path(folder)/"missing.mha"))
            self.assertEqual(validate_case(case)["status"],"unvalidated")

    def test_gamma_keeps_absolute_scaling(self):
        x=np.linspace(-20,20,401);dose=np.exp(-x*x/20)
        self.assertEqual(gamma_1d(x,dose,x,dose)["passing_fraction"],1)
        self.assertLess(gamma_1d(x,dose,x,dose*2)["passing_fraction"],.9)
