"""Native EGS history, charge, energy and units must survive import exactly."""
import json
from pathlib import Path
import struct
import tempfile
import unittest
import numpy as np
import uproot
from minibeam.io.egs_phase_space import read_header, iter_particles, write_native, export_root, ELECTRON_MASS_MEV


class NativePhaseSpaceTests(unittest.TestCase):
    def test_native_roundtrip_preserves_histories_and_conventions(self):
        particles = dict(KineticEnergy=np.array([9., .7, 2.]), Weight=np.array([1., .5, 3.]),
                         PDGCode=np.array([11, 22, -11]), OriginalHistoryID=np.array([0, 0, 1]),
                         PrePosition_X=np.array([3., -4., 0.]), PrePosition_Y=np.array([1., 2., 3.]),
                         PreDirection_X=np.array([0., .6, 0.]), PreDirection_Y=np.array([0., 0., .8]),
                         PreDirection_Z=np.array([1., -.8, .6]))
        with tempfile.TemporaryDirectory() as folder:
            path, output = Path(folder)/"native.egsphsp1", Path(folder)/"beam.root"
            write_native(path, particles, 100)
            self.assertEqual(read_header(path)["original_histories"], 100)
            batches = list(iter_particles(path, 42.6, batch_size=1))
            combined = {key: np.concatenate([b[key] for b in batches]) for key in batches[0]}
            for key in ("KineticEnergy", "Weight", "PDGCode", "OriginalHistoryID", "PrePosition_X", "PrePosition_Y", "PreDirection_Z"):
                np.testing.assert_allclose(combined[key], particles[key], atol=4e-7)
            np.testing.assert_allclose(combined["PrePosition_Z"],42.6)
            report = export_root(path, output, 42.6, "applicator-exit")
            self.assertEqual(report["forward_records"], 2)
            self.assertEqual(report["recorded_history_groups"], 2)
            with output.open("rb") as stream, uproot.open(stream) as source:
                arrays = source["PhaseSpace"].arrays(library="np")
                np.testing.assert_array_equal(arrays["EventID"],[0,0,1])
            self.assertEqual(json.loads(output.with_suffix('.json').read_text())["original_source_histories"],100)
            with self.assertRaises(FileExistsError):export_root(path,output,42.6,"applicator-exit")

    def test_mode2_big_endian_and_malformed_data(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"mode2.egsphsp1"
            header=b"MODE2"+struct.pack(">iifff",1,0,3.,3.,10.)+b"\0"*7
            record=struct.pack(">Ifffffff",1<<30,-(3+ELECTRON_MASS_MEV),.1,.2,0.,0.,1.,-2.)
            path.write_bytes(header+record)
            result = next(iter_particles(path,7.))
            self.assertEqual(read_header(path)["byte_order"],">" )
            np.testing.assert_allclose(result["KineticEnergy"],3.,atol=2e-7)
            np.testing.assert_allclose(result["EGS_LastInteractionZ_mm"],-20.)
            self.assertEqual(result["PrePosition_Z"][0],7.)
            path.write_bytes(header+record[:-1])
            with self.assertRaises(ValueError):read_header(path)
            with self.assertRaisesRegex(ValueError,"IAEA"):
                read_header(Path(folder)/"source.IAEAphsp")

    def test_subthreshold_total_energy_is_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"bad.egsphsp1"
            path.write_bytes(b"MODE0"+struct.pack("<iifff",1,0,1.,0.,10.)+b"\0"*3+
                             struct.pack("<Iffffff",1<<30,-.1,0.,0.,0.,0.,1.))
            with self.assertRaisesRegex(ValueError,"energy"):
                list(iter_particles(path,0.))
