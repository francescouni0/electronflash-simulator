import unittest
import tempfile
from pathlib import Path
import numpy as np
import uproot
from types import SimpleNamespace
from simulations.ct import get_ct_rotation, transformed_bounds, get_ct_center
from minibeam.analysis.phase_space import geometry, export_forward
from minibeam.io.runs import fingerprint
from minibeam.simulation.phase_space_source import add_replay_source


class CTTests(unittest.TestCase):
    def test_native_direction_and_beam_rotation(self):
        direction = np.diag([-1., -1., 1.])
        rotation = get_ct_rotation("+y", direction)
        np.testing.assert_allclose(rotation.T @ rotation, np.eye(3))
        self.assertAlmostEqual(np.linalg.det(rotation), 1.)
        np.testing.assert_allclose(direction @ rotation.T @ [0, 0, 1], [0, 1, 0])
        extent = np.array([15., 13., 24.])
        center = get_ct_center(None, rotation, extent, 51.55, .631)
        lo, hi = transformed_bounds(center, rotation, extent)
        self.assertAlmostEqual(lo[2]-51.55, .631)
        self.assertGreater(hi[2], lo[2])

    def test_all_records_are_used_for_phase_bounds(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"phsp.root"
            with uproot.recreate(path) as f:
                f.mktree("PhaseSpace", {k: "float64" for k in ["KineticEnergy", "Weight", "PDGCode", "PrePosition_X", "PrePosition_Y", "PrePosition_Z", "PreDirection_X", "PreDirection_Y", "PreDirection_Z"]})
                for z in [51.45, 51.55]:
                    f["PhaseSpace"].extend(dict(KineticEnergy=[9.], Weight=[1.], PDGCode=[11.],
                        PrePosition_X=[0.], PrePosition_Y=[0.], PrePosition_Z=[z],
                        PreDirection_X=[0.], PreDirection_Y=[0.], PreDirection_Z=[1.]))
            info = geometry(path)
            self.assertEqual(info["entries"], 2)
            self.assertAlmostEqual(info["z_max"], 51.55)

    def test_forward_export_preserves_weights(self):
        with tempfile.TemporaryDirectory() as tmp:
            source, output = Path(tmp)/"source.root", Path(tmp)/"forward.root"
            with uproot.recreate(source) as f:
                arrays = {k: np.array([0., 0.]) for k in ["PrePosition_X", "PrePosition_Y", "PrePosition_Z", "PreDirection_X", "PreDirection_Y"]}
                arrays.update(PreDirection_Z=np.array([1., -1.]), KineticEnergy=np.array([8., 7.]),
                              Weight=np.array([2., 3.]), PDGCode=np.array([11, 22], dtype=np.int32))
                f.mktree("PhaseSpace", {k:v.dtype for k,v in arrays.items()})
                f["PhaseSpace"].extend(arrays)
            export_forward(source, output)
            report = geometry(output)
            self.assertEqual(report["entries"], 1)
            self.assertEqual(report["forward_fraction"], 1)
            self.assertEqual(report["species"]["11"]["weight"], 2.)
            with self.assertRaises(FileExistsError):
                export_forward(source, output)
            output.write_bytes(b"old simulation output")
            export_forward(source, output, overwrite=True)
            self.assertEqual(geometry(output)["species"]["11"]["weight"], 2.)
            original = source.read_bytes()
            with self.assertRaises(ValueError):
                export_forward(source, source, overwrite=True)
            self.assertEqual(source.read_bytes(), original)

            # Even all-forward input needs a normalized ROOT tree for Gate 10.0.2.
            particle_source = SimpleNamespace()
            sim = SimpleNamespace(add_source=lambda *args: particle_source)
            args = SimpleNamespace(events=1, threads=1, batch_size=10)
            report = dict(phase_space=fingerprint(output), phase_space_geometry=geometry(output),
                          replay_all_forward_records=True)
            replay_output = Path(tmp)/"replay"
            add_replay_source(sim, args, report, replay_output)
            # Replay may use its validated shared cache instead of a per-run copy.
            self.assertTrue(Path(particle_source.phsp_file).is_file())
            self.assertEqual(geometry(particle_source.phsp_file)["species"]["11"]["weight"], 2.)
