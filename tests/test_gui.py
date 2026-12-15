"""GUI command boundaries and real subprocess lifecycle; no display required."""
from pathlib import Path
import json
import queue
import sys
import tempfile
import time
import unittest

from minibeam.gui.commands import SIMULATIONS, build_command, defaults, workflow_for
from minibeam.gui.jobs import JobRunner


ROOT = Path(__file__).resolve().parents[1]


class CommandTests(unittest.TestCase):
    def test_water_box_dimensions_and_replay_input(self):
        workflow = SIMULATIONS["water-box"]
        values = dict(defaults(workflow), **{"water-size-mm": "80, 60, 100",
                                             "dose-spacing-mm": "0.2 0.5 1"})
        command = build_command(workflow, values, ROOT, check_paths=False)
        start = command.index("--water-size-mm") + 1
        self.assertEqual(command[start:start+3], ["80", "60", "100"])
        for change in ({"dose-spacing-mm": "0.3 0.5 1"}, {"water-size-mm": "0 60 100"},
                       {"dose-spacing-mm": "nan 1 1"}, {"source-model": "phase-space"}):
            with self.assertRaises(ValueError):
                build_command(workflow, dict(values, **change), ROOT, check_paths=False)
        command = build_command(workflow, dict(values, **{"source-model": "phase-space",
                                "phase-space": "beam.root", "applicator": "", "pattern": ""}),
                                ROOT, check_paths=False)
        self.assertIn("--phase-space", command)
        self.assertNotIn("--applicator", command)

    def test_paths_are_single_arguments(self):
        workflow = workflow_for("water-box", "phase-space")
        values = dict(defaults(workflow), **{"phase-space": "folder with spaces/beam.root",
                      "output": "Film; $(touch unwanted)"})
        command = build_command(workflow, values, ROOT, check_paths=False)
        self.assertIn(str(ROOT / "folder with spaces/beam.root"), command)
        self.assertEqual(command[command.index("--output") + 1], str(ROOT / "Film; $(touch unwanted)"))

    def test_invalid_event_counts_and_geometry_are_rejected(self):
        workflow = workflow_for("water-box", "exit-disc")
        for changes in ({"events": "101", "threads": "2"},
                        {"events": "0"}, {"source-radius-mm": "nan"},
                        {"source-radius-mm": "-1"}):
            with self.assertRaises(ValueError):
                build_command(workflow, dict(defaults(workflow), **changes), ROOT, check_paths=False)

    def test_existing_output_folder_is_allowed_and_missing_input_still_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp).resolve()  # Resolved: on macOS /var links to /private/var.
            beam = folder / "beam.root"
            beam.touch()
            output_path = folder / "result"
            workflow = workflow_for("water-box", "phase-space")
            values = dict(defaults(workflow), **{"phase-space": str(beam), "output": str(output_path)})
            build_command(workflow, values, ROOT)
            output_path.mkdir()
            (output_path / "run.json").write_text("existing report")
            (output_path / "mouse-placement.json").write_text("saved placement")
            build_command(workflow, values, ROOT)
            from minibeam.io.runs import prepare_output
            self.assertEqual(prepare_output(output_path), output_path)
            self.assertEqual((output_path / "mouse-placement.json").read_text(), "saved placement")
            values["output"] = str(beam)  # A file is not an output folder.
            with self.assertRaises(ValueError):
                build_command(workflow, values, ROOT)
            values["output"] = str(folder / "fresh")
            beam.unlink()
            with self.assertRaises(ValueError):
                build_command(workflow, values, ROOT)

    def test_every_simulation_has_a_buildable_command(self):
        for workflow in SIMULATIONS.values():
            values = defaults(workflow)
            for field in workflow.fields:
                if not values[field.key] and not field.optional:
                    values[field.key] = "input.root"
            command = build_command(workflow, values, ROOT, check_paths=False)
            self.assertEqual(command[0], sys.executable)
            self.assertEqual(command[1], str(ROOT / workflow.command[0]))

    def test_gui_commands_only_run_simulations(self):
        self.assertEqual(SIMULATIONS["water-box"].command, ("simulations/electronflash.py",))
        self.assertEqual(SIMULATIONS["ct"].command, ("simulations/electronflash.py",))
        for workflow in SIMULATIONS.values():
            self.assertTrue(all(field.key not in ("roi", "depth-mm", "band-mm", "valley-window-mm")
                                for field in workflow.fields))

    def test_cli_profile_loader_explains_raw_scan_input(self):
        from minibeam.analysis.comparison import load_profile
        with self.assertRaisesRegex(ValueError, "Process the before/after film scans"):
            load_profile(ROOT / "data/raw/film/after/Gaf7_001.tif")


def collect(runner, timeout=10):
    logs = []
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        try:
            kind, value = runner.messages.get(timeout=.1)
        except queue.Empty:
            continue
        if kind == "done":
            return "".join(logs), value
        logs.append(value)
    runner.cancel()
    raise AssertionError("Subprocess did not finish")


class JobTests(unittest.TestCase):
    def test_command_executes_and_streams_output(self):
        runner = JobRunner()
        command = [sys.executable, "-m", "minibeam", "verify-data", str(ROOT / "data/manifest.json")]
        runner.start(command, ROOT)
        log, result = collect(runner)
        self.assertEqual(result, (0, False))
        count=len(json.loads((ROOT/'data/manifest.json').read_text())['records'])
        self.assertIn(f"Verified {count} dataset files", log)

    def test_failure_has_exit_status_and_error_output(self):
        runner = JobRunner()
        runner.start([sys.executable, "-c", "print('input error'); raise SystemExit(7)"], ROOT)
        log, result = collect(runner)
        self.assertEqual(result, (7, False))
        self.assertIn("input error", log)

    @unittest.skipIf(sys.platform == "win32", "POSIX process-group cancellation")
    def test_cancel_reaches_stubborn_child_process(self):
        runner = JobRunner()
        child = "import signal,time; signal.signal(signal.SIGTERM,signal.SIG_IGN); print('child ready',flush=True); time.sleep(60)"
        parent = f"import subprocess,sys,time; subprocess.Popen([sys.executable,'-c',{child!r}]); time.sleep(60)"
        runner.start([sys.executable, "-c", parent], ROOT)
        kind, value = runner.messages.get(timeout=5)
        self.assertEqual(kind, "log")
        self.assertIn("child ready", value)
        runner.cancel()
        _, result = collect(runner, timeout=8)
        self.assertTrue(result[1])
        self.assertNotEqual(result[0], 0)
