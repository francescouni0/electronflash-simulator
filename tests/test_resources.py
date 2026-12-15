"""Memory observations and CLI process isolation; never import Gate or run transport."""
import json
import os
import sys
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from minibeam.io.resources import ResourceRecorder, memory_snapshot
from minibeam.platforms import linux
from minibeam.io.runs import run_simulation
from minibeam.simulation import workflow, multifield

ROOT = Path(__file__).resolve().parents[1]


class ResourceTests(unittest.TestCase):
    def test_process_tree_deduplicates_children_and_reports_system_memory(self):
        with tempfile.TemporaryDirectory() as tmp:
            proc = Path(tmp)
            for pid,rss,anonymous,peak,children in ((10,100,60,150,'11 11'),(11,200,170,250,'')):
                root = proc/str(pid)
                task = root/'task'/str(pid)
                task.mkdir(parents=True)
                (root/'status').write_text(f'VmRSS: {rss} kB\nRssAnon: {anonymous} kB\nVmHWM: {peak} kB\n')
                (task/'children').write_text(children)
            (proc/'meminfo').write_text('MemTotal: 1000 kB\nMemAvailable: 700 kB\nSwapTotal: 500 kB\nSwapFree: 450 kB\n')
            # A fake /proc exercises the Linux module on every system.
            report = linux.memory_snapshot(10,proc)
            if sys.platform.startswith('linux'):
                self.assertEqual(memory_snapshot(10,proc), report)
            self.assertEqual(report['processes'],2)
            self.assertEqual(report['rss_bytes_sum'],300*1024)
            self.assertEqual(report['anonymous_rss_bytes_sum'],230*1024)
            self.assertEqual(report['largest_process_peak_rss_bytes'],250*1024)
            self.assertEqual(report['system_memory_bytes']['MemAvailable'],700*1024)
            self.assertEqual(linux.memory_snapshot(999,proc)['rss_bytes_sum'],0)

    def test_resource_samples_are_readable_and_never_truncate_existing_log(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'resources.jsonl'
            path.write_text('previous diagnostic data\n')
            with ResourceRecorder(path) as recorder:
                self.assertNotEqual(recorder.path,path)
            self.assertEqual(path.read_text(),'previous diagnostic data\n')
            records = [json.loads(line) for line in recorder.path.read_text().splitlines()]
            self.assertEqual(len(records),2)
            self.assertTrue(all(row['pid']==os.getpid() for row in records))
            self.assertGreater(records[0]['rss_bytes_sum'],0)
            self.assertLessEqual(records[0]['elapsed_s'],records[-1]['elapsed_s'])

    def test_cli_runs_transport_in_its_existing_process_and_records_resources(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp)/'run'
            calls=[]
            class Simulation:
                def run(self,**options):
                    calls.append(options)
                    (output/'stats.json').write_text(json.dumps({'events':{'value':1}}))
            report = dict(kind='water_box',run={'events':1, 'threads':1})
            with patch.object(workflow,'build',return_value=(Simulation(),None,report)),patch('faulthandler.enable'):
                workflow.main(['--source-model','exit-disc','--events','1','--threads','1','--output',str(output)])
            self.assertEqual(calls,[{'start_new_process':False}])
            saved = json.loads((output/'run.json').read_text())
            self.assertEqual(saved['status'],'complete')
            self.assertTrue(saved['execution']['transport_in_workflow_process'])
            self.assertTrue((output/saved['execution']['resource_log']).is_file())
            with self.assertRaises(FileExistsError):
                workflow.main(['--source-model','exit-disc','--events','1','--threads','1','--output',str(output)])

    def test_parent_recorder_tracks_the_child_process(self):
        from minibeam.simulation.output import run_logged
        import sys
        import io
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'process-resources.jsonl'
            with patch('sys.stdout',io.StringIO()):
                code = run_logged([sys.executable,'-c',"print('synthetic child',flush=True)"],
                                  ROOT,dict(os.environ),io.StringIO(),resource_path=path)
            self.assertEqual(code,0)
            records = [json.loads(line) for line in path.read_text().splitlines()]
            self.assertNotEqual(records[0]['pid'],os.getpid())
            self.assertIn('system_memory_bytes',records[0])

    def test_resource_disk_failure_does_not_block_child_output(self):
        from minibeam.simulation.output import run_logged
        import sys
        import io
        with tempfile.TemporaryDirectory() as tmp:
            console,log = io.StringIO(),io.StringIO()
            with patch.object(ResourceRecorder,'sample',side_effect=OSError('disk fixture')), \
                 patch('sys.stdout',console),patch('sys.stderr',io.StringIO()):
                code = run_logged([sys.executable,'-c',"print('still completed',flush=True)"],ROOT,
                    dict(os.environ),log,resource_path=Path(tmp)/'resources.jsonl')
            self.assertEqual(code,0)
            self.assertIn('still completed',log.getvalue())

    def test_native_exit_code_is_preserved_in_field_and_plan_reports(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            output = root/'output'
            plan_file = root/'plan.json'
            plan_file.write_text(json.dumps({'settings':{'target':'ct'}}))
            prepared = [dict(name='Field 2',output=str(output/'field-02'),command=['fake'])]
            def terminate(command,repo,environment,log,resource_path=None):
                self.assertEqual(environment['PYTHONFAULTHANDLER'],'1')
                (output/'field-02/run.json').write_text(json.dumps({'status':'running'}))
                return -11
            with patch.object(multifield,'prepare',return_value=prepared),patch.object(multifield,'run_logged',side_effect=terminate), \
                 patch('sys.argv',['multifield','--plan',str(plan_file),'--output',str(output)]):
                with self.assertRaisesRegex(RuntimeError,'signal SIGSEGV'):
                    multifield.main()
            failed = json.loads((output/'field-02/run.json').read_text())
            self.assertEqual(failed['status'],'failed')
            self.assertEqual(failed['process_returncode'],-11)
            self.assertEqual(json.loads((output/'run.json').read_text())['failed_stage'],'transport')
