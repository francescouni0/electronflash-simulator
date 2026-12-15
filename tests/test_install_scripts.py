"""The OS-specific installer steps, run with stub system commands so both the
Linux and macOS branches are checked on any machine."""
import json
import os
from pathlib import Path
import plistlib
import stat
import subprocess
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / 'scripts' / 'install'


def stub(folder, name, output, code=0):
    path = Path(folder) / name
    path.write_text(f'#!/bin/sh\nprintf "%s\\n" "{output}"\nexit {code}\n')
    path.chmod(path.stat().st_mode | stat.S_IEXEC)


def run_step(os_name, command, stubs, home):
    """Source one OS file and run one of its functions with stubbed tools on PATH."""
    with tempfile.TemporaryDirectory() as folder:
        for name, output in stubs.items():
            stub(folder, name, output)
        script = (f'fail() {{ printf "%s\\n" "$*" >&2; exit 1; }}\n'
                  f'. "{SCRIPTS / (os_name + ".sh")}"\n{command}\n')
        environment = dict(os.environ, PATH=f'{folder}:/usr/bin:/bin', HOME=str(home))
        environment.pop('GLIBC_TUNABLES', None)  # Each OS step must set (or not set) it itself.
        return subprocess.run(['bash', '-c', script], capture_output=True, text=True, env=environment)


class MacOSInstallTests(unittest.TestCase):
    def check(self, arch, version):
        with tempfile.TemporaryDirectory() as home:
            return run_step('macos', 'efsim_os_check', {'uname': arch, 'sw_vers': version}, home)

    def test_apple_silicon_needs_macos_15(self):
        result = self.check('arm64', '14.6.1')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('macOS 15', result.stderr)
        self.assertEqual(self.check('arm64', '15.1').returncode, 0)
        self.assertEqual(self.check('arm64', '26.0').returncode, 0)

    def test_intel_macs_are_accepted(self):
        self.assertEqual(self.check('x86_64', '12.7.4').returncode, 0)

    def test_application_bundle_launches_the_repository_app(self):
        with tempfile.TemporaryDirectory() as home:
            result = run_step('macos', f'efsim_os_desktop "{ROOT}"', {}, home)
            self.assertEqual(result.returncode, 0, result.stderr)
            app = Path(home) / 'Applications/electronFLASH.app/Contents'
            info = plistlib.loads((app / 'Info.plist').read_bytes())
            self.assertEqual(info['CFBundleExecutable'], 'electronFLASH')
            launcher = app / 'MacOS/electronFLASH'
            self.assertTrue(os.access(launcher, os.X_OK))
            self.assertIn(f'exec "{ROOT}/scripts/efsim"', launcher.read_text())

    def test_no_glibc_setting_on_macos(self):
        with tempfile.TemporaryDirectory() as home:
            result = run_step('macos', 'efsim_os_environment; printf "%s" "${GLIBC_TUNABLES:-unset}"', {}, home)
        self.assertEqual(result.stdout, 'unset')


class LinuxInstallTests(unittest.TestCase):
    def check(self, glibc, arch='x86_64'):
        with tempfile.TemporaryDirectory() as home:
            return run_step('linux', 'efsim_os_check', {'getconf': f'glibc {glibc}', 'uname': arch}, home)

    def test_glibc_234_or_newer_is_required(self):
        old = self.check('2.28')
        self.assertNotEqual(old.returncode, 0)
        self.assertIn('Apptainer', old.stderr)
        self.assertEqual(self.check('2.34').returncode, 0)
        self.assertEqual(self.check('2.39').returncode, 0)
        self.assertEqual(self.check('3.1').returncode, 0)

    def test_architectures(self):
        self.assertEqual(self.check('2.39', 'aarch64').returncode, 0)
        self.assertNotEqual(self.check('2.39', 'ppc64le').returncode, 0)

    def test_desktop_entry_and_environment(self):
        with tempfile.TemporaryDirectory() as home:
            result = run_step('linux', f'efsim_os_desktop "{ROOT}"; efsim_os_environment; printf "%s" "$GLIBC_TUNABLES"',
                              {}, home)
            self.assertEqual(result.returncode, 0, result.stderr)
            entry = Path(home) / '.local/share/applications/electronflash.desktop'
            self.assertIn(f'Exec={ROOT}/scripts/efsim', entry.read_text())
            self.assertTrue(result.stdout.endswith('glibc.rtld.optional_static_tls=2000000'))


class SharedScriptTests(unittest.TestCase):
    def test_both_os_files_define_the_same_steps(self):
        for name in ('linux', 'macos'):
            text = (SCRIPTS / f'{name}.sh').read_text()
            for step in ('efsim_os_check', 'efsim_os_environment', 'efsim_os_desktop', 'efsim_os_path_hint', 'efsim_os_lfs_hint'):
                self.assertIn(f'{step}() {{', text, f'{name}.sh lacks {step}')

    def test_installer_help_and_unknown_option(self):
        install = ROOT / 'scripts/install.sh'
        self.assertIn('--headless', subprocess.run(['bash', install, '--help'], capture_output=True, text=True).stdout)
        result = subprocess.run(['bash', install, '--frobnicate'], capture_output=True, text=True)
        self.assertEqual(result.returncode, 1)
        self.assertIn('unknown option', result.stderr)


class MachineDefaultsTests(unittest.TestCase):
    def test_tuning_rules(self):
        from minibeam.config import tuned
        self.assertEqual(tuned(dict(cores=16, memory_bytes=64 * 1024**3)), dict(threads=4, job_workers=1))
        self.assertEqual(tuned(dict(cores=16, memory_bytes=4 * 1024**3)), dict(threads=2, job_workers=1))
        self.assertEqual(tuned(dict(cores=2, memory_bytes=64 * 1024**3)), dict(threads=1, job_workers=1))
        self.assertEqual(tuned(dict(cores=1, memory_bytes=None)), dict(threads=1, job_workers=1))

    def test_user_values_survive_reinstall_and_environment_wins(self):
        from minibeam import config
        with tempfile.TemporaryDirectory() as tmp:
            location = Path(tmp) / 'config.json'
            config.write_machine_defaults(location, dict(system='Linux', cores=16, memory_bytes=64 * 1024**3))
            data = json.loads(location.read_text())
            data['threads'] = 3
            location.write_text(json.dumps(data))
            config.write_machine_defaults(location, dict(system='Linux', cores=8, memory_bytes=8 * 1024**3))
            data = json.loads(location.read_text())
            self.assertEqual(data['threads'], 3)
            self.assertEqual(data['machine']['cores'], 8)
            self.assertEqual(config.load(location)['threads'], 3)
            with patch.dict(os.environ, {'EFSIM_THREADS': '6'}):
                self.assertEqual(config.load(location)['threads'], 6)
            with patch.dict(os.environ, {'EFSIM_THREADS': '0'}), self.assertRaises(ValueError):
                config.load(location)

    def test_runs_folder_falls_back_when_the_repository_is_read_only(self):
        from minibeam import config
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp) / 'repo'
            repo.mkdir()
            missing = Path(tmp) / 'none.json'
            self.assertEqual(config.runs_dir(repo, missing), repo / 'runs')
            repo.chmod(0o555)
            try:
                if os.access(repo, os.W_OK):
                    self.skipTest('running with permissions that ignore read-only folders')
                self.assertEqual(config.runs_dir(repo, missing), Path.home() / 'efsim-runs')
            finally:
                repo.chmod(0o755)
            with patch.dict(os.environ, {'EFSIM_RUNS_DIR': str(Path(tmp) / 'mine')}):
                self.assertEqual(config.runs_dir(repo, missing), Path(tmp) / 'mine')


if __name__ == '__main__':
    unittest.main()


class GuiDefaultsTests(unittest.TestCase):
    def test_form_defaults_follow_user_settings(self):
        from minibeam.gui.app import user_defaults
        from minibeam.gui.commands import SIMULATIONS, defaults
        workflow = SIMULATIONS['water-box']
        with tempfile.TemporaryDirectory() as tmp:
            home_config = Path(tmp) / 'config'
            (home_config / 'efsim').mkdir(parents=True)
            (home_config / 'efsim/config.json').write_text(json.dumps(dict(threads=4, job_workers=1)))
            with patch.dict(os.environ, {'XDG_CONFIG_HOME': str(home_config)}):
                values = user_defaults(workflow, ROOT)
                self.assertEqual(values['threads'], '4')
                self.assertEqual(values['output'], defaults(workflow)['output'])  # still runs/...
                with patch.dict(os.environ, {'EFSIM_RUNS_DIR': str(Path(tmp) / 'results')}):
                    values = user_defaults(workflow, ROOT)
                    self.assertEqual(values['output'], str(Path(tmp) / 'results/gui-water-box'))
