"""Exercise the build entry points in a disposable checkout without a compiler."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[2]
FRESH = ('compile_clean.sh', 'compile_debug.sh', 'compile_gui.sh')


class BuildScripts(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.cwd = Path(tmp.name)
        self.root = self.cwd / 'source tree'
        self.build = self.root / 'build'
        self.build.mkdir(parents=True)
        (self.root / 'src').mkdir()
        scripts = self.root / 'scripts'
        scripts.mkdir()
        for name in FRESH + ('recompile.sh',):
            shutil.copy(ROOT / name, self.root)
        for path in (ROOT / 'scripts').glob('simple_build*.sh'):
            shutil.copy(path, scripts)
        self.log = self.cwd / 'steps'
        self.env = dict(os.environ, HOME=str(self.cwd), STEP_LOG=str(self.log),
                        PATH=str(self.cwd) + os.pathsep + os.environ['PATH'],
                        NICE_PYTHON3=str(self.cwd / 'nice-python'), CMAKE_BUILD_PARALLEL_LEVEL='3')
        self.env.pop('SIMPLE_BUILD_DIR', None)
        self.stub('nice-python', 'echo 3.12')
        self.stub('cmake', '''step configure "$@"
while [[ $1 != -B && $# -gt 0 ]]; do shift; done
mkdir -p "$2"''')
        self.stub('make', 'if [[ $* == *install* ]]; then step install "$@"; else step compile "$@"; fi')
        self.stub('source tree/scripts/check_tree.sh', 'step static "$@"')
        self.stub('source tree/scripts/run_fast_gate.sh', 'step gate "$@"')

    def stub(self, name, body):
        path = self.cwd / name
        path.write_text('''#!/bin/bash
step() {
    echo "$*" >> "$STEP_LOG"
    if [[ $1 == "$FAIL" ]]; then exit 17; fi
}
''' + body + '\n')
        path.chmod(0o755)

    def build_with(self, script, *args, fail='', status=0):
        self.log.write_text('')
        result = subprocess.run([str(self.root / script)] + list(args), cwd=self.cwd,
                                env=dict(self.env, FAIL=fail), stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, universal_newlines=True)
        self.assertEqual(result.returncode, status, result.stdout)
        self.commands = self.log.read_text().splitlines()
        return [line.split()[0] for line in self.commands]

    def test_fresh_builds(self):
        for script, option in zip(FRESH, ('-DCMAKE_BUILD_TYPE=Release', '-DCMAKE_BUILD_TYPE=Debug', '-DNICE=ON')):
            with self.subTest(script=script):
                args = ['--traps'] if script == 'compile_debug.sh' else []
                self.assertEqual(self.build_with(script, *args),
                                 ['static', 'configure', 'compile', 'gate', 'install'])
                self.assertIn(option, self.commands[1])
                self.assertIn('-DBUILD_TESTS=ON', self.commands[1])
                self.assertIn('-j3', self.commands[2])
                self.assertIn('--after-static', self.commands[3])
                if args:
                    self.assertIn('-DSIMPLE_DEBUG_TRAPS=ON', self.commands[1])
                if script == 'compile_gui.sh':
                    self.assertIn(self.env['NICE_PYTHON3'], self.commands[1])

    def test_exclusions_keep_static_checks_and_protect_callers_build(self):
        other = self.cwd / 'build'
        other.mkdir()
        marker = other / 'keep'
        marker.touch()
        for script in FRESH:
            with self.subTest(script=script):
                self.assertEqual(self.build_with(script, '--exclude-tests', '--exclude-gtk',
                                                 '--exclude-mlx', '--jobs', '2'),
                                 ['static', 'configure', 'compile', 'install'])
                self.assertTrue(marker.exists())
                for option in ('BUILD_TESTS', 'USE_GTK', 'USE_MLX'):
                    self.assertIn('-D' + option + '=OFF', self.commands[1])
                self.assertIn('-j2', self.commands[2])

    def test_failures_stop_before_the_next_step(self):
        steps = ['static', 'configure', 'compile', 'gate', 'install']
        for index, step in enumerate(steps):
            with self.subTest(step=step):
                self.assertEqual(self.build_with('compile_debug.sh', fail=step, status=17), steps[:index+1])

    def test_early_exit_preserves_the_existing_build(self):
        marker = self.build / 'keep'
        marker.touch()
        self.assertEqual(self.build_with('compile_clean.sh', '--help'), [])
        self.assertEqual(self.build_with('compile_clean.sh', '--jobs=0', status=1), [])
        self.assertEqual(self.build_with('compile_clean.sh', '--traps', status=1), [])
        self.env['NICE_PYTHON3'] = str(self.cwd / 'missing')
        self.assertEqual(self.build_with('compile_gui.sh', status=1), [])
        self.assertEqual(self.build_with('compile_clean.sh', fail='static', status=17), ['static'])
        self.assertTrue(marker.exists())

    def test_standalone_gate_checks_the_tree(self):
        shutil.copy(ROOT / 'scripts' / 'run_fast_gate.sh', self.root / 'scripts')
        self.stub('nproc', 'echo 2')
        self.stub('ctest', 'step ctest')
        self.stub('budget', 'step budget')
        (self.build / 'CTestTestfile.cmake').touch()
        (self.build / 'CMakeCache.txt').write_text('SIMPLE_PYTHON3:INTERNAL=' + str(self.cwd / 'budget') + '\n')
        args = ('scripts/run_fast_gate.sh', str(self.build))
        self.assertEqual(self.build_with(*args), ['static', 'ctest', 'budget'])
        self.assertEqual(self.build_with(*args, '--after-static'), ['ctest', 'budget'])
        self.assertEqual(self.build_with(*args, fail='static', status=17), ['static'])

    def test_incremental_build(self):
        build = self.cwd / 'other build'
        build.mkdir()
        cache = build / 'CMakeCache.txt'
        cache.write_text('BUILD_TESTS:BOOL=ON\n')
        args = ('recompile.sh', '--build-dir', build.name)
        self.assertEqual(self.build_with(*args), ['static', 'configure', 'compile', 'gate', 'install'])
        self.assertIn(str(build), self.commands[2])
        self.assertEqual(self.build_with(*args, '--no-gate'), ['static', 'compile', 'install'])
        (self.root / 'src' / 'extra.f90').touch()
        self.assertEqual(self.build_with(*args, fail='configure', status=17), ['static', 'configure'])
        cache.write_text('BUILD_TESTS:BOOL=OFF\n')
        self.assertEqual(self.build_with(*args), ['static', 'configure', 'compile', 'install'])


if __name__ == '__main__':
    unittest.main()
