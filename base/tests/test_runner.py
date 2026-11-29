"""Portable orchestration tests; end-to-end test uses real source inputs."""
import importlib.util
import os
from pathlib import Path
import tempfile
import unittest
import zipfile

ROOT = Path(__file__).resolve().parents[1]

class SafetyTests(unittest.TestCase):
    def test_safe_zip_rejects_escape_and_symlink(self):
        self.assertTrue((ROOT / 'run_all.py').exists(), 'portable runner missing')
        spec = importlib.util.spec_from_file_location('runner', ROOT / 'run_legacy_verified.py')
        runner = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(runner)
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            for name in ['../escape', '/absolute', 'ok/../../escape', 'C:/escape', 'a\\escape']:
                z = p / 'bad.zip'
                with zipfile.ZipFile(z, 'w') as f:
                    f.writestr(name, 'bad')
                with self.assertRaises(ValueError):
                    runner.safe_extract(z, p / 'out')
            z = p / 'symlink.zip'
            with zipfile.ZipFile(z, 'w') as f:
                i = zipfile.ZipInfo('link'); i.create_system = 3
                i.external_attr = 0o120777 << 16
                f.writestr(i, '../escape')
            with self.assertRaises(ValueError):
                runner.safe_extract(z, p / 'out')
            z = p / 'good.zip'
            with zipfile.ZipFile(z, 'w') as f:
                f.writestr('safe/file.txt', 'real')
            runner.safe_extract(z, p / 'good')
            self.assertEqual((p / 'good/safe/file.txt').read_text(), 'real')

class EndToEndTests(unittest.TestCase):
    def test_source_to_all_numerics_and_seven_figures(self):
        import json
        import subprocess
        import sys
        keys = ('BRAUN_WORKBOOK', 'BRAUN_SCORES', 'JAVELIN_SCORES')
        if not all(os.environ.get(k) for k in keys):
            self.skipTest('Set BRAUN_WORKBOOK, BRAUN_SCORES and JAVELIN_SCORES to pinned local sources.')
        source_args = sum(([flag, os.environ[key]] for flag, key in zip(
            ('--braun-workbook','--braun-scores','--javelin-scores'),keys)), [])
        # Set RUN_OUTPUT to retain the complete real run outside a temp directory.
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(os.environ.get('RUN_OUTPUT', str(Path(tmp) / 'run')))
            proc = subprocess.run([sys.executable, str(ROOT / 'run_all.py'), '--output', str(out), *source_args],
                                  text=True, capture_output=True)
            print(proc.stdout)
            print(proc.stderr)
            self.assertEqual(proc.returncode, 0, 'source rebuild failed')
            self.assertTrue((out / 'VERIFICATION.json').exists(), 'end-to-end verification missing')
            v = json.loads((out / 'VERIFICATION.json').read_text())
            self.assertTrue(v['complete'])
            self.assertGreaterEqual(v['analysis_numeric_matches'], 15)
            self.assertEqual(v['figures_generated'], 7)
            self.assertEqual(v['frequency_product_matches'], 10)
            self.assertEqual(v['S1_R_partition_cases'], 322)
            self.assertEqual(v['extended_R_partition_cases'], 1102)
            self.assertEqual(v['extended_R_medoid_checks'], 777)
            self.assertTrue(v['fresh_validation_bridge'])
            self.assertTrue(v['source_unchanged'])
            source = json.loads((out / 'OFFICIAL_SOURCE_VERIFICATION.json').read_text())
            self.assertEqual(source['bridge_rows'],311)
            self.assertFalse((out / 's1/reference').exists())
            again = subprocess.run([sys.executable, str(ROOT / 'run_all.py'), '--output', str(out), *source_args],
                                   text=True, capture_output=True)
            self.assertNotEqual(again.returncode, 0, 'runner must not overwrite evidence')

if __name__ == '__main__':
    unittest.main(verbosity=2)
