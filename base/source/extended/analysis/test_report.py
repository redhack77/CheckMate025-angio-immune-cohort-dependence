import unittest,importlib.util,json,hashlib
from pathlib import Path
class Report(unittest.TestCase):
 def test_machine_summary_counts_hashes_and_chinese_report(self):
  self.assertIsNotNone(importlib.util.find_spec('report'),'reporting feature missing')
  import report
  result=report.build()
  self.assertEqual(result['counts']['partition_cases'],1102)
  self.assertEqual(result['counts']['patient_collection_records'],1287)
  self.assertEqual(result['verification']['R_passed'],1102)
  self.assertEqual(result['Q2']['actual_dynamic']['changed'],56)
  self.assertEqual(result['Q5']['addition_cases'],777)
  for path,digest in result['files_sha256'].items():self.assertEqual(hashlib.sha256((report.P/path).read_bytes()).hexdigest(),digest)
  self.assertIn('不能', (report.P/'RESULTS_SUMMARY.md').read_text())
if __name__=='__main__':unittest.main()
