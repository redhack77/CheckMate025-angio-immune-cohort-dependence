import unittest,json,csv
import run
class Export(unittest.TestCase):
 def test_all_cases_exported_without_duplicate_legacy_subsets(self):
  self.assertTrue(hasattr(run,'export'),'independent verification export missing')
  result=run.export()
  self.assertEqual(result['partition_cases'],1102)
  cases=list(csv.DictReader((run.O/'verify_cases.csv').open()))
  self.assertEqual(len(cases),1102)
  self.assertEqual(len({r['case_id'] for r in cases}),1102)
  self.assertEqual(sum(r['kind']=='addition' for r in cases),777)
  for r in cases:
   self.assertEqual(len(r['indices_1based'].split(';')),len(r['labels'].split(';')))
   self.assertEqual(len(r['sample_ids'].split(';')),len(r['labels'].split(';')))
if __name__=='__main__':unittest.main()
