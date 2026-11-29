import unittest,importlib.util
class Pipeline(unittest.TestCase):
 def test_pipeline_has_actual_success_receipts(self):
  self.assertIsNotNone(importlib.util.find_spec('run_pipeline'),'pipeline runner missing')
  import run_pipeline
  result=run_pipeline.main()
  self.assertTrue(result['complete'])
  self.assertEqual(len(result['steps']),4)
  self.assertTrue(all(s['exit_code']==0 for s in result['steps']))
if __name__=='__main__':unittest.main()
