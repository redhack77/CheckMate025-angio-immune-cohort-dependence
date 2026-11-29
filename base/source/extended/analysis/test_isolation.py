import unittest,importlib.util
class Isolation(unittest.TestCase):
 def test_source_only_rerun_has_identical_numerical_artifacts(self):
  self.assertIsNotNone(importlib.util.find_spec('isolate'),'source-only isolation runner missing')
  import isolate
  result=isolate.main()
  self.assertTrue(result['complete'])
  self.assertGreaterEqual(result['compared_output_files'],10)
  self.assertTrue(all(result['equal'].values()))
if __name__=='__main__':unittest.main()
