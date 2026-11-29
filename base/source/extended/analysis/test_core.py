import unittest, importlib.util
import numpy as np
class Alignment(unittest.TestCase):
 def test_mapping_enumerates_ties_and_excludes_query(self):
  self.assertIsNotNone(importlib.util.find_spec('core'), 'alignment feature missing')
  import core
  a=core.align(np.array([0,0,1,1,2,2]),np.array([2,2,0,0,1,1]))
  self.assertEqual(a['mapping'],[1,2,0]);self.assertEqual(a['ties'],1)
  b=core.align(np.array([0,1,2]),np.array([0,0,0]))
  self.assertEqual(b['ties'],6);self.assertEqual(len(b['scores']),6)
  self.assertEqual(core.metrics(np.array([0,1,2]),np.array([0,2,1]))['C3_jaccard'],0)
if __name__=='__main__': unittest.main()
