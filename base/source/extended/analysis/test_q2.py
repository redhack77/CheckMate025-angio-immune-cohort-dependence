import unittest,importlib.util,json
from pathlib import Path
class Q2(unittest.TestCase):
 def test_actual_and_legacy_controls(self):
  self.assertIsNotNone(importlib.util.find_spec('run'), 'Q2 runner missing')
  import run
  out=run.q2()
  self.assertEqual(out['actual_dynamic']['table'],[[80,3,0],[28,42,24],[0,1,72]])
  self.assertEqual(out['actual_dynamic']['changed'],56)
  self.assertEqual(out['actual_dynamic']['C3_boundary_changes'],25)
  self.assertEqual(out['legacy_controls_reproduced'],40)
  self.assertEqual(out['actual_fixed']['n'],250)
if __name__=='__main__':unittest.main()
