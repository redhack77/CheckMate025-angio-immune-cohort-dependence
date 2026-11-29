import unittest,json
import numpy as np
import run
class Q3(unittest.TestCase):
 def test_hundred_fixed_size_memberships_and_positions(self):
  self.assertTrue(hasattr(run,'q3'),'Q3 feature missing')
  result=run.q3()
  cases=json.loads((run.O/'Q3_cases.json').read_text())
  self.assertEqual(len(cases),100)
  rng=np.random.Generator(np.random.PCG64(20261114))
  for c in cases:
   self.assertEqual(c['indices'],sorted(rng.choice(311,250,replace=False).tolist()))
   self.assertEqual(len(c['labels']),250)
   self.assertEqual(c['C3_boundary_changes'],c['C3_exit']+c['C3_enter'])
  for v in result['actual_descriptive_position'].values(): self.assertEqual(v['below']+v['equal']+v['above'],100)
if __name__=='__main__':unittest.main()
