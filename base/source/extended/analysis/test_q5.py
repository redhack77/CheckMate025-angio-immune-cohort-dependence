import unittest,json
import numpy as np
import run
from core import align
class Q5(unittest.TestCase):
 def test_multiscale_and_all_omissions_three_references(self):
  self.assertTrue(hasattr(run,'q5'),'Q5 feature missing')
  summary=run.q5();data=run.load()
  self.assertEqual(summary['first_reference_reproduced'],259)
  records=json.loads((run.O/'Q5_cases.json').read_text())
  self.assertEqual(len(records['subsets']),180)
  self.assertEqual(len(records['additions']),777)
  for name,d in data.items():
   for fraction,seed in [(.7,17070),(.8,17),(.9,17090)]:
    got=[r for r in records['subsets'] if r['cohort']==name and r['fraction']==fraction]
    self.assertEqual([r['indices'] for r in got],[ix.tolist() for ix in run.subsets(len(d['ids']),fraction,seed)])
   for refid in range(3):
    ref=run.subsets(len(d['ids']),.8,17)[refid];refcase=run.case(d,ref,'test');rlabel=np.array(refcase['labels'])
    cases=[r for r in records['additions'] if r['cohort']==name and r['reference_id']==refid]
    self.assertEqual(sorted(r['new_index'] for r in cases),np.setdiff1d(np.arange(len(d['ids'])),ref).tolist())
    for r in cases:
     self.assertEqual(r['indices'][:-1],ref.tolist());self.assertEqual(r['indices'][-1],r['new_index'])
     self.assertEqual(r['mapping'],align(rlabel,np.array(r['raw_labels'][:-1]))['mapping'])
     self.assertEqual(r['alignment_n'],len(ref));self.assertEqual(r['fixed_reference_changes'],0)
if __name__=='__main__':unittest.main()
