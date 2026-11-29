import unittest,json,csv
import numpy as np
import run
class Q4(unittest.TestCase):
 def test_patient_actual_denominators_and_signatures(self):
  self.assertTrue(hasattr(run,'q4'),'Q4 feature missing')
  result=run.q4();data=run.load()
  rows=list(csv.DictReader((run.O/'Q4_patients.csv').open()))
  self.assertEqual(len(rows),sum(len(d['ids']) for d in data.values()))
  cases=json.loads((run.O/'Q4_legacy_cases.json').read_text())
  for name,d in data.items():
   counts=np.zeros(len(d['ids']),int);flips=counts.copy();entry=counts.copy();exits=counts.copy()
   for c in cases[name]:
    ix=np.array(c['indices']);lab=np.array(c['labels']);base=d['base'][ix]
    counts[ix]+=1;flips[ix]+=base!=lab;entry[ix]+=(base!=2)&(lab==2);exits[ix]+=(base==2)&(lab!=2)
   patients=[r for r in rows if r['cohort']==name]
   for i,r in enumerate(patients):
    self.assertIn('publication_label',r,'original publication label must be preserved separately from collection baseline')
    self.assertIn('by_publication_label',result[name])
    self.assertEqual(int(r['publication_label']),int(d['publication'][i]))
    self.assertEqual(r['sample_id'],d['ids'][i]);self.assertEqual(int(r['coverage']),counts[i])
    self.assertEqual(int(r['flips']),flips[i]);self.assertEqual(int(r['C3_enter']),entry[i]);self.assertEqual(int(r['C3_exit']),exits[i])
    self.assertAlmostEqual(float(r['flip_rate']),flips[i]/counts[i])
    for s in run.SIGNATURES:self.assertEqual(float(r[s]),d['x'][d['features'].index(s),i])
if __name__=='__main__':unittest.main()
