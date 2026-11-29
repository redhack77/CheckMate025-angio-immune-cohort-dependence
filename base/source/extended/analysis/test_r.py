import unittest,csv
from pathlib import Path
class RVerification(unittest.TestCase):
 def test_independent_R_all_cases_and_medoid(self):
  p=Path(__file__).parent/'outputs/R_verification.csv'
  self.assertTrue(p.exists(),'independent R verification not implemented/executed')
  rows=list(csv.DictReader(p.open()));self.assertEqual(len(rows),1102)
  self.assertTrue(all(r['passed']=='TRUE' for r in rows))
  self.assertEqual(sum(r['medoid_checked']=='TRUE' for r in rows),777)
if __name__=='__main__':unittest.main()
