import unittest, importlib.util
from pathlib import Path
P=Path(__file__).resolve().parent

def module():
    spec=importlib.util.spec_from_file_location('frequency',P/'frequency.py')
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

class Tests(unittest.TestCase):
    def test_exact_summary_slice(self):
        self.assertTrue((P/'frequency.py').exists(),'summary implementation missing')
        m=module()
        rows=[{'flips':f,'coverage':c} for f,c in [(0,10),(1,10),(2,20),(3,10)]]
        s=m.describe(rows)
        self.assertEqual([s[k] for k in ['zero','exactly_one','multiple']],[1,1,2])
        self.assertEqual(s['all']['median'],0.1)
        self.assertAlmostEqual(s['all']['q1'],0.075)
        self.assertEqual(s['positive']['n'],3)
        self.assertEqual(m.distribution(rows),[('0/1',1),('1/10',2),('3/10',1)])
        self.assertEqual(m.describe([{'flips':0,'coverage':11}])['positive']['n'],0)

    def test_reconstruct_real_cases(self):
        m=module()
        self.assertTrue(hasattr(m,'reconstruct'),'independent reconstruction missing')
        rows,audit=m.reconstruct()
        self.assertEqual(len(rows),1287)
        self.assertEqual(audit['numerator_denominator_matches'],1287)
        self.assertEqual(audit['signature_values_checked'],3861)
        self.assertEqual(audit['baseline_publication_differences']['JAVELIN'],0)
        self.assertEqual(audit['baseline_publication_differences']['Braun'],0)
        self.assertGreater(audit['baseline_publication_differences']['CM025'],0)

    def test_export_and_independent_R(self):
        m=module()
        self.assertTrue(hasattr(m,'main'),'complete export missing')
        m.main()
        import csv,json,subprocess,os,struct
        s=json.loads((P/'summary.json').read_text())
        self.assertEqual(len(s['strata']),12)
        for name in ['summary_statistics','change_counts','coverage_counts','frequency_distribution','joint_counts']:
            self.assertTrue(list(csv.DictReader((P/(name+'.csv')).read_text().splitlines())))
        wrapper=os.environ.get('RSCRIPT','Rscript').split()
        subprocess.run(wrapper+[str(P/'verify_plot.R')],check=True)
        data=(P/'S5_Fig_frequency.png').read_bytes()
        self.assertEqual(data[:8],b'\x89PNG\r\n\x1a\n')
        self.assertEqual(struct.unpack('>II',data[16:24]),(3600,1500))
        pos=data.index(b'pHYs');self.assertEqual(struct.unpack('>IIB',data[pos+4:pos+13]),(11811,11811,1))
        self.assertTrue((P/'R_VERIFIED.txt').exists())

if __name__=='__main__':unittest.main(verbosity=2)
