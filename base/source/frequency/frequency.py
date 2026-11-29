"""Bounded summaries of saved Q4 memberships; never reclusters. Standard library only."""
from pathlib import Path
from fractions import Fraction
from collections import Counter
import csv,json,hashlib,io
P=Path(__file__).resolve().parent
ROOT=P.parents[1]

def quantiles(values):
    a=sorted(values);n=len(a)
    if not n:return {'n':0,'min':None,'q1':None,'median':None,'q3':None,'max':None}
    out={'n':n}
    for key,p in [('min',Fraction(0)),('q1',Fraction(1,4)),('median',Fraction(1,2)),('q3',Fraction(3,4)),('max',Fraction(1))]:
        h=(n-1)*p;i=h.numerator//h.denominator
        out[key]=float(a[i]+(h-i)*(a[min(i+1,n-1)]-a[i]))
    return out

def distribution(rows):
    c=Counter(Fraction(r['flips'],r['coverage']) for r in rows)
    return [(f'{v.numerator}/{v.denominator}',c[v]) for v in sorted(c)]

def reconstruct():
    source=ROOT/'analysis'
    rows=list(csv.DictReader(io.StringIO((source/'outputs/Q4_patients.csv').read_text())))
    cases=json.loads((source/'outputs/Q4_legacy_cases.json').read_text())
    sigs=['AngiogenesisSignature','HALLMARK_ANGIOGENESIS','GO_T_CELL_ACTIVATION']
    originals={}
    for cohort,fn in [('JAVELIN','Javelin-Renal-Enrichment-and-Cluster-Results.txt'),('Braun','Enrichment-Angio-Immune-Clusters-Braun.txt')]:
        raw=list(csv.reader(io.StringIO((source/'inputs'/fn).read_text()),delimiter='\t'))
        sigrows={r[0]:r[1:] for r in raw if r[0] in sigs}
        originals[cohort]={sid:dict(publication=int(raw[1][i+1][1:])-1,**{s:float(sigrows[s][i]) for s in sigs}) for i,sid in enumerate(raw[0][1:])}
    audit={'numerator_denominator_matches':0,'signature_values_checked':0,'baseline_publication_differences':{},'case_count':sum(map(len,cases.values()))}
    for cohort,cc in cases.items():
        rr=[r for r in rows if r['cohort']==cohort]
        byindex={int(r['index_0based']):r for r in rr}
        acc={i:[0,0,0,0] for i in byindex};bases={}
        assert len(cc)==20 and len(byindex)==len(rr)
        for c in cc:
            assert len(set(c['indices']))==len(c['indices'])
            assert len(c['indices'])==len(c['sample_ids'])==len(c['labels'])==len(c['reference_labels'])
            for i,sid,lab,base,raw in zip(c['indices'],c['sample_ids'],c['labels'],c['reference_labels'],c['raw_labels']):
                assert byindex[i]['sample_id']==sid
                assert c['mapping'][raw]==lab
                assert bases.setdefault(i,base)==base
                a=acc[i];a[0]+=1;a[1]+=int(lab!=base);a[2]+=int(base!=2 and lab==2);a[3]+=int(base==2 and lab!=2)
        audit['baseline_publication_differences'][cohort]=0
        scores={r['sample_id']:r for r in csv.DictReader(io.StringIO((source/f'outputs/{cohort}_scores.csv').read_text()))}
        for i,r in byindex.items():
            for field in ['coverage','flips','baseline_label','publication_label','C3_enter','C3_exit']:r[field]=int(r[field])
            assert acc[i]==[r[k] for k in ['coverage','flips','C3_enter','C3_exit']]
            assert bases[i]==r['baseline_label']==int(scores[r['sample_id']]['baseline_label'])
            assert abs(float(r['flip_rate'])-acc[i][1]/acc[i][0])<1e-15
            orig=originals['Braun' if cohort=='CM025' else cohort][r['sample_id']]
            assert orig['publication']==r['publication_label']
            audit['baseline_publication_differences'][cohort]+=int(bases[i]!=orig['publication'])
            for s in sigs:
                assert float(r[s])==orig[s]==float(scores[r['sample_id']][s])
                audit['signature_values_checked']+=1
            audit['numerator_denominator_matches']+=1
    return rows,audit

def write_csv(name,rows):
    with (P/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    paths=sorted(p for p in (ROOT/'analysis').rglob('*') if p.is_file() and '__pycache__' not in str(p))
    before={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    rows,audit=reconstruct()
    tables={k:[] for k in ['summary_statistics','change_counts','coverage_counts','frequency_distribution','joint_counts']}
    strata=[]
    for cohort in ['JAVELIN','Braun','CM025']:
        for label in ['ALL','C1','C2','C3']:
            rr=[r for r in rows if r['cohort']==cohort and (label=='ALL' or r['baseline_label']==int(label[1])-1)]
            key={'cohort':cohort,'baseline_class':label};s=describe(rr);strata.append(dict(key,**s))
            tables['change_counts'].append(dict(key,**{k:s[k] for k in ['n','zero','exactly_one','multiple']}))
            for pop in ['all','positive']:
                sub=[r for r in rr if pop=='all' or r['flips']>0]
                tables['summary_statistics'].append(dict(key,population=pop,**s[pop]))
                counts=Counter(r['coverage'] for r in sub)
                for c in range(21):tables['coverage_counts'].append(dict(key,population=pop,coverage=c,count=counts[c],denominator=len(sub)))
                cumulative=0
                for ratio,n in distribution(sub):
                    cumulative+=n
                    tables['frequency_distribution'].append(dict(key,population=pop,frequency_exact=ratio,frequency=float(Fraction(ratio)),count=n,denominator=len(sub),cumulative_count=cumulative,ecdf=cumulative/len(sub)))
                joint=Counter((r['flips'],r['coverage']) for r in sub)
                for (f,c),n in sorted(joint.items()):tables['joint_counts'].append(dict(key,population=pop,flips=f,coverage=c,frequency_exact=str(Fraction(f,c)),count=n,denominator=len(sub)))
    for name,table in tables.items():write_csv(name,table)
    # Identifier-free reconstruction output; index is within collection, not a name.
    write_csv('reconstructed_counts',[{k:r[k] for k in ['cohort','index_0based','baseline_label','coverage','flips','C3_enter','C3_exit']} for r in rows])
    after={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    assert before==after
    (P/'source_hashes.json').write_text(json.dumps({'before':before,'after':after,'unchanged':True},indent=2))
    result={'protocol_reference':'../../EDITORIAL_SCOPE.md, item 4; read before new summaries','unit':'patient-collection record; CM025 is nested in Braun, not independent','frequency':'aligned membership disagreements / actual inclusions among 20 saved overlapping perturbations','quantiles':'type 7, computed with exact rational arithmetic then serialized as decimal','label_mapping':{'0':'C1','1':'C2','2':'C3'},'baseline':'collection-specific; CM025 uses its own saved reclustered baseline, not publication labels','audit':audit,'source_hashes_unchanged':True,'strata':strata}
    (P/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps({'audit':audit,'overall':[s for s in strata if s['baseline_class']=='ALL']},indent=2))

def describe(rows):
    vals=[Fraction(r['flips'],r['coverage']) for r in rows]
    return {'n':len(rows),'zero':sum(r['flips']==0 for r in rows),'exactly_one':sum(r['flips']==1 for r in rows),'multiple':sum(r['flips']>=2 for r in rows),'all':quantiles(vals),'positive':quantiles([v for v in vals if v>0])}

if __name__=='__main__':main()

