import csv,json,itertools,hashlib
from pathlib import Path
import numpy as np
from scipy.cluster.hierarchy import linkage,cut_tree
from scipy.spatial.distance import pdist,squareform
from scipy.optimize import linear_sum_assignment
p=Path(__file__).parent

def match(a,b):
    ua=np.unique(a);ub=np.unique(b)
    c=np.array([[np.sum((a==x)&(b==y)) for y in ub] for x in ua])
    i,j=linear_sum_assignment(-c)
    count=int(c[i,j].sum())
    # independent enumeration of all label permutations
    brute=max(sum(c[r,k] for r,k in enumerate(z)) for z in itertools.permutations(range(len(ub)),len(ua)))
    assert count==brute
    return {'matched':count,'n':len(a),'agreement':count/len(a),'table':c.tolist()}

def partition(d):return cut_tree(linkage(d,method='complete'),n_clusters=3).ravel()
out={}
for cohort,name,skip in [('JAVELIN','Javelin-Renal-Enrichment-and-Cluster-Results.txt',2),('Braun','Enrichment-Angio-Immune-Clusters-Braun.txt',7)]:
    rows=list(csv.reader((p/name).open(),delimiter='\t'))
    ids=rows[0][1:];truth=np.array(rows[1][1:]);x=np.array([r[1:] for r in rows[skip:]],float)
    assert x.shape==(91,len(ids)) and len(set(ids))==len(ids) and np.isfinite(x).all()
    assert (x.std(axis=0)>0).all()
    c=np.corrcoef(x.T)
    centered=x-x.mean(axis=0);z=centered/np.linalg.norm(centered,axis=0)
    err=float(np.max(np.abs(c-z.T@z)));assert err<1e-12
    d=pdist(c,metric='euclidean');dm=squareform(d);base=partition(d)
    validation=match(base,truth)
    rng=np.random.default_rng(17);tests=[]
    for rep in range(20):
        idx=np.sort(rng.choice(len(ids),int(len(ids)*.8),replace=False))
        sub_c=c[np.ix_(idx,idx)]
        # Verify fixed feature vectors yield unchanged pairwise correlations.
        assert np.allclose(sub_c,np.corrcoef(x[:,idx].T),atol=1e-12)
        recalc=partition(pdist(sub_c));control=partition(squareform(dm[np.ix_(idx,idx)],checks=False))
        tests.append({'rep':rep,'indices':idx.tolist(),'recomputed_reference':match(base[idx],recalc),'fixed_full_distance':match(base[idx],control)})
    summary={}
    for key in ['recomputed_reference','fixed_full_distance']:
        v=[t[key]['agreement'] for t in tests]
        summary[key]={'min':min(v),'median':float(np.median(v)),'max':max(v)}
    out[cohort]={'n':len(ids),'features':91,'published_label_counts':dict(zip(*[v.tolist() for v in np.unique(truth,return_counts=True)])),'published_partition_agreement':validation,'baseline_gate_pass':validation['agreement']>=.95,'correlation_independent_max_error':err,'summary':summary,'replicates':tests}
    with (p/(cohort+'_baseline.tsv')).open('w') as f:
        f.write('sample_id\tpublication_cluster\treimplementation_cluster\n')
        for a,b,k in zip(ids,truth,base):f.write(f'{a}\t{b}\t{k}\n')
(p/'results.json').write_text(json.dumps(out,indent=2))
print(json.dumps({k:{q:v for q,v in a.items() if q!='replicates'} for k,a in out.items()},indent=2))
