import csv,json,itertools
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.cluster.hierarchy import linkage,cut_tree
from scipy.spatial.distance import pdist,squareform
p=Path(__file__).parent;old=p.parent/'renal-classifier-portability-v3'

def load(name,skip):
 r=list(csv.reader((old/name).open(),delimiter='\t'))
 return np.array(r[0][1:]),np.array([int(t[1:])-1 for t in r[1][1:]]),np.array([q[1:] for q in r[skip:]],float),r

def cluster(c):return cut_tree(linkage(pdist(c),method='complete'),n_clusters=3).ravel()
def align(ref,raw):
 opts=[]
 for perm in itertools.permutations(range(3)):
  mapped=np.array(perm)[raw];opts.append((int(np.sum(mapped==ref)),perm))
 best=max(t[0] for t in opts);perms=[t[1] for t in opts if t[0]==best]
 return np.array(perms[0]),len(perms),best

def trans(a,b):
 t=np.array([[np.sum((a==i)&(b==j)) for j in range(3)] for i in range(3)])
 return {'table':t.tolist(),'n':len(a),'changed':int(np.sum(a!=b)),'C3_exit':int(np.sum((a==2)&(b!=2))),'C3_denom':int(np.sum(a==2)),'C3_enter':int(np.sum((a!=2)&(b==2))),'nonC3_denom':int(np.sum(a!=2))}

jid,jlab,jx,_=load('Javelin-Renal-Enrichment-and-Cluster-Results.txt',2)
bid,blab,bx,brows=load('Enrichment-Angio-Immune-Clusters-Braun.txt',7)
clinical=list(csv.DictReader((p/'clinical_bridge_R.csv').open()))
lookup={r['R_make_names']:r for r in clinical};assert len(lookup)==len(clinical)==311
assert set(bid)==set(lookup)
metadata={r[0]:r[1:] for r in brows[2:7]}
bridge=[]
for i,key in enumerate(bid):
 r=lookup[key]
 assert metadata['Arm'][i].upper()==r['Arm'].upper(),(key,metadata['Arm'][i],r['Arm'])
 for fld in ['OS','OS_CNSR','PFS','PFS_CNSR']:
  assert np.isclose(float(metadata[fld][i]),float(r[fld]),rtol=1e-7,atol=1e-7),(key,fld)
 bridge.append({'author_column':key,'RNA_ID_original':r['RNA_ID'],'SUBJID':r['SUBJID'],'Cohort':r['Cohort'],'Arm':r['Arm'],'match_type':'exact' if key==r['RNA_ID'] else 'R_make.names','metadata_crosscheck':True})
with (p/'identity_bridge.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(bridge[0]));w.writeheader();w.writerows(bridge)
idx25=np.array([i for i,k in enumerate(bid) if lookup[k]['Cohort']=='CM-025'])
assert len(idx25)==250
mapping={'total':len(bid),'match_types':dict(Counter(q['match_type'] for q in bridge)),'trials':dict(Counter(q['Cohort'] for q in bridge)),'CM025_arms':dict(Counter(lookup[bid[i]]['Arm'] for i in idx25)),'metadata_crosscheck':'all Arm + four original endpoint values agree; no event interpretation'}
(p/'mapping.json').write_text(json.dumps(mapping,indent=2))
v3=json.loads((old/'results.json').read_text());allout={};verify_cases=[]
for cohort,ids,publ,x in [('JAVELIN',jid,jlab,jx),('Braun',bid,blab,bx),('CM025',bid[idx25],blab[idx25],bx[:,idx25])]:
 assert x.shape==(91,len(ids)) and np.isfinite(x).all()
 c=np.corrcoef(x.T);raw=cluster(c);mp,nt,nmatch=align(publ,raw);base=mp[raw]
 if cohort!='CM025':assert np.array_equal(base,publ)
 np.savetxt(p/(cohort+'_features.csv'),x,delimiter=',')
 np.savetxt(p/(cohort+'_baseline.csv'),base,fmt='%d',delimiter=',')
 verify_cases.append({'cohort':cohort,'name':'baseline','indices':list(range(len(ids))),'labels':base.tolist()})
 rng=np.random.default_rng(17)
 subsets=[np.array(t['indices']) for t in v3[cohort]['replicates']] if cohort!='CM025' else [np.sort(rng.choice(len(ids),int(.8*len(ids)),replace=False)) for _ in range(20)]
 records=[]
 for rep,ix in enumerate(subsets):
  raw=cluster(c[np.ix_(ix,ix)]);mp,ties,n=align(base[ix],raw);lab=mp[raw];t=trans(base[ix],lab)
  if cohort!='CM025':assert n==v3[cohort]['replicates'][rep]['recomputed_reference']['matched']
  records.append({'rep':rep,'indices':ix.tolist(),'labels':lab.tolist(),'mapping_ties':ties,**t})
  verify_cases.append({'cohort':cohort,'name':f'subset_{rep}','indices':ix.tolist(),'labels':lab.tolist()})
 # frozen reference: first subset partition; reference semantics anchored to full baseline
 ref=subsets[0];rlabel=np.array(records[0]['labels']);hold=np.setdiff1d(np.arange(len(ids)),ref)
 cr=c[np.ix_(ref,ref)];dr=squareform(pdist(cr));med=[]
 for k in range(3):
  ii=np.where(rlabel==k)[0];med.append(ii[np.argmin(dr[np.ix_(ii,ii)].sum(axis=1))])
 singles=[]
 for hi,h in enumerate(hold):
  ix=np.r_[ref,h];raw=cluster(c[np.ix_(ix,ix)]);mp,ties,n=align(rlabel,raw[:-1]);lab=mp[raw]
  query=c[h,ref];dist=np.linalg.norm(cr[med]-query,axis=1);fixed=int(np.argmin(dist));tie=int(np.sum(np.isclose(dist,dist.min(),rtol=1e-12,atol=1e-12)))
  singles.append({'new_index':int(h),'sample_id':str(ids[h]),'reference_changed':int(np.sum(lab[:-1]!=rlabel)),'reference_n':len(ref),'reference_C3_transition':trans(rlabel,lab[:-1]),'dynamic_new_label':int(lab[-1]),'fixed_medoid_new_label':fixed,'full_cohort_label':int(base[h]),'mapping_ties':ties,'medoid_distance_ties':tie})
  verify_cases.append({'cohort':cohort,'name':f'single_{hi}','indices':ix.tolist(),'labels':lab.tolist()})
 def stats(vals):return {'min':float(np.min(vals)),'median':float(np.median(vals)),'max':float(np.max(vals))}
 summary={'subset_changed_rate':stats([r['changed']/r['n'] for r in records]),'C3_exit_rate':stats([r['C3_exit']/r['C3_denom'] for r in records]),'C3_enter_rate':stats([r['C3_enter']/r['nonC3_denom'] for r in records]),'subset_mapping_ties':sum(r['mapping_ties']>1 for r in records),'single_n':len(singles),'single_any_reference_change':sum(t['reference_changed']>0 for t in singles),'single_reference_changes':stats([t['reference_changed'] for t in singles]),'single_dynamic_vs_full_disagree':sum(t['dynamic_new_label']!=t['full_cohort_label'] for t in singles),'single_dynamic_vs_fixed_disagree':sum(t['dynamic_new_label']!=t['fixed_medoid_new_label'] for t in singles),'single_C3_dynamic_vs_fixed_disagree':sum((t['dynamic_new_label']==2)!=(t['fixed_medoid_new_label']==2) for t in singles),'single_mapping_ties':sum(t['mapping_ties']>1 for t in singles)}
 allout[cohort]={'n':len(ids),'public_to_recluster':trans(publ,base),'baseline_mapping_ties':nt,'baseline_counts':dict(zip(*[a.tolist() for a in np.unique(base,return_counts=True)])),'summary':summary,'subsets':records,'reference_indices':ref.tolist(),'reference_labels':rlabel.tolist(),'reference_medoid_local_indices':[int(t) for t in med],'single_additions':singles}
 (p/'results.json').write_text(json.dumps(allout,indent=2))
(p/'verify_cases.json').write_text(json.dumps(verify_cases))
# Simple CSV interface for independent R implementation, no JSON R dependency.
with (p/'verify_cases.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['cohort','name','indices','labels'])
 for q in verify_cases:w.writerow([q['cohort'],q['name'],';'.join(str(i+1) for i in q['indices']),';'.join(map(str,q['labels']))])
print(json.dumps({'mapping':mapping,'results':{k:{a:b for a,b in v.items() if a in ['n','public_to_recluster','baseline_counts','summary']} for k,v in allout.items()}},indent=2))
