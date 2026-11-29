"""Fixed-score v10 audit. All data paths relative to this file; no network."""
import csv,json,hashlib,platform,time,sys
from pathlib import Path
import numpy as np
import scipy
from scipy.cluster.hierarchy import linkage,cut_tree
from scipy.spatial.distance import pdist,squareform
from core import align,metrics
P=Path(__file__).resolve().parent
O=P/'outputs';O.mkdir(exist_ok=True)
SIGNATURES=['AngiogenesisSignature','HALLMARK_ANGIOGENESIS','GO_T_CELL_ACTIVATION']

def dump(name,data):
 (O/name).write_text(json.dumps(data,indent=2,allow_nan=False))

def load():
 data={}
 for name,fn,skip in [('JAVELIN','Javelin-Renal-Enrichment-and-Cluster-Results.txt',2),('Braun','Enrichment-Angio-Immune-Clusters-Braun.txt',7)]:
  rows=list(csv.reader((P/'inputs'/fn).open(),delimiter='\t'))
  data[name]={'ids':np.array(rows[0][1:]),'publication':np.array([int(v[1:])-1 for v in rows[1][1:]]),'x':np.array([r[1:] for r in rows[skip:]],float),'features':[r[0] for r in rows[skip:]]}
 bridge={r['author_column']:r for r in csv.DictReader((P/'inputs/identity_bridge.csv').open())}
 b=data['Braun'];ix=np.array([i for i,k in enumerate(b['ids']) if bridge[k]['Cohort']=='CM-025'])
 assert len(ix)==250 and len(bridge)==311 and set(bridge)==set(b['ids'])
 data['CM025']={'ids':b['ids'][ix],'publication':b['publication'][ix],'x':b['x'][:,ix],'features':b['features'],'braun_indices':ix}
 for name,d in data.items():
  assert d['x'].shape==(91,len(d['ids'])) and np.isfinite(d['x']).all() and len(set(d['ids']))==len(d['ids'])
  assert all(s in d['features'] for s in SIGNATURES)
  d['c']=np.corrcoef(d['x'].T);d['dm']=squareform(pdist(d['c']))
  raw=cut_tree(linkage(pdist(d['c']),method='complete'),n_clusters=3).ravel()
  d['alignment']=align(d['publication'],raw);d['base']=np.array(d['alignment']['mapping'])[raw];d['raw']=raw
  if name!='CM025':assert np.array_equal(d['base'],d['publication'])
 return data

def subsets(n,fraction,seed,count=20,size=None):
 rng=np.random.default_rng(seed)
 return [np.sort(rng.choice(n,int(n*fraction) if size is None else size,replace=False)) for _ in range(count)]

def case(d,ix,name,mode='dynamic',reference=None):
 dist=pdist(d['c'][np.ix_(ix,ix)]) if mode=='dynamic' else squareform(d['dm'][np.ix_(ix,ix)],checks=False)
 raw=cut_tree(linkage(dist,method='complete'),n_clusters=3).ravel()
 ref=d['base'][ix] if reference is None else reference
 al=align(ref,raw[:len(ref)]);labels=np.array(al['mapping'])[raw]
 return {'name':name,'mode':mode,'indices':ix.tolist(),'sample_ids':d['ids'][ix].tolist(),'raw_labels':raw.tolist(),'labels':labels.tolist(),'alignment_n':len(ref),'reference_labels':ref.tolist(),**al,**metrics(ref,labels[:len(ref)])}

def stats(vals):
 a=np.array([v for v in vals if v is not None],float)
 return {'n':len(a),'min':float(a.min()),'q25':float(np.quantile(a,.25)),'median':float(np.median(a)),'q75':float(np.quantile(a,.75)),'max':float(a.max()),'mean':float(a.mean())} if len(a) else {'n':0}

def summarize(records):
 keys=['changed','change_rate','C3_exit','C3_enter','C3_exit_rate','C3_enter_rate','C3_boundary_changes','C3_jaccard']
 return {'cases':len(records),'mapping_tied_cases':sum(r['ties']>1 for r in records),**{k:stats([r[k] for r in records]) for k in keys}}

def q2():
 data=load();b=data['Braun'];ix=data['CM025']['braun_indices']
 actual=[case(b,ix,'actual025_'+mode,mode) for mode in ['dynamic','fixed']]
 old=json.loads((P/'validation/v3_results.json').read_text());records=[];ok=0
 for name in ['JAVELIN','Braun']:
  d=data[name]
  for rep,ix in enumerate(subsets(len(d['ids']),.8,17)):
   prior=old[name]['replicates'][rep];assert ix.tolist()==prior['indices']
   for mode,key in [('dynamic','recomputed_reference'),('fixed','fixed_full_distance')]:
    r=case(d,ix,f'legacy80_{rep}_{mode}',mode);r.update(cohort=name,rep=rep)
    assert r['matched']==prior[key]['matched'];records.append(r)
   ok+=1
 result={'actual_dynamic':actual[0],'actual_fixed':actual[1],'legacy_controls_reproduced':ok,'legacy_summary':{name:{mode:summarize([r for r in records if r['cohort']==name and r['mode']==mode]) for mode in ['dynamic','fixed']} for name in ['JAVELIN','Braun']}}
 dump('Q2_cases.json',{'actual':actual,'legacy':records});dump('Q2_summary.json',result)
 print('Q2 completed: actual dynamic/fixed and legacy controls',ok,flush=True)
 return result

def q3():
 data=load();d=data['Braun']
 records=[case(d,ix,f'random250_{rep}') for rep,ix in enumerate(subsets(311,1,20261114,count=100,size=250))]
 actual=case(d,data['CM025']['braun_indices'],'actual025_dynamic')
 keys=['changed','change_rate','C3_exit','C3_enter','C3_exit_rate','C3_enter_rate','C3_boundary_changes','C3_jaccard']
 position={k:{'actual':actual[k],'below':sum(r[k]<actual[k] for r in records),'equal':sum(r[k]==actual[k] for r in records),'above':sum(r[k]>actual[k] for r in records)} for k in keys}
 result={'seed':20261114,'generator':'NumPy default_rng / PCG64','summary':summarize(records),'actual_descriptive_position':position,'interpretation':'Descriptive only, overlapping sets with different patients; no p-values or causal decomposition.'}
 dump('Q3_cases.json',records);dump('Q3_summary.json',result)
 print('Q3 completed: 100 random retain250 cases',flush=True)
 return result

def q4():
 data=load();allcases={};patients=[];summary={}
 for name,d in data.items():
  n=len(d['ids']);records=[case(d,ix,f'legacy80_{rep}') for rep,ix in enumerate(subsets(n,.8,17))];allcases[name]=records
  counts=np.zeros(n,int);flips=counts.copy();entry=counts.copy();exits=counts.copy()
  for r in records:
   ix=np.array(r['indices']);lab=np.array(r['labels']);base=d['base'][ix]
   counts[ix]+=1;flips[ix]+=(base!=lab);entry[ix]+=(base!=2)&(lab==2);exits[ix]+=(base==2)&(lab!=2)
  rows=[]
  for i,key in enumerate(d['ids']):
   row={'cohort':name,'index_0based':i,'sample_id':str(key),'baseline_label':int(d['base'][i]),'publication_label':int(d['publication'][i]),'coverage':int(counts[i]),'flips':int(flips[i]),'flip_rate':int(flips[i])/int(counts[i]) if counts[i] else None,'C3_enter':int(entry[i]),'C3_exit':int(exits[i]),'C3_enter_rate':int(entry[i])/int(counts[i]) if counts[i] else None,'C3_exit_rate':int(exits[i])/int(counts[i]) if counts[i] else None,'C3_entry_eligible':bool(d['base'][i]!=2),'C3_exit_eligible':bool(d['base'][i]==2),**{s:float(d['x'][d['features'].index(s),i]) for s in SIGNATURES}}
   rows.append(row)
  def group(rs):
   return {'patients':len(rs),'ever_flip':sum(r['flips']>0 for r in rs),'ever_C3_enter':sum(r['C3_enter']>0 for r in rs),'ever_C3_exit':sum(r['C3_exit']>0 for r in rs),'coverage':stats([r['coverage'] for r in rs]),'flip_rate':stats([r['flip_rate'] for r in rs]),'C3_enter_rate_eligible':stats([r['C3_enter_rate'] for r in rs if r['C3_entry_eligible']]),'C3_exit_rate_eligible':stats([r['C3_exit_rate'] for r in rs if r['C3_exit_eligible']]),'signature_values':{s:stats([r[s] for r in rs]) for s in SIGNATURES},'signature_by_ever_flip':{str(f):{s:stats([r[s] for r in rs if (r['flips']>0)==f]) for s in SIGNATURES} for f in [False,True]}}
  summary[name]={'overall':group(rows),'by_baseline_label':{str(k):group([r for r in rows if r['baseline_label']==k]) for k in range(3)},'by_publication_label':{str(k):group([r for r in rows if r['publication_label']==k]) for k in range(3)},'by_coverage':{str(k):group([r for r in rows if r['coverage']==k]) for k in sorted(set(counts.tolist()))}}
  patients.extend(rows)
 with (O/'Q4_patients.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(patients[0]));w.writeheader();w.writerows(patients)
 dump('Q4_legacy_cases.json',allcases);dump('Q4_summary.json',summary)
 print('Q4 completed: patient-collection records',len(patients),flush=True)
 return summary

def q5():
 data=load();old=json.loads((P/'validation/v4_results.json').read_text());allsub=[];additions=[];references=[];summary={};reproduced=0
 for name,d in data.items():
  n=len(d['ids']);scales={};byref={}
  for fraction,seed in [(.7,17070),(.8,17),(.9,17090)]:
   records=[]
   for rep,ix in enumerate(subsets(n,fraction,seed)):
    r=case(d,ix,f'subset_{fraction}_{rep}');r.update(cohort=name,fraction=fraction,seed=seed,rep=rep)
    if fraction==.8:
     prior=old[name]['subsets'][rep]
     assert r['indices']==prior['indices'] and r['labels']==prior['labels']
    records.append(r)
   scales[str(fraction)]=summarize(records);allsub.extend(records)
  for refid,ref in enumerate(subsets(n,.8,17)[:3]):
   refcase=case(d,ref,f'reference_{refid}');rlabel=np.array(refcase['labels']);cr=d['c'][np.ix_(ref,ref)];dr=squareform(pdist(cr));med=[];medties=[];medexact=[]
   for k in range(3):
    ii=np.where(rlabel==k)[0];sums=dr[np.ix_(ii,ii)].sum(axis=1);med.append(int(ii[np.argmin(sums)]));medties.append(int(np.sum(np.isclose(sums,sums.min(),rtol=1e-12,atol=1e-12))));medexact.append(int(np.sum(sums==sums.min())))
   reference={'cohort':name,'reference_id':refid,'indices':ref.tolist(),'sample_ids':d['ids'][ref].tolist(),'labels':rlabel.tolist(),'medoid_local_indices':med,'medoid_global_indices':ref[med].tolist(),'medoid_ids':d['ids'][ref[med]].tolist(),'medoid_selection_near_ties':medties,'medoid_selection_exact_ties':medexact}
   references.append(reference);records=[]
   for hi,h in enumerate(np.setdiff1d(np.arange(n),ref)):
    ix=np.r_[ref,h];r=case(d,ix,f'addition_ref{refid}_{h}',reference=rlabel)
    dist=np.linalg.norm(cr[med]-d['c'][h,ref],axis=1);fixed=int(np.argmin(dist))
    r.update(cohort=name,reference_id=refid,new_index=int(h),new_sample_id=str(d['ids'][h]),dynamic_new_label=r['labels'][-1],fixed_medoid_new_label=fixed,full_cohort_label=int(d['base'][h]),medoid_distances=dist.tolist(),medoid_distance_ties=int(np.sum(np.isclose(dist,dist.min(),rtol=1e-12,atol=1e-12))),medoid_distance_exact_ties=int(np.sum(dist==dist.min())),fixed_reference_changes=0)
    if refid==0:
     prior=old[name]['single_additions'][hi]
     for k in ['new_index','dynamic_new_label','fixed_medoid_new_label','full_cohort_label','medoid_distance_ties']:assert r[k]==prior[k],(name,k)
     assert r['ties']==prior['mapping_ties'] and r['changed']==prior['reference_changed']
     assert r['table']==prior['reference_C3_transition']['table']
     reproduced+=1
    records.append(r)
   byref[str(refid)]={**summarize(records),'any_reference_change':sum(r['changed']>0 for r in records),'dynamic_vs_full_disagree':sum(r['dynamic_new_label']!=r['full_cohort_label'] for r in records),'dynamic_vs_fixed_disagree':sum(r['dynamic_new_label']!=r['fixed_medoid_new_label'] for r in records),'C3_dynamic_vs_fixed_disagree':sum((r['dynamic_new_label']==2)!=(r['fixed_medoid_new_label']==2) for r in records),'medoid_distance_tied_cases':sum(r['medoid_distance_ties']>1 for r in records),'medoid_selection_near_ties':medties}
   additions.extend(records)
   print('Q5 completed',name,'reference',refid,'additions',len(records),flush=True)
  summary[name]={'multiscale':scales,'references':byref}
 result={'collections':summary,'subset_cases':len(allsub),'addition_cases':len(additions),'first_reference_reproduced':reproduced}
 dump('Q5_cases.json',{'subsets':allsub,'additions':additions,'references':references});dump('Q5_summary.json',result)
 return result

def export():
 data=load();records=[]
 for name,d in data.items():
  r=case(d,np.arange(len(d['ids'])),'baseline',reference=d['publication']);r.update(cohort=name,kind='baseline');records.append(r)
  with (O/f'{name}_scores.csv').open('w') as f:
   w=csv.writer(f);w.writerow(['sample_id','publication_label','baseline_label']+d['features'])
   for i,key in enumerate(d['ids']):w.writerow([key,int(d['publication'][i]),int(d['base'][i])]+d['x'][:,i].tolist())
 q2=json.loads((O/'Q2_cases.json').read_text());q3=json.loads((O/'Q3_cases.json').read_text());q5=json.loads((O/'Q5_cases.json').read_text())
 for r in q2['actual']:r.update(cohort='Braun',kind='actual');records.append(r)
 for r in q2['legacy']:
  if r['mode']=='fixed':r['kind']='fixed_legacy';records.append(r)
 for r in q3:r.update(cohort='Braun',kind='random250');records.append(r)
 for r in q5['subsets']:r['kind']='subset';records.append(r)
 for r in q5['additions']:r['kind']='addition';records.append(r)
 fields=['case_id','cohort','kind','mode','indices_1based','sample_ids','raw_labels','labels','reference_labels','alignment_n','mapping','mapping_ties','changed','C3_exit','C3_enter','C3_jaccard','fixed_medoid_new_label','medoid_distance_ties']
 with (O/'verify_cases.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
  for r in records:
   row={k:r.get(k,'') for k in fields};row.update(case_id=r['cohort']+'__'+r['name'],indices_1based=';'.join(str(i+1) for i in r['indices']),mapping_ties=r['ties'])
   for k in ['sample_ids','raw_labels','labels','reference_labels','mapping']:row[k]=';'.join(map(str,r[k]))
   w.writerow(row)
 counts={k:sum(r['kind']==k for r in records) for k in sorted(set(r['kind'] for r in records))}
 result={'partition_cases':len(records),'by_kind':counts,'mapping_tied_cases':sum(r['ties']>1 for r in records),'label_encoding':'0=C1,1=C2,2=C3; indices_1based exported for R; JSON indices are 0-based'}
 dump('case_counts.json',result);return result

if __name__=='__main__':
 q2();q3();q4();q5();export()
