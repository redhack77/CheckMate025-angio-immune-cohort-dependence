import csv,json,itertools,hashlib,shutil
from pathlib import Path
import numpy as np
p=Path(__file__).parent
# Flat inputs make the archive runnable independently of the original project tree.
inp=p/'inputs';inp.mkdir(exist_ok=True)
source=p.parent
needed={'Braun.txt':source/'renal-classifier-portability-v3/Enrichment-Angio-Immune-Clusters-Braun.txt','v4_results.json':source/'renal-portability-followup-v4/results.json','identity_bridge.csv':source/'renal-portability-followup-v4/identity_bridge.csv','verify_cases.csv':source/'renal-portability-followup-v4/verify_cases.csv'}
for dst,src in needed.items():
 if not (inp/dst).exists():shutil.copyfile(src,inp/dst)
r=json.loads((inp/'v4_results.json').read_text())
rows=list(csv.reader((inp/'Braun.txt').open(),delimiter='\t'))
ids=rows[0][1:];old=np.array([int(x[1:])-1 for x in rows[1][1:]])
x=np.array([a[1:] for a in rows[7:]],float);features=[a[0] for a in rows[7:]]
bridge={q['author_column']:q for q in csv.DictReader((inp/'identity_bridge.csv').open())}
ix=np.array([i for i,k in enumerate(ids) if bridge[k]['Cohort']=='CM-025'])
new=np.empty(250,dtype=int)
# Stored baseline labels are reconstructed from the validated baseline case input if not copied already.
basefile=inp/'CM025_baseline.csv'
if not basefile.exists():shutil.copyfile(source/'renal-portability-followup-v4/CM025_baseline.csv',basefile)
keyed=list(csv.DictReader((inp/'CM025_labels_by_id.csv').open()))
assert len(keyed)==250 and len({q['sample_id'] for q in keyed})==250
lookup={q['sample_id']:q for q in keyed};assert set(lookup)==set(np.array(ids)[ix])
new=np.array([int(lookup[ids[i]]['new_label']) for i in ix]);old25=old[ix];x25=x[:,ix]
assert all(int(lookup[ids[i]]['old_label'])==old[i] for i in ix)
assert new.shape==(250,) and x25.shape==(91,250)

def metrics(t):
 t=np.asarray(t);n=int(t.sum());changed=n-int(np.trace(t));c3=int(t[2,:].sum()+t[:,2].sum()-2*t[2,2]);c12=int(t[0,1]+t[1,0]);assert changed==c12+c3
 union=int(t[2,:].sum()+t[:,2].sum()-t[2,2])
 return {'n':n,'changed':changed,'C1_C2_changes':c12,'C3_boundary_changes':c3,'overall_change_rate':changed/n,'C3_boundary_change_rate':c3/n,'C3_binary_agreement':1-c3/n,'C3_jaccard':float(t[2,2]/union),'C3_old_n':int(t[2,:].sum()),'C3_new_n':int(t[:,2].sum())}
trans=np.array([[np.sum((old25==i)&(new==j)) for j in range(3)] for i in range(3)])
assert trans.tolist()==r['CM025']['public_to_recluster']['table']
main=metrics(trans);sub=[]
for cohort,v in r.items():
 for rep in v['subsets']:sub.append({'cohort':cohort,'rep':rep['rep'],**metrics(rep['table'])})
with (p/'subsets.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(sub[0]));w.writeheader();w.writerows(sub)

def cent(x,l):return np.stack([x[:,l==k].mean(axis=1) for k in range(3)],axis=1)
c311=cent(x,old);c25old=cent(x25,old25);c25new=cent(x25,new)
np.savetxt(p/'centroid_original311.csv',c311,delimiter=',');np.savetxt(p/'centroid_original025.csv',c25old,delimiter=',');np.savetxt(p/'centroid_new025.csv',c25new,delimiter=',')
correlations={}
for key,c in [('original311',c311),('original025',c25old)]:
 cor=np.corrcoef(c.T,c25new.T)[:3,3:];perms=[{'old_to_new':[int(i) for i in v],'sum_correlation':float(sum(cor[i,j] for i,j in enumerate(v)))} for v in itertools.permutations(range(3))];perms.sort(key=lambda q:q['sum_correlation'],reverse=True)
 correlations[key]={'matrix':cor.tolist(),'all_assignments':perms,'best_second_gap':perms[0]['sum_correlation']-perms[1]['sum_correlation']}
 np.savetxt(p/('correlation_'+key+'.csv'),cor,delimiter=',')
selected=['AngiogenesisSignature','HALLMARK_ANGIOGENESIS','GO_T_CELL_ACTIVATION']
sigs=[];groups=[]
for mode,labels,mat in [('original311',old,x),('original025',old25,x25),('new025',new,x25)]:
 for k in range(3):
  for sig in selected:
   vals=mat[features.index(sig),labels==k]
   groups.append({'label_system':mode,'cluster':'C'+str(k+1),'signature':sig,'n':len(vals),'min':float(vals.min()),'q25':float(np.quantile(vals,.25)),'median':float(np.median(vals)),'q75':float(np.quantile(vals,.75)),'max':float(vals.max())})
for j,i in enumerate(ix):
 status='C3_retained' if old25[j]==2 and new[j]==2 else 'C3_entered' if old25[j]!=2 and new[j]==2 else 'C3_exited' if old25[j]==2 and new[j]!=2 else 'nonC3_both'
 for sig in selected:sigs.append({'sample_id':ids[i],'old_cluster':int(old25[j])+1,'new_cluster':int(new[j])+1,'transition':status,'signature':sig,'value':float(x25[features.index(sig),j])})
for filename,data in [('signature_groups.csv',groups),('signature_patient_values.csv',sigs)]:
 with (p/filename).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
transition_summaries=[]
for st in ['C3_retained','C3_entered','C3_exited','nonC3_both']:
 for sig in selected:
  vals=np.array([q['value'] for q in sigs if q['transition']==st and q['signature']==sig]);transition_summaries.append({'transition':st,'signature':sig,'n':len(vals),'median':float(np.median(vals)),'q25':float(np.quantile(vals,.25)),'q75':float(np.quantile(vals,.75))})
summary={'CM025_transition_table':trans.tolist(),'CM025_main':main,'subset_summary':{k:{m:{'min':min(q[m] for q in sub if q['cohort']==k),'median':float(np.median([q[m] for q in sub if q['cohort']==k])),'max':max(q[m] for q in sub if q['cohort']==k)} for m in ['overall_change_rate','C3_boundary_change_rate','C3_jaccard']} for k in r},'centroid_correspondence':correlations,'signature_groups':groups,'signature_transitions':transition_summaries}
(p/'results.json').write_text(json.dumps(summary,indent=2))
with (p/'labels025.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['sample_id','old','new']);w.writerows(zip(np.array(ids)[ix],old25,new))
np.savetxt(p/'features025.csv',x25,delimiter=',')
(p/'input_manifest.json').write_text(json.dumps({a.name:{'bytes':a.stat().st_size,'sha256':hashlib.sha256(a.read_bytes()).hexdigest()} for a in inp.iterdir()},indent=2))
with (p/'transition_summaries.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(transition_summaries[0]));w.writeheader();w.writerows(transition_summaries)
with (p/'assignments.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['reference','rank','permutation','sum_correlation','best_second_gap'])
 for key,v in correlations.items():
  for rank,q in enumerate(v['all_assignments'],1):w.writerow([key,rank,';'.join(map(str,q['old_to_new'])),q['sum_correlation'],v['best_second_gap']])
print(json.dumps(summary,indent=2))
