import itertools
import numpy as np
from scipy.cluster.hierarchy import linkage,cut_tree
from scipy.spatial.distance import pdist,squareform

def align(ref,raw):
 options=list(itertools.permutations(range(3)))
 scores=[int(np.sum(np.array(p)[raw]==ref)) for p in options]
 best=max(scores);optimal=[list(p) for p,s in zip(options,scores) if s==best]
 return {'mapping':optimal[0],'ties':len(optimal),'optimal_mappings':optimal,'scores':scores,'matched':best}

def metrics(a,b):
 n=len(a);c3=a==2;new=b==2
 exit=int(np.sum(c3&~new));enter=int(np.sum(~c3&new));changed=int(np.sum(a!=b));union=int(np.sum(c3|new))
 return {'n':n,'changed':changed,'change_rate':changed/n,'C3_exit':exit,'C3_denom':int(c3.sum()),'C3_exit_rate':exit/int(c3.sum()) if c3.any() else None,'C3_enter':enter,'nonC3_denom':int((~c3).sum()),'C3_enter_rate':enter/int((~c3).sum()) if (~c3).any() else None,'C3_boundary_changes':exit+enter,'C3_jaccard':int(np.sum(c3&new))/union if union else None,'table':[[int(np.sum((a==i)&(b==j))) for j in range(3)] for i in range(3)]}
