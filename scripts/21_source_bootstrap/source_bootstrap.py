from pathlib import Path
import argparse
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--input', default='example.csv')
parser.add_argument('--outdir', default='results')
parser.add_argument('--metric',choices=['wasserstein','energy','centroid'],default='wasserstein')
parser.add_argument('--max_points',type=int,default=0)
parser.add_argument('--iterations',type=int,default=1000)
from scipy.spatial.distance import cdist
from scipy.optimize import linprog
from scipy.sparse import kron, eye, csr_matrix, vstack

def distance(x,y,kind):
    if kind=='centroid': return float(np.linalg.norm(x.mean(0)-y.mean(0)))
    C=cdist(x,y)
    if kind=='energy': return float(2*C.mean()-cdist(x,x).mean()-cdist(y,y).mean())
    try:
        import ot
        return float(ot.emd2(np.ones(len(x))/len(x),np.ones(len(y))/len(y),C,numItermax=1000000))
    except ImportError:
        a,b=len(x),len(y); A=vstack([kron(eye(a),csr_matrix(np.ones((1,b)))),kron(csr_matrix(np.ones((1,a))),eye(b))],format='csr')
        fit=linprog(C.ravel(),A_eq=A,b_eq=np.r_[np.ones(a)/a,np.ones(b)/b],bounds=(0,None),method='highs')
        if not fit.success: raise RuntimeError(fit.message)
        return float(fit.fun)
args=parser.parse_args()
out=Path(args.outdir); out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(args.input)
assert d.genome_id.is_unique
rng=np.random.default_rng(42)
groups={s:g[['PC1','PC2']].to_numpy() for s,g in d.groupby('isolation_source')}; assert all(np.isfinite(x).all() for x in groups.values())
if args.max_points>0: groups={s:x[rng.choice(len(x),min(len(x),args.max_points),replace=False)] for s,x in groups.items()}
ref=groups.pop('Human/Clinical'); assert groups
rows=[]
for i in range(args.iterations):
    for s,x in groups.items(): rows.append(dict(iteration=i,source=s,distance=distance(x[rng.integers(len(x),size=len(x))],ref,args.metric)))
r=pd.DataFrame(rows); r['rank']=r.groupby('iteration').distance.rank(method='average'); r.to_csv(out/'bootstrap_distances.csv',index=False)
r.groupby('source').agg(mean=('distance','mean'),sd=('distance','std'),ci_low=('distance',lambda x:x.quantile(.025)),ci_high=('distance',lambda x:x.quantile(.975)),top3_frequency=('rank',lambda x:(x<=3).mean())).sort_values('mean').to_csv(out/'bootstrap_summary.csv')
