from pathlib import Path
import argparse
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--input', default='example.csv')
parser.add_argument('--outdir', default='results')
parser.add_argument('--initializations',type=int,default=100)
from sklearn.mixture import GaussianMixture
args=parser.parse_args()
out=Path(args.outdir); out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(args.input)
assert d.genome_id.is_unique
X=d[['PC1','PC2']]; assert np.isfinite(X).all().all(); rows=[]
for k in range(2,13):
    m=GaussianMixture(n_components=k,covariance_type='full',n_init=args.initializations,random_state=42); m.fit(X)
    rows.append(dict(K=k,AIC=m.aic(X),BIC=m.bic(X),converged=m.converged_))
    if k==12:
        d['component']=m.predict(X); d['component_probability']=m.predict_proba(X).max(1); d.to_csv(out/'component_assignments.csv',index=False)
pd.DataFrame(rows).to_csv(out/'gmm_information_criteria.csv',index=False)
