from pathlib import Path
import argparse
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--input', default='example.csv')
parser.add_argument('--outdir', default='results')
from sklearn.preprocessing import StandardScaler
from sklearn.covariance import GraphicalLassoCV
args=parser.parse_args()
out=Path(args.outdir); out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(args.input)
assert d.genome_id.is_unique
cols=['R_shannon','V_shannon','S_shannon','R_richness','V_richness','S_richness','FI']; X=StandardScaler().fit_transform(d[cols]); fit=GraphicalLassoCV().fit(X); P=fit.precision_; r=-P/np.sqrt(np.outer(P.diagonal(),P.diagonal())); np.fill_diagonal(r,1); pd.DataFrame(r,index=cols,columns=cols).to_csv(out/'partial_correlations.csv'); pd.DataFrame([(a,b,r[i,j]) for i,a in enumerate(cols) for j,b in enumerate(cols) if i<j and abs(r[i,j])>=.05],columns=['node1','node2','partial_corr']).to_csv(out/'edges.csv',index=False)
