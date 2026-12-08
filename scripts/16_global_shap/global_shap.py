from pathlib import Path
import argparse
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--input', default='example.csv')
parser.add_argument('--outdir', default='results')
parser.add_argument('--model',choices=['hist','xgboost','lightgbm','forest'],default='hist')
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score, precision_score, recall_score
from sklearn.base import clone
features = ['R_total', 'R_richness', 'R_shannon', 'R_density_per_Mb', 'V_total', 'V_richness', 'V_shannon', 'V_density_per_Mb', 'S_total', 'S_richness', 'S_shannon', 'S_density_per_Mb', 'log_Length', 'N50', 'Contigs', 'FI']
def model(name):
    if name == 'hist': clf = HistGradientBoostingClassifier(random_state=42)
    elif name == 'logistic': clf = LogisticRegression(max_iter=4000, random_state=42)
    elif name == 'forest': clf = RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=2)
    elif name == 'xgboost':
        from xgboost import XGBClassifier
        clf = XGBClassifier(random_state=42, n_jobs=2)
    elif name == 'lightgbm':
        from lightgbm import LGBMClassifier
        clf = LGBMClassifier(random_state=42, n_jobs=2, verbosity=-1)
    else: raise ValueError(name)
    return make_pipeline(StandardScaler(), clf)
def metrics(y,p):
    pred = p >= .5
    return dict(AUROC=roc_auc_score(y,p), AP=average_precision_score(y,p), F1=f1_score(y,pred,zero_division=0), Precision=precision_score(y,pred,zero_division=0), Recall=recall_score(y,pred,zero_division=0))
def evaluate(d, cols, splits, name):
    X=d[cols]; y=d.label_clinical.to_numpy(); assert np.isfinite(X).all().all() and set(y)=={0,1}
    rows=[]; p=np.full(len(d),np.nan); folds=np.zeros(len(d),int)
    for f,(tr,te) in enumerate(splits,1):
        assert len(np.unique(y[tr]))==2 and len(np.unique(y[te]))==2
        m=model(name); m.fit(X.iloc[tr],y[tr]); p[te]=m.predict_proba(X.iloc[te])[:,1]; folds[te]=f
        rows.append(dict(fold=f,held_out=';'.join(sorted(d.species.iloc[te].unique())),n_test=len(te),**metrics(y[te],p[te])))
    assert np.isfinite(p).all()
    pred=d[['genome_id','species','isolation_source','label_clinical']].assign(oof_prob=p,fold=folds)
    return pd.DataFrame(rows),pred,metrics(y,p)
args=parser.parse_args()
out=Path(args.outdir); out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(args.input)
assert d.genome_id.is_unique
import shap
rows=[]; values=[]
for f,(tr,te) in enumerate(GroupKFold(3).split(d,groups=d.species),1):
    m=model(args.model); m.fit(d[features].iloc[tr],d.label_clinical.iloc[tr]); X=m[0].transform(d[features].iloc[te]); v=np.asarray(shap.TreeExplainer(m[1]).shap_values(X)); v=v[:,:,1] if v.ndim==3 else v
    assert v.shape==X.shape
    rows.append(pd.DataFrame(dict(fold=f,feature=features,mean_abs_shap=np.abs(v).mean(0))))
    values.append(pd.DataFrame(v,columns=features).assign(genome_id=d.genome_id.iloc[te].to_numpy(),fold=f))
pd.concat(rows).to_csv(out/'shap_importance.csv',index=False); pd.concat(values).to_csv(out/'shap_values.csv',index=False)
