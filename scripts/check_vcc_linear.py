import json,numpy as np,pandas as pd
from baselinefirst import baselines as bl,features,metrics
import pathlib; R=str(pathlib.Path(__file__).resolve().parents[1])+'/'
z=np.load(R+'data/processed/vcc.npz'); g,tr,te=z['genes'],z['train'],z['test']; D,T,q=z['D_train'].astype(float),z['D_test'].astype(float),z['fdr']
col={x:i for i,x in enumerate(g)}; skip=[col.get(t,-1) for t in te]; print('test genes not measured',[t for t in te if t not in col])
S=json.load(open(R+'data/raw/kg_sentences.json')); F=features.string_partners(S,[*tr,*te]); Ftr,Fte=F[:150],F[150:]
def pa(P): return np.array([metrics.score(P[i],T[i],q[i],[skip[i]] if skip[i]>=0 else [])['pearson_delta_all'] for i in range(100)])
def pd_(P): return np.array([metrics.score(P[i],T[i],q[i],[skip[i]] if skip[i]>=0 else [])['pearson_delta_de'] for i in range(100)])
M=pa(bl.training_mean(D,100)); m=bl.LinearModel(.3).fit(Ftr,D); L=pa(m.predict(Fte)); print('mean',M.mean(),'linear',L.mean(),'genes improved',(L>M).sum(),'median gain',np.median(L-M))
rng=np.random.default_rng(1); s=[pa(m.predict(Fte[rng.permutation(100)])).mean() for _ in range(30)]; print('shuffled gene identity',np.mean(s),np.min(s),np.max(s))
d=pd.DataFrame({'gene':te,'gain':L-M,'linear':L,'n':z['n_cells'],'shared':[((Ftr>0)&(f>0)).any(1).sum() for f in Fte]}).sort_values('gain'); print(d.tail(12).to_string(),d.head(6).to_string())
print('gain by whether a training gene is linked:',d.groupby(d.shared>0).gain.agg(['mean','size']))
print('without top 10 gains',d.gain[:-10].mean())
direct=[len({t for t in tr}&set(x.split()[2] for x in S[t].splitlines() if x.startswith(t+' functional') and len(x.split())==3)) for t in te]; print('test genes with a training gene as direct partner',sum(x>0 for x in direct))
x=T.mean(0); print('corr of true test-mean with train mean',metrics.pearson(x,D.mean(0)))
