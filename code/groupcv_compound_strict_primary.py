import csv,json,collections,math,hashlib,random
import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
base='work/npass_audit';src=json.load(open(base+'/medicinal_plant_compounds.json',encoding='utf-8'));source=set(sum(src.values(),[]))
with open(base+'/NPASS3.0_target.txt',encoding='utf-8-sig',newline='') as f: targets={x['target_id'] for x in csv.DictReader(f,delimiter='\t') if x['target_type'] in ('Individual protein','Single protein') and x['target_organism']=='Homo sapiens'}
obs=[];source_pmids=set()
with open(base+'/NPASS3.0_activities.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x['target_id'] not in targets or x['activity_type'].upper()!='IC50' or x.get('ref_id_type')!='PMID':continue
  if x['np_id'] in source and x.get('ref_id','').strip():source_pmids.add(x['ref_id'].strip())
  try:v=float(x['activity_value'])
  except:continue
  fac={'nm':1,'um':1000,'μm':1000,'µm':1000,'mm':1e6,'m':1e9}.get(x['activity_units'].lower().strip())
  if fac is None:continue
  nm=v*fac;rel=x['activity_relation'].strip();y=1 if rel in ('=','<','<=') and nm<=1000 else 0 if rel in ('=','>','>=') and nm>=10000 else None
  if y is not None:obs.append((x['np_id'],x['target_id'],y,(x.get('ref_id') or '').strip(),x['np_id'] in source))
pmids=source_pmids
def collapse(rows):
 d=collections.defaultdict(set)
 for c,t,y,p,s in rows:d[c,t].add(y)
 return {k:next(iter(v)) for k,v in d.items() if len(v)==1}
train=collapse([r for r in obs if not r[4] and r[3] and r[3] not in pmids])
needed={c for c,t in train};sm={}
with open(base+'/NPASS3.0_naturalproducts_structure.complete.txt',encoding='utf-8-sig',newline='') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['np_id'] in needed:sm[r['np_id']]=r.get('SMILES','')
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048);fps={}
for c,s in sm.items():
 m=Chem.MolFromSmiles(s)
 if m:fps[c]=gen.GetFingerprint(m)
def makeX(pairs,tidx,interaction):
 nT=len(tidx); hd=1<<18; rows=[];cols=[];vals=[]
 for i,((c,t),y) in enumerate(pairs.items()):
  if c not in fps:continue
  known=t in tidx;bits=fps[c].GetOnBits()
  if known:rows.append(i);cols.append(tidx[t]);vals.append(1.)
  for b in bits:
   rows.append(i);cols.append(nT+b);vals.append(1.)
   if interaction and known:
    h=(tidx[t]*1315423911+b*2654435761)&(hd-1);rows.append(i);cols.append(nT+2048+h);vals.append(1.)
 X=sparse.coo_matrix((vals,(rows,cols)),shape=(len(pairs),nT+2048+(hd if interaction else 0))).tocsr()
 return X,np.array(list(pairs.values()),dtype=float)
def fitpred(tr,va,interaction):
 tids=sorted({t for c,t in tr});tidx={t:i for i,t in enumerate(tids)}
 X,y=makeX(tr,tidx,interaction);V,vy=makeX(va,tidx,interaction)
 def fun(theta):
  w=theta[:-1];b=theta[-1];z=X@w+b;loss=np.logaddexp(0,z).sum()-np.dot(y,z)+.5*np.dot(w,w);d=expit(z)-y
  return loss,np.r_[np.asarray(X.T@d).ravel()+w,d.sum()]
 theta=np.zeros(X.shape[1]+1);theta[-1]=math.log(y.mean()/(1-y.mean()))
 result=minimize(fun,theta,jac=True,method='L-BFGS-B',options={'maxiter':250,'ftol':1e-8})
 return np.asarray(expit(V@result.x[:-1]+result.x[-1])),result.success,result.nit
def metric(y,s):
 p=sum(y);n=len(y)-p;order=sorted(range(len(y)),key=lambda i:s[i],reverse=True);ap=tp=last=0.;i=0
 while i<len(y):
  j=i+1
  while j<len(y) and s[order[j]]==s[order[i]]:j+=1
  tp+=sum(y[order[k]] for k in range(i,j));rec=tp/p;ap+=(rec-last)*tp/j;last=rec;i=j
 asc=sorted(range(len(y)),key=lambda i:s[i]);rs=0.;i=0
 while i<len(y):
  j=i+1
  while j<len(y) and s[asc[j]]==s[asc[i]]:j+=1
  rs+=((i+1+j)/2)*sum(y[asc[k]] for k in range(i,j));i=j
 auc=(rs-p*(p+1)/2)/(p*n)
 return round(ap,4),round(auc,4)
compfold={c:int(hashlib.md5(c.encode()).hexdigest()[:8],16)%3 for c,t in train}
out={name:{} for name in ('y','prior','add','inter')};statuses=[]
for fold in range(3):
 tr={k:v for k,v in train.items() if compfold[k[0]]!=fold};va={k:v for k,v in train.items() if compfold[k[0]]==fold}
 by=collections.defaultdict(list)
 for (c,t),v in tr.items():by[t].append(v)
 g=sum(tr.values())/len(tr)
 for (c,t),v in va.items():out['y'][c,t]=v;out['prior'][c,t]=sum(by[t])/len(by[t]) if t in by else g
 for flag,name in ((True,'inter'),):
  pred,ok,it=fitpred(tr,va,flag);statuses.append((fold,name,ok,it))
  for ((c,t),v),score in zip(va.items(),pred):out[name][c,t]=float(score)
 print('fold',fold,'train',len(tr),'validation',len(va),'targets_unseen',sum(t not in by for c,t in va),'optimizer',statuses[-2:],flush=True)
keys=list(out['y']); yy=[out['y'][k] for k in keys]
for name in ('prior','inter'):print(name,metric(yy,[out[name][k] for k in keys]))
print('n_compounds',len({c for c,t in keys}),'n_pairs',len(keys),'n_positive',sum(yy),'optimizer_all_converged',all(x[2] for x in statuses)); raise SystemExit
# Cluster bootstrap over held-out compounds for paired differences.
groups=collections.defaultdict(list)
for i,(c,t) in enumerate(keys):groups[c].append(i)
ids=list(groups);rng=random.Random(21);prior_s=[out['prior'][k] for k in keys]; inter_s=[out['inter'][k] for k in keys];add_s=[out['add'][k] for k in keys]
def ap_auc(ii,s):return metric([yy[i] for i in ii],[s[i] for i in ii])
def boot(sa,sb):
 da=[];du=[]
 for _ in range(500):
  chosen=[rng.choice(ids) for __ in ids];ix=[i for c in chosen for i in groups[c]];a=ap_auc(ix,sa);b=ap_auc(ix,sb);da.append(b[0]-a[0]);du.append(b[1]-a[1])
 def ci(x):x.sort();return (round(x[12],4),round(x[487],4))
 return ci(da),ci(du),round(sum(x>0 for x in da)/len(da),3),round(sum(x>0 for x in du)/len(du),3)
print('inter_minus_prior_CI_AP_AUC_probPositive',boot(prior_s,inter_s))
print('inter_minus_additive_CI_AP_AUC_probPositive',boot(add_s,inter_s))



