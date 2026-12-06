import csv,json,collections,math,hashlib
import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
base='work/npass_audit';src=json.load(open(base+'/medicinal_plant_compounds.json',encoding='utf-8'));source=set(sum(src.values(),[]))
with open(base+'/NPASS3.0_target.txt',encoding='utf-8-sig',newline='') as f:targets={x['target_id'] for x in csv.DictReader(f,delimiter='\t') if x['target_type'] in ('Individual protein','Single protein') and x['target_organism']=='Homo sapiens'}
raw=[]
with open(base+'/NPASS3.0_activities.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x['target_id'] not in targets or x['activity_type'].upper()!='IC50' or x.get('ref_id_type')!='PMID':continue
  try:v=float(x['activity_value'])
  except:continue
  fac={'nm':1,'um':1000,'μm':1000,'µm':1000,'mm':1e6,'m':1e9}.get(x['activity_units'].lower().strip())
  if fac is None:continue
  nm=v*fac;rel=x['activity_relation'].strip();y=1 if rel in ('=','<','<=') and nm<=1000 else 0 if rel in ('=','>','>=') and nm>=10000 else None
  pm=(x.get('ref_id') or '').strip()
  if y is not None and pm and x['np_id'] not in source:raw.append((x['np_id'],x['target_id'],y,pm))
# Exclude formula-related PMIDs even when the record itself concerns a non-formula compound.
# use source PMID membership from source-compound rows across all eligible records
formula_pmids=set()
with open(base+'/NPASS3.0_activities.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x['np_id'] in source and x['target_id'] in targets and x['activity_type'].upper()=='IC50' and x.get('ref_id_type')=='PMID':
   pm=(x.get('ref_id') or '').strip()
   if pm:formula_pmids.add(pm)
raw=[r for r in raw if r[3] not in formula_pmids]
def collapse(rows):
 d=collections.defaultdict(set)
 for c,t,y,p in rows:d[c,t].add(y)
 return {k:next(iter(v)) for k,v in d.items() if len(v)==1},sum(len(v)>1 for v in d.values())
# Exclude compound-target pairs with conflicting threshold labels across the full internal pool.
global_clean,_=collapse(raw); raw=[r for r in raw if (r[0],r[1]) in global_clean]
# Load structures for all compounds used in these internal PMID folds.
needed={r[0] for r in raw};sm={}
with open(base+'/NPASS3.0_naturalproducts_structure.complete.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x['np_id'] in needed:sm[x['np_id']]=x.get('SMILES','')
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048);fps={}
for c,s in sm.items():
 m=Chem.MolFromSmiles(s)
 if m:fps[c]=gen.GetFingerprint(m)
def fitpred(tr,va):
 tids=sorted({t for c,t in tr});tidx={t:i for i,t in enumerate(tids)};nT=len(tidx);hd=1<<18;rr=[];cc=[];vv=[]
 def build(pairs):
  rr=[];cc=[];vv=[]
  for i,((c,t),y) in enumerate(pairs.items()):
   if c not in fps:continue
   known=t in tidx;bits=fps[c].GetOnBits()
   if known:rr.append(i);cc.append(tidx[t]);vv.append(1.)
   for b in bits:
    rr.append(i);cc.append(nT+b);vv.append(1.)
    if known:
     rr.append(i);cc.append(nT+2048+((tidx[t]*1315423911+b*2654435761)&(hd-1)));vv.append(1.)
  return sparse.coo_matrix((vv,(rr,cc)),shape=(len(pairs),nT+2048+hd)).tocsr(),np.array(list(pairs.values()),float)
 X,y=build(tr);V,vy=build(va)
 def fun(theta):
  w=theta[:-1];b=theta[-1];z=X@w+b;loss=np.logaddexp(0,z).sum()-np.dot(y,z)+.5*np.dot(w,w);d=expit(z)-y
  return loss,np.r_[np.asarray(X.T@d).ravel()+w,d.sum()]
 theta=np.zeros(X.shape[1]+1);theta[-1]=math.log(y.mean()/(1-y.mean()))
 res=minimize(fun,theta,jac=True,method='L-BFGS-B',options={'maxiter':200,'ftol':1e-8})
 return np.asarray(expit(V@res.x[:-1]+res.x[-1])),res.success,res.nit
preds={'paper':collections.defaultdict(list),'dual':collections.defaultdict(list)};labels={'paper':{},'dual':{}}
for fold in range(3):
 va_raw=[r for r in raw if int(hashlib.md5(r[3].encode()).hexdigest()[:8],16)%3==fold]
 tr_raw=[r for r in raw if int(hashlib.md5(r[3].encode()).hexdigest()[:8],16)%3!=fold]
 tr,tc=collapse(tr_raw);va,vc=collapse(va_raw);overlap=set(tr)&set(va)
 for k in overlap:tr.pop(k,None);va.pop(k,None)
 pp,ok,it=fitpred(tr,va)
 for (pair,y),sc in zip(va.items(),pp):preds['paper'][pair].append(float(sc));labels['paper'][pair]=y
 val_comp={c for c,t in va}
 tr2,_=collapse([r for r in tr_raw if r[0] not in val_comp]);va2=va
 overlap2=set(tr2)&set(va2)
 for k in overlap2:tr2.pop(k,None);va2.pop(k,None)
 pd,ok2,it2=fitpred(tr2,va2)
 for (pair,y),sc in zip(va2.items(),pd):preds['dual'][pair].append(float(sc));labels['dual'][pair]=y
 print('fold',fold,'paper train/test',len(tr),len(va),'dual train/test',len(tr2),len(va2),'dual_compounds_held',len(val_comp),'optimizer',ok,it,ok2,it2,flush=True)
def metric(y,s):
 p=sum(y);n=len(y)-p;o=sorted(range(len(y)),key=lambda i:s[i],reverse=True);tp=ap=last=0.;i=0
 while i<len(y):
  j=i+1
  while j<len(y) and s[o[j]]==s[o[i]]:j+=1
  tp+=sum(y[o[k]] for k in range(i,j));rec=tp/p;ap+=(rec-last)*tp/j;last=rec;i=j
 asc=sorted(range(len(y)),key=lambda i:s[i]);rs=0.;i=0
 while i<len(y):
  j=i+1
  while j<len(y) and s[asc[j]]==s[asc[i]]:j+=1
  rs+=(i+1+j)/2*sum(y[asc[k]] for k in range(i,j));i=j
 return round(ap,4),round((rs-p*(p+1)/2)/(p*n),4)
for mode in ('paper','dual'):
 ks=list(preds[mode]);ys=[labels[mode][k] for k in ks];ss=[sum(preds[mode][k])/len(preds[mode][k]) for k in ks]
 print(mode,'n_pairs',len(ks),'n_compounds',len({c for c,t in ks}),'positives',sum(ys),'AP_AUC',metric(ys,ss),'avg_predictions_per_pair',round(sum(len(preds[mode][k]) for k in ks)/max(1,len(ks)),2),flush=True)

