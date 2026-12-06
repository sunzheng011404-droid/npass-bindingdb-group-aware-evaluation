import csv,json,collections,math
import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit
from rdkit import Chem,DataStructs,RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog('rdApp.error')
base='work/npass_audit';source=set(sum(json.load(open(base+'/medicinal_plant_compounds.json',encoding='utf-8')).values(),[]));ext=json.load(open(base+'/bindingdb_external_test.json',encoding='utf-8'))['external_test']
with open(base+'/NPASS3.0_target.txt',encoding='utf-8-sig',newline='') as f:trg=list(csv.DictReader(f,delimiter='\t'))
human={x['target_id'] for x in trg if x['target_type'] in ('Individual protein','Single protein') and x['target_organism']=='Homo sapiens'}
up_map={x['target_id']:x['uniprot_id'].strip() for x in trg if x['target_id'] in human and x['uniprot_id'].strip() not in ('','n.a.')}
obs=[]
with open(base+'/NPASS3.0_activities.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x['target_id'] not in human or x['activity_type'].upper()!='IC50':continue
  try:v=float(x['activity_value'])
  except:continue
  fac={'nm':1,'um':1000,'μm':1000,'µm':1000,'mm':1e6,'m':1e9}.get(x['activity_units'].lower().strip())
  if fac is None:continue
  nm=v*fac;rel=x['activity_relation'].strip();y=1 if rel in ('=','<','<=') and nm<=1000 else 0 if rel in ('=','>','>=') and nm>=10000 else None
  pm=(x.get('ref_id') or '').strip()
  if y is not None:obs.append((x['np_id'],x['target_id'],y,pm,x['np_id'] in source))
pmids={r[3] for r in obs if r[4] and r[3]}
def collapse(rows):
 d=collections.defaultdict(set)
 for c,t,y,*_ in rows:d[c,t].add(y)
 return {k:next(iter(v)) for k,v in d.items() if len(v)==1},sum(len(v)>1 for v in d.values())
train_id,_=collapse([r for r in obs if not r[4] and r[3] and r[3] not in pmids])
# Retrieve SMILES/InChIKey for NPASS training IDs; canonicalize the model by exact InChIKey.
trcomp={c for c,t in train_id};struct={}
with open(base+'/NPASS3.0_naturalproducts_structure.complete.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x['np_id'] in trcomp:struct[x['np_id']]=(x.get('InChIKey','').strip(),x.get('SMILES','').strip())
raw_train=[]
for (c,t),y in train_id.items():
 k,sm=struct.get(c,('',''))
 up=up_map.get(t,'')
 if k and sm and up:raw_train.append((k,up,y,sm))
train,train_conf=collapse(raw_train)
train_sm={}
for k,up,y,sm in raw_train:train_sm.setdefault(k,sm)
# Test canonical pairs were already held out by PMID and exact training/source structures.
test={(x['inchikey'],x['uniprot']):x['label'] for x in ext if x['inchikey'] and x['uniprot']}
test_sm={x['inchikey']:x['smiles'] for x in ext if x['inchikey'] and x['smiles']}
allsm={**train_sm,**test_sm};gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048);fps={};invalid=set()
for k,s in allsm.items():
 m=Chem.MolFromSmiles(s)
 if m:fps[k]=gen.GetFingerprint(m)
 else:invalid.add(k)
# Create sparse features with train-only target vocabulary; unseen targets get molecular features only.
tids=sorted({t for c,t in train});tidx={t:i for i,t in enumerate(tids)};nT=len(tids);nFP=2048;HD=1<<18
def makeX(pairs,interaction):
 rr=[];cc=[];vv=[]
 for i,((k,t),y) in enumerate(pairs.items()):
  if k not in fps:continue
  known=t in tidx;bits=fps[k].GetOnBits()
  if known:rr.append(i);cc.append(tidx[t]);vv.append(1.)
  for b in bits:
   rr.append(i);cc.append(nT+b);vv.append(1.)
   if interaction and known:rr.append(i);cc.append(nT+nFP+((tidx[t]*1315423911+b*2654435761)&(HD-1)));vv.append(1.)
 X=sparse.coo_matrix((vv,(rr,cc)),shape=(len(pairs),nT+nFP+(HD if interaction else 0))).tocsr();y=np.array(list(pairs.values()),float)
 return X,y
def train_model(interaction):
 X,y=makeX(train,interaction);V,vy=makeX(test,interaction)
 def f(theta):
  w=theta[:-1];b=theta[-1];z=X@w+b;loss=np.logaddexp(0,z).sum()-np.dot(y,z)+.5*np.dot(w,w);d=expit(z)-y
  return loss,np.r_[np.asarray(X.T@d).ravel()+w,d.sum()]
 theta=np.zeros(X.shape[1]+1);theta[-1]=math.log(y.mean()/(1-y.mean()))
 res=minimize(f,theta,jac=True,method='L-BFGS-B',options={'maxiter':250,'ftol':1e-8})
 return np.asarray(expit(V@res.x[:-1]+res.x[-1])),res

def metrics(y,s):
 n=len(y);p=sum(y);neg=n-p
 if not p or not neg:return {'n':n,'positive':p}
 order=sorted(range(n),key=lambda i:s[i],reverse=True);tp=ap=last=0.;i=0
 while i<n:
  j=i+1
  while j<n and s[order[j]]==s[order[i]]:j+=1
  tp+=sum(y[order[k]] for k in range(i,j));rec=tp/p;ap+=(rec-last)*tp/j;last=rec;i=j
 asc=sorted(range(n),key=lambda i:s[i]);rs=0.;i=0
 while i<n:
  j=i+1
  while j<n and s[asc[j]]==s[asc[i]]:j+=1
  rs+=(i+1+j)/2*sum(y[asc[k]] for k in range(i,j));i=j
 auc=(rs-p*(p+1)/2)/(p*neg)
 return {'n':n,'positive':p,'prevalence':round(p/n,4),'AP':round(ap,4),'AUROC':round(auc,4)}
# Baselines
bytarget=collections.defaultdict(list);bytarget_comp=collections.defaultdict(list)
for (k,t),y in train.items():bytarget[t].append(y);bytarget_comp[t].append((k,y))
globalp=sum(train.values())/len(train);prior=[];knn=[];ys=list(test.values());keys=list(test)
for (k,t),y in test.items():
 ex=bytarget.get(t,[]);prior.append(sum(ex)/len(ex) if ex else globalp)
 train_ex=bytarget_comp.get(t,[])
 if k in fps and train_ex:
  near=sorted(((DataStructs.TanimotoSimilarity(fps[k],fps[ck]),yy) for ck,yy in train_ex if ck in fps),reverse=True)[:5]
  weights=[max(s,1e-8)**2 for s,v in near];knn.append(sum(w*v for w,(_,v) in zip(weights,near))/sum(weights) if weights else globalp)
 else:knn.append(globalp)
# run models
add,resadd=train_model(False);inter,resint=train_model(True)
# subsets / reporting
warm=[i for i,(k,t) in enumerate(keys) if t in bytarget];cold=[i for i,(k,t) in enumerate(keys) if t not in bytarget];valididx=[i for i,(k,t) in enumerate(keys) if k in fps]
all_npkeys=set()
with open(base+'/NPASS3.0_naturalproducts_structure.complete.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x.get('InChIKey'):all_npkeys.add(x['InChIKey'].strip())
npidx=[i for i,(k,t) in enumerate(keys) if k in all_npkeys]; validset=set(valididx);warm=[i for i in warm if i in validset];cold=[i for i in cold if i in validset];npidx=[i for i in npidx if i in validset]
def sub(arr,idx):return [arr[i] for i in idx]
print('TRAIN',len(train),'pairs',len({k for k,t in train}),'compounds',len({t for k,t in train}),'targets','positive',sum(train.values()),'conflicts',train_conf)
print('EXTERNAL',len(test),'pairs','labels',collections.Counter(test.values()),'compounds',len({k for k,t in test}),'targets',len({t for k,t in test}),'target_warm_pairs',len(warm),'target_cold_pairs',len(cold),'NPASS_represented_pairs',len(npidx),'invalid_smiles',len(invalid),'optimizer',resadd.success,resadd.nit,resint.success,resint.nit)
score_sets=[('global_prevalence',[globalp]*len(test)),('target_prior',prior),('Morgan_top5',knn),('additive_logit',add),('target_fingerprint_interaction',inter)]
print('valid_pairs',len(valididx),'invalid_test_pairs',len(test)-len(valididx))
for name,scores in score_sets:
 print(name,'all',metrics(sub(ys,valididx),sub(scores,valididx)),'warm',metrics(sub(ys,warm),sub(scores,warm)),'cold',metrics(sub(ys,cold),sub(scores,cold)),'NPASS_represented',metrics(sub(ys,npidx),sub(scores,npidx)))
# Save frozen primary-model scores for label-threshold sensitivity only.
import json as _json
_extmap={(x['inchikey'],x['uniprot']):x for x in ext}
_pred=[]
for i,(k,t) in enumerate(keys):
    rec=_extmap[(k,t)]
    _pred.append({'inchikey':k,'uniprot':t,'label_primary':test[(k,t)],'pmids':rec['pmids'],'smiles':rec['smiles'],'target_warm':t in bytarget,'target_prior':prior[i],'morgan_top5':knn[i],'additive_logit':float(add[i]),'interaction_logit':float(inter[i]),'valid_smiles':k in fps})
_json.dump(_pred,open(base+'/bindingdb_external_predictions.json','w',encoding='utf-8'))
# Compound-cluster bootstrap for the primary known-target external set.
import random
def bootdiff(sa,sb,idxs,B=200,seed=64021):
 groups=collections.defaultdict(list)
 for i in idxs:groups[keys[i][0]].append(i)
 ids=list(groups);rng=random.Random(seed);da=[];du=[]
 for _ in range(B):
  chosen=[rng.choice(ids) for __ in ids];ii=[i for c in chosen for i in groups[c]]
  a=metrics(sub(ys,ii),sub(sa,ii));b=metrics(sub(ys,ii),sub(sb,ii));da.append(a['AP']-b['AP']);du.append(a['AUROC']-b['AUROC'])
 def ci(v):v.sort();return (v[int(.025*(len(v)-1))],v[int(.975*(len(v)-1))])
 return {'B':B,'delta_AP_95CI':ci(da),'delta_AUROC_95CI':ci(du),'P_delta_AP_gt0':sum(x>0 for x in da)/B,'P_delta_AUROC_gt0':sum(x>0 for x in du)/B}
print('warm interaction_minus_prior',bootdiff(inter,prior,warm))
print('warm interaction_minus_Morgan_top5',bootdiff(inter,knn,warm))
