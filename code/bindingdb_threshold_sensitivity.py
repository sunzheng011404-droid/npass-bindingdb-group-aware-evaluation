import csv,json,collections,re,math
base='work/npass_audit'
preds=json.load(open(base+'/bindingdb_external_predictions.json',encoding='utf-8'))
by_pair={(r['inchikey'],r['uniprot']):r for r in preds if r['valid_smiles']}
allowed=set(by_pair)
with open(base+'/NPASS3.0_target.txt',encoding='utf-8-sig',newline='') as f:human={x['target_id'] for x in csv.DictReader(f,delimiter='\t') if x['target_type'] in ('Individual protein','Single protein') and x['target_organism']=='Homo sapiens'}
npass_pmids=set()
with open(base+'/NPASS3.0_activities.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x['target_id'] in human and x['activity_type'].upper()=='IC50' and x.get('ref_id'):npass_pmids.add(x['ref_id'].strip())
pat=re.compile(r'^\s*([<>]=?)?\s*([0-9]*\.?[0-9]+(?:[eE][+-]?\d+)?)')
thresholds=[(1000,10000),(100,10000),(1000,30000),(100,30000)]
labels={th:collections.defaultdict(set) for th in thresholds};rows_seen=0
with open(base+'/bindingdb/BindingDB_BindingDB_Articles.tsv',encoding='utf-8-sig',newline='',errors='replace') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if (x.get('Target Source Organism According to Curator or DataSource') or '').strip()!='Homo sapiens':continue
  if (x.get('Number of Protein Chains in Target (>1 implies a multichain complex)') or '').strip()!='1':continue
  up=(x.get('UniProt (SwissProt) Primary ID of Target Chain 1') or '').strip() or (x.get('UniProt (TrEMBL) Primary ID of Target Chain 1') or '').strip()
  key=(x.get('Ligand InChI Key') or '').strip();pair=(key,up)
  if pair not in allowed:continue
  pm=(x.get('PMID') or '').strip()
  if not pm or pm in npass_pmids:continue
  m=pat.match((x.get('IC50 (nM)') or '').strip())
  if not m:continue
  rel=m.group(1) or '='
  try:nm=float(m.group(2))
  except:continue
  rows_seen+=1
  for hi,lo in thresholds:
   y=1 if rel in ('=','<','<=') and nm<=hi else 0 if rel in ('=','>','>=') and nm>=lo else None
   if y is not None:labels[(hi,lo)][pair].add(y)
print('BDB measurement rows within frozen primary test pairs',rows_seen,'NPASS PMID set',len(npass_pmids))
def metrics(y,s):
 n=len(y);p=sum(y);q=n-p
 if not p or not q:return {'n':n,'positive':p}
 o=sorted(range(n),key=lambda i:s[i],reverse=True);tp=ap=last=0.;i=0
 while i<n:
  j=i+1
  while j<n and s[o[j]]==s[o[i]]:j+=1
  tp+=sum(y[o[k]] for k in range(i,j));rec=tp/p;ap+=(rec-last)*tp/j;last=rec;i=j
 asc=sorted(range(n),key=lambda i:s[i]);rs=0.;i=0
 while i<n:
  j=i+1
  while j<n and s[asc[j]]==s[asc[i]]:j+=1
  rs+=(i+1+j)/2*sum(y[asc[k]] for k in range(i,j));i=j
 return {'n':n,'positive':p,'prevalence':round(p/n,4),'AP':round(ap,4),'AUROC':round((rs-p*(p+1)/2)/(p*q),4)}
for th,d in labels.items():
 clean={pair:next(iter(v)) for pair,v in d.items() if len(v)==1};conf=sum(len(v)>1 for v in d.values())
 warm=[pair for pair in clean if by_pair[pair]['target_warm']]
 yy=[clean[p] for p in warm]; prior=[by_pair[p]['target_prior'] for p in warm]; inter=[by_pair[p]['interaction_logit'] for p in warm]
 print('threshold nM active/low',th,'clean_pairs',len(clean),'conflicts',conf,'warm_pairs',len(warm),'prior',metrics(yy,prior),'interaction',metrics(yy,inter))
