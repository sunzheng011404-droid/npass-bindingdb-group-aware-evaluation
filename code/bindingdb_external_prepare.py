import csv,json,collections,re,os
base='work/npass_audit';plants=json.load(open(base+'/medicinal_plant_compounds.json',encoding='utf-8'));source=set(sum(plants.values(),[]))
with open(base+'/NPASS3.0_target.txt',encoding='utf-8-sig',newline='') as f:targetrows=list(csv.DictReader(f,delimiter='\t'))
human={x['target_id'] for x in targetrows if x['target_type'] in ('Individual protein','Single protein') and x['target_organism']=='Homo sapiens'}
np_up={x['target_id']:x['uniprot_id'].strip() for x in targetrows if x['target_id'] in human and x['uniprot_id'].strip() not in ('','n.a.')}
obs=[];all_np_pmids=set()
with open(base+'/NPASS3.0_activities.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x['target_id'] not in human or x['activity_type'].upper()!='IC50':continue
  pm=(x.get('ref_id') or '').strip()
  if pm:all_np_pmids.add(pm)
  try:v=float(x['activity_value'])
  except:continue
  fac={'nm':1,'um':1000,'μm':1000,'µm':1000,'mm':1e6,'m':1e9}.get(x['activity_units'].lower().strip())
  if fac is None:continue
  nm=v*fac; rel=x['activity_relation'].strip(); y=1 if rel in ('=','<','<=') and nm<=1000 else 0 if rel in ('=','>','>=') and nm>=10000 else None
  if y is not None:obs.append((x['np_id'],x['target_id'],y,pm,x['np_id'] in source))
source_pmids={r[3] for r in obs if r[4] and r[3]}
def collapse(items):
 d=collections.defaultdict(set)
 for c,t,y,*_ in items:d[c,t].add(y)
 return {k:next(iter(v)) for k,v in d.items() if len(v)==1},sum(len(v)>1 for v in d.values())
train_np,train_conf=collapse([r for r in obs if not r[4] and r[3] and r[3] not in source_pmids])
# Canonicalize NPASS targets by UniProt to align with BindingDB; keep only unambiguous, supported proteins.
tr_uniprot_obs=[]
for (c,t),y in train_np.items():
 up=np_up.get(t)
 if up:tr_uniprot_obs.append((c,up,y))
train,up_conf=collapse(tr_uniprot_obs)
# Exact structure key indexes
source_keys=set();train_keys=set();sm={};train_compounds={c for c,up in train}
with open(base+'/NPASS3.0_naturalproducts_structure.complete.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  k=(x.get('InChIKey') or '').strip()
  if not k:continue
  if x['np_id'] in source:source_keys.add(k)
  if x['np_id'] in train_compounds:train_keys.add(k)
pat=re.compile(r'^\s*([<>]=?)?\s*([0-9]*\.?[0-9]+(?:[eE][+-]?\d+)?)')
rows=collections.defaultdict(set);smiles={};refs=collections.defaultdict(set);stats=collections.Counter()
with open(base+'/bindingdb/BindingDB_BindingDB_Articles.tsv',encoding='utf-8-sig',newline='',errors='replace') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if (x.get('Target Source Organism According to Curator or DataSource') or '').strip()!='Homo sapiens':continue
  if (x.get('Number of Protein Chains in Target (>1 implies a multichain complex)') or '').strip()!='1':continue
  up=(x.get('UniProt (SwissProt) Primary ID of Target Chain 1') or '').strip() or (x.get('UniProt (TrEMBL) Primary ID of Target Chain 1') or '').strip()
  if not up:continue
  stats['human_single_rows']+=1
  pm=(x.get('PMID') or '').strip()
  if not pm:stats['missing_pmid']+=1;continue
  if pm in all_np_pmids:stats['npass_pmid_overlap']+=1;continue
  key=(x.get('Ligand InChI Key') or '').strip()
  if not key:stats['missing_key']+=1;continue
  if key in train_keys:stats['exact_train_compound_overlap']+=1;continue
  if key in source_keys:stats['formula_source_compound']+=1;continue
  m=pat.match((x.get('IC50 (nM)') or '').strip())
  if not m:stats['non_numeric_ic50']+=1;continue
  rel=m.group(1) or '='
  try:nm=float(m.group(2))
  except:continue
  y=1 if rel in ('=','<','<=') and nm<=1000 else 0 if rel in ('=','>','>=') and nm>=10000 else None
  if y is None:stats['gray_range']+=1;continue
  pair=(key,up);rows[pair].add(y);refs[pair].add(pm)
  if x.get('Ligand SMILES'):smiles[key]=x['Ligand SMILES'].strip()
  stats['classifiable_bdb_rows']+=1
ext={k:next(iter(v)) for k,v in rows.items() if len(v)==1};conf=sum(len(v)>1 for v in rows.values())
# remove conflicting labels by compound-target and export external test set
out=[{'inchikey':k[0],'uniprot':k[1],'label':y,'smiles':smiles.get(k[0],''),'pmids':sorted(refs[k])} for k,y in ext.items()]
json.dump({'bindingdb_release':'2026-11','source':'BindingDB_BindingDB_Articles_202611_tsv.zip','train_np_pairs':len(train),'train_np_conflicts':train_conf,'uniprot_collapsed_train_conflicts':up_conf,'external_test':out,'external_conflicting_pairs_excluded':conf,'excluded_np_pmids':len(all_np_pmids)},open(base+'/bindingdb_external_test.json','w',encoding='utf-8'))
print('NPASS training before UniProt mapping',len(train_np),'conflicts',train_conf,'mapped and collapsed train pairs',len(train),'uniprot conflicts',up_conf,'train compounds',len({c for c,up in train}),'targets',len({up for c,up in train}))
print('External BindingDB exclusion counts',dict(stats))
print('External test clean pairs',len(ext),'labels',collections.Counter(ext.values()),'compounds',len({k[0] for k in ext}),'targets',len({k[1] for k in ext}),'PMIDs',len({p for v in refs.values() for p in v}),'target warm in NPASS',len({up for k,up in ext if up in {u for c,u in train}}),'of',len({up for k,up in ext}))
print('external candidate exact duplicate pair conflicts excluded',conf,'test SMILES missing',sum(not x['smiles'] for x in out))
