import csv,json,zipfile,collections,re,os
base='work/npass_audit'
src=json.load(open(base+'/medicinal_plant_compounds.json',encoding='utf-8'));source_ids=set(sum(src.values(),[]))
# NPASS exact structure keys for formula source compounds
np_keys=collections.defaultdict(set)
with open(base+'/NPASS3.0_naturalproducts_structure.complete.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x['np_id'] in source_ids and x.get('InChIKey'):np_keys[x['InChIKey'].strip()].add(x['np_id'])
np_conn=collections.defaultdict(set)
for k,ids in np_keys.items():np_conn[k[:14]].update(ids)
# Human single-protein NPASS IC50 PMID set for conservative publication de-duplication
with open(base+'/NPASS3.0_target.txt',encoding='utf-8-sig',newline='') as f:
 human_targets={x['target_id'] for x in csv.DictReader(f,delimiter='\t') if x['target_type'] in ('Individual protein','Single protein') and x['target_organism']=='Homo sapiens'}
npass_pmids=set();npass_targets=set()
with open(base+'/NPASS3.0_activities.txt',encoding='utf-8-sig',newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):
  if x['target_id'] in human_targets and x['activity_type'].upper()=='IC50':
   if x.get('ref_id'):npass_pmids.add(x['ref_id'].strip())
   npass_targets.add(x['target_id'])
# exact UniProt IDs mapped to NPASS target IDs
with open(base+'/NPASS3.0_target.txt',encoding='utf-8-sig',newline='') as f:
 uniprot_to_np=collections.defaultdict(set)
 for x in csv.DictReader(f,delimiter='\t'):
  if x['target_id'] in human_targets and x['uniprot_id'].strip() not in ('','n.a.'):
   uniprot_to_np[x['uniprot_id'].strip()].add(x['target_id'])
pat=re.compile(r'^\s*([<>]=?)?\s*([0-9]*\.?[0-9]+(?:[eE][+-]?\d+)?)')
matched=[];stats=collections.Counter();key_conn_matched=0
with open(base+'/bindingdb/BindingDB_BindingDB_Articles.tsv',encoding='utf-8-sig',newline='',errors='replace') as f:
 r=csv.DictReader(f,delimiter='\t')
 print('FIELDS',len(r.fieldnames),'has',all(x in r.fieldnames for x in ['Ligand InChI Key','IC50 (nM)','Target Source Organism According to Curator or DataSource','BindingDB Target Chain Sequence 1','Number of Protein Chains in Target (>1 implies a multichain complex)','PMID']))
 for x in r:
  key=(x.get('Ligand InChI Key') or '').strip(); idset=np_keys.get(key)
  if not idset:continue
  stats['exact_source_key_rows']+=1
  organism=(x.get('Target Source Organism According to Curator or DataSource') or '').strip()
  if organism!='Homo sapiens':continue
  stats['human_rows']+=1
  if (x.get('Number of Protein Chains in Target (>1 implies a multichain complex)') or '').strip()!='1':continue
  up=(x.get('UniProt (SwissProt) Primary ID of Target Chain 1') or '').strip()
  if not up:up=(x.get('UniProt (TrEMBL) Primary ID of Target Chain 1') or '').strip()
  nptargets=uniprot_to_np.get(up)
  if not nptargets:continue
  stats['mapped_single_human_rows']+=1
  val=(x.get('IC50 (nM)') or '').strip();m=pat.match(val)
  if not m:continue
  rel=m.group(1) or '='
  try:nm=float(m.group(2))
  except:continue
  y=1 if rel in ('=','<','<=') and nm<=1000 else 0 if rel in ('=','>','>=') and nm>=10000 else None
  if y is None:continue
  stats['classifiable_rows']+=1
  pmid=(x.get('PMID') or '').strip()
  for nt in nptargets:
   matched.append((next(iter(idset)),nt,y,pmid,up,rel,nm))
   if pmid and pmid in npass_pmids:stats['overlap_npass_pmid_rows']+=1
   elif pmid:stats['nonoverlap_pmid_rows']+=1
   else:stats['missing_pmid_rows']+=1
# retain only PMID-distinct external evidence
ext=[r for r in matched if r[3] and r[3] not in npass_pmids]
def collapse(rows):
 d=collections.defaultdict(set);pids=collections.defaultdict(set);comps=collections.defaultdict(set)
 for c,t,y,p,*_ in rows:d[c,t].add(y);pids[c,t].add(p)
 return {k:next(iter(v)) for k,v in d.items() if len(v)==1},sum(len(v)>1 for v in d.values()),d,pids
pairs,conf,d,pids=collapse(ext)
print('source IDs with exact structure key',len(set().union(*np_keys.values())) if np_keys else 0,'of',len(source_ids),'distinct exact keys',len(np_keys))
print('NPASS comparison PMID set',len(npass_pmids),'human single-protein targets',len(uniprot_to_np))
print('BindingDB row stats',{k:stats[k] for k in stats})
print('external PMID-distinct raw rows',len(ext),'PMIDs',len({r[3] for r in ext}),'compounds',len({r[0] for r in ext}),'targets',len({r[1] for r in ext}))
from collections import Counter
print('classifiable external pairs',len(pairs),'labels',Counter(pairs.values()),'conflicts',conf,'compounds',len({c for c,t in pairs}),'targets',len({t for c,t in pairs}),'PMIDs',len({p for v in pids.values() for p in v if p}))
print('overlap exact pairs with NPASS formula test? reported against 823 later using standardized source keys')
