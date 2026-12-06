import csv, json, hashlib
from collections import defaultdict

base = 'work/npass_audit'
source = set(sum(json.load(open(base + '/medicinal_plant_compounds.json', encoding='utf-8')).values(), []))
with open(base + '/NPASS3.0_target.txt', encoding='utf-8-sig', newline='') as f:
    human_targets = {r['target_id'] for r in csv.DictReader(f, delimiter='\t')
                     if r['target_type'] in ('Individual protein', 'Single protein')
                     and r['target_organism'] == 'Homo sapiens'}

rows = []
source_pmids = set()
with open(base + '/NPASS3.0_activities.txt', encoding='utf-8-sig', newline='') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['target_id'] not in human_targets or r['activity_type'].upper() != 'IC50' or r.get('ref_id_type') != 'PMID':
            continue
        pmid = (r.get('ref_id') or '').strip()
        if r['np_id'] in source and pmid:
            source_pmids.add(pmid)
        if r['np_id'] in source or not pmid:
            continue
        try:
            value = float(r['activity_value'])
        except (TypeError, ValueError):
            continue
        factor = {'nm': 1, 'um': 1000, 'μm': 1000, 'µm': 1000, 'mm': 1e6, 'm': 1e9}.get(r['activity_units'].lower().strip())
        if factor is None:
            continue
        nm = value * factor
        relation = r['activity_relation'].strip()
        label = (1 if relation in ('=', '<', '<=') and nm <= 1000
                 else 0 if relation in ('=', '>', '>=') and nm >= 10000 else None)
        if label is not None:
            rows.append((r['np_id'], r['target_id'], label, pmid))

rows = [r for r in rows if r[3] not in source_pmids]
labels = defaultdict(set)
pmid_members = defaultdict(set)
for compound, target, label, pmid in rows:
    labels[(compound, target)].add(label)
    pmid_members[(compound, target)].add(pmid)
conflicts = {k for k, values in labels.items() if len(values) != 1}
clean = {k: next(iter(values)) for k, values in labels.items() if len(values) == 1}
fold = lambda key: int(hashlib.md5(key.encode()).hexdigest()[:8], 16) % 3
out = 'outputs/NPASS_strict_PMID_pair_fold_manifest.csv'
fields = ['compound_id', 'target_id', 'label_high_activity', 'n_pmids', 'pmids',
          'compound_fold', 'pmid_fold_memberships', 'pmid_grouped_oof_fold',
          'pmid_split_status', 'dual_cold_oof_fold']
with open(out, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for (compound, target), label in sorted(clean.items()):
        pmids = sorted(pmid_members[(compound, target)])
        p_folds = sorted({fold(p) for p in pmids})
        assigned = p_folds[0] if len(p_folds) == 1 else ''
        w.writerow({'compound_id': compound, 'target_id': target, 'label_high_activity': label,
                    'n_pmids': len(pmids), 'pmids': ';'.join(pmids),
                    'compound_fold': fold(compound),
                    'pmid_fold_memberships': ';'.join(map(str, p_folds)),
                    'pmid_grouped_oof_fold': assigned,
                    'pmid_split_status': 'included' if assigned != '' else 'excluded_cross_fold_pair_overlap',
                    'dual_cold_oof_fold': assigned})

valid = [k for k in clean if len({fold(p) for p in pmid_members[k]}) == 1]
by_fold = defaultdict(list)
for k in valid:
    by_fold[fold(next(iter(pmid_members[k])))].append(k)
print('pairs', len(clean), 'conflicting_pairs', len(conflicts), 'high', sum(clean.values()),
      'source_pmids_excluded', len(source_pmids), 'pmid_oof_pairs', len(valid),
      'pmid_oof_high', sum(clean[k] for k in valid),
      'pmid_oof_fold_counts', {i: len(by_fold[i]) for i in range(3)}, 'manifest', out)
