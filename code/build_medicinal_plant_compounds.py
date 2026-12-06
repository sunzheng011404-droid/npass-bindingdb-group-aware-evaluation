import csv, json
from pathlib import Path

BASE = Path('work/npass_audit')
OUTPUT = Path('work/npass_audit/medicinal_plant_compounds.json')
GROUPED_OUTPUT = Path('work/npass_audit/medicinal_plant_ingredient_groups.json')
CROSSWALK_OUTPUT = Path('work/npass_audit/NPASS_TCM_seven_medicine_source_key_crosswalk.csv')
SOURCE_NAMES = [
    'Astragalus membranaceus', 'Angelica sinensis', 'Carthamus tinctorius',
    'Ligusticum chuanxiong', 'Prunus persica', 'Paeonia veitchii',
    'Paeonia lactiflora', 'Radix paeoniae rubra', 'Pheretima aspergillum',
]
INGREDIENT_GROUPS = {
    'Astragali Radix (Huangqi)': ['Astragalus membranaceus'],
    'Angelicae Sinensis Radix (Danggui)': ['Angelica sinensis'],
    'Radix Paeoniae Rubra (Chishao)': ['Paeonia veitchii', 'Paeonia lactiflora', 'Radix paeoniae rubra'],
    'Chuanxiong Rhizoma': ['Ligusticum chuanxiong'],
    'Carthami Flos (Honghua)': ['Carthamus tinctorius'],
    'Persicae Semen (Taoren)': ['Prunus persica'],
    'Pheretima (Dilong)': ['Pheretima aspergillum'],
}
OUTPUT.parent.mkdir(parents=True, exist_ok=True)
GROUPED_OUTPUT.parent.mkdir(parents=True, exist_ok=True)
CROSSWALK_OUTPUT.parent.mkdir(parents=True, exist_ok=True)

with (BASE / 'NPASS3.0_species_info.txt').open(encoding='utf-8-sig', newline='') as f:
    species = {r['org_name'].casefold(): r['org_id'] for r in csv.DictReader(f, delimiter='\t')}
missing = [name for name in SOURCE_NAMES if name.casefold() not in species]
if missing:
    raise SystemExit(f'Names missing from the NPASS taxonomy table: {missing}')
organism_ids = {name: species[name.casefold()] for name in SOURCE_NAMES}
compounds = {name: set() for name in SOURCE_NAMES}
org_to_name = {org_id: name for name, org_id in organism_ids.items()}
with (BASE / 'NPASS3.0_naturalproducts_species_pair.txt').open(encoding='utf-8-sig', newline='') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        name = org_to_name.get(row['org_id'])
        if name:
            compounds[name].add(row['np_id'])
result = {name: sorted(compounds[name]) for name in SOURCE_NAMES}
OUTPUT.write_text(json.dumps(result, ensure_ascii=False, separators=(',', ':')) + '\n', encoding='utf-8')
grouped = {
    group: sorted(set.union(*(compounds[name] for name in names)))
    for group, names in INGREDIENT_GROUPS.items()
}
GROUPED_OUTPUT.write_text(json.dumps(grouped, ensure_ascii=False, separators=(',', ':')) + '\n', encoding='utf-8')
with CROSSWALK_OUTPUT.open('w', encoding='utf-8', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=['ingredient_group', 'npass_source_name_key', 'key_npc_count', 'group_unique_npc_count'], lineterminator='\n')
    writer.writeheader()
    for group, names in INGREDIENT_GROUPS.items():
        for name in names:
            writer.writerow({
                'ingredient_group': group,
                'npass_source_name_key': name,
                'key_npc_count': len(compounds[name]),
                'group_unique_npc_count': len(grouped[group]),
            })
print('organism IDs:', json.dumps(organism_ids, ensure_ascii=False))
print('source-name–NPC memberships:', sum(map(len, compounds.values())))
print('unique NPC IDs:', len(set.union(*compounds.values())))
print('wrote:', OUTPUT)
print('ingredient groups:', len(grouped), 'group memberships:', sum(map(len, grouped.values())))
print('wrote:', GROUPED_OUTPUT)
print('wrote:', CROSSWALK_OUTPUT)
