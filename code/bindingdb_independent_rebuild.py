"""Independent row-level rebuild of the frozen BindingDB external candidate set."""
import collections
import csv
import json
import re

base = "work/npass_audit"
plants = json.load(open(f"{base}/medicinal_plant_compounds.json", encoding="utf-8"))
source_ids = set().union(*map(set, plants.values()))

with open(f"{base}/NPASS3.0_target.txt", encoding="utf-8-sig", newline="") as f:
    target_rows = list(csv.DictReader(f, delimiter="\t"))
human_targets = {
    r["target_id"] for r in target_rows
    if r["target_type"] in {"Individual protein", "Single protein"}
    and r["target_organism"] == "Homo sapiens"
}
target_to_up = {
    r["target_id"]: r["uniprot_id"].strip()
    for r in target_rows if r["target_id"] in human_targets
    and r["uniprot_id"].strip() not in {"", "n.a."}
}

activity_rows = []
all_human_ic50_pmids = set()
with open(f"{base}/NPASS3.0_activities.txt", encoding="utf-8-sig", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["target_id"] not in human_targets or r["activity_type"].upper() != "IC50":
            continue
        pmid = (r.get("ref_id") or "").strip()
        if pmid:
            all_human_ic50_pmids.add(pmid)
        try:
            value = float(r["activity_value"])
        except (TypeError, ValueError):
            continue
        unit = r["activity_units"].lower().strip()
        factor = {"nm": 1, "um": 1000, "μm": 1000, "µm": 1000,
                  "mm": 1e6, "m": 1e9}.get(unit)
        if factor is None:
            continue
        nm = value * factor
        relation = r["activity_relation"].strip()
        label = (1 if relation in {"=", "<", "<="} and nm <= 1000
                 else 0 if relation in {"=", ">", ">="} and nm >= 10000
                 else None)
        if label is not None:
            activity_rows.append((r["np_id"], r["target_id"], label, pmid,
                                  r["np_id"] in source_ids))

source_pmids = {r[3] for r in activity_rows if r[4] and r[3]}
def unique_label(rows, keyfn):
    labels = collections.defaultdict(set)
    for row in rows:
        labels[keyfn(row)].add(row[2])
    clean = {k: next(iter(v)) for k, v in labels.items() if len(v) == 1}
    return clean, sum(len(v) > 1 for v in labels.values())

train_np, train_np_conflicts = unique_label(
    (r for r in activity_rows if not r[4] and r[3] and r[3] not in source_pmids),
    lambda r: (r[0], r[1]))
train_mapped, train_up_conflicts = unique_label(
    ((compound, target_to_up[target], label)
     for (compound, target), label in train_np.items() if target in target_to_up),
    lambda r: (r[0], r[1]))
train_compounds = {compound for compound, _ in train_mapped}

source_keys = set()
train_keys = set()
with open(f"{base}/NPASS3.0_naturalproducts_structure.complete.txt",
          encoding="utf-8-sig", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        key = (r.get("InChIKey") or "").strip()
        if not key:
            continue
        if r["np_id"] in source_ids:
            source_keys.add(key)
        if r["np_id"] in train_compounds:
            train_keys.add(key)

numeric = re.compile(r"^\s*([<>]=?)?\s*([0-9]*\.?[0-9]+(?:[eE][+-]?\d+)?)")
counts = collections.Counter()
labels = collections.defaultdict(set)
refs = collections.defaultdict(set)
smiles = {}
with open(f"{base}/bindingdb/BindingDB_BindingDB_Articles.tsv",
          encoding="utf-8-sig", newline="", errors="replace") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if (r.get("Target Source Organism According to Curator or DataSource") or "").strip() != "Homo sapiens":
            continue
        if (r.get("Number of Protein Chains in Target (>1 implies a multichain complex)") or "").strip() != "1":
            continue
        counts["human_single_chain_rows"] += 1
        up = ((r.get("UniProt (SwissProt) Primary ID of Target Chain 1") or "").strip()
              or (r.get("UniProt (TrEMBL) Primary ID of Target Chain 1") or "").strip())
        if not up:
            counts["missing_uniprot"] += 1
            continue
        pmid = (r.get("PMID") or "").strip()
        if not pmid:
            counts["missing_pmid"] += 1
            continue
        if pmid in all_human_ic50_pmids:
            counts["npass_pmid_overlap"] += 1
            continue
        key = (r.get("Ligand InChI Key") or "").strip()
        if not key:
            counts["missing_inchikey"] += 1
            continue
        if key in train_keys:
            counts["exact_training_structure"] += 1
            continue
        if key in source_keys:
            counts["formula_source_structure"] += 1
            continue
        match = numeric.match((r.get("IC50 (nM)") or "").strip())
        if not match:
            counts["non_numeric_ic50"] += 1
            continue
        relation = match.group(1) or "="
        nm = float(match.group(2))
        label = (1 if relation in {"=", "<", "<="} and nm <= 1000
                 else 0 if relation in {"=", ">", ">="} and nm >= 10000
                 else None)
        if label is None:
            counts["gray_or_unsupported_relation"] += 1
            continue
        pair = (key, up)
        labels[pair].add(label)
        refs[pair].add(pmid)
        if r.get("Ligand SMILES"):
            smiles[key] = r["Ligand SMILES"].strip()
        counts["eligible_measurement_rows"] += 1

rebuilt = {pair: next(iter(vals)) for pair, vals in labels.items() if len(vals) == 1}
conflicts = {pair for pair, vals in labels.items() if len(vals) > 1}
prepared = json.load(open(f"{base}/bindingdb_external_test.json", encoding="utf-8"))
prepared_pairs = {(r["inchikey"], r["uniprot"]): r for r in prepared["external_test"]}
rebuilt_pairs = set(rebuilt)
prepared_set = set(prepared_pairs)
common = rebuilt_pairs & prepared_set
label_mismatch = [pair for pair in common if rebuilt[pair] != prepared_pairs[pair]["label"]]
pmid_mismatch = [pair for pair in common if sorted(refs[pair]) != prepared_pairs[pair]["pmids"]]
smiles_mismatch = [pair for pair in common
                   if smiles.get(pair[0], "") != prepared_pairs[pair]["smiles"]]

print("NPASS rebuilt training pairs", len(train_mapped), "train-pair conflicts before UniProt", train_np_conflicts,
      "after UniProt", train_up_conflicts, "compounds", len(train_compounds),
      "unique training InChIKeys", len(train_keys), "source keys", len(source_keys))
print("BindingDB filter counts", dict(counts))
print("Rebuilt clean external pairs", len(rebuilt), "label conflicts excluded", len(conflicts),
      "labels", dict(collections.Counter(rebuilt.values())),
      "compounds", len({k for k, _ in rebuilt}), "targets", len({t for _, t in rebuilt}),
      "PMIDs", len({p for pair in rebuilt for p in refs[pair]}))
print("Prepared vs rebuilt", "prepared", len(prepared_set), "rebuilt", len(rebuilt_pairs),
      "shared", len(common), "prepared-only", len(prepared_set - rebuilt_pairs),
      "rebuilt-only", len(rebuilt_pairs - prepared_set), "label mismatches", len(label_mismatch),
      "PMID-set mismatches", len(pmid_mismatch), "SMILES mismatches", len(smiles_mismatch))
print("Rebuilt target coverage in NPASS training",
      len({t for _, t in rebuilt} & {t for _, t in train_mapped}), "of", len({t for _, t in rebuilt}))
