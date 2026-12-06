import csv, json, collections, hashlib, math
import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

base = "work/npass_audit"
source = set(sum(json.load(open(base + "/medicinal_plant_compounds.json", encoding="utf-8")).values(), []))
with open(base + "/NPASS3.0_target.txt", encoding="utf-8-sig", newline="") as f:
    human = {r["target_id"] for r in csv.DictReader(f, delimiter="\t")
             if r["target_type"] in ("Individual protein", "Single protein")
             and r["target_organism"] == "Homo sapiens"}

raw = []
source_pmids = set()
with open(base + "/NPASS3.0_activities.txt", encoding="utf-8-sig", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["target_id"] not in human or r["activity_type"].upper() != "IC50":
            continue
        pmid = (r.get("ref_id") or "").strip()
        if r["np_id"] in source and pmid:
            source_pmids.add(pmid)
        if not pmid:
            continue
        try:
            val = float(r["activity_value"])
        except (TypeError, ValueError):
            continue
        factor = {"nm": 1, "um": 1000, "μm": 1000, "µm": 1000,
                  "mm": 1e6, "m": 1e9}.get(r["activity_units"].lower().strip())
        if factor is None:
            continue
        nm = val * factor
        rel = r["activity_relation"].strip()
        y = (1 if rel in ("=", "<", "<=") and nm <= 1000
             else 0 if rel in ("=", ">", ">=") and nm >= 10000 else None)
        if y is None:
            continue
        if r["np_id"] not in source:
            raw.append((r["np_id"], r["target_id"], y, pmid))
raw = [r for r in raw if r[3] not in source_pmids]

def collapse(rows):
    by_pair = collections.defaultdict(set)
    for c, t, y, pmid in rows:
        by_pair[c, t].add(y)
    return {k: next(iter(v)) for k, v in by_pair.items() if len(v) == 1}

global_clean = collapse(raw)
raw = [r for r in raw if (r[0], r[1]) in global_clean]
compounds = {r[0] for r in raw}
smiles = {}
with open(base + "/NPASS3.0_naturalproducts_structure.complete.txt", encoding="utf-8-sig", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["np_id"] in compounds:
            smiles[r["np_id"]] = r.get("SMILES", "")
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fps = {}
for compound, smi in smiles.items():
    mol = Chem.MolFromSmiles(smi)
    if mol:
        fps[compound] = gen.GetFingerprint(mol)

def build(pairs, tids):
    tidx = {t: i for i, t in enumerate(tids)}
    n_target, hashed = len(tidx), 1 << 18
    rr, cc, vv = [], [], []
    for i, ((c, t), label) in enumerate(pairs.items()):
        if c not in fps:
            continue
        known = t in tidx
        bits = fps[c].GetOnBits()
        if known:
            rr.append(i); cc.append(tidx[t]); vv.append(1.)
        for b in bits:
            rr.append(i); cc.append(n_target + b); vv.append(1.)
            if known:
                h = (tidx[t] * 1315423911 + b * 2654435761) & (hashed - 1)
                rr.append(i); cc.append(n_target + 2048 + h); vv.append(1.)
    x = sparse.coo_matrix((vv, (rr, cc)),
                          shape=(len(pairs), n_target + 2048 + hashed)).tocsr()
    return x, np.asarray(list(pairs.values()), dtype=float)

def fit_predict(train, valid, lam):
    tids = sorted({t for c, t in train})
    x, y = build(train, tids)
    v, _ = build(valid, tids)
    def objective(theta):
        w, bias = theta[:-1], theta[-1]
        z = x @ w + bias
        loss = np.logaddexp(0, z).sum() - np.dot(y, z) + 0.5 * lam * np.dot(w, w)
        grad = expit(z) - y
        return loss, np.r_[np.asarray(x.T @ grad).ravel() + lam * w, grad.sum()]
    theta = np.zeros(x.shape[1] + 1)
    theta[-1] = math.log(y.mean() / (1 - y.mean()))
    result = minimize(objective, theta, jac=True, method="L-BFGS-B",
                      options={"maxiter": 250, "ftol": 1e-8})
    return np.asarray(expit(v @ result.x[:-1] + result.x[-1])), result.success, result.nit

def metric(y, score):
    n, positives = len(y), sum(y)
    order = sorted(range(n), key=lambda i: score[i], reverse=True)
    tp = ap = prev = 0.0
    i = 0
    while i < n:
        j = i + 1
        while j < n and score[order[j]] == score[order[i]]:
            j += 1
        tp += sum(y[order[k]] for k in range(i, j))
        recall = tp / positives
        ap += (recall - prev) * tp / j
        prev = recall
        i = j
    asc = sorted(range(n), key=lambda i: score[i])
    rank_sum = 0.0
    i = 0
    while i < n:
        j = i + 1
        while j < n and score[asc[j]] == score[asc[i]]:
            j += 1
        rank_sum += ((i + 1 + j) / 2) * sum(y[asc[k]] for k in range(i, j))
        i = j
    auc = (rank_sum - positives * (positives + 1) / 2) / (positives * (n - positives))
    return round(ap, 4), round(auc, 4)

lambdas = (0.1, 1.0, 10.0)
preds = {lam: collections.defaultdict(list) for lam in lambdas}
labels = {}
fit_status = []
for fold in range(3):
    is_valid_pmid = lambda p: int(hashlib.md5(p.encode()).hexdigest()[:8], 16) % 3 == fold
    valid_raw = [r for r in raw if is_valid_pmid(r[3])]
    train_raw = [r for r in raw if not is_valid_pmid(r[3])]
    train = collapse(train_raw)
    valid = collapse(valid_raw)
    overlap = set(train) & set(valid)
    for pair in overlap:
        train.pop(pair, None); valid.pop(pair, None)
    valid_compounds = {c for c, _ in valid}
    train = collapse(r for r in train_raw if r[0] not in valid_compounds)
    train = {pair: y for pair, y in train.items() if pair not in valid}
    for lam in lambdas:
        scores, ok, nit = fit_predict(train, valid, lam)
        fit_status.append((fold, lam, ok, nit))
        for pair, label, score in zip(valid, valid.values(), scores):
            preds[lam][pair].append(float(score))
            labels[pair] = label
    print("fold", fold, "train", len(train), "valid", len(valid), "heldout_compounds",
          len(valid_compounds), "fits", fit_status[-3:], flush=True)

keys = sorted(labels)
y = [labels[k] for k in keys]
print("pooled dual-cold OOF", "pairs", len(keys), "compounds", len({c for c, t in keys}),
      "positives", sum(y), "all_optimizers_converged", all(x[2] for x in fit_status))
for lam in lambdas:
    score = [sum(preds[lam][k]) / len(preds[lam][k]) for k in keys]
    print("L2", lam, "AP/AUROC", metric(y, score), "pairs_with_multiple_oof_predictions",
          sum(len(preds[lam][k]) > 1 for k in keys))
