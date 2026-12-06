import csv, json, collections, hashlib, math
import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from sklearn.ensemble import RandomForestClassifier, HistGradientBoostingClassifier

base = "work/npass_audit"
source = set(sum(json.load(open(base + "/medicinal_plant_compounds.json", encoding="utf-8")).values(), []))
with open(base + "/NPASS3.0_target.txt", encoding="utf-8-sig", newline="") as f:
    human = {r["target_id"] for r in csv.DictReader(f, delimiter="\t")
             if r["target_type"] in ("Individual protein", "Single protein")
             and r["target_organism"] == "Homo sapiens"}
raw, source_pmids = [], set()
with open(base + "/NPASS3.0_activities.txt", encoding="utf-8-sig", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["target_id"] not in human or r["activity_type"].upper() != "IC50" or r.get("ref_id_type") != "PMID":
            continue
        pmid = (r.get("ref_id") or "").strip()
        if r["np_id"] in source and pmid:
            source_pmids.add(pmid)
        if not pmid:
            continue
        try:
            value = float(r["activity_value"])
        except (ValueError, TypeError):
            continue
        factor = {"nm": 1, "um": 1000, "μm": 1000, "µm": 1000,
                  "mm": 1e6, "m": 1e9}.get(r["activity_units"].lower().strip())
        if factor is None:
            continue
        nm = value * factor
        relation = r["activity_relation"].strip()
        y = (1 if relation in ("=", "<", "<=") and nm <= 1000
             else 0 if relation in ("=", ">", ">=") and nm >= 10000 else None)
        if y is not None and r["np_id"] not in source:
            raw.append((r["np_id"], r["target_id"], y, pmid))
raw = [r for r in raw if r[3] not in source_pmids]

def collapse(rows):
    labels = collections.defaultdict(set)
    for c, t, y, pmid in rows:
        labels[c, t].add(y)
    return {k: next(iter(v)) for k, v in labels.items() if len(v) == 1}

global_clean = collapse(raw)
raw = [r for r in raw if (r[0], r[1]) in global_clean]
needed = {r[0] for r in raw}
smiles = {}
with open(base + "/NPASS3.0_naturalproducts_structure.complete.txt", encoding="utf-8-sig", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["np_id"] in needed:
            smiles[r["np_id"]] = r.get("SMILES", "")
generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fps = {}
for c, smi in smiles.items():
    mol = Chem.MolFromSmiles(smi)
    if mol:
        fps[c] = generator.GetFingerprint(mol)

def matrix(pairs, tids, interaction):
    tidx = {t: i for i, t in enumerate(tids)}
    n_target, hashed = len(tidx), 1 << 18
    rr, cc, vv = [], [], []
    for i, ((c, t), y) in enumerate(pairs.items()):
        if c not in fps:
            continue
        known = t in tidx
        bits = fps[c].GetOnBits()
        if known:
            rr.append(i); cc.append(tidx[t]); vv.append(1.)
        for b in bits:
            rr.append(i); cc.append(n_target + b); vv.append(1.)
            if interaction and known:
                h = (tidx[t] * 1315423911 + b * 2654435761) & (hashed - 1)
                rr.append(i); cc.append(n_target + 2048 + h); vv.append(1.)
    return sparse.coo_matrix((vv, (rr, cc)),
                             shape=(len(pairs), n_target + 2048 + (hashed if interaction else 0))).tocsr(), np.asarray(list(pairs.values()), dtype=float)

def fit_predict(train, valid, interaction):
    tids = sorted({t for c, t in train})
    x, y = matrix(train, tids, interaction)
    v, _ = matrix(valid, tids, interaction)
    def objective(theta):
        w, bias = theta[:-1], theta[-1]
        z = x @ w + bias
        grad = expit(z) - y
        loss = np.logaddexp(0, z).sum() - np.dot(y, z) + 0.5 * np.dot(w, w)
        return loss, np.r_[np.asarray(x.T @ grad).ravel() + w, grad.sum()]
    theta = np.zeros(x.shape[1] + 1)
    theta[-1] = math.log(y.mean() / (1 - y.mean()))
    opt = minimize(objective, theta, jac=True, method="L-BFGS-B",
                   options={"maxiter": 250, "ftol": 1e-8})
    return expit(v @ opt.x[:-1] + opt.x[-1]), opt.success

def metric(y, score):
    n, p = len(y), sum(y)
    order = sorted(range(n), key=lambda i: score[i], reverse=True)
    tp = ap = previous = 0.0
    i = 0
    while i < n:
        j = i + 1
        while j < n and score[order[j]] == score[order[i]]:
            j += 1
        tp += sum(y[order[k]] for k in range(i, j))
        recall = tp / p
        ap += (recall - previous) * tp / j
        previous = recall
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
    return round(ap, 4), round((rank_sum - p * (p + 1) / 2) / (p * (n - p)), 4)

preds = {name: collections.defaultdict(list) for name in
         ("target_prior", "Morgan_top5", "additive_logit", "interaction_logit",
          "random_forest", "rf_leaf5", "rf_mtry25", "hist_gradient_boosting",
          "hgb_leaf7", "hgb_leaf31")}
labels, optimizers = {}, []
paper_membership = collections.defaultdict(set)
for fold in range(3):
    is_val = lambda pmid: int(hashlib.md5(pmid.encode()).hexdigest()[:8], 16) % 3 == fold
    train_raw = [r for r in raw if not is_val(r[3])]
    valid_raw = [r for r in raw if is_val(r[3])]
    train = collapse(train_raw)
    valid = collapse(valid_raw)
    valid_pmids_by_pair = collections.defaultdict(set)
    for c, t, label, pmid in valid_raw:
        valid_pmids_by_pair[c, t].add(pmid)
    for pair in set(train) & set(valid):
        train.pop(pair, None); valid.pop(pair, None)
    valid_compounds = {c for c, _ in valid}
    train = collapse(r for r in train_raw if r[0] not in valid_compounds)
    train = {pair: y for pair, y in train.items() if pair not in valid}
    for pair in valid:
        paper_membership[pair].update(valid_pmids_by_pair[pair])
    by_target = collections.defaultdict(list)
    for (c, t), y in train.items():
        if c in fps:
            by_target[t].append((c, y))
    global_prior = sum(train.values()) / len(train)
    for (c, t), y in valid.items():
        labels[c, t] = y
        examples = by_target.get(t, [])
        preds["target_prior"][c, t].append(sum(v for _, v in examples) / len(examples) if examples else global_prior)
        if c in fps and examples:
            sims = [(s, v) for other, v in examples for s in [DataStructs.TanimotoSimilarity(fps[c], fps[other])]]
            sims.sort(key=lambda pair: pair[0], reverse=True)
            top = sims[:5]
            weights = [max(s, 1e-8) ** 2 for s, _ in top]
            preds["Morgan_top5"][c, t].append(sum(w * v for w, (_, v) in zip(weights, top)) / sum(weights))
        else:
            preds["Morgan_top5"][c, t].append(global_prior)
    for interaction, name in ((False, "additive_logit"), (True, "interaction_logit")):
        scores, ok = fit_predict(train, valid, interaction)
        optimizers.append(ok)
        for (pair, y), score in zip(valid.items(), scores):
            preds[name][pair].append(float(score))
    tids = sorted({t for c, t in train})
    tidx = {t: i for i, t in enumerate(tids)}
    def dense_features(pairs):
        x = np.zeros((len(pairs), len(tids) + 2048), dtype=np.float32)
        for i, ((c, t), label) in enumerate(pairs.items()):
            if t in tidx:
                x[i, tidx[t]] = 1.0
            if c in fps:
                x[i, len(tids) + np.asarray(fps[c].GetOnBits(), dtype=int)] = 1.0
        return x, np.asarray(list(pairs.values()), dtype=int)
    xtr, ytr = dense_features(train)
    xva, _ = dense_features(valid)
    forest = RandomForestClassifier(n_estimators=300, max_features="sqrt",
                                    min_samples_leaf=2, class_weight="balanced_subsample",
                                    n_jobs=-1, random_state=5500 + fold)
    forest.fit(sparse.csr_matrix(xtr), ytr)
    for (pair, y), score in zip(valid.items(), forest.predict_proba(sparse.csr_matrix(xva))[:, 1]):
        preds["random_forest"][pair].append(float(score))
    for name, leaf, max_features in (("rf_leaf5", 5, "sqrt"), ("rf_mtry25", 2, 0.25)):
        model = RandomForestClassifier(n_estimators=300, max_features=max_features,
                                       min_samples_leaf=leaf, class_weight="balanced_subsample",
                                       n_jobs=-1, random_state=7500 + fold)
        model.fit(sparse.csr_matrix(xtr), ytr)
        for (pair, y), score in zip(valid.items(), model.predict_proba(sparse.csr_matrix(xva))[:, 1]):
            preds[name][pair].append(float(score))
    boost = HistGradientBoostingClassifier(max_iter=150, learning_rate=0.05,
                                           max_leaf_nodes=15, max_features=0.2,
                                           min_samples_leaf=20, l2_regularization=1.0,
                                           early_stopping=False, class_weight="balanced",
                                           random_state=6600 + fold)
    boost.fit(xtr, ytr)
    for (pair, y), score in zip(valid.items(), boost.predict_proba(xva)[:, 1]):
        preds["hist_gradient_boosting"][pair].append(float(score))
    for name, leaves in (("hgb_leaf7", 7), ("hgb_leaf31", 31)):
        model = HistGradientBoostingClassifier(max_iter=150, learning_rate=0.05,
                                               max_leaf_nodes=leaves, max_features=0.2,
                                               min_samples_leaf=20, l2_regularization=1.0,
                                               early_stopping=False, class_weight="balanced",
                                               random_state=8600 + fold)
        model.fit(xtr, ytr)
        for (pair, y), score in zip(valid.items(), model.predict_proba(xva)[:, 1]):
            preds[name][pair].append(float(score))
    print("fold", fold, "train", len(train), "valid", len(valid),
          "heldout_compounds", len(valid_compounds), "logistic_converged", optimizers[-2:],
          "rf_trees", len(forest.estimators_), "hgb_iterations", boost.n_iter_, flush=True)

keys = sorted(labels)
y = [labels[k] for k in keys]
print("dual-cold OOF", "pairs", len(keys), "compounds", len({c for c, _ in keys}),
      "positives", sum(y), "logistic_fits_converged", all(optimizers))
for name in preds:
    score = [sum(preds[name][k]) / len(preds[name][k]) for k in keys]
    print(name, "PR_AUC/ROC_AUC", metric(y, score))

# Paired compound-cluster bootstrap on the pooled out-of-fold predictions.
groups = collections.defaultdict(list)
for i, (compound, target) in enumerate(keys):
    groups[compound].append(i)
group_ids = list(groups)
score_arrays = {name: np.array([sum(preds[name][k]) / len(preds[name][k]) for k in keys])
                for name in preds}

# Multi-membership two-factor bootstrap: each OOF pair can cite one or more validation PMIDs.
paper_ids = sorted({p for key in keys for p in paper_membership[key]})
paper_idx = {p: i for i, p in enumerate(paper_ids)}
paper_lists = [[paper_idx[p] for p in sorted(paper_membership[key])] for key in keys]
paper_degree = np.array([len(ix) for ix in paper_lists], dtype=float)
paper_values = np.concatenate([np.full(len(ix), 1.0 / len(ix)) for ix in paper_lists])
paper_indices = np.concatenate([np.asarray(ix, dtype=int) for ix in paper_lists])
paper_indptr = np.r_[0, np.cumsum([len(ix) for ix in paper_lists])]
paper_matrix = sparse.csr_matrix((paper_values, paper_indices, paper_indptr),
                                 shape=(len(keys), len(paper_ids)))

def weighted_metric(score_name, weight):
    posw, negw = weight * np.asarray(y), weight * (1 - np.asarray(y))
    pos, neg = posw.sum(), negw.sum()
    if not pos or not neg:
        return np.nan, np.nan
    score = score_arrays[score_name]
    def groups(desc):
        order = np.argsort(-score if desc else score, kind="mergesort")
        sorted_score = score[order]
        ends = np.flatnonzero(np.r_[sorted_score[1:] != sorted_score[:-1], True])
        return order, ends
    order, ends = groups(True)
    total = np.cumsum(weight[order])[ends]
    tp = np.cumsum(posw[order])[ends]
    recall = tp / pos
    precision = np.divide(tp, total, out=np.zeros_like(tp), where=total > 0)
    ap = np.sum((recall - np.r_[0.0, recall[:-1]]) * precision)
    order, ends = groups(False)
    p_cum = np.cumsum(posw[order])[ends]
    n_cum = np.cumsum(negw[order])[ends]
    p_group = p_cum - np.r_[0.0, p_cum[:-1]]
    n_group = n_cum - np.r_[0.0, n_cum[:-1]]
    auc = np.sum(p_group * (n_cum - n_group + 0.5 * n_group)) / (pos * neg)
    return ap, auc

joint_rng = np.random.default_rng(20261122)
joint_deltas = collections.defaultdict(list)
compound_ids = sorted({c for c, t in keys})
compound_index = {c: i for i, c in enumerate(compound_ids)}
row_compound = np.array([compound_index[c] for c, t in keys])
for _ in range(1000):
    c_counts = np.bincount(joint_rng.integers(0, len(compound_ids), len(compound_ids)),
                           minlength=len(compound_ids))
    p_counts = np.bincount(joint_rng.integers(0, len(paper_ids), len(paper_ids)),
                           minlength=len(paper_ids))
    w = c_counts[row_compound] * paper_matrix.dot(p_counts)
    if np.dot(w, y) == 0 or np.dot(w, 1 - np.asarray(y)) == 0:
        continue
    scores = {name: weighted_metric(name, w) for name in score_arrays}
    for baseline in ("target_prior", "Morgan_top5", "additive_logit", "random_forest",
                     "hist_gradient_boosting"):
        joint_deltas[baseline].append(tuple(scores["interaction_logit"][i] - scores[baseline][i]
                                            for i in (0, 1)))
print("dual OOF PMID memberships", "unique_PMIDs", len(paper_ids),
      "multi-PMID_pairs", sum(len(x) > 1 for x in paper_lists),
      "unmapped_pairs", sum(len(x) == 0 for x in paper_lists))
for baseline, values in joint_deltas.items():
    arr = np.asarray(values)
    lo, med, hi = np.quantile(arr, [0.025, 0.5, 0.975], axis=0)
    print("two_factor interaction_minus", baseline,
          "AP median/95CI", tuple(round(float(x), 4) for x in (med[0], lo[0], hi[0])),
          "AUROC median/95CI", tuple(round(float(x), 4) for x in (med[1], lo[1], hi[1])))

rng = np.random.default_rng(52211)
deltas = collections.defaultdict(list)
for _ in range(500):
    sampled = rng.choice(group_ids, size=len(group_ids), replace=True)
    ix = [i for compound in sampled for i in groups[compound]]
    for baseline in ("target_prior", "Morgan_top5", "additive_logit"):
        a = metric([y[i] for i in ix], [score_arrays[baseline][i] for i in ix])
        b = metric([y[i] for i in ix], [score_arrays["interaction_logit"][i] for i in ix])
        deltas[baseline].append((b[0] - a[0], b[1] - a[1]))
for baseline, values in deltas.items():
    a = np.asarray(values)
    lo, med, hi = np.quantile(a, [0.025, 0.5, 0.975], axis=0)
    print("interaction_minus", baseline, "median_delta_and_95CI_AP_AUROC",
          "AP", (round(med[0], 4), round(lo[0], 4), round(hi[0], 4)),
          "ROC", (round(med[1], 4), round(lo[1], 4), round(hi[1], 4)))

for model in ("random_forest", "hist_gradient_boosting"):
    for baseline in ("Morgan_top5", "additive_logit", "interaction_logit"):
        da, du = [], []
        for _ in range(500):
            sampled = rng.choice(group_ids, size=len(group_ids), replace=True)
            ix = [i for compound in sampled for i in groups[compound]]
            a = metric([y[i] for i in ix], [score_arrays[baseline][i] for i in ix])
            b = metric([y[i] for i in ix], [score_arrays[model][i] for i in ix])
            da.append(b[0] - a[0]); du.append(b[1] - a[1])
        def ci(v):
            return tuple(round(float(x), 4) for x in np.quantile(v, [0.025, 0.5, 0.975]))
        print(model, "minus", baseline, "delta_AP_95CI_median", ci(da),
              "delta_AUROC_95CI_median", ci(du))

