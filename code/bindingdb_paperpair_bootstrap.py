"""Paper-pair expanded two-way cluster bootstrap on frozen BindingDB scores."""
import collections
import json
import numpy as np

with open("work/npass_audit/bindingdb_external_predictions.json", encoding="utf-8") as f:
    pairs = [r for r in json.load(f) if r["valid_smiles"] and r["target_warm"]]
obs = []
for r in pairs:
    for pmid in r["pmids"]:
        obs.append((r, pmid))

compound_ids = sorted({r["inchikey"] for r, p in obs})
pmid_ids = sorted({p for r, p in obs})
ci = {x: i for i, x in enumerate(compound_ids)}
pi = {x: i for i, x in enumerate(pmid_ids)}
row_compound = np.array([ci[r["inchikey"]] for r, p in obs])
row_pmid = np.array([pi[p] for r, p in obs])
y = np.array([r["label_primary"] for r, p in obs], dtype=float)
scores = {
    name: np.array([r[name] for r, p in obs], dtype=float)
    for name in ("target_prior", "morgan_top5", "additive_logit", "interaction_logit")
}

def rank_groups(score, descending):
    order = np.argsort(-score if descending else score, kind="mergesort")
    sorted_score = score[order]
    ends = np.flatnonzero(np.r_[sorted_score[1:] != sorted_score[:-1], True])
    return order, ends

rankings = {name: (rank_groups(score, True), rank_groups(score, False))
            for name, score in scores.items()}

def weighted_metrics(weight, name):
    posw, negw = weight * y, weight * (1 - y)
    pos, neg = posw.sum(), negw.sum()
    if pos == 0 or neg == 0:
        return np.nan, np.nan
    (desc, desc_end), (asc, asc_end) = rankings[name]
    total = np.cumsum(weight[desc])[desc_end]
    tp = np.cumsum(posw[desc])[desc_end]
    recall = tp / pos
    precision = np.divide(tp, total, out=np.zeros_like(tp), where=total > 0)
    ap = np.sum((recall - np.r_[0.0, recall[:-1]]) * precision)
    p_cum = np.cumsum(posw[asc])[asc_end]
    n_cum = np.cumsum(negw[asc])[asc_end]
    p_group = p_cum - np.r_[0.0, p_cum[:-1]]
    n_group = n_cum - np.r_[0.0, n_cum[:-1]]
    auc = np.sum(p_group * (n_cum - n_group / 2.0)) / (pos * neg)
    return ap, auc

unit = np.ones(len(obs), dtype=float)
print("expanded_observations", len(obs), "unique_pairs", len(pairs),
      "compounds", len(compound_ids), "pmids", len(pmid_ids),
      "positive_prevalence", round(float(y.mean()), 4),
      "pairs_with_multiple_pmids", sum(len(r["pmids"]) > 1 for r in pairs))
for name in scores:
    ap, auc = weighted_metrics(unit, name)
    print(name, "paper_pair_PR_AUC_ROC_AUC", round(ap, 4), round(auc, 4))

rng = np.random.default_rng(20261123)
deltas = collections.defaultdict(list)
valid = 0
for _ in range(2000):
    cc = np.bincount(rng.integers(0, len(compound_ids), len(compound_ids)),
                     minlength=len(compound_ids))
    pc = np.bincount(rng.integers(0, len(pmid_ids), len(pmid_ids)),
                     minlength=len(pmid_ids))
    w = cc[row_compound] * pc[row_pmid]
    if np.dot(w, y) == 0 or np.dot(w, 1 - y) == 0:
        continue
    valid += 1
    vals = {name: weighted_metrics(w, name) for name in scores}
    for baseline in ("target_prior", "morgan_top5", "additive_logit"):
        deltas[baseline].append(tuple(vals["interaction_logit"][k] - vals[baseline][k]
                                      for k in (0, 1)))
print("valid_replicates", valid)
for baseline, value in deltas.items():
    a = np.asarray(value)
    lo, med, hi = np.quantile(a, [0.025, 0.5, 0.975], axis=0)
    print("interaction_minus", baseline,
          "AP median/95CI", tuple(round(float(x), 4) for x in (med[0], lo[0], hi[0])),
          "AUROC median/95CI", tuple(round(float(x), 4) for x in (med[1], lo[1], hi[1])))
