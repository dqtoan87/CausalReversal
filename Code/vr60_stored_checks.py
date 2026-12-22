#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR60 — Checks computed from stored outputs and cohort counts only; no learner is fitted (post-inspection).

Parts of the output (Result/vr60_stored_checks.json):
  refit_center   Table 1: mean and median of the 5,000 three-seed refitted contrasts against the point estimate, the interval
                 reflected around the point estimate, the gap at the 0.42 and 99.58 percent quantiles and the share of
                 replicates with a gap of the sign of the point gap (from vr19/ and vr39/, loader of vr43).
  dose           tau_k(0.5, 0), tau_k(1, 0) and tau_k(1, -1) with a percentile bootstrap over the 20 paired replicates, and
                 the replicates with a positive contrast at the reference dose and a negative one at the higher dose (vr46/).
  stages         Recorded negatives by tertile: share with a manual tag, share with linked histopathology among the tagged,
                 and the factorization B_V = ratio of tag shares x ratio of link shares (cohort, training pool, test).
  sign_benchmark log(g_1/g_0) from counts of the resampled training patients of vr22, against G_k of the same replicate, on the
                 observed calibrated gap of that replicate, errors averaged over replicates for each concept and over
                 replicates and concepts for the pooled row (Result/vr22_pointwise_bridge.json.partial, not distributed; the
                 first 50 replicates are also in vr55/).
  headswap       Head-swap table of Supplementary Section S5: contrasts of the retrained M0-M0 and M2-M2 pairs against the fine-tuned networks on the same seeds.
  containment    Semi-synthetic table of Supplementary Section S2: sets that contain the true psi, by target scenario.
  class_counts   Verified training lesions and patients by recorded label and tertile.
  tabular_cap    Tabular rows of the table on the upper clip, Supplementary Section S7: lower-tertile test lesions with q-hat >= s at the point floor, those for which the second
                 branch q-hat + 1 - sigma-hat also reaches one, and the part of all lesions with q-hat >= s in the lower-stratum
                 mean of the clipped two-branch bound (vr55/qhat_tabular_s*.npz and vl_nuisance.npz, not distributed).
Run from Code/:  python3 vr60_stored_checks.py
"""
from __future__ import annotations

import glob
import json
import os

import numpy as np

import vr_common as R
from vr43_three_seed_primary import load as load_three_seed, EXTRA

PRIMARY = ["color_variegation", "size", "lesion_skin_contrast"]
A_B = 0.05 / 6


def jload(*p):
    return json.load(open(os.path.join(R.RES, *p)))


def pct(v, a):
    return [float(np.percentile(v, 100 * a / 2)), float(np.percentile(v, 100 * (1 - a / 2)))]


def refit_center():
    s43 = jload("vr43_three_seed_primary.json")["families"]
    out = {}
    for fam in ("tabular", "image"):
        v19, ex, bs = load_three_seed(fam)
        fo = {"B": len(bs)}
        for c in R.CONCEPTS:
            d0 = np.array([np.mean([v19[b][c][0]] + [ex[f"{b}|{o}"][c]["d0"] for o in EXTRA]) for b in bs])
            d2 = np.array([np.mean([v19[b][c][1]] + [ex[f"{b}|{o}"][c]["d2"] for o in EXTRA]) for b in bs])
            p0, p2 = s43[fam]["concepts"][c]["d0_orig"], s43[fam]["concepts"][c]["d2_orig"]
            e = {}
            for nm, v, p in (("M0", d0, p0), ("M2", d2, p2)):
                lo, hi = pct(v, A_B)
                e[nm] = {"point": p, "mean": float(v.mean()), "median": float(np.median(v)), "sd": float(v.std(ddof=1)),
                         "mean_minus_point": float(v.mean() - p), "median_minus_point": float(np.median(v) - p),
                         "quantiles": [lo, hi], "reflected": [2 * p - hi, 2 * p - lo],
                         "share_sign_of_point": float(np.mean(np.sign(v) == np.sign(p)))}
            g, gp = d0 - d2, p0 - p2
            e["gap"] = {"point": gp, "mean": float(g.mean()), "q95": pct(g, 0.05), "q_bonf": pct(g, A_B),
                        "n_sign_of_point": int(np.sum(np.sign(g) == np.sign(gp)))}
            sep = lambda a, b: bool((a[0] > 0 and b[1] < 0) or (a[1] < 0 and b[0] > 0))
            e["separated_quantiles"] = sep(e["M0"]["quantiles"], e["M2"]["quantiles"])
            e["separated_reflected"] = sep(e["M0"]["reflected"], e["M2"]["reflected"])
            e["n_opposite"] = int(np.sum(d0 * d2 < 0))
            e["n_reversal_as_point"] = int(np.sum((np.sign(d0) == np.sign(p0)) & (np.sign(d2) == np.sign(p2))))
            fo[c] = e
        out[fam] = fo
    return out


def dose():
    out = {}
    for f in sorted(glob.glob(os.path.join(R.RES, "vr46", "*.json"))):
        z = json.load(open(f)); et = z["etas"]; c = z["concept"]
        D = np.array([[a[c] for a in z["reps"][k]["raw"]] for k in sorted(z["reps"], key=int)])
        e = {"B": len(D), "mean": dict(zip(map(str, et), D.mean(0).tolist()))}
        for a, b in ((0.5, 0.0), (1.0, 0.0), (1.0, -1.0), (0.0, -1.0)):
            d = D[:, et.index(a)] - D[:, et.index(b)]
            bs = np.random.default_rng(60).choice(d, (10_000, len(d))).mean(1)
            e[f"tau({a:g},{b:g})"] = {"mean": float(d.mean()), "ci": np.percentile(bs, [2.5, 97.5]).tolist(), "n_neg": int((d < 0).sum()),
                                      "n_pos_to_neg": int(np.sum((D[:, et.index(b)] > 0) & (D[:, et.index(a)] < 0))),
                                      "n_pos_at_reference": int(np.sum(D[:, et.index(b)] > 0))}
        out[f"{z['family']}|{c}|{z['n_ben']}"] = e
    return out


def stages(df, fold):
    Y, S, F = df.Y.to_numpy(), df.S.to_numpy(), df.F.to_numpy()
    assert not np.any((S == 1) & (F == 0)) and not np.any((Y == 1) & (S == 0))
    pid = df[R.SV.GROUP].to_numpy()
    pops = {"cohort": np.ones(len(df), bool), "train": fold == "train", "test": fold == "test"}
    out = {}
    for pn, pm in pops.items():
        po = {}
        for c, col in R.CONCEPTS.items():
            T = R.SV.tertile(df, col).fillna(-1).to_numpy()
            cells = {}
            for t in (0, 1):
                m = pm & (Y == 0) & (T == t)
                cells[t] = (int(m.sum()), int((m & (F == 1)).sum()), int((m & (S == 1)).sum()))
            tag = [cells[t][1] / cells[t][0] for t in (0, 1)]; link = [cells[t][2] / cells[t][1] for t in (0, 1)]
            po[c] = {"n_tag_link": cells, "tag_share": tag, "link_share": link, "ratio_tag": tag[1] / tag[0],
                     "ratio_link": link[1] / link[0], "B_V": tag[1] / tag[0] * link[1] / link[0],
                     "share_log_from_tag": float(np.log(tag[1] / tag[0]) / np.log(tag[1] / tag[0] * link[1] / link[0]))}
        out[pn] = po
    # patient-cluster bootstrap of the two ratios, whole cohort
    ps, inv = np.unique(pid, return_inverse=True)
    rng = np.random.default_rng(61); W = [np.bincount(rng.integers(0, len(ps), len(ps)), minlength=len(ps)) for _ in range(2000)]
    for c, col in R.CONCEPTS.items():
        T = R.SV.tertile(df, col).fillna(-1).to_numpy()
        cnt = np.array([[np.bincount(inv, weights=((Y == 0) & (T == t) & e).astype(float), minlength=len(ps))
                         for e in (np.ones(len(df), bool), F == 1, S == 1)] for t in (0, 1)])
        rt, rl = [], []
        for w in W:
            k = cnt @ w
            rt.append((k[1, 1] / k[1, 0]) / (k[0, 1] / k[0, 0])); rl.append((k[1, 2] / k[1, 1]) / (k[0, 2] / k[0, 1]))
        out["cohort"][c]["ratio_tag_ci"] = np.percentile(rt, [2.5, 97.5]).tolist()
        out["cohort"][c]["ratio_link_ci"] = np.percentile(rl, [2.5, 97.5]).tolist()
    return out


def sign_benchmark(df, fold):
    old = json.load(open(os.path.join(R.RES, "vr22_pointwise_bridge.json.partial")))
    Y, S = df.Y.to_numpy(), df.S.to_numpy(); pid = df[R.SV.GROUP].to_numpy()
    tr_all = np.flatnonzero(fold == "train"); trp, inv = np.unique(pid[tr_all], return_inverse=True)
    cnt = {}
    for c, col in R.CONCEPTS.items():
        T = R.SV.tertile(df, col).fillna(-1).to_numpy()[tr_all]
        cnt[c] = np.array([[np.bincount(inv, weights=((Y[tr_all] == 0) & (T == t) & e).astype(float), minlength=len(trp))
                            for e in (np.ones(len(tr_all), bool), S[tr_all] == 1)] for t in (0, 1)])
    out = {}
    nrep = len(old["tabular"])
    logB = {c: [] for c in R.CONCEPTS}
    for b in range(nrep):                                   # the same patient draw as replicate b of vr22
        w = np.bincount(np.random.default_rng(70_000 + b).choice(len(trp), len(trp)), minlength=len(trp))
        for c in R.CONCEPTS:
            k = cnt[c] @ w; logB[c].append(np.log((k[1, 1] / k[1, 0]) / (k[0, 1] / k[0, 0])))
    for fam in ("tabular", "image"):
        fo = {"B": nrep, "concepts": {}}; eb, eg = [], []
        for c in R.CONCEPTS:
            gap = np.array([r["concepts"][c][0] for r in old[fam]]); G = np.array([r["concepts"][c][1] for r in old[fam]]); lb = np.array(logB[c])
            eb.append(np.abs(lb - gap)); eg.append(np.abs(G - gap))
            fo["concepts"][c] = {"gap_median": float(np.median(gap)), "G_median": float(np.median(G)), "logB_median": float(np.median(lb)),
                                 "sign_G": int(np.sum(np.sign(G) == np.sign(gap))), "sign_logB": int(np.sum(np.sign(lb) == np.sign(gap))),
                                 "abs_err_G": float(np.mean(np.abs(G - gap))), "abs_err_logB": float(np.mean(np.abs(lb - gap))),
                                 "n_G_closer": int(np.sum(np.abs(G - gap) < np.abs(lb - gap))),
                                 "corr_G_gap": float(np.corrcoef(G, gap)[0, 1]), "corr_logB_gap": float(np.corrcoef(lb, gap)[0, 1])}
        eb, eg = np.array(eb).mean(0), np.array(eg).mean(0)            # mean absolute error over the five concepts, per replicate
        d = eg - eb
        for k, v in (("mae_G", eg), ("mae_logB", eb), ("mae_diff_G_minus_logB", d)):     # mean over replicates, as in the rows by concept
            fo[k] = {"mean": float(v.mean()), "range95": np.percentile(v, [2.5, 97.5]).tolist()}
        fo["n_reps_G_smaller"] = int(np.sum(d < 0))
        out[fam] = fo
    return out


def headswap():
    """Same seeds (0-2): the retrained diagonal pairs of the head-swap table against the fine-tuned networks, raw tertile contrasts."""
    h = jload("vr13_headswap.json")["runs"]; ft = jload("vr9_closing.json")["families"]["ft"]["concepts"]
    g = {(r["seed"], r["encoder"], r["head"]): r["delta"] for r in h}; out = {}
    for c in R.CONCEPTS:
        e = {}
        for m in ("M0", "M2"):
            e[f"retrained_{m}"] = [float(g[(s, m, m)][c]) for s in range(3)]; e[f"finetuned_{m}"] = [float(v) for v in ft[c]["tertile"][f"{m}_seeds"]]
        out[c] = e | {f"mean_{k}": float(np.mean(v)) for k, v in e.items()}
    return out


def containment():
    d = jload("vr53_semisynth_target.json")["designs"]; out = {}
    for sc in ("aligned", "null", "reversed"):
        v = [x["covers"] for g in ("mlp", "gbm") for f in ("tabular", "image") for r in d[g][f]["rows"] if r["scenario"] == sc for x in r["est"].values()]
        out[sc] = {"contains": int(sum(v)), "sets": len(v)}
    out["total"] = {k: sum(out[s][k] for s in ("aligned", "null", "reversed")) for k in ("contains", "sets")}
    return out


def class_counts(df, fold):
    Y, S = df.Y.to_numpy(), df.S.to_numpy(); pid = df[R.SV.GROUP].to_numpy(); tr = fold == "train"
    out = {}
    for c in PRIMARY:
        T = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy(); out[c] = {}
        for t in (0, 1):
            for y in (0, 1):
                m = tr & (S == 1) & (T == t) & (Y == y)
                out[c][f"t{t}_y{y}"] = {"lesions": int(m.sum()), "patients": int(len(np.unique(pid[m])))}
    m = tr & (S == 1)
    out["all"] = {f"y{y}": {"lesions": int((m & (Y == y)).sum()), "patients": int(len(np.unique(pid[m & (Y == y)])))} for y in (0, 1)}
    return out


def tabular_cap(df):
    sig = np.load(os.path.join(R.RES, "vl_nuisance.npz"), allow_pickle=False)["sigma"].astype(float)
    ref = jload("vr55_checks.json")["unclipped"]["tabular"]; hi = 1 - 1e-7; out = {}
    for key, v in ref.items():
        c, e = key.split("|"); s = v["floor"]; r = {"floor": s, "n_q_ge_floor": [], "n_bound_at_one": [], "contribution_two_branch": []}
        for k in range(3):
            z = np.load(os.path.join(R.RES, "vr55", f"qhat_tabular_s{k}.npz")); te = z["te"]
            m = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()[te] == 0
            q, sg = z[e][m].astype(float), sig[te][m]; a = q >= s; U = np.clip(np.minimum(q / s, q + 1 - sg), 1e-7, hi)
            r["n_q_ge_floor"].append(int(a.sum())); r["n_bound_at_one"].append(int((a & (U >= hi)).sum()))
            r["contribution_two_branch"].append(float(R.logit(U)[a].sum() / m.sum()))
        assert r["n_q_ge_floor"] == v["n_q_ge_floor"], key
        out[key] = r
    return out


def main():
    df, fold = R.load_isic(); fold = np.asarray(fold)
    out = {"refit_center": refit_center(), "dose": dose(), "stages": stages(df, fold), "sign_benchmark": sign_benchmark(df, fold),
           "headswap": headswap(), "containment": containment(), "class_counts": class_counts(df, fold), "tabular_cap": tabular_cap(df)}
    R.save_json(out, "vr60_stored_checks.json")


if __name__ == "__main__":
    main()
