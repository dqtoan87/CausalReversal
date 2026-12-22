#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Summaries of vr59 (called by vr59_image_bounds.py point | summarize). Every image-feature bound uses p̄ = min{q̂/s, 1}."""
from __future__ import annotations

import glob
import json
import os

import numpy as np

import vr_common as R
from vr59_image_bounds import OUTD, CACHE, EST, PRIMARY, free

A_B = 0.05 / 6


def originals():
    z = [np.load(os.path.join(OUTD, f"qhat_image_s{s}.npz")) for s in range(3)]
    assert all(np.array_equal(z[0]["te"], a["te"]) for a in z)
    return z, z[0]["te"]


def stored():
    by = {}
    for f in glob.glob(os.path.join(OUTD, "image_*.json")):
        by.update({int(k): v for k, v in json.load(open(f))["reps"].items()})
    return by


def proxy_weights(df, fold, te, zs):
    """Image rows of the estimated-weight table of Supplementary Section S7: stratum formula and PCA-based proxy weights (as vr42), with the bound min{q̂/s, 1}."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    from vr42_sharp_weighted import S_FINE, lg, tip, B
    Z = np.load(os.path.join(CACHE, "Z64.npy"))[te]
    pid = df[R.SV.GROUP].to_numpy()[te]; pats, pc = np.unique(pid, return_inverse=True); n = len(pats)
    rng = np.random.default_rng(42); fold_p = rng.integers(0, 5, n)[pc]
    W = np.array([np.ones(n)] + [np.bincount(rng.integers(0, n, n), minlength=n).astype(float) for _ in range(B)])   # draws of vr42
    q95 = lambda v: (lambda x: None if x > 1 else float(x))(float(np.quantile([9.0 if z is None else z for z in v], 0.95, method="inverted_cdf")))
    agg = lambda v, m: np.bincount(pc[m], weights=v[m], minlength=n)
    res = {}
    for c in PRIMARY:
        t = R.SV.tertile(df, R.CONCEPTS[c]).to_numpy()[te]; T = np.where(np.isnan(t), -1, t).astype(int); t3 = np.where(np.isnan(t), 2, t).astype(int)
        pr = np.zeros((len(te), 2))
        for k in range(5):
            g = HistGradientBoostingClassifier(max_depth=4, max_iter=300, learning_rate=0.05, random_state=k).fit(Z[fold_p != k], t3[fold_p != k])
            pr[fold_p == k] = g.predict_proba(Z[fold_p == k])[:, :2]
        ahat = pr[:, 1] / (T == 1).mean() - pr[:, 0] / (T == 0).mean()
        m1, m0 = T == 1, T == 0; N1, N0 = W @ agg(np.ones(len(te)), m1), W @ agg(np.ones(len(te)), m0)
        st, px = np.zeros((len(W), len(S_FINE))), np.zeros((len(W), len(S_FINE)))
        for z in zs:
            q = z["mlp_platt"]; lq = lg(q); up = W @ agg(lq, m1) / N1
            for j, s in enumerate(S_FINE):
                lU = lg(np.minimum(q / s, 1.0)); Lx = np.where(ahat > 0, lq, lU)
                st[:, j] += (up - W @ agg(lU, m0) / N0) / 3
                px[:, j] += (W @ agg(Lx, m1) / N1 - W @ agg(Lx, m0) / N0) / 3
        res[c] = {"tertile_formula": {"s_star": tip(st[0]), "stability": q95([tip(v) for v in st[1:]])},
                  "sharp_plugin": {"s_star": tip(px[0]), "stability": q95([tip(v) for v in px[1:]])},
                  "sign_agreement": float(np.mean(np.sign(ahat[T != -1]) == np.where(T[T != -1] == 1, 1, -1)))}
        R.log(f"proxy {c}: {res[c]}")
    return res


def point():
    import vr55_checks as V55
    from vr19_primary_bootstrap import S_FINE
    from vr24_full_bootstrap import tip
    from vr25_psi_sensitivity import psiL_two, psiL_wins, GRID2
    df, fold = R.load_isic(); fold = np.asarray(fold); zs, te = originals(); orig = [stored()[b] for b in (-1, -2, -3)]
    S = df.S.to_numpy(); Yt = df.Y.to_numpy()[te]; grid = S_FINE.tolist()
    sig = np.load(os.path.join(R.MISS_RES, "vl_nuisance.npz"))["sigma"]; trS = np.flatnonzero((fold == "train") & (S == 1))
    out = {"bounds": {}, "sensitivity": {}, "two_floor": {}, "events": {}}
    low = {q: sig[te] < np.quantile(sig[trS], q) for q in (0.01, 0.05)}
    for c in PRIMARY:
        T = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()[te]
        L, U = (np.mean([o["concepts"][c][f"psi{e}_mlp_platt"] for o in orig], 0) for e in "LU")
        out["bounds"][c] = {"s_star": tip(L), "at": {str(s): [float(L[grid.index(s)]), float(U[grid.index(s)])] for s in (0.5, 0.7, 0.9)}}
        cur = {k: np.mean([free(z[f], T) for z in zs], 0) for k, f in (("raw", "raw"), ("platt", "mlp_platt"), ("iso", "mlp_iso"), ("beta", "beta"))}
        cur["winsor"] = np.mean([psiL_wins(z["mlp_platt"], z["mlp_platt"], T) for z in zs], 0)
        out["sensitivity"][c] = {k: tip(v) for k, v in cur.items()}
        # isotonic lower bound of the fit moved to 1e-5 and 1e-7 (never reached for image features, kept for the supplementary table)
        out["sensitivity"][c]["iso_lower"] = {f"{b:g}": tip(np.mean([free(np.where(z["mlp_iso"] <= 1e-6 * 1.0001, b, np.maximum(z["mlp_iso"], b)), T) for z in zs], 0))
                                              for b in (1e-5, 1e-6, 1e-7)}
        out["two_floor"][c] = {}
        for qn, lo in low.items():
            g = np.mean([[[psiL_two(z["mlp_platt"], z["mlp_platt"], T, lo, sl, sh) for sh in GRID2] for sl in GRID2] for z in zs], 0)
            out["two_floor"][c][str(qn)] = {str(sh): (float(GRID2[ok[0]]) if len(ok := np.flatnonzero(g[:, j] > 0)) else None) for j, sh in enumerate(GRID2)}
    T = R.SV.tertile(df, R.CONCEPTS["color_variegation"]).fillna(-1).to_numpy()[te]
    for e in EST:                                                                  # image rows of the supplementary table
        out["events"][e] = {str(t): {"n": int((T == t).sum()), "observed": int(Yt[T == t].sum()),
                                     "sum_q": float(np.mean([z[e][T == t].sum() for z in zs])), "mean_q": float(np.mean([z[e][T == t].mean() for z in zs])),
                                     "mean_logit_q": float(np.mean([R.logit(z[e][T == t]).mean() for z in zs])),
                                     "frac_below_5e-4": float(np.mean([np.mean(z[e][T == t] < 5e-4) for z in zs]))} for t in (0, 1)}
    V55.OUTD = OUTD                                                                # the tail and clipping diagnostics of vr55 on these fits
    out["tail"] = V55.tail()["image"]
    t2 = {"image": {"concepts": {c: {f"input|{e}": {"point": tip(np.mean([o["concepts"][c][f"psiL_{e}"] for o in orig], 0))} for e in EST} for c in PRIMARY}}}
    out["unclipped"] = V55.unclipped(t2)["image"]
    out["proxy"] = proxy_weights(df, fold, te, zs)
    R.save_json(out, "vr59_image_points.json")


def summarize():
    from vr19_primary_bootstrap import S_FINE
    from vr24_full_bootstrap import tip
    from vr30_q_bootstrap import BINS
    by = stored(); origs = [by[b] for b in (-1, -2, -3)]; ks = sorted(k for k in by if k >= 0); reps = [by[k] for k in ks]; B = len(reps)
    assert ks == list(range(B)), "replicates missing"
    old = {}
    for f in glob.glob(os.path.join(R.RES, "vr30", "image_*.json")):
        old.update({int(k): v for k, v in json.load(open(f))["reps"].items()})
    pct = lambda v, a: [float(np.percentile(v, 100 * a / 2)), float(np.percentile(v, 100 * (1 - a / 2)))]
    out = {"B": B, "bound": "min{q/s, 1}", "grid": S_FINE.tolist(), "concepts": {}, "diagnostics": {}}
    for k in origs[0]["diagnostics"]:
        ds = [o["diagnostics"][k] for o in origs]; nn = lambda i: [d["bins"][i]["mean_q"] for d in ds if d["bins"][i]["mean_q"] is not None]
        out["diagnostics"][k] = {"logloss": float(np.mean([d["logloss"] for d in ds])), "brier": float(np.mean([d["brier"] for d in ds])),
                                 "bins": [{"range": ds[0]["bins"][i]["range"], "n": float(np.mean([d["bins"][i]["n"] for d in ds])),
                                           "mean_q": float(np.mean(nn(i))) if nn(i) else None,
                                           "n_pos": float(np.mean([d["bins"][i]["n_pos"] for d in ds]))} for i in range(len(BINS) - 1)]}
    rng = np.random.default_rng(59); i8 = S_FINE.tolist().index(0.8)
    chk = {e: {"cases": 0, "same_sign_every_floor": 0, "max_abs_from_0.2": 0.0} for e in EST}
    rep30 = {"max_abs_d0": 0.0, "max_abs_d2": 0.0, "by_estimator": {e: {"cases": 0, "tip_equal": 0, "max_abs_psiL_from_0.2": 0.0} for e in EST}}
    same = lambda a, b: a == b or (np.isnan(a) and np.isnan(b))
    for c in R.CONCEPTS:
        d0, d2 = (np.array([r["concepts"][c][d] for r in reps]) for d in ("d0", "d2"))
        sep = lambda a: bool((pct(d0, a)[0] > 0 > pct(d2, a)[1]) or (pct(d0, a)[1] < 0 < pct(d2, a)[0]))
        e0 = {"robust_95": sep(0.05), "robust_bonf": sep(A_B)}
        for k in by:
            for d in ("d0", "d2"):
                rep30[f"max_abs_{d}"] = max(rep30[f"max_abs_{d}"], abs(by[k]["concepts"][c][d] - old[k]["concepts"][c][d]))
        if c in PRIMARY:
            for e in EST:
                cv = np.array([r["concepts"][c][f"psiL_{e}"] for r in reps]); mc = np.mean([o["concepts"][c][f"psiL_{e}"] for o in origs], 0)
                st = lambda a: tip(np.where(np.mean(a > 0, axis=0) >= 0.95, 1.0, -1.0))
                ml, mj = [], []
                for _ in range(500):
                    ix = rng.integers(0, B, B); ml.append(st(cv[ix])); mj.append(np.mean((cv[ix, i8] > 0) & (d2[ix] < 0)))
                ml = np.array(ml, float)
                e0[e] = {"point": tip(mc), "delta_q": float(mc[-1]), "lcb_floor": st(cv),
                         "lcb_floor_mc_range": [float(np.nanpercentile(ml, 2.5)), float(np.nanpercentile(ml, 97.5))] if np.isfinite(ml).any() else None,
                         "lcb_floor_mc_undefined": float(np.mean(~np.isfinite(ml))), "joint_08_mc_range": pct(mj, 0.05),
                         "joint_counts": {str(s): int(np.sum((cv[:, i] > 0) & (d2 < 0))) for i, s in enumerate(S_FINE) if round(s * 10, 6) % 1 == 0},
                         "n_pos_at_1": int(np.sum(cv[:, -1] > 0)),
                         "support": {qn: {"point": tip(np.mean([o["concepts"][c][f"sup_{e}"][qn] for o in origs], 0))} for qn in origs[0]["concepts"][c][f"sup_{e}"]}}
                for k, r in by.items():
                    v = r["concepts"][c][f"vs_common_{e}"]; chk[e]["cases"] += 1; chk[e]["same_sign_every_floor"] += int(v["same_sign_every_floor"])
                    chk[e]["max_abs_from_0.2"] = max(chk[e]["max_abs_from_0.2"], v["max_abs_from_0.2"])
                    q = rep30["by_estimator"][e]; q["cases"] += 1; o30, n59 = old[k]["concepts"][c][f"psiL_{e}"], r["concepts"][c][f"psiL_{e}"]      # both stored with four decimals
                    q["tip_equal"] += int(same(tip(o30), tip(n59)))
                    q["max_abs_psiL_from_0.2"] = max(q["max_abs_psiL_from_0.2"], float(np.max(np.abs(np.array(o30) - np.array(n59))[S_FINE >= 0.2 - 1e-9])))
        out["concepts"][c] = e0
    out["common_sigma_check"] = chk; out["reproduction_of_vr30"] = rep30
    out["gbm_vr30_point"] = {c: json.load(open(os.path.join(R.RES, "vr30_q_bootstrap.json")))["families"]["image"]["concepts"][c]["gbm_platt"]["point"] for c in PRIMARY}
    out["gbm_vr30_delta_q"] = {c: float(np.mean([old[b]["concepts"][c]["psiL_gbm_platt"][-1] for b in (-1, -2, -3)])) for c in PRIMARY}
    out["prep"] = json.load(open(os.path.join(OUTD, "prep.json")))
    R.save_json(out, "vr59_image_bounds.json")
    for c in PRIMARY:
        R.log(f"{c}: " + " ".join(f"{e} pt {out['concepts'][c][e]['point']} stab {out['concepts'][c][e]['lcb_floor']} j8 {out['concepts'][c][e]['joint_counts']['0.8']}" for e in EST))
    R.log(f"common σ̂ check {chk}; reproduction {rep30}")
