#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR63 — Further checks from stored outputs and cohort counts only; no learner is fitted (post-inspection, analysis lock section 63).

Parts of the output (Result/vr63_stored_checks.json):
  diameter          Lesions by estimated long diameter around 2.5 mm: below, exactly at, above, missing, split by the manual tag.
  support           Verified training lesions and patients by recorded label and outer tertile, full release and lesions of at least
                    2.5 mm (the training data of M2 in vr30 and vr61).
  endpoints         The endpoints that decide the separation label with all three splits resampled, one seed per replicate:
                    0.42 and 99.58 percent quantiles of Delta_M0 and Delta_M2. Full release from vr30/, lesions of at least 2.5 mm
                    from vr61/. The Monte Carlo share that reproduces a label is copied from vr47 (full release) and vr61.
  dose_pairs        Effects of the designed dose between pairs of doses (vr46/) against two predictions of the same rule:
                    the Bayes offset (exact with the cap for tabular inputs, first order without the cap for image features) and
                    the log ratio of mean inclusion probabilities between the outer tertiles (vr54).
  refit_center      Distance of the point estimate from the median of the 5,000 refits, distances of the 0.42 and 99.58 percent
                    quantiles from the median, the sign of each learner's refits, and bias-corrected percentile endpoints.
Run from Code/:  python3 vr63_stored_checks.py
"""
from __future__ import annotations

import glob
import json
import os

import numpy as np
from scipy.stats import norm

import vr_common as R
from vr43_three_seed_primary import load as load_three_seed, EXTRA
from vr60_stored_checks import PRIMARY, A_B, jload, pct
from vr61_export_rule import DIAM, CUT

FAMS = ("tabular", "image")
PAIRS = ((-1.0, 0.0), (0.0, 0.5), (0.0, 1.0))


def sep(a, b):
    return bool((a[0] > 0 and b[1] < 0) or (a[1] < 0 and b[0] > 0))


def diameter(df):
    d, F = df[DIAM].to_numpy(float), df.F.to_numpy() == 1
    g = {"below": d < CUT, "at": d == CUT, "above": d > CUT, "missing": ~np.isfinite(d)}
    return {"min_untagged": float(np.nanmin(d[~F])), "decimals_at_cut": sorted({float(x) for x in d[np.abs(d - CUT) < 0.005]}),
            **{k: {"all": int(m.sum()), "untagged": int((m & ~F).sum()), "tagged": int((m & F).sum())} for k, m in g.items()}}


def support(df, fold):
    Y, S, pid = df.Y.to_numpy(), df.S.to_numpy(), df[R.SV.GROUP].to_numpy()
    n = lambda m: {"lesions": int(m.sum()), "patients": int(len(np.unique(pid[m])))}
    out = {}
    for nm, pop in (("full", np.ones(len(df), bool)), ("at_least_2.5", df[DIAM].to_numpy() >= CUT)):
        m = pop & (fold == "train") & (S == 1); o = {"all": n(m), "y0": n(m & (Y == 0)), "y1": n(m & (Y == 1))}
        for c in PRIMARY:
            T = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()
            o[c] = {f"t{t}_y{y}": n(m & (T == t) & (Y == y)) for t in (0, 1) for y in (0, 1)}
        out[nm] = o
    return out


def endpoints():
    s47, s61 = jload("vr47_counts_audit.json")["allsplits_mc"], jload("vr61_export_rule.json")["families"]
    out = {"full": {}, "at_least_2.5": {}}
    for fam in FAMS:
        for nm, pat in (("full", "vr30"), ("at_least_2.5", "vr61")):
            reps = {}
            for f in glob.glob(os.path.join(R.RES, pat, f"{fam}_*.json")):
                reps.update({int(k): v for k, v in json.load(open(f))["reps"].items() if int(k) >= 0})
            bs = sorted(reps); assert bs == list(range(1000)), (pat, fam, len(bs))
            o = {}
            for c in PRIMARY:
                d0, d2 = (np.array([reps[b]["concepts"][c][k] for b in bs], float) for k in ("d0", "d2"))
                q0, q2 = pct(d0, A_B), pct(d2, A_B); lab = sep(q0, q2)
                mc = s47[fam][c]["reproduced"] if nm == "full" else s61[fam]["concepts"][c]["mc_reproduce_bonf"]
                assert nm != "full" or (np.allclose(s47[fam][c]["d0_bonf"], q0) and (s47[fam][c]["label"] == "Bonferroni") == lab)
                o[c] = {"M0": q0, "M2": q2, "separated": lab, "mc_reproduce": float(mc), "separated_95": sep(pct(d0, .05), pct(d2, .05)),
                        "n_M0_not_positive": int((d0 <= 0).sum()), "n_M2_not_negative": int((d2 >= 0).sum()), "n_opposite": int((d0 * d2 < 0).sum())}
                if nm == "at_least_2.5":
                    e = s61[fam]["concepts"][c]
                    assert np.allclose(e["M0"]["ci_bonf"], q0) and np.allclose(e["M2"]["ci_bonf"], q2) and e["sep_bonf"] == lab
            out[nm][fam] = o
    return out


def dose_pairs():
    inc = jload("vr54_scope_checks.json")["dose"]; out = {"pairs": [list(p) for p in PAIRS], "cells": {}}
    for fam in FAMS:
        for c in PRIMARY:
            z = jload("vr46", f"{fam}_{c}_320.json"); et = z["etas"]; reps = [z["reps"][k] for k in sorted(z["reps"], key=int)]; assert len(reps) == 20
            raw = np.array([[a[c] for a in r["raw"]] for r in reps]); rows = []
            ratio = {float(k): v for k, v in inc[c]["inclusion_ratio"].items()} | {0.0: 1.0}
            for lo, hi in PAIRS:
                i, j = et.index(lo), et.index(hi); d = raw[:, j] - raw[:, i]
                bs = np.random.default_rng(60).choice(d, (10_000, len(d))).mean(1)
                if fam == "tabular":                       # same test lesions and cut points as the contrasts, cap included
                    off = np.array([r["exact"][j][c] - r["exact"][i][c] for r in reps]); assert np.ptp(off) < 1e-9
                else:                                      # -(eta_hi - eta_lo) times the stratum contrast of the ridge mean of z
                    off = np.array([(hi - lo) * r["ridge"][c] for r in reps])
                cnt = -float(np.log(ratio[hi] / ratio[lo]))
                rows.append({"pair": [lo, hi], "observed": float(d.mean()), "ci": np.percentile(bs, [2.5, 97.5]).tolist(), "offset": float(off.mean()), "count": cnt,
                             "err_offset": float(abs(off.mean() - d.mean())), "err_count": float(abs(cnt - d.mean())),
                             "n_offset_closer": int(np.sum(np.abs(off - d) < np.abs(cnt - d)))})
            out["cells"][f"{fam}|{c}"] = rows
    out["mean_abs_error"] = {fam: {f"{lo:g} to {hi:g}": {k: float(np.mean([out["cells"][f"{fam}|{c}"][n][k] for c in PRIMARY])) for k in ("err_offset", "err_count")}
                                   for n, (lo, hi) in enumerate(PAIRS)} for fam in FAMS}
    return out


def refit_center():
    s43 = jload("vr43_three_seed_primary.json")["families"]; out = {}
    for fam in FAMS:
        v19, ex, bs = load_three_seed(fam); fo = {"B": len(bs)}
        for c in PRIMARY:
            k = s43[fam]["concepts"][c]; e = {}; sg = {}
            for nm, ix, d, p in (("M0", 0, "d0", k["d0_orig"]), ("M2", 1, "d2", k["d2_orig"])):
                v = np.array([np.mean([v19[b][c][ix]] + [ex[f"{b}|{o}"][c][d] for o in EXTRA]) for b in bs])
                lo, hi = pct(v, A_B); md = float(np.median(v)); z0 = norm.ppf(np.mean(v < p))
                lv = [float(norm.cdf(2 * z0 + norm.ppf(a))) for a in (A_B / 2, 1 - A_B / 2)]
                e[nm] = {"point": p, "median": md, "point_minus_median": p - md, "median_to_lower": md - lo, "upper_to_median": hi - md,
                         "share_below_point": float(np.mean(v < p)), "bc_levels": lv, "bc_tail_counts": [lv[0] * len(v), (1 - lv[1]) * len(v)],
                         "bc": [float(np.percentile(v, 100 * a)) for a in lv], "n_positive": int((v > 0).sum()), "n_negative": int((v < 0).sum())}
                assert abs((2 * p - lo) - (p + e[nm]["point_minus_median"] + e[nm]["median_to_lower"])) < 1e-12
                sg[nm] = np.sign(v)
            e["n_M0_pos_M2_neg"] = int(np.sum((sg["M0"] > 0) & (sg["M2"] < 0))); e["n_M0_neg_M2_pos"] = int(np.sum((sg["M0"] < 0) & (sg["M2"] > 0)))
            e["separated_bc"] = sep(e["M0"]["bc"], e["M2"]["bc"]); fo[c] = e
        out[fam] = fo
    return out


def main():
    df, fold = R.load_isic(); fold = np.asarray(fold)
    R.save_json({"diameter": diameter(df), "support": support(df, fold), "endpoints": endpoints(), "dose_pairs": dose_pairs(),
                 "refit_center": refit_center()}, "vr63_stored_checks.json")


if __name__ == "__main__":
    main()
