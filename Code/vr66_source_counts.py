#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR66 — Count benchmark for the change in the source of training negatives (post-inspection, analysis lock section 66).

The size-matched control replaces uniform draws from all recorded-negative training lesions by uniform draws from a pool b, either
manually tagged without linked histopathology ("flag") or biopsied ("ver"). Relative to the random arm, two predictions exist:
  offset  minus the stratum contrast of log g_b on the test lesions, g_b = P(pool b | x, Y = 0) estimated on the learner's input;
  count   -log[(n_b1 / N_1) / (n_b0 / N_0)], with N_t and n_bt the recorded-negative training lesions of tertile t in all and in pool b.
          The sampling fraction of an arm cancels between tertiles.
Both are compared with the observed mean shift from the random arm:
  calibrated  mean shift of Platt-calibrated logits over 10 replicates, validation drawn per arm (vr21),
  raw|v       mean paired effect on the raw logit over 20 replicates with a shared validation set of source v (vr55).

vr21 used one seed and no Platt calibration for g_b. The option --fit refits only g_b, on the original split with seeds 0 to 2, and
calibrates it on the recorded-negative validation lesions, as vr57_g_support.py does for the biopsied pool. No M0, M2 or arm learner is
refitted. CPU only.

  CUDA_VISIBLE_DEVICES="" python3 vr66_source_counts.py --fit image --arm ver --seed 0     -> Result/vr66/image_ver_0.json
  (both families, arms "ver" and "flag", seeds 0 to 2; the twelve fits are independent and can run in parallel)
  python3 vr66_source_counts.py                                                            -> Result/vr66_source_counts.json
"""
from __future__ import annotations

import argparse
import json
import os

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

import vr_common as R
from vr60_stored_checks import PRIMARY, jload

FAMS = ("tabular", "image")
ARMS = {"ver": "biopsied", "flag": "tagged"}
SEEDS = (0, 1, 2)


def pool_masks(df):
    Y, F, S = (df[k].to_numpy() for k in "YFS")
    return {"flag": (Y == 0) & (F == 1) & (S == 0), "ver": (Y == 0) & (S == 1)}


def part(kind, arm, seed):
    return os.path.join(R.RES, "vr66", f"{kind}_{arm}_{seed}.json")


def fit(kind, arm, seed):
    """Calibrated g_b of one pool on the original split; stratum contrasts of log g_b on the test lesions."""
    import vl_models as M
    from vr22_pointwise_bridge import features
    from vr57_g_support import calibrated_log_g
    df, fold = R.load_isic(); fold = np.asarray(fold); Y = df.Y.to_numpy(); n = len(df)
    tr, va, te = (np.flatnonzero(fold == k) for k in ("train", "val", "test")); vneg = va[Y[va] == 0]
    T = {c: R.SV.tertile(df, col).fillna(-1).to_numpy()[te] for c, col in R.CONCEPTS.items()}
    X, hid = features(df, kind); one = np.ones(n, np.float32); neg = (Y == 0).astype(np.float32); m = pool_masks(df)[arm]
    A = dict(x=X, Y=m.astype(np.float32), F=neg, S=neg, sigma=one, L=one, U=one, m=np.zeros(n, np.float32))
    g = M.train("erm_verified", A, tr, va, hid=hid, seed=seed)
    lg, a, b = calibrated_log_g(M.predict(g, X[vneg])["pD"].astype(np.float64), m[vneg].astype(int), M.predict(g, X[te])["pD"].astype(np.float64), 1e-7)
    e = {"platt": [a, b], "contrast_log_g": {c: float(lg[t == 1].mean() - lg[t == 0].mean()) for c, t in T.items()}}
    os.makedirs(os.path.dirname(part(kind, arm, seed)), exist_ok=True)
    with open(part(kind, arm, seed), "w") as fh:
        json.dump(e, fh)
    R.log(f"vr66 {kind} {arm} seed {seed}: " + " ".join(f"{c} {v:+.2f}" for c, v in e["contrast_log_g"].items()))


def summarize():
    df, fold = R.load_isic(); fold = np.asarray(fold); neg = (fold == "train") & (df.Y.to_numpy() == 0); P = pool_masks(df)
    v21, v55 = jload("vr21_dose_calibrated.json")["families"], jload("vr55_checks.json")["matched"]["families"]
    counts, cells = {}, {}
    for c, col in R.CONCEPTS.items():
        T = R.SV.tertile(df, col).fillna(-1).to_numpy(); N = [int((neg & (T == t)).sum()) for t in (0, 1)]
        for arm in ARMS:
            k = [int((neg & P[arm] & (T == t)).sum()) for t in (0, 1)]; r = (k[1] / N[1]) / (k[0] / N[0])
            counts[f"{arm}|{c}"] = {"pool_lower_upper": k, "all_lower_upper": N, "ratio": r, "prediction": float(-np.log(r))}
    for f in FAMS:
        for arm, nm in ARMS.items():
            for c in R.CONCEPTS:
                e = v21[f]["arms"][arm][c]; G = [json.load(open(part(f, arm, s)))["contrast_log_g"][c] for s in SEEDS]
                cells[f"{f}|{arm}|{c}"] = {
                    "observed": {"calibrated": e["observed_shift"], **{f"raw|{v}": v55[f][c][f"effect_{nm}_vs_random|{v}"]["mean"] for v in ("random", "biopsied")}},
                    "offset": e["predicted_shift"], "offset_calibrated_g": float(-np.mean(G)), "offset_calibrated_g_by_seed": [-x for x in G], "count": counts[f"{arm}|{c}"]["prediction"]}
    out = {"counts": counts, "cells": cells, "summary": {}}
    for f in FAMS:
        for nm, cs in (("primary", PRIMARY), ("all", list(R.CONCEPTS))):
            z = [cells[f"{f}|{arm}|{c}"] for arm in ARMS for c in cs]
            for sc in z[0]["observed"]:
                o = np.array([x["observed"][sc] for x in z]); q = {p: np.array([x[p] for x in z]) for p in ("offset", "offset_calibrated_g", "count")}
                err = {p: np.abs(o - v) for p, v in q.items()}
                out["summary"][f"{f}|{nm}|{sc}"] = {"n_cells": len(z), **{p: {"mean_abs_err": float(err[p].mean()), "same_sign": int((o * q[p] > 0).sum())} for p in q},
                                                    "offset_closer": int((err["offset"] < err["count"]).sum()), "offset_calibrated_g_closer": int((err["offset_calibrated_g"] < err["count"]).sum())}
    R.save_json(out, "vr66_source_counts.json")


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--fit", choices=FAMS); a.add_argument("--arm", choices=tuple(ARMS)); a.add_argument("--seed", type=int, choices=SEEDS)
    a = a.parse_args()
    fit(a.fit, a.arm, a.seed) if a.fit else summarize()
