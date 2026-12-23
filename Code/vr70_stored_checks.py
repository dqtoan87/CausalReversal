#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR70 — Checks from stored outputs and cohort counts; no learner is fitted (post-inspection).

Parts of the output (Result/vr70_stored_checks.json):
  no_floor_clip  For the plug-in set without a floor of vr69 (q <= p <= q + 1 - sigma): where the width comes from. The upper
                 bound on risk is computed as min{1, q-hat + 1 - sigma-hat} and then clipped to [1e-7, 1 - 1e-7]. Per outer
                 tertile of the test lesions and averaged over seeds 0 to 2: the share with a bound of at least 0.99, the share
                 at which the upper clip binds (bound >= 1 - 1e-7), the share with q-hat > sigma-hat (the two nuisances are
                 fitted separately, so the raw sum exceeds one there), and the mean clipped logits of q-hat and of the bound.
                 Raising sigma-hat to max(q-hat, sigma-hat) gives the same clipped bound; the script asserts it.
  m2_sign        Sign of the calibrated M2 contrast predicted from the calibrated M0 contrast of the same fit, by the offset
                 (Delta_M0 - G-hat) and by the count benchmark (Delta_M0 - log B_V), in the 50 joint resamples per family of
                 vr55 (part bridge). log B_V is recomputed from the training resample of each replicate (generator
                 70,000 + b, the patient draw of vr22 and vr55). The offset rows reproduce vr56_stored_checks.json.
  dose_pairs     For the 18 cells of the dose-sign diagnostic of vr69 (320 expected negatives): the number of the 20 paired
                 fits with a negative contrast at the dose, the number that are positive at eta = 0 and negative at the dose,
                 and a percentile interval of the mean contrast at the dose over 10,000 resamples of the 20 replicates.
Run from Code/:  python3 vr70_stored_checks.py
"""
from __future__ import annotations

import glob
import json
import os

import numpy as np

import vr_common as R
from vr60_stored_checks import PRIMARY, jload
from vr63_stored_checks import FAMS

EST = ("mlp_platt", "mlp_iso", "gbm_platt")
EPS = 1e-7


def no_floor_clip(df, fold):
    sig = {"tabular": np.load(os.path.join(R.MISS_RES, "vl_nuisance.npz"), allow_pickle=False)["sigma"].astype(float),
           "image": np.load(os.path.join(R.RES, "vr40_sigma.npz"))["mlp_img"].astype(float)}
    src = {"tabular": ("vr55", "qhat_tabular_s{}.npz"), "image": ("vr59", "qhat_image_s{}.npz")}
    te_all = np.flatnonzero(fold == "test"); old = jload("vr69_stored_checks.json")["no_floor"]["cells"]
    out = {"eps": EPS, "cells": {}}
    for fam in FAMS:
        zs = [np.load(os.path.join(R.RES, src[fam][0], src[fam][1].format(k))) for k in range(3)]
        for c in PRIMARY:
            Tf = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()
            for e in EST:
                rows = []
                for z in zs:
                    te = z["te"].astype(int); assert np.array_equal(np.sort(te), te_all)
                    T = Tf[te]; q = np.clip(z[e].astype(float), EPS, 1 - EPS); s = sig[fam][te]
                    raw = q + 1 - s                                   # can exceed one where q-hat > sigma-hat
                    U = np.clip(np.minimum(1.0, raw), EPS, 1 - EPS)   # probability bound first, then the clip
                    assert np.array_equal(U, np.clip(raw, EPS, 1 - EPS))                      # the order used in vr69
                    assert np.allclose(U, np.clip(q + 1 - np.maximum(q, s), EPS, 1 - EPS), rtol=0, atol=1e-15)
                    lq, lu = R.logit(q), R.logit(U); r = []
                    for t in (0, 1):
                        m = T == t
                        r += [np.mean(raw[m] >= 0.99), np.mean(raw[m] >= 1 - EPS), np.mean(q[m] > s[m]), lq[m].mean(), lu[m].mean()]
                    rows.append(r + [np.mean(q > s)])
                m = np.mean(rows, 0); cell = {}
                for i, t in enumerate(("lower", "upper")):
                    cell[t] = {"share_bound_ge_0.99": float(m[5 * i]), "share_clip_binds": float(m[5 * i + 1]),
                               "share_q_gt_sigma": float(m[5 * i + 2]), "mean_logit_q": float(m[5 * i + 3]),
                               "mean_logit_bound": float(m[5 * i + 4])}
                cell["share_q_gt_sigma_test"] = float(m[10])
                cell["psiL"] = cell["upper"]["mean_logit_q"] - cell["lower"]["mean_logit_bound"]
                cell["psiU"] = cell["upper"]["mean_logit_bound"] - cell["lower"]["mean_logit_q"]
                o = old[f"{fam}|{c}|{e}"]                                                       # the endpoints of vr69
                assert abs(cell["psiL"] - o["psiL"]) < 1e-9 and abs(cell["psiU"] - o["psiU"]) < 1e-9, (fam, c, e)
                assert abs(cell["lower"]["share_bound_ge_0.99"] - o["share_lower_bound_ge_0.99"]) < 1e-12
                out["cells"][f"{fam}|{c}|{e}"] = cell
        k = f"{fam}|color_variegation|mlp_platt"; v = out["cells"][k]
        R.log(f"no floor {k}: lower tertile >=0.99 {v['lower']['share_bound_ge_0.99']:.3f} clip {v['lower']['share_clip_binds']:.3f} "
              f"q>sigma {v['lower']['share_q_gt_sigma']:.3f} mean logit bound {v['lower']['mean_logit_bound']:+.2f}; "
              f"upper tertile clip {v['upper']['share_clip_binds']:.3f} mean logit q {v['upper']['mean_logit_q']:+.2f}")
    return out


def m2_sign(df, fold):
    Y, S = df.Y.to_numpy(), df.S.to_numpy(); pid = df[R.SV.GROUP].to_numpy()
    tr_all = np.flatnonzero(fold == "train"); trp, inv = np.unique(pid[tr_all], return_inverse=True)
    cnt = {}
    for c, col in R.CONCEPTS.items():                       # recorded negatives of the training split: all, and linked, by tertile
        T = R.SV.tertile(df, col).fillna(-1).to_numpy()[tr_all]
        cnt[c] = np.array([[np.bincount(inv, weights=((Y[tr_all] == 0) & (T == t) & e).astype(float), minlength=len(trp))
                            for e in (np.ones(len(tr_all), bool), S[tr_all] == 1)] for t in (0, 1)])

    def log_bv(b):                                          # the patient draw of replicate b in vr22 and vr55
        w = np.bincount(np.random.default_rng(70_000 + b).choice(len(trp), len(trp)), minlength=len(trp))
        return {c: float(np.log((k[1, 1] / k[1, 0]) / (k[0, 1] / k[0, 0]))) for c in R.CONCEPTS for k in [cnt[c] @ w]}

    ref = jload("vr60_stored_checks.json")["sign_benchmark"]          # check of the reconstruction on the 200 replicates of vr22
    lb200 = [log_bv(b) for b in range(ref["tabular"]["B"])]
    for c in R.CONCEPTS:
        assert abs(np.median([x[c] for x in lb200]) - ref["tabular"]["concepts"][c]["logB_median"]) < 1e-12, c
    v56 = jload("vr56_stored_checks.json")["bridge"]
    out = {}
    for fam in FAMS:
        reps = {}
        for f in glob.glob(os.path.join(R.RES, "vr55", f"bridge_{fam}_*.json")):
            reps.update(json.load(open(f))["reps"])
        keys = sorted(reps, key=int); assert keys == [str(b) for b in range(50)], (fam, len(keys))
        fo = {"B": len(keys), "concepts": {}}
        for c in R.CONCEPTS:
            a = {f: np.array([reps[k]["concepts"][c][f] for k in keys]) for f in ("G", "d0_cal", "d2_cal")}
            lb = np.array([lb200[int(k)][c] for k in keys])
            obs_rev = np.sign(a["d0_cal"]) != np.sign(a["d2_cal"]); e = {"n": len(keys), "obs_reversals": int(obs_rev.sum())}
            for name, shift in (("offset", a["G"]), ("count", lb)):
                pred = a["d0_cal"] - shift; pred_rev = np.sign(a["d0_cal"]) != np.sign(pred)
                e[name] = {"sign_correct": int(np.sum(np.sign(pred) == np.sign(a["d2_cal"]))),
                           "rev_both": int(np.sum(pred_rev & obs_rev)), "rev_observed_only": int(np.sum(~pred_rev & obs_rev)),
                           "rev_predicted_only": int(np.sum(pred_rev & ~obs_rev)), "rev_neither": int(np.sum(~pred_rev & ~obs_rev)),
                           "median_pred_M2": float(np.median(pred)), "mean_abs_err_M2": float(np.mean(np.abs(pred - a["d2_cal"])))}
            o = v56[fam]["concepts"][c]                                                        # offset rows as published
            assert e["offset"]["sign_correct"] == o["offset_rule"] and e["offset"]["rev_observed_only"] == o["rev_observed_only"]
            assert e["offset"]["rev_predicted_only"] == o["rev_predicted_only"] and e["obs_reversals"] == o["opposite"]
            e["median_obs_M2"] = float(np.median(a["d2_cal"])); e["median_log_BV"] = float(np.median(lb)); e["median_G"] = float(np.median(a["G"]))
            e["n_same_prediction"] = int(np.sum(np.sign(a["d0_cal"] - a["G"]) == np.sign(a["d0_cal"] - lb)))
            fo["concepts"][c] = e
        for name in ("offset", "count"):
            fo[name] = {k: int(sum(v[name][k] for v in fo["concepts"].values()))
                        for k in ("sign_correct", "rev_both", "rev_observed_only", "rev_predicted_only", "rev_neither")}
        fo["n"] = 50 * len(R.CONCEPTS); fo["obs_reversals"] = int(sum(v["obs_reversals"] for v in fo["concepts"].values()))
        out[fam] = fo
        R.log(f"m2 sign {fam}: offset {fo['offset']}  count {fo['count']}  observed reversals {fo['obs_reversals']} of {fo['n']}")
    out["total"] = {name: {k: out["tabular"][name][k] + out["image"][name][k] for k in out["tabular"][name]} for name in ("offset", "count")}
    out["total"]["n"] = out["tabular"]["n"] + out["image"]["n"]
    out["total"]["obs_reversals"] = out["tabular"]["obs_reversals"] + out["image"]["obs_reversals"]
    return out


def dose_pairs():
    v60 = jload("vr60_stored_checks.json")["dose"]; v69 = jload("vr69_stored_checks.json")["dose_sign"]["cells"]; out = {}
    for fam in FAMS:
        for c in PRIMARY:
            z = json.load(open(os.path.join(R.RES, "vr46", f"{fam}_{c}_320.json"))); et = z["etas"]; i0 = et.index(0.0)
            D = np.array([[a[c] for a in z["reps"][k]["raw"]] for k in sorted(z["reps"], key=int)]); assert D.shape == (20, 5)
            rows = []
            for r in v69[f"{fam}|{c}"]:
                i = et.index(r["eta"]); d = D[:, i]; assert abs(d.mean() - r["observed"]) < 1e-9 and abs(D[:, i0].mean() - r["anchor"]) < 1e-9
                bs = np.random.default_rng(70).choice(d, (10_000, len(d))).mean(1)
                e = {"eta": r["eta"], "mean": float(d.mean()), "ci95": np.percentile(bs, [2.5, 97.5]).tolist(),
                     "n_neg": int(np.sum(d < 0)), "n_pos_at_0": int(np.sum(D[:, i0] > 0)),
                     "n_pos_to_neg": int(np.sum((D[:, i0] > 0) & (d < 0))), "n_sign_differs": int(np.sum((D[:, i0] > 0) != (d > 0)))}
                if r["eta"] > 0:                                                                # as Table of paired sign changes (vr60)
                    assert e["n_pos_to_neg"] == v60[f"{fam}|{c}|320"][f"tau({r['eta']:g},0)"]["n_pos_to_neg"]
                rows.append(e)
            out[f"{fam}|{c}"] = rows
            R.log(f"dose {fam:8s} {c:22s} " + "  ".join(f"eta {e['eta']:+g}: mean {e['mean']:+.2f} [{e['ci95'][0]:+.2f}, {e['ci95'][1]:+.2f}] "
                                                         f"neg {e['n_neg']}/20 pos->neg {e['n_pos_to_neg']}/20" for e in rows))
    return out


def main():
    df, fold = R.load_isic(); fold = np.asarray(fold)
    out = {"no_floor_clip": no_floor_clip(df, fold), "m2_sign": m2_sign(df, fold), "dose_pairs": dose_pairs()}
    R.save_json(out, "vr70_stored_checks.json")


if __name__ == "__main__":
    main()
