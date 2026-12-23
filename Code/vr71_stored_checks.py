#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR71 — Checks from stored outputs and cohort counts; no learner is fitted (post-inspection).

Parts of the output (Result/vr71_stored_checks.json):
  gap_scale      The M0-M2 gap on two output scales in the 50 joint resamples per family of vr55 (part bridge), the first
                 50 of the 200 resamples of vr22 with the same seeds. For each concept and replicate: the gap of the raw
                 logits (logit of the clipped probability, before Platt scaling) and the gap of the Platt-calibrated logits
                 of the same fits, each compared with the estimated offset contrast G-hat and with the count benchmark
                 log B_V of the same training resample (generator 70,000 + b). M0 and M2 are calibrated separately, each on
                 its own validation lesions, so the calibrated gap is a_2 * (raw gap) + (a_0 - a_2) * (raw M0 contrast);
                 the Platt slopes a_0 and a_2 are reported. Also: the number of replicates with a positive calibrated M2
                 contrast per cell (0 or 50 means that the sign did not vary) and the sign matches of -G-hat alone.
  no_floor_cap   The plug-in set without a floor of vr69 and vr70 with the upper bound on risk capped at 0.99:
                 U' = max{q-hat, min(U, 0.99)}, with the same clip of 1e-7 before the logit. The capped set is a subset of
                 the plug-in set, so if it contains zero, the risks above 0.99 are not needed for both signs. Also, per
                 outer tertile: the share with q-hat > sigma-hat (the two fitted nuisances violate q <= sigma strictly) and
                 the share at which the upper clip binds (q-hat + 1 - sigma-hat >= 1 - 1e-7), which also holds lesions with
                 0 <= sigma-hat - q-hat <= 1e-7.
Run from Code/:  python3 vr71_stored_checks.py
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
CAP = 0.99


def gap_scale(df, fold):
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

    v70 = jload("vr70_stored_checks.json")["m2_sign"]; out = {}
    for fam in FAMS:
        reps = {}
        for f in glob.glob(os.path.join(R.RES, "vr55", f"bridge_{fam}_*.json")):
            reps.update(json.load(open(f))["reps"])
        keys = sorted(reps, key=int); assert keys == [str(b) for b in range(50)], (fam, len(keys))
        pl = np.array([reps[k]["platt"] for k in keys]); assert pl.shape == (50, 3)       # slopes of M0, M2 and g-hat
        fo = {"B": 50, "platt_slope_median": {"M0": float(np.median(pl[:, 0])), "M2": float(np.median(pl[:, 1])), "g": float(np.median(pl[:, 2]))},
              "platt_slope_range": {"M0": [float(pl[:, 0].min()), float(pl[:, 0].max())], "M2": [float(pl[:, 1].min()), float(pl[:, 1].max())]},
              "concepts": {}}
        err = {(s, p): [] for s in ("raw", "cal") for p in ("offset", "count")}; closer = {"raw": 0, "cal": 0}
        for c in R.CONCEPTS:
            a = {f: np.array([reps[k]["concepts"][c][f] for k in keys]) for f in ("G", "gap", "d0_cal", "d2_cal", "d0_raw", "d2_raw")}
            lb = np.array([log_bv(int(k))[c] for k in keys])
            assert np.allclose(a["gap"], a["d0_cal"] - a["d2_cal"], atol=1e-9)
            assert np.allclose(a["d0_cal"], pl[:, 0] * a["d0_raw"], atol=1e-3) and np.allclose(a["d2_cal"], pl[:, 1] * a["d2_raw"], atol=1e-3)
            assert abs(np.median(lb) - v70[fam]["concepts"][c]["median_log_BV"]) < 1e-12
            g = {"raw": a["d0_raw"] - a["d2_raw"], "cal": a["gap"]}; e = {}
            for s in ("raw", "cal"):
                eo, ec = np.abs(a["G"] - g[s]), np.abs(lb - g[s])
                err[s, "offset"].append(eo.mean()); err[s, "count"].append(ec.mean()); closer[s] += int(np.sum(eo < ec))
                e[s] = {"median_gap": float(np.median(g[s])), "mae_offset": float(eo.mean()), "mae_count": float(ec.mean()),
                        "n_offset_closer": int(np.sum(eo < ec))}
            e["median_G"] = float(np.median(a["G"])); e["median_log_BV"] = float(np.median(lb))
            e["n_M2_cal_positive"] = int(np.sum(a["d2_cal"] > 0)); e["n_M2_raw_positive"] = int(np.sum(a["d2_raw"] > 0))
            e["n_M0_cal_positive"] = int(np.sum(a["d0_cal"] > 0))
            e["n_sign_minus_G"] = int(np.sum(np.sign(-a["G"]) == np.sign(a["d2_cal"])))
            e["n_sign_minus_log_BV"] = int(np.sum(np.sign(-lb) == np.sign(a["d2_cal"])))
            fo["concepts"][c] = e
        for s in ("raw", "cal"):
            fo[s] = {"mae_offset": float(np.mean(err[s, "offset"])), "mae_count": float(np.mean(err[s, "count"])),
                     "n_offset_closer": closer[s], "n": 50 * len(R.CONCEPTS)}
        fo["m2_sign_constant_in_every_cell"] = bool(all(v["n_M2_cal_positive"] in (0, 50) for v in fo["concepts"].values()))
        fo["n_sign_minus_G"] = int(sum(v["n_sign_minus_G"] for v in fo["concepts"].values()))
        fo["n_sign_minus_log_BV"] = int(sum(v["n_sign_minus_log_BV"] for v in fo["concepts"].values()))
        out[fam] = fo
        R.log(f"gap scale {fam}: raw MAE offset {fo['raw']['mae_offset']:.2f} count {fo['raw']['mae_count']:.2f} (offset closer {closer['raw']}/250); "
              f"calibrated {fo['cal']['mae_offset']:.2f} / {fo['cal']['mae_count']:.2f} ({closer['cal']}/250); Platt slopes M0 "
              f"{fo['platt_slope_median']['M0']:.2f} M2 {fo['platt_slope_median']['M2']:.2f}; M2 sign constant {fo['m2_sign_constant_in_every_cell']}; "
              f"-G {fo['n_sign_minus_G']}/250, -log B_V {fo['n_sign_minus_log_BV']}/250")
    return out


def no_floor_cap(df, fold):
    sig = {"tabular": np.load(os.path.join(R.MISS_RES, "vl_nuisance.npz"), allow_pickle=False)["sigma"].astype(float),
           "image": np.load(os.path.join(R.RES, "vr40_sigma.npz"))["mlp_img"].astype(float)}
    src = {"tabular": ("vr55", "qhat_tabular_s{}.npz"), "image": ("vr59", "qhat_image_s{}.npz")}
    te_all = np.flatnonzero(fold == "test"); old = jload("vr70_stored_checks.json")["no_floor_clip"]["cells"]
    out = {"eps": EPS, "cap": CAP, "cells": {}}
    for fam in FAMS:
        zs = [np.load(os.path.join(R.RES, src[fam][0], src[fam][1].format(k))) for k in range(3)]
        for c in PRIMARY:
            Tf = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()
            for e in EST:
                rows = []
                for z in zs:
                    te = z["te"].astype(int); assert np.array_equal(np.sort(te), te_all)
                    T = Tf[te]; q = np.clip(z[e].astype(float), EPS, 1 - EPS); s = sig[fam][te]
                    raw = q + 1 - s
                    U = np.clip(np.minimum(1.0, raw), EPS, 1 - EPS)
                    Uc = np.maximum(q, np.minimum(U, CAP)); assert np.all(Uc <= U) and np.all(Uc >= q)
                    lq, lu, lc = R.logit(q), R.logit(U), R.logit(Uc); r = []
                    for t in (0, 1):
                        m = T == t
                        r += [lq[m].mean(), lu[m].mean(), lc[m].mean(), np.mean(q[m] > s[m]), np.mean(raw[m] >= 1 - EPS),
                              np.mean((raw[m] >= 1 - EPS) & (q[m] <= s[m])), np.mean(q[m] > CAP)]
                    rows.append(r)
                m = np.mean(rows, 0); lo, up = m[:7], m[7:]
                cell = {"psiL": float(up[0] - lo[1]), "psiU": float(up[1] - lo[0]),
                        "psiL_cap": float(up[0] - lo[2]), "psiU_cap": float(up[2] - lo[0]),
                        "lower": {"mean_logit_q": float(lo[0]), "mean_logit_bound": float(lo[1]), "mean_logit_bound_cap": float(lo[2]),
                                  "share_q_gt_sigma": float(lo[3]), "share_clip_binds": float(lo[4]), "share_clip_without_violation": float(lo[5]),
                                  "share_q_gt_cap": float(lo[6])},
                        "upper": {"mean_logit_q": float(up[0]), "mean_logit_bound": float(up[1]), "mean_logit_bound_cap": float(up[2]),
                                  "share_q_gt_sigma": float(up[3]), "share_clip_binds": float(up[4]), "share_clip_without_violation": float(up[5]),
                                  "share_q_gt_cap": float(up[6])}}
                o = old[f"{fam}|{c}|{e}"]
                assert abs(cell["psiL"] - o["psiL"]) < 1e-9 and abs(cell["psiU"] - o["psiU"]) < 1e-9, (fam, c, e)
                assert abs(cell["lower"]["share_clip_binds"] - o["lower"]["share_clip_binds"]) < 1e-12
                assert cell["psiL"] <= cell["psiL_cap"] <= cell["psiU_cap"] <= cell["psiU"]
                cell["cap_contains_zero"] = bool(cell["psiL_cap"] < 0 < cell["psiU_cap"])
                out["cells"][f"{fam}|{c}|{e}"] = cell
        k = f"{fam}|color_variegation|mlp_platt"; v = out["cells"][k]
        R.log(f"no floor {k}: [{v['psiL']:+.1f}, {v['psiU']:+.1f}] capped at {CAP}: [{v['psiL_cap']:+.2f}, {v['psiU_cap']:+.2f}]; lower tertile "
              f"q>sigma {v['lower']['share_q_gt_sigma']:.4f} clip {v['lower']['share_clip_binds']:.4f} clip without violation "
              f"{v['lower']['share_clip_without_violation']:.5f}")
    cells = out["cells"].values()
    out["n_cap_contains_zero"] = int(sum(v["cap_contains_zero"] for v in cells)); out["n"] = len(out["cells"])
    out["psiL_cap_range"] = [float(min(v["psiL_cap"] for v in cells)), float(max(v["psiL_cap"] for v in cells))]
    out["psiU_cap_range"] = [float(min(v["psiU_cap"] for v in cells)), float(max(v["psiU_cap"] for v in cells))]
    out["max_share_clip_without_violation"] = float(max(max(v[t]["share_clip_without_violation"] for t in ("lower", "upper")) for v in cells))
    R.log(f"no floor capped: {out['n_cap_contains_zero']} of {out['n']} contain zero; psiL {out['psiL_cap_range']} psiU {out['psiU_cap_range']}; "
          f"largest share at the clip without a strict violation {out['max_share_clip_without_violation']:.6f}")
    return out


def main():
    df, fold = R.load_isic(); fold = np.asarray(fold)
    out = {"gap_scale": gap_scale(df, fold), "no_floor_cap": no_floor_cap(df, fold)}
    R.save_json(out, "vr71_stored_checks.json")


if __name__ == "__main__":
    main()
