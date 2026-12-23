#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR72 — Checks from stored outputs and cohort counts; no learner is fitted (post-inspection).

Parts of the output (Result/vr72_stored_checks.json):
  floor_from_records  What the records alone say about the verification of malignant lesions. From Y = D*S,
                      p <= q + 1 - sigma, so s = q/p >= q / (q + 1 - sigma) wherever q > 0. This bound is sharp and needs
                      no floor. Its plug-in value b-hat = q-hat / min{1, q-hat + 1 - sigma-hat} is computed at the test
                      lesions, for the three estimates of q of the original fits (seeds 0 to 2) and both inputs, with the
                      same sigma-hat as the plug-in set without a floor of vr69 to vr71. Reported per outer tertile of each
                      primary concept and over all test lesions: quantiles, and the share of lesions with b-hat below 0.01,
                      at or above 0.1 and at or above the plug-in tipping floor of the same specification (vr30, vr59).
                      A pointwise floor s_min is implied by the records only if b >= s_min at every input that the
                      evaluation law weights.
  q_above_cap         Lesions of the outer tertiles with q-hat > 0.99, per specification and seed. At these lesions the
                      capped bound of vr71, max{q-hat, min(q-hat + 1 - sigma-hat, 0.99)}, stays at q-hat above 0.99.
  prevalence          Cohort counts behind the two compatible readings: recorded positives over all released lesions
                      (the prevalence of disease if every malignant lesion is verified) and over verified lesions.
Run from Code/:  python3 vr72_stored_checks.py
"""
from __future__ import annotations

import os

import numpy as np

import vr_common as R
from vr60_stored_checks import PRIMARY, jload
from vr63_stored_checks import FAMS

EST = ("mlp_platt", "mlp_iso", "gbm_platt")
EPS = 1e-7
CAP = 0.99
QS = (0.5, 0.95, 0.99)


def point_floor(fam, c, e):
    """Plug-in tipping floor of the seed-averaged curve, as printed in Table 2 and Table S23 (None: no floor up to one)."""
    if fam == "tabular":
        x = jload("vr30_q_bootstrap.json")["families"]["tabular"]["concepts"][c][e]["point"]
    else:
        x = jload("vr59_image_bounds.json")["concepts"][c][e]["point"]
    return None if x is None or not np.isfinite(x) or x > 1 else float(x)


def summarize(b, m, sstar):
    x = b[m]
    out = {"n": int(m.sum()), "min": float(x.min()), "max": float(x.max()),
           "share_below_0.01": float(np.mean(x < 0.01)), "share_ge_0.1": float(np.mean(x >= 0.1))}
    out.update({f"q{int(100 * p)}": float(np.quantile(x, p)) for p in QS})
    out["share_ge_point_floor"] = None if sstar is None else float(np.mean(x >= sstar))
    return out


def main():
    df, fold = R.load_isic(); fold = np.asarray(fold)
    Y, S = df.Y.to_numpy(), df.S.to_numpy()
    sig = {"tabular": np.load(os.path.join(R.MISS_RES, "vl_nuisance.npz"), allow_pickle=False)["sigma"].astype(float),
           "image": np.load(os.path.join(R.RES, "vr40_sigma.npz"))["mlp_img"].astype(float)}
    src = {"tabular": ("vr55", "qhat_tabular_s{}.npz"), "image": ("vr59", "qhat_image_s{}.npz")}
    te_all = np.flatnonzero(fold == "test")
    fr, qc = {}, {}
    for fam in FAMS:
        zs = [np.load(os.path.join(R.RES, src[fam][0], src[fam][1].format(k))) for k in range(3)]
        for c in PRIMARY:
            Tf = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()
            for e in EST:
                sstar = point_floor(fam, c, e)
                per_seed, above = [], []
                for z in zs:
                    te = z["te"].astype(int); assert np.array_equal(np.sort(te), te_all)
                    T = Tf[te]; q = np.clip(z[e].astype(float), EPS, 1 - EPS); s = sig[fam][te]
                    b = q / np.minimum(1.0, q + 1 - s); assert np.all((b > 0) & (b <= 1))
                    per_seed.append({"lower": summarize(b, T == 0, sstar), "upper": summarize(b, T == 1, sstar),
                                     "all": summarize(b, np.ones(len(b), bool), sstar)})
                    above.append({"lower": int(np.sum(q[T == 0] > CAP)), "upper": int(np.sum(q[T == 1] > CAP)),
                                  "n_lower": int(np.sum(T == 0)), "n_upper": int(np.sum(T == 1))})
                cell = {"point_floor": sstar}
                for part in ("lower", "upper", "all"):
                    keys = [k for k in per_seed[0][part] if per_seed[0][part][k] is not None]
                    cell[part] = {k: float(np.mean([p[part][k] for p in per_seed])) for k in keys}
                    cell[part]["max_over_seeds"] = float(max(p[part]["max"] for p in per_seed))
                fr[f"{fam}|{c}|{e}"] = cell
                qc[f"{fam}|{c}|{e}"] = {"per_seed": above, "max_lower": max(a["lower"] for a in above), "max_upper": max(a["upper"] for a in above)}
        k = f"{fam}|color_variegation|mlp_platt"; v = fr[k]["lower"]
        R.log(f"records-implied floor {k}, lower tertile: median {v['q50']:.2e}, 99th percentile {v['q99']:.4f}, below 0.01 "
              f"{100 * v['share_below_0.01']:.2f} percent, at or above 0.1 {100 * v['share_ge_0.1']:.3f} percent, at or above the point floor "
              f"{fr[k]['point_floor']}: {v.get('share_ge_point_floor')}")
    low = [v["lower"] for v in fr.values()]
    summary = {"share_below_0.01_lower_range": [float(min(x["share_below_0.01"] for x in low)), float(max(x["share_below_0.01"] for x in low))],
               "share_ge_0.1_lower_range": [float(min(x["share_ge_0.1"] for x in low)), float(max(x["share_ge_0.1"] for x in low))],
               "q99_lower_range": [float(min(x["q99"] for x in low)), float(max(x["q99"] for x in low))],
               "share_ge_point_floor_lower_max": float(max(x["share_ge_point_floor"] for x in low if "share_ge_point_floor" in x)),
               "n_specifications": len(fr)}
    n_above = {k: max(v["max_lower"], v["max_upper"]) for k, v in qc.items()}
    q_summary = {"specifications_with_q_above_cap": int(sum(x > 0 for x in n_above.values())),
                 "specifications_with_q_above_cap_keys": sorted(k for k, x in n_above.items() if x > 0),
                 "max_lesions_in_a_tertile": int(max(n_above.values())), "n_specifications": len(qc)}
    R.log(f"records-implied floor, lower tertile, 18 specifications: below 0.01 {summary['share_below_0.01_lower_range']}, "
          f"at or above 0.1 {summary['share_ge_0.1_lower_range']}, at or above the point floor at most {summary['share_ge_point_floor_lower_max']:.5f}")
    R.log(f"q-hat above {CAP}: {q_summary}")
    n, n_pos, n_ver = int(len(df)), int(Y.sum()), int(S.sum())
    prev = {"n_lesions": n, "n_recorded_positive": n_pos, "n_verified": n_ver, "positive_over_all": n_pos / n, "positive_over_verified": n_pos / n_ver,
            "verified_over_all": n_ver / n}
    R.log(f"prevalence if every malignant lesion is verified: {n_pos} / {n} = {100 * n_pos / n:.4f} percent; among verified: {n_pos} / {n_ver} = "
          f"{100 * n_pos / n_ver:.1f} percent")
    R.save_json({"eps": EPS, "cap": CAP, "floor_from_records": {"cells": fr, "summary": summary},
                 "q_above_cap": {"cells": qc, "summary": q_summary}, "prevalence": prev}, "vr72_stored_checks.json")


if __name__ == "__main__":
    main()
