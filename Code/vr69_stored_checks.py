#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR69 — Checks from stored outputs and cohort counts; no learner is fitted (post-inspection).

Parts of the output (Result/vr69_stored_checks.json):
  no_floor      Plug-in endpoints of the clipped disease target when NO floor on malignant verification is assumed. From
                Y = D·S alone, q <= p <= q + 1 - sigma. The lower endpoint takes q in the upper and q + 1 - sigma in the lower
                tertile; the upper endpoint swaps them. q-hat: the three stored estimates of the original fits (seeds 0 to 2,
                vr55 for tabular, vr59 for image features). sigma-hat: the out-of-fold gradient-boosting estimate on tabular
                features (vl_nuisance.npz) for the tabular input, and the Platt-calibrated perceptron on the image input
                (vr40_sigma.npz) for image features. Bounds are clipped to [1e-7, 1 - 1e-7] before the logit, as elsewhere.
  dose_sign     Sign of the mean contrast at a designed dose, predicted by adding each predicted shift (offset, count benchmark;
                vr63) to the observed mean contrast at the neutral dose (vr46), against the observed sign. A within-cohort
                diagnostic: the anchor is an observed value.
  label_layers  Log odds ratio of the recorded label Y between the outer tertiles among all lesions, among manually tagged
                lesions (F = 1) and among lesions with linked histopathology (S = 1), whole cohort, with patient-cluster
                percentile intervals. The 2,000 resamples are those of vr35_marginal_rr.py for the whole cohort, shared by
                the three layers, so the linked layer reproduces the verified-only log odds ratio of that script. Because
                Y = 1 implies Z = 1 for Z in {F, S}, log OR_{Y|Z=1} = log OR_Y - log[P(Z=1 | Y=0, t=1) / P(Z=1 | Y=0, t=0)]
                exactly.
Run from Code/:  python3 vr69_stored_checks.py
"""
from __future__ import annotations

import os

import numpy as np

import vr_common as R
from vr60_stored_checks import PRIMARY, jload
from vr63_stored_checks import FAMS

EST = ("mlp_platt", "mlp_iso", "gbm_platt")
EPS = 1e-7
B = 2000


def no_floor(df, fold):
    sig = {"tabular": np.load(os.path.join(R.MISS_RES, "vl_nuisance.npz"), allow_pickle=False)["sigma"].astype(float),
           "image": np.load(os.path.join(R.RES, "vr40_sigma.npz"))["mlp_img"].astype(float)}
    src = {"tabular": ("vr55", "qhat_tabular_s{}.npz"), "image": ("vr59", "qhat_image_s{}.npz")}
    S = df.S.to_numpy(); te_all = np.flatnonzero(fold == "test")
    out = {"share_verified_test": float(S[te_all].mean()), "share_verified_cohort": float(S.mean()), "cells": {}}
    for fam in FAMS:
        zs = [np.load(os.path.join(R.RES, src[fam][0], src[fam][1].format(k))) for k in range(3)]
        for c in PRIMARY:
            Tf = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()
            for e in EST:
                rows = []
                for z in zs:
                    te = z["te"].astype(int); assert np.array_equal(np.sort(te), te_all)
                    T = Tf[te]; q = np.clip(z[e].astype(float), EPS, 1 - EPS)
                    U = np.clip(q + 1 - sig[fam][te], EPS, 1 - EPS)
                    lq, lu = R.logit(q), R.logit(U)
                    rows.append([lq[T == 1].mean() - lu[T == 0].mean(), lu[T == 1].mean() - lq[T == 0].mean(),
                                 lq[T == 1].mean() - lq[T == 0].mean(), np.mean(U[T == 0] >= 0.99), np.median(U[T == 0])])
                m = np.mean(rows, 0)
                out["cells"][f"{fam}|{c}|{e}"] = {"psiL": float(m[0]), "psiU": float(m[1]), "delta_q": float(m[2]),
                                                  "share_lower_bound_ge_0.99": float(m[3]), "median_lower_bound": float(m[4]),
                                                  "psiL_by_seed": [float(r[0]) for r in rows]}
    return out


def dose_sign():
    cells = jload("vr63_stored_checks.json")["dose_pairs"]["cells"]; v46 = jload("vr46_dose_fixed_val.json")
    etas = v46["etas"]; i0 = etas.index(0.0); out = {"cells": {}}
    for fam in FAMS:
        for c in PRIMARY:
            m = v46["families"][fam][f"{c}|320"]["raw"]["mean_by_eta"]; base = m[i0]; rows = []
            for e in cells[f"{fam}|{c}"]:
                a, b = e["pair"]; assert 0.0 in (a, b)
                assert abs((m[etas.index(b)] - m[etas.index(a)]) - e["observed"]) < 1e-9, (fam, c, e["pair"])
                sgn, eta = (1.0, b) if a == 0.0 else (-1.0, a)             # predicted contrast at the other dose of the pair
                obs = m[etas.index(eta)]
                rows.append({"eta": eta, "anchor": base, "observed": obs, "pred_offset": base + sgn * e["offset"],
                             "pred_count": base + sgn * e["count"]})
            out["cells"][f"{fam}|{c}"] = rows
    allr = [(k, r) for k, rs in out["cells"].items() for r in rs]
    same = lambda x, y: (x > 0) == (y > 0)
    for name in ("offset", "count"):
        hit = [same(r[f"pred_{name}"], r["observed"]) for _, r in allr]
        cross = [r for _, r in allr if not same(r["observed"], r["anchor"])]; stay = [r for _, r in allr if same(r["observed"], r["anchor"])]
        out[name] = {"n_cells": len(allr), "n_sign_matched": int(sum(hit)),
                     "missed": [f"{k}|{r['eta']:g}" for (k, r), h in zip(allr, hit) if not h],
                     "n_crossing": len(cross), "n_crossing_predicted": int(sum(not same(r[f"pred_{name}"], r["anchor"]) for r in cross)),
                     "n_no_crossing": len(stay), "n_false_crossing": int(sum(not same(r[f"pred_{name}"], r["anchor"]) for r in stay))}
    return out


def label_layers(df, fold):
    Y, S, F = (df[k].to_numpy().astype(float) for k in ("Y", "S", "F"))
    pid = df[R.SV.GROUP].to_numpy(); pats, pcode = np.unique(pid, return_inverse=True)
    rng = np.random.default_rng(35); n_te = len(np.unique(pid[fold == "test"]))      # the stream of vr35: test population first
    for b in range(B):
        rng.integers(0, n_te, n_te)
    W = np.zeros((B, len(pats)), dtype=np.float32)
    for b in range(B):
        np.add.at(W[b], rng.integers(0, len(pats), len(pats)), 1.0)
    one = np.ones(len(df)); layers = (("all", one), ("tagged", F), ("linked", S)); out = {"B": B, "concepts": {}}

    def cells(w, T, m):
        return [(w * m * y * (T == t)).sum() for t in (0, 1) for y in (1 - Y, Y)]          # t0 y0, t0 y1, t1 y0, t1 y1

    def lor(w, T, m):
        n00, n01, n10, n11 = cells(w, T, m)
        return np.log((n11 / n10) / (n01 / n00))

    for c, col in R.CONCEPTS.items():
        T = R.SV.tertile(df, col).fillna(-1).to_numpy()
        bs = np.array([[lor(W[b][pcode], T, m) for _, m in layers] for b in range(B)])
        r = {}
        for i, (name, m) in enumerate(layers):
            n = cells(one, T, m)
            r[name] = {"log_or": float(lor(one, T, m)), "ci95": np.percentile(bs[:, i], [2.5, 97.5]).tolist(),
                       "counts_t0y0_t0y1_t1y0_t1y1": [int(x) for x in n], "share_negative": float(np.mean(bs[:, i] < 0))}
        # exact identity: log OR_{Y|Z=1} = log OR_Y - log[P(Z=1|Y=0,t=1)/P(Z=1|Y=0,t=0)]
        a = cells(one, T, one)
        for name, m in layers[1:]:
            z = cells(one, T, m); ratio = (z[2] / a[2]) / (z[0] / a[0])
            assert abs(r[name]["log_or"] - (r["all"]["log_or"] - np.log(ratio))) < 1e-9, (c, name)
            r[name]["ratio_among_recorded_negatives"] = float(ratio)
        ref = jload("vr35_marginal_rr.json")["populations"]["cohort"][c]
        assert abs(r["linked"]["log_or"] - ref["log_or_verified"]) < 1e-9 and np.allclose(r["linked"]["ci95"], ref["log_or_verified_ci95"], atol=1e-9), c
        out["concepts"][c] = r
        R.log(f"{c:22s} " + "  ".join(f"{k} {v['log_or']:+.2f} [{v['ci95'][0]:+.2f}, {v['ci95'][1]:+.2f}]" for k, v in r.items()))
    return out


def main():
    df, fold = R.load_isic(); fold = np.asarray(fold)
    out = {"no_floor": no_floor(df, fold), "dose_sign": dose_sign(), "label_layers": label_layers(df, fold)}
    R.save_json(out, "vr69_stored_checks.json")


if __name__ == "__main__":
    main()
