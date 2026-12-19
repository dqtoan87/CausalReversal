#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR65 — Checks from stored outputs, cohort fields and the known dose rule; no learner is fitted (post-inspection, analysis lock
section 65).

Parts of the output (Result/vr65_stored_checks.json):
  jensen     For the designed dose at each eta, J_t = log E[rho | t] - E[log rho | t] in the lower and upper tertile, on the test
             lesions and on the recorded-negative training pool, from rho_eta(z) = min{1, kappa exp(eta z)} with 320 expected draws.
             The log ratio of means minus the contrast of mean logs is J_1 - J_0. At eta = 0 the rule is constant and both are zero.
  protocols  Three protocols around the 2.5 mm cut for the six primary comparisons: original learners on all test lesions (vr43),
             original learners on test lesions of at least 2.5 mm (vr61, part fixed), learners refitted with training, validation
             and test restricted (vr61). Unrounded changes between consecutive protocols.
  pools      Attributes of the recorded-negative pools of the size-matched control (vr12, vr55), training split: site, lighting,
             diameter, outer tertiles. Training negatives are drawn uniformly from each pool, so these are the expected shares
             of a draw.
Run from Code/:  python3 vr65_stored_checks.py
"""
from __future__ import annotations

import numpy as np

import vr_common as R
from vr26_dose_poisson import poisson_probs
from vr60_stored_checks import PRIMARY, jload
from vr61_export_rule import CUT, DIAM
from vr63_stored_checks import FAMS

N_BEN = 320
ETAS = (-1.0, 0.0, 0.5, 1.0)


def jensen(df, fold):
    ref = jload("vr64_stored_checks.json")["aggregation"]; neg = np.flatnonzero((fold == "train") & (df.Y.to_numpy() == 0))
    groups = {"train_pool": neg, "test": np.flatnonzero(fold == "test")}; out = {}
    for c in PRIMARY:
        col = R.CONCEPTS[c]; z = ((df[col] - df[col].mean()) / df[col].std()).fillna(0.0).to_numpy(); T = R.SV.tertile(df, col).fillna(-1).to_numpy(); out[c] = {}
        for eta in ETAS:
            _, kap = poisson_probs(np.exp(eta * z[neg]), N_BEN); rho = np.minimum(1.0, kap * np.exp(eta * z)); e = {}
            for g, ix in groups.items():
                m = {t: (float(np.log(rho[ix][T[ix] == t].mean())), float(np.log(rho[ix][T[ix] == t]).mean())) for t in (0, 1)}
                J = {t: m[t][0] - m[t][1] for t in (0, 1)}
                e[g] = {"J_lower": J[0], "J_upper": J[1], "J_upper_minus_lower": J[1] - J[0], "log_ratio_of_means": m[1][0] - m[0][0], "contrast_of_mean_logs": m[1][1] - m[0][1]}
                assert min(J.values()) > -1e-9 and abs(e[g]["log_ratio_of_means"] - e[g]["contrast_of_mean_logs"] - (J[1] - J[0])) < 1e-9
            out[c][str(eta)] = e
        for row in ref[c]:
            a, b = (out[c][str(x)] for x in row["pair"])
            for g in groups:
                assert abs((row[g]["log_of_mean"] - row[g]["mean_of_log"]) + (b[g]["J_upper_minus_lower"] - a[g]["J_upper_minus_lower"])) < 1e-6
    return out


def protocols():
    v43, v61 = jload("vr43_three_seed_primary.json")["families"], jload("vr61_export_rule.json"); cells = {}
    for f in FAMS:
        for c in PRIMARY:
            a, b, r = v43[f]["concepts"][c], v61["fixed"]["families"][f][c], v61["families"][f]["concepts"][c]
            cells[f"{f}|{c}"] = {"original_all_test": [a["d0_orig"], a["d2_orig"]], "original_test_big": [b[m]["point"] for m in ("M0", "M2")], "refit_big": [r[m]["point"] for m in ("M0", "M2")]}
    out = {"cells": cells}
    for k, (p, q) in {"test_only": ("original_all_test", "original_test_big"), "refit": ("original_test_big", "refit_big")}.items():
        d = np.array([np.subtract(e[q], e[p]) for e in cells.values()])
        out[k] = {m: {"min": float(d[:, i].min()), "max": float(d[:, i].max()), "max_abs": float(np.abs(d[:, i]).max())} for i, m in enumerate(("M0", "M2"))}
    return out


def pools(df, fold):
    Y, F, S = (df[k].to_numpy() for k in "YFS"); tr = fold == "train"; pid = df[R.SV.GROUP].to_numpy()
    P = {"random": tr & (Y == 0), "tagged": tr & (Y == 0) & (F == 1) & (S == 0), "biopsied": tr & (Y == 0) & (S == 1)}
    site = df["attribution"].astype(str).to_numpy(); names = sorted(set(site)); white = df["tbp_tile_type"].to_numpy() == "3D: white"
    big = df[DIAM].to_numpy(float) >= CUT; tert = {c: R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy() for c in PRIMARY}; out = {}
    ref = jload("vr55_checks.json")["matched"]["design"]["pools_train"]
    for k, m in P.items():
        n = int(m.sum()); assert n == ref[k]
        out[k] = {"lesions": n, "patients": int(len(np.unique(pid[m]))), "white": int((m & white).sum()), "below_cut": int((m & ~big).sum()),
                  "site": {f"Site {i + 1}": int((m & (site == s)).sum()) for i, s in enumerate(names)},
                  "site_white": {f"Site {i + 1}": int((m & white & (site == s)).sum()) for i, s in enumerate(names)},
                  "tertiles": {c: {str(t): int((m & (T == t)).sum()) for t in (0, 1)} for c, T in tert.items()}}
        assert sum(out[k]["site"].values()) == n and sum(out[k]["site_white"].values()) == out[k]["white"]
    return out


def main():
    df, fold = R.load_isic(); fold = np.asarray(fold)
    R.save_json({"jensen": jensen(df, fold), "protocols": protocols(), "pools": pools(df, fold)}, "vr65_stored_checks.json")


if __name__ == "__main__":
    main()
