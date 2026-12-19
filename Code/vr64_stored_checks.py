#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR64 — Checks from stored outputs, cohort counts and the known dose rule; no learner is fitted (post-inspection, analysis lock
section 64).

Parts of the output (Result/vr64_stored_checks.json):
  aggregation   The two predictions of a designed dose differ in two respects: the offset takes the mean of the log inclusion
                probability over TEST lesions, the count ratio the log of the mean over recorded negatives of the TRAINING pool.
                Both orders of averaging are computed here on both groups from the same rule rho_eta(z) = min{1, kappa exp(eta z)}
                with 320 expected draws, for the dose pairs of vr63. The image-input offset (ridge mean of z, no cap) is copied
                from vr63 for comparison.
  closeness     Cells of vr63 in which each prediction is closer to the mean observed effect, and the mean absolute errors with and
                without the cell of size from 0 to 1.
  same_fits     Raw and Platt-calibrated gap Delta_M0 - Delta_M2 of the same original fits (vr19, seeds 0 to 2).
  lower_tertile Share of lesions below 2.5 mm and share of recorded positives among the verified training lesions of a tertile.
  diameter      Number of decimals of the recorded diameter and the counts at 2.50 and 2.51 mm.
Run from Code/:  python3 vr64_stored_checks.py
"""
from __future__ import annotations

import glob
import json
import os

import numpy as np

import vr_common as R
from vr26_dose_poisson import poisson_probs
from vr60_stored_checks import PRIMARY, jload
from vr61_export_rule import DIAM
from vr63_stored_checks import FAMS, PAIRS

N_BEN = 320


def aggregation(df, fold):
    cells = jload("vr63_stored_checks.json")["dose_pairs"]["cells"]
    neg = np.flatnonzero((fold == "train") & (df.Y.to_numpy() == 0)); groups = {"train_pool": neg, "test": np.flatnonzero(fold == "test")}
    out = {}
    for c in PRIMARY:
        col = R.CONCEPTS[c]; z = ((df[col] - df[col].mean()) / df[col].std()).fillna(0.0).to_numpy()
        T = R.SV.tertile(df, col).fillna(-1).to_numpy(); q = {}
        for eta in sorted({e for p in PAIRS for e in p}):
            _, kap = poisson_probs(np.exp(eta * z[neg]), N_BEN); rho = np.minimum(1.0, kap * np.exp(eta * z))
            for g, ix in groups.items():
                hi, lo = (rho[ix][T[ix] == t] for t in (1, 0))
                q[eta, g] = {"mean_of_log": float(np.log(hi).mean() - np.log(lo).mean()), "log_of_mean": float(np.log(hi.mean() / lo.mean()))}
        rows = []
        for i, (lo, hi) in enumerate(PAIRS):
            e = {"pair": [lo, hi], **{g: {k: -(q[hi, g][k] - q[lo, g][k]) for k in ("mean_of_log", "log_of_mean")} for g in groups}}
            s = {f: cells[f"{f}|{c}"][i] for f in FAMS}; assert all(x["pair"] == [lo, hi] for x in s.values())
            assert abs(e["test"]["mean_of_log"] - s["tabular"]["offset"]) < 1e-6 and abs(e["train_pool"]["log_of_mean"] - s["tabular"]["count"]) < 1e-6
            e["image_input_offset"] = s["image"]["offset"]; e["observed"] = {f: s[f]["observed"] for f in FAMS}
            rows.append(e)
        out[c] = rows
    return out


def closeness():
    cells = jload("vr63_stored_checks.json")["dose_pairs"]["cells"]; out = {}
    for f in FAMS:
        rows = [(c, r) for c in PRIMARY for r in cells[f"{f}|{c}"]]; assert len(rows) == 9
        rest = [r for c, r in rows if not (c == "size" and r["pair"] == [0.0, 1.0])]; assert len(rest) == 8
        mae = lambda x: {k: float(np.mean([r[k] for r in x])) for k in ("err_offset", "err_count")}
        out[f] = {"n_cells": 9, "n_offset_closer": sum(r["err_offset"] < r["err_count"] for _, r in rows), "all": mae([r for _, r in rows]),
                  "without_size_0_to_1": mae(rest)}
    return out


def same_fits():
    out = {}
    for f in FAMS:
        reps = {}
        for p in glob.glob(os.path.join(R.RES, "vr19", f"{f}_*.json")):
            with open(p) as fh:
                reps.update({int(k): v for k, v in json.load(fh)["reps"].items() if int(k) < 0})
        assert sorted(reps) == [-3, -2, -1]; out[f] = {}
        for c in PRIMARY:
            e = [reps[k]["concepts"][c] for k in sorted(reps)]; m = {k: float(np.mean([x[k] for x in e])) for k in ("d0", "d2", "d0c", "d2c")}
            out[f][c] = {**m, "gap_raw": m["d0"] - m["d2"], "gap_calibrated": m["d0c"] - m["d2c"]}
    return out


def lower_tertile():
    s = jload("vr63_stored_checks.json")["support"]; out = {}
    for c in PRIMARY:
        n = {p: {t: [s[p][c][f"t{t}_y{y}"]["lesions"] for y in (0, 1)] for t in (0, 1)} for p in ("full", "at_least_2.5")}
        low, big, up = n["full"][0], n["at_least_2.5"][0], n["full"][1]
        out[c] = {"n_lower": sum(low), "n_lower_below": sum(low) - sum(big), "share_below": 1 - sum(big) / sum(low),
                  "pos_lower_full": [low[1], sum(low)], "pos_lower_big": [big[1], sum(big)], "pos_upper_full": [up[1], sum(up)],
                  "pos_upper_big": [n["at_least_2.5"][1][1], sum(n["at_least_2.5"][1])]}
    return out


def diameter(df):
    d = df[DIAM].to_numpy(float); r = np.round(d, 2)
    return {"two_decimals_share": float(np.mean(np.abs(d - r) < 1e-9)), "at_2.50": int((r == 2.50).sum()), "at_2.51": int((r == 2.51).sum())}


def main():
    df, fold = R.load_isic(); fold = np.asarray(fold)
    R.save_json({"aggregation": aggregation(df, fold), "closeness": closeness(), "same_fits": same_fits(), "lower_tertile": lower_tertile(),
                 "diameter": diameter(df)}, "vr64_stored_checks.json")


if __name__ == "__main__":
    main()
