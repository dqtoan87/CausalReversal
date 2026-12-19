#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR68 — Difference between the two fitted pipelines, observed and predicted (post-inspection, analysis lock sections 68 and 69). Stored
outputs only; no learner or nuisance is refitted.

A count ratio uses no learner input, so it predicts the same effect for both feature families, that is a difference of zero. The offset
is computed on each family's own input and predicts a difference. For every cell the script takes tabular minus image features of
  dose    the mean effect between two doses (vr46/, 20 replicates, 320 expected negatives, three concepts, three pairs), on the raw
          logit and, as a check of the scale, on the Platt-calibrated logit of the same fits,
  gap     the calibrated gap M0 - M2 (vr22_pointwise_bridge.json.partial, 200 joint resamples, five concepts),
  source  the raw-logit effect of the source of training negatives (vr55/matched.json, 20 replicates, two arms, three concepts) at
          each source of validation negatives,
and the same difference of the two predictions. The pipelines also differ in hidden width (128 and 256) and in the scale of their output,
so the difference is not the effect of the input alone.

Two steps. `--replicates` collects one line per replicate, comparison and concept in Result/vr68_family_replicates.csv: the observed
effect or gap and the offset of each family, no lesion-level data. The default step reads only this file and the tracked JSON files, so
every number of the summary, including the 200 joint resamples, can be recomputed from the repository. The first step needs the
per-resample output of vr22_pointwise_bridge.py, which is not distributed.

Aggregation. Dose and source cells compare the prediction with the MEAN effect over the replicates, and errors are averaged over cells.
Gap rows compare prediction and gap within each resample, and errors are averaged over resamples.

Pairing. In each design the random generator of a replicate does not depend on the family, and all its draws of lesions or patients
precede any family-specific step (vr46: 46,000 + 1000 r + 7 concept + n; vr22: 70,000 + b; vr55: 36,000 + r). Replicate r of the two
families therefore uses the same lesions, not only the same seed. For the dose design the realized counts are compared as a check.
Intervals are taken over the paired differences. In the source design the offset is fixed, so its intervals do not include the
variability of the estimated pool propensity; the difference with the calibrated three-seed propensity of vr66 is also given.

  python3 vr68_family_contrast.py --replicates   -> Result/vr68_family_replicates.csv
  python3 vr68_family_contrast.py                -> Result/vr68_family_contrast.json
"""
from __future__ import annotations

import csv
import os
import sys

import numpy as np

import vr_common as R
from vr60_stored_checks import PRIMARY, jload

FAMS = ("tabular", "image")
PAIRS = ((-1.0, 0.0), (0.0, 0.5), (0.0, 1.0))
ARMS = {"ver": "biopsied", "flag": "tagged"}
CSV = "vr68_family_replicates.csv"
HEAD = ["design", "comparison", "scale", "concept", "replicate", "observed_tabular", "observed_image", "offset_tabular", "offset_image"]


def collect():
    """One line per replicate, comparison and concept, from the stored outputs of vr46, vr22 and vr55 (offsets of vr55 from vr66)."""
    out = []
    for c in PRIMARY:
        z = {f: jload("vr46", f"{f}_{c}_320.json") for f in FAMS}; et = z["image"]["etas"]
        for lo, hi in PAIRS:
            i, j = et.index(lo), et.index(hi)
            for sc, k in (("raw", "raw"), ("calibrated", "cal")):
                for r in range(20):
                    t, m = (z[f]["reps"][str(r)] for f in FAMS); assert t["n_neg"] == m["n_neg"]        # same lesions in both families
                    out.append(["dose", f"{lo:g} to {hi:g}", sc, c, r, t[k][j][c] - t[k][i][c], m[k][j][c] - m[k][i][c],
                                t["exact"][j][c] - t["exact"][i][c], (hi - lo) * m["ridge"][c]])
    z = jload("vr22_pointwise_bridge.json.partial"); assert len(z["tabular"]) == len(z["image"]) == 200
    for c in R.CONCEPTS:
        for b, (t, m) in enumerate(zip(z["tabular"], z["image"])):
            out.append(["gap", "M0 minus M2", "calibrated", c, b, t["concepts"][c][0], m["concepts"][c][0], t["concepts"][c][1], m["concepts"][c][1]])
    z, v66 = jload("vr55", "matched.json")["reps"], jload("vr66_source_counts.json")["cells"]
    for v in ("random", "biopsied"):
        for arm, nm in ARMS.items():
            for c in PRIMARY:
                for r in range(20):
                    e = [z[f"{f}|{r}"][f"{nm}|{v}"][c] - z[f"{f}|{r}"][f"random|{v}"][c] for f in FAMS]
                    out.append([f"source, {v} validation negatives", f"{nm} minus random", "raw", c, r, *e, *(v66[f"{f}|{arm}|{c}"]["offset"] for f in FAMS)])
    with open(os.path.join(R.RES, CSV), "w", newline="", encoding="utf-8") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(HEAD); w.writerows(out)
    print(len(out), "lines ->", CSV)


def load():
    """(design, comparison, scale, concept) -> array replicate x (observed tabular, observed image, offset tabular, offset image)."""
    d = {}
    with open(os.path.join(R.RES, CSV), encoding="utf-8") as h:
        rows = csv.reader(h); assert next(rows) == HEAD
        for a, b, s, c, r, *x in rows:
            q = d.setdefault((a, b, s, c), []); assert int(r) == len(q); q.append([float(y) for y in x])
    return {k: np.array(x) for k, x in d.items()}


def boot(d, seed=68):
    return np.percentile(np.random.default_rng(seed).choice(d, (10_000, len(d))).mean(1), [2.5, 97.5]).tolist()


def row(d, off, **kw):
    """d: observed difference per replicate; off: predicted difference (scalar or per replicate)."""
    o, p = float(np.mean(d)), float(np.mean(off))
    return {**kw, "observed": o, "ci": boot(d), "offset": p, "err_offset": abs(p - o), "err_zero": abs(o), "same_sign": bool(p * o > 0),
            "n_rep": len(d), "n_rep_offset_closer": int(np.sum(np.abs(off - d) < np.abs(d)))}


def total(rows):
    return {"n_cells": len(rows), "mae_offset": float(np.mean([r["err_offset"] for r in rows])), "mae_zero": float(np.mean([r["err_zero"] for r in rows])),
            "offset_closer": int(sum(r["err_offset"] < r["err_zero"] for r in rows)), "same_sign": int(sum(r["same_sign"] for r in rows)),
            "observed_negative": int(sum(r["observed"] < 0 for r in rows)), "offset_negative": int(sum(r["offset"] < 0 for r in rows))}


def error_difference(D, sc, seed=68, B=10_000):
    """Mean absolute error of the offset minus that of zero over the nine cells, replicates resampled within concept, shared by the pairs."""
    rng = np.random.default_rng(seed); e = []
    for c in PRIMARY:
        X = np.stack([D["dose", f"{lo:g} to {hi:g}", sc, c] for lo, hi in PAIRS]); i = rng.integers(20, size=(B, 20))      # pair x replicate x 4
        o, p = ((X[:, :, a] - X[:, :, a + 1])[:, i].mean(2) for a in (0, 2)); e.append(np.abs(p - o) - np.abs(o))            # pair x B
    return np.percentile(np.concatenate(e).mean(0), [2.5, 97.5]).tolist()


def dose(D, sc="raw"):
    rows = []
    for c in PRIMARY:
        for lo, hi in PAIRS:
            x = D["dose", f"{lo:g} to {hi:g}", sc, c]; rows.append(row(x[:, 0] - x[:, 1], x[:, 2] - x[:, 3], concept=c, pair=[lo, hi]))
    return {"rows": rows, "total": total(rows) | {"diff_ci": error_difference(D, sc)}}


def against_count(D):
    """Offset and count ratio (vr63) against the mean effect of each family, on both scales; raw values repeat vr63 and vr64."""
    cells = jload("vr63_stored_checks.json")["dose_pairs"]["cells"]; out = {}
    for sc in ("raw", "calibrated"):
        for k, f in enumerate(FAMS):
            rows = []
            for c in PRIMARY:
                for e in cells[f"{f}|{c}"]:
                    x = D["dose", f"{e['pair'][0]:g} to {e['pair'][1]:g}", sc, c]; o, p = x[:, k].mean(), x[:, k + 2].mean()
                    assert abs(p - e["offset"]) < 1e-9 and (sc != "raw" or abs(o - e["observed"]) < 1e-9)
                    rows.append({"concept": c, "pair": e["pair"], "observed": float(o), "err_offset": float(abs(p - o)), "err_count": float(abs(e["count"] - o)),
                                 "same_sign": bool(p * o > 0 and e["count"] * o > 0)})
            mae = lambda R_: {a: float(np.mean([r[a] for r in R_])) for a in ("err_offset", "err_count")}
            out[f"{f}|{sc}"] = {"rows": rows, "n_offset_closer": int(sum(r["err_offset"] < r["err_count"] for r in rows)), "n_same_sign": int(sum(r["same_sign"] for r in rows)),
                                "all": mae(rows), "without_size_0_to_1": mae([r for r in rows if not (r["concept"] == "size" and r["pair"] == [0.0, 1.0])])}
    return out


def platt_slopes():
    """Slope of calibrated on raw contrasts over the five concepts of each fit, 320 expected negatives: the Platt slope of that fit."""
    out = {}
    for f in FAMS:
        for c in PRIMARY:
            z = jload("vr46", f"{f}_{c}_320.json"); a = {}
            for k, e in enumerate(z["etas"]):
                s = [np.polyfit([r["raw"][k][j] for j in R.CONCEPTS], [r["cal"][k][j] for j in R.CONCEPTS], 1)[0] for r in z["reps"].values()]
                a[f"{e:g}"] = {"median": float(np.median(s)), "n_negative": int(np.sum(np.array(s) < 0)), "n": len(s)}
            out[f"{f}|{c}"] = a
    return out


def gap(D):
    V = np.stack([D["gap", "M0 minus M2", "calibrated", c] for c in R.CONCEPTS], 1); B = len(V)                              # B x concept x 4
    d = np.stack([V[:, :, 0] - V[:, :, 1], V[:, :, 2] - V[:, :, 3]], 2); rows = []
    for k, c in enumerate(R.CONCEPTS):
        o, g = d[:, k, 0], d[:, k, 1]
        rows.append({"concept": c, "observed_median": float(np.median(o)), "observed_q": np.percentile(o, [2.5, 97.5]).tolist(),
                     "offset_median": float(np.median(g)), "offset_q": np.percentile(g, [2.5, 97.5]).tolist(),
                     "err_offset": float(np.mean(np.abs(g - o))), "err_zero": float(np.mean(np.abs(o))), "n_same_sign": int(np.sum(g * o > 0)),
                     "n_rep_offset_closer": int(np.sum(np.abs(g - o) < np.abs(o)))})
    eo, ez = np.abs(d[:, :, 1] - d[:, :, 0]).mean(1), np.abs(d[:, :, 0]).mean(1)
    return {"B": B, "rows": rows, "total": {"mae_offset": float(eo.mean()), "mae_zero": float(ez.mean()), "n_rep_offset_closer": int(np.sum(eo < ez)),
                                            "diff_q": np.percentile(eo - ez, [2.5, 97.5]).tolist()}}


def source(D):
    v66 = jload("vr66_source_counts.json")["cells"]; out = {}
    for v in ("random", "biopsied"):
        rows = []
        for arm, nm in ARMS.items():
            for c in PRIMARY:
                x = D[f"source, {v} validation negatives", f"{nm} minus random", "raw", c]; a, b = v66[f"tabular|{arm}|{c}"], v66[f"image|{arm}|{c}"]
                for k, e in enumerate((a, b)):
                    assert abs(x[:, k].mean() - e["observed"][f"raw|{v}"]) < 1e-9 and np.ptp(x[:, k + 2]) == 0 and x[0, k + 2] == e["offset"]
                assert a["count"] == b["count"]                                         # the count ratio predicts no difference
                q = row(x[:, 0] - x[:, 1], a["offset"] - b["offset"], arm=nm, concept=c)
                q["offset_calibrated_g"] = a["offset_calibrated_g"] - b["offset_calibrated_g"]; q["err_offset_calibrated_g"] = abs(q["offset_calibrated_g"] - q["observed"])
                rows.append(q)
        out[v] = {"rows": rows, "total": total(rows) | {"mae_offset_calibrated_g": float(np.mean([r["err_offset_calibrated_g"] for r in rows]))}}
    return out


if __name__ == "__main__":
    if "--replicates" in sys.argv[1:]:
        collect()
    else:
        D = load()
        R.save_json({"dose": dose(D), "dose_calibrated": dose(D, "calibrated"), "dose_against_count": against_count(D), "platt_slopes": platt_slopes(),
                     "gap": gap(D), "source": source(D)}, "vr68_family_contrast.json")
