#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR68 — Difference between the two input families, observed and predicted (post-inspection, analysis lock section 68). Stored outputs
only; no learner or nuisance is refitted.

A count ratio uses no learner input, so it predicts the same effect for both families, that is a difference of zero. The offset is
computed on each family's own input and predicts a difference. For every cell the script takes tabular minus image features of
  dose    the mean raw-logit effect between two doses (vr46/, 20 replicates, 320 expected negatives, three concepts, three pairs),
  gap     the calibrated gap M0 - M2 (vr22_pointwise_bridge.json.partial, 200 joint resamples, five concepts; file not distributed),
  source  the raw-logit effect of the source of training negatives (vr55/matched.json, 20 replicates, two arms, three concepts) at
          each source of validation negatives,
and the same difference of the two predictions.

Pairing. In each design the random generator of a replicate does not depend on the family, and all its draws of lesions or patients
precede any family-specific step (vr46: 46,000 + 1000 r + 7 concept + n; vr22: 70,000 + b; vr55: 36,000 + r). Replicate r of the two
families therefore uses the same lesions, not only the same seed. For the dose design the realized counts are compared as a check.
Intervals are taken over the paired differences. In the source design the offset is fixed, so its intervals do not include the
variability of the estimated pool propensity; the difference with the calibrated three-seed propensity of vr66 is also given.

  python3 vr68_family_contrast.py      -> Result/vr68_family_contrast.json
"""
from __future__ import annotations

import numpy as np

import vr_common as R
from vr60_stored_checks import PRIMARY, jload

PAIRS = ((-1.0, 0.0), (0.0, 0.5), (0.0, 1.0))
ARMS = {"ver": "biopsied", "flag": "tagged"}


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


def dose():
    rows = []
    for c in PRIMARY:
        z = {f: jload("vr46", f"{f}_{c}_320.json") for f in ("tabular", "image")}; et = z["image"]["etas"]
        T, I = ([z[f]["reps"][str(r)] for r in range(20)] for f in ("tabular", "image"))
        assert [a["n_neg"] for a in T] == [a["n_neg"] for a in I]                       # same lesions drawn in both families
        for lo, hi in PAIRS:
            i, j = et.index(lo), et.index(hi)
            eff = lambda Z: np.array([r["raw"][j][c] - r["raw"][i][c] for r in Z])
            off = np.array([(t["exact"][j][c] - t["exact"][i][c]) - (hi - lo) * m["ridge"][c] for t, m in zip(T, I)])
            rows.append(row(eff(T) - eff(I), off, concept=c, pair=[lo, hi]))
    return {"rows": rows, "total": total(rows)}


def gap():
    z = jload("vr22_pointwise_bridge.json.partial"); B = len(z["tabular"]); assert B == len(z["image"]) == 200
    V = {f: np.array([[r["concepts"][c] for c in R.CONCEPTS] for r in z[f]]) for f in ("tabular", "image")}   # B x concept x (gap, G)
    d = V["tabular"] - V["image"]; rows = []
    for k, c in enumerate(R.CONCEPTS):
        o, g = d[:, k, 0], d[:, k, 1]
        rows.append({"concept": c, "observed_median": float(np.median(o)), "observed_q": np.percentile(o, [2.5, 97.5]).tolist(),
                     "offset_median": float(np.median(g)), "offset_q": np.percentile(g, [2.5, 97.5]).tolist(),
                     "err_offset": float(np.mean(np.abs(g - o))), "err_zero": float(np.mean(np.abs(o))), "n_same_sign": int(np.sum(g * o > 0)),
                     "n_rep_offset_closer": int(np.sum(np.abs(g - o) < np.abs(o)))})
    eo, ez = np.abs(d[:, :, 1] - d[:, :, 0]).mean(1), np.abs(d[:, :, 0]).mean(1)
    return {"B": B, "rows": rows, "total": {"mae_offset": float(eo.mean()), "mae_zero": float(ez.mean()), "n_rep_offset_closer": int(np.sum(eo < ez)),
                                            "diff_q": np.percentile(eo - ez, [2.5, 97.5]).tolist()}}


def source():
    z, v66 = jload("vr55", "matched.json")["reps"], jload("vr66_source_counts.json")["cells"]; out = {}
    for v in ("random", "biopsied"):
        rows = []
        for arm, nm in ARMS.items():
            for c in PRIMARY:
                eff = {f: np.array([z[f"{f}|{r}"][f"{nm}|{v}"][c] - z[f"{f}|{r}"][f"random|{v}"][c] for r in range(20)]) for f in ("tabular", "image")}
                a, b = v66[f"tabular|{arm}|{c}"], v66[f"image|{arm}|{c}"]
                for f, e in (("tabular", a), ("image", b)):
                    assert abs(eff[f].mean() - e["observed"][f"raw|{v}"]) < 1e-9
                assert a["count"] == b["count"]                                         # the count ratio predicts no difference
                q = row(eff["tabular"] - eff["image"], a["offset"] - b["offset"], arm=nm, concept=c)
                q["offset_calibrated_g"] = a["offset_calibrated_g"] - b["offset_calibrated_g"]; q["err_offset_calibrated_g"] = abs(q["offset_calibrated_g"] - q["observed"])
                rows.append(q)
        out[v] = {"rows": rows, "total": total(rows) | {"mae_offset_calibrated_g": float(np.mean([r["err_offset_calibrated_g"] for r in rows]))}}
    return out


if __name__ == "__main__":
    R.save_json({"dose": dose(), "gap": gap(), "source": source()}, "vr68_family_contrast.json")
