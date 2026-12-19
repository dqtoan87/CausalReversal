#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR67 — Two checks from stored outputs (post-inspection, analysis lock section 67). No learner or nuisance is refitted.

semisynth   The plug-in sets of vr34 have clipped endpoints. vr53 compared them with the unclipped target and oracle set. Here the same
            sets are compared with the target and the oracle set clipped at 1e-7, as vr34 stored them, so that endpoint, target and
            oracle set are on one scale, that of psi^epsilon in Section III-B. Counts over the 96 sets of each target scenario.
one_seed    The 0.42 percent quantile of the M0 contrast in the one-seed bootstraps: validation fixed (vr19, 5,000 replicates) and all
            three splits resampled (vr30, 1,000 replicates). The first is also split into five disjoint blocks of 1,000 replicates, so
            that both protocols are read with one seed and 1,000 replicates. "separated" is the rule of Table 1.

  python3 vr67_stored_checks.py     -> Result/vr67_stored_checks.json
"""
from __future__ import annotations

import glob
import json
import os

import numpy as np

import vr_common as R
from vr60_stored_checks import PRIMARY, jload

FAMS = ("tabular", "image")
EST = ("mlp_platt", "mlp_iso", "gbm_platt")
ALPHA = 0.05 / 6
BLOCK = 1000


def semisynth():
    unc = jload("vr53_semisynth_target.json")["designs"]
    out, changed = {}, []
    for dgp, name in (("mlp", "vr34_semisynth.json"), ("gbm", "vr34_semisynth_gbm.json")):
        st = jload(name)["families"]
        for f in FAMS:
            rows, ref = st[f]["rows"], unc[dgp][f]["rows"]
            assert len(rows) == len(ref) == 24
            for r, q in zip(rows, ref):
                assert all(r[k] == q[k] for k in ("scenario", "prev", "s_true", "draw"))
                z = out.setdefault(r["scenario"], dict.fromkeys(("n_sets", "covers", "covers_unclipped", "excludes_zero", "excludes_zero_oracle_contains", "wrong", "n_oracle", "oracle_excludes_zero", "oracle_covers"), 0))
                psi, oex = r["psi"], r["oracle_L"] > 0 or r["oracle_U"] < 0
                z["n_oracle"] += 1; z["oracle_excludes_zero"] += oex; z["oracle_covers"] += r["oracle_L"] <= psi <= r["oracle_U"]
                for k in EST:
                    L, U = r["est"][k]["L"], r["est"][k]["U"]; c, cu, ex = L <= psi <= U, q["est"][k]["covers"], L > 0 or U < 0
                    assert c == r["est"][k]["covers"]
                    z["n_sets"] += 1; z["covers"] += c; z["covers_unclipped"] += cu; z["excludes_zero"] += ex
                    z["excludes_zero_oracle_contains"] += ex and not oex; z["wrong"] += (L > 0 and psi < -0.05) or (U < 0 and psi > 0.05)
                    if c != cu:
                        changed.append({"design": dgp, "family": f, "scenario": r["scenario"], "estimator": k, "L": L, "U": U, "psi_clipped": psi, "psi_unclipped": q["psi_unclipped"]})
    return {"scenarios": {s: {k: int(v) for k, v in z.items()} for s, z in out.items()}, "changed": changed}


def reps(folder, fam):
    m = {}
    for p in glob.glob(os.path.join(R.RES, folder, f"{fam}_*.json")):
        with open(p) as fh:
            m.update({int(k): v["concepts"] for k, v in json.load(fh)["reps"].items() if int(k) >= 0})
    assert sorted(m) == list(range(len(m)))
    return [m[i] for i in range(len(m))]


def ends(d0, d2):
    lo, hi = 100 * ALPHA / 2, 100 * (1 - ALPHA / 2); a, b = np.percentile(d0, [lo, hi]), np.percentile(d2, [lo, hi])
    return {"B": len(d0), "M0_low": float(a[0]), "M2_high": float(b[1]), "separated": bool((a[0] > 0 and b[1] < 0) or (a[1] < 0 and b[0] > 0)), "M0_not_positive": int((d0 <= 0).sum())}


def one_seed():
    out = {}
    for f in FAMS:
        fix, al = reps("vr19", f), reps("vr30", f); assert len(fix) == 5 * BLOCK and len(al) == BLOCK
        for c in PRIMARY:
            g = lambda x, k: np.array([r[c][k] for r in x])
            a0, a2 = g(fix, "d0"), g(fix, "d2")
            out[f"{f}|{c}"] = {"validation_fixed": ends(a0, a2), "blocks": [ends(a0[i:i + BLOCK], a2[i:i + BLOCK]) for i in range(0, len(a0), BLOCK)], "all_splits": ends(g(al, "d0"), g(al, "d2"))}
    return out


if __name__ == "__main__":
    o = {"semisynth": semisynth(), "one_seed": one_seed()}
    R.save_json(o, "vr67_stored_checks.json")
    for s, z in o["semisynth"]["scenarios"].items():
        print(s, z)
    for k, z in o["one_seed"].items():
        print(k, {n: (round(z[n]["M0_low"], 3), z[n]["separated"], z[n]["M0_not_positive"]) for n in ("validation_fixed", "all_splits")}, [(round(b["M0_low"], 3), b["separated"]) for b in z["blocks"]])
