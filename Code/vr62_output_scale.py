#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR62 — Tertile contrasts under other summaries of the learner output (post-inspection; analysis lock, section 62; no refit).

The paper averages the logit within each outer tertile. From the stored test logits of the three original fits
(closing_heads.npz), this script also computes, per fit and averaged over seeds 0 to 2:
  mean_logit    the contrast of the paper
  median_logit  difference of the tertile medians; its sign is the same on every increasing scale of the output
  mean_prob     log ratio of the mean predicted probabilities of the two tertiles
Intervals: 2,000 resamples of test patients, conditional on the fitted learners.
Out -> Result/vr62_output_scale.json
"""
from __future__ import annotations

import os

import numpy as np

import vr_common as R


def wmedian(order, v, w):
    c = np.cumsum(w[order]); return float(v[order[np.searchsorted(c, 0.5 * c[-1])]])


def main(B=2000):
    df, _ = R.load_isic(); h = np.load(os.path.join(R.RES, "closing_heads.npz")); te = h["test_idx"]
    ps, inv = np.unique(df[R.SV.GROUP].to_numpy()[te], return_inverse=True)
    rng = np.random.default_rng(62); W = [np.ones(len(te))] + [np.bincount(rng.integers(0, len(ps), len(ps)), minlength=len(ps))[inv].astype(float) for _ in range(B)]
    out = {"B": B, "families": {}}
    for fam in ("tabular", "image"):
        fo = {}
        for c, col in R.CONCEPTS.items():
            T = R.SV.tertile(df, col).fillna(-1).to_numpy()[te]; e, bs = {}, {}
            for m in ("M0", "M2"):
                val = np.zeros((3, B + 1, 3))
                for s in range(3):
                    l = h[f"{fam}_{m}_s{s}"].astype(np.float64); p = 1 / (1 + np.exp(-l)); g = []
                    for t in (0, 1):
                        ix = np.flatnonzero(T == t); v, q = l[ix], p[ix]; o = np.argsort(v, kind="stable")
                        g.append(np.array([(w[ix] @ v / w[ix].sum(), wmedian(o, v, w[ix]), np.log(w[ix] @ q / w[ix].sum())) for w in W]))
                    val[s] = g[1] - g[0]
                bs[m] = val.mean(0)
                e[m] = {k: {"point": float(bs[m][0, i]), "ci": np.percentile(bs[m][1:, i], [2.5, 97.5]).tolist()} for i, k in enumerate(("mean_logit", "median_logit", "mean_prob"))}
            e["share_opposite"] = {k: float(np.mean(bs["M0"][1:, i] * bs["M2"][1:, i] < 0)) for i, k in enumerate(("mean_logit", "median_logit", "mean_prob"))}
            fo[c] = e
            R.log(f"{fam} {c}: " + " | ".join(f"{k} {e['M0'][k]['point']:+.2f}/{e['M2'][k]['point']:+.2f} opp {e['share_opposite'][k]:.3f}" for k in e["share_opposite"]))
        out["families"][fam] = fo
    R.save_json(out, "vr62_output_scale.json")


if __name__ == "__main__":
    main()
