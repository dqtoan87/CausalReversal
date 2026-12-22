#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR57 — Post-inspection diagnostic of the quantity that enters log ĝ (Proposition 1, Section IV-C, Supplementary Section S6).

On the ORIGINAL patient split (no resampling), seeds 0 to 2, the script fits the two propensity models of the bridge
analyses exactly as vr22_pointwise_bridge.py and vr33_bridge_alt.py do:
  mlp  perceptron of S among recorded negatives on the learner's input ("erm_verified" with F = S = 1{Y = 0}),
  gbm  gradient boosting of S among recorded negatives of the training split (image: 64 principal components).
Raw probabilities are clipped to [c, 1 − c] with c = 1e-7 before the logit, Platt-calibrated on the recorded negatives of
the validation split with S as label, and log ĝ is the log of the calibrated probability (always finite, ĝ > 0).
On the test population it reports, overall and in each outer tertile of every concept:
  share of raw probabilities at or below the lower clip c (and equal to 0 in single precision), at or above 1 − c;
  the smallest calibrated ĝ; the stratum contrast Ĝ_k = E[log ĝ | t = 1] − E[log ĝ | t = 0];
  Ĝ_k when the raw clip is 1e-9 or 1e-5 instead of 1e-7 (Platt refitted with the same clip).
No learner M0 or M2 is refitted. CPU only, so that it does not compete with other GPU jobs.

  CUDA_VISIBLE_DEVICES="" python3 vr57_g_support.py      -> Result/vr57_g_support.json
"""
from __future__ import annotations

import json
import os

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

import vr_common as R
from vr22_pointwise_bridge import features, platt
from vr30_q_bootstrap import gbm_input

SEEDS = (0, 1, 2)
CLIPS = (1e-9, 1e-7, 1e-5)


def calibrated_log_g(p_val, s_val, p_te, c):
    lv = np.log(np.clip(p_val, c, 1 - c) / (1 - np.clip(p_val, c, 1 - c)))
    a, b = platt(lv, s_val)
    lt = np.log(np.clip(p_te, c, 1 - c) / (1 - np.clip(p_te, c, 1 - c)))
    return -np.log1p(np.exp(-(a * lt + b))), float(a), float(b)


def summarize(p_te, lg_by_clip, T):
    out = {"lower_clip_share": float(np.mean(p_te <= 1e-7)), "zero_share": float(np.mean(p_te == 0)),
           "upper_clip_share": float(np.mean(p_te >= 1 - 1e-7)), "min_g": float(np.exp(lg_by_clip[1e-7].min())),
           "concepts": {}}
    for c, t in T.items():
        e = {}
        for k in (0, 1):
            m = t == k
            e[f"t{k}_lower_clip_share"] = float(np.mean(p_te[m] <= 1e-7))
            e[f"t{k}_min_g"] = float(np.exp(lg_by_clip[1e-7][m].min()))
        for cl, lg in lg_by_clip.items():
            e[f"G|{cl:g}"] = float(lg[t == 1].mean() - lg[t == 0].mean())
        out["concepts"][c] = e
    return out


def main():
    import vl_models as M
    from sklearn.ensemble import HistGradientBoostingClassifier
    df, fold = R.load_isic()
    Y, S = df.Y.to_numpy(), df.S.to_numpy()
    tr, va, te = (np.flatnonzero(fold == k) for k in ("train", "val", "test"))
    vneg = va[Y[va] == 0]; trn = tr[Y[tr] == 0]
    T = {c: R.SV.tertile(df, col).fillna(-1).to_numpy()[te] for c, col in R.CONCEPTS.items()}
    path = os.path.join(R.RES, "vr57_g_support.json")
    res = json.load(open(path)) if os.path.exists(path) else {"design": {"seeds": list(SEEDS), "clips": list(CLIPS),
                                                                         "test_lesions": int(len(te))}, "fits": {}}
    for kind in ("tabular", "image"):
        X, hid = features(df, kind)
        Xg = gbm_input(df, X, kind, tr)
        n = len(df)
        base = dict(sigma=np.ones(n, np.float32), L=np.ones(n, np.float32), U=np.ones(n, np.float32), m=np.zeros(n, np.float32))
        negm = (Y == 0).astype(np.float32)
        Ag = dict(x=X, Y=S.astype(np.float32), F=negm, S=negm, **base)
        for s in SEEDS:
            key = f"{kind}|{s}"
            if key in res["fits"]:
                continue
            mg = M.train("erm_verified", Ag, tr, va, hid=hid, seed=s)
            gb = HistGradientBoostingClassifier(max_depth=4, max_iter=400, learning_rate=0.05, random_state=s).fit(Xg[trn], S[trn])
            raw = {"mlp": (M.predict(mg, X[vneg])["pD"].astype(np.float64), M.predict(mg, X[te])["pD"].astype(np.float64)),
                   "gbm": (gb.predict_proba(Xg[vneg])[:, 1], gb.predict_proba(Xg[te])[:, 1])}
            rec = {}
            for nm, (pv, pt) in raw.items():
                lgs = {cl: calibrated_log_g(pv, S[vneg], pt, cl)[0] for cl in CLIPS}
                rec[nm] = summarize(pt, lgs, T)
            res["fits"][key] = rec
            json.dump(res, open(path + ".tmp", "w")); os.replace(path + ".tmp", path)
            R.log(f"vr57 {key}: mlp lower clip {rec['mlp']['lower_clip_share']:.4f} min g {rec['mlp']['min_g']:.2e}; "
                  f"gbm lower clip {rec['gbm']['lower_clip_share']:.4f} min g {rec['gbm']['min_g']:.2e}; color G mlp "
                  + " ".join(f"{k.split('|')[1]} {v:+.3f}" for k, v in rec['mlp']['concepts']['color_variegation'].items() if k.startswith('G|')))
    R.log("VR57 DONE")


if __name__ == "__main__":
    main()
