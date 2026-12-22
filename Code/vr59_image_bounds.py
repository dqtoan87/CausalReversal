#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR59 — Plug-in bounds for the image-feature target from q̂ on the image input alone.

Proposition 2 needs q and σ on the same input. The common σ̂ of vr30 is fitted on the tabular features, so for image features
this script uses the outer bound p ≤ min{q/s_min, 1}, which follows from the floor alone and needs no σ. It reruns the
bootstrap of vr30 for the image family (generator 110,000 + b, training seed b, the same order of fits) and keeps, for every
replicate, the lower-endpoint curves under that bound.

Reproducibility: the principal components behind the gradient-boosting estimate use scikit-learn's randomized solver, whose
output depends on the number of BLAS threads. Here the PCA runs with one BLAS thread; gradient boosting is then bitwise
reproducible for any number of threads.

Parts (run from Code/; NUMPY_MADVISE_HUGEPAGE=0 avoids slow page compaction on a fragmented host):
  prep                      standardized image features and the 64 components -> $VR59_CACHE (default Result/vr59/cache)
  boot --start a --end b    b = -3..-1 are the original fits (seeds 0-2); 0..999 the bootstrap replicates
  point                     image-feature rows of the tables of Supplementary Section S7, from the original fits (CPU)
  summarize                 -> Result/vr59_image_bounds.json
Durable run: setsid nohup bash supervise_vr59.sh
"""
from __future__ import annotations

import os
os.environ.setdefault("NUMPY_MADVISE_HUGEPAGE", "0")

import argparse
import glob
import hashlib
import json

import numpy as np

import vr_common as R

OUTD = os.path.join(R.RES, "vr59")
CACHE = os.environ.get("VR59_CACHE", os.path.join(OUTD, "cache"))
EST = ("mlp_platt", "mlp_iso", "gbm_platt")
PRIMARY = ["color_variegation", "size", "lesion_skin_contrast"]
HID = 256
N_REP = 1000


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def prep():
    from sklearn.decomposition import PCA
    from threadpoolctl import threadpool_limits
    from vr19_primary_bootstrap import features
    os.makedirs(CACHE, exist_ok=True); os.makedirs(OUTD, exist_ok=True)
    df, fold = R.load_isic()
    X, hid = features(df, "image"); assert hid == HID
    tr = np.flatnonzero(np.asarray(fold) == "train")
    with threadpool_limits(1):
        Z = PCA(64, random_state=0).fit(X[tr[::4]]).transform(X).astype(np.float32)
    np.save(os.path.join(CACHE, "X_image.npy"), X); np.save(os.path.join(CACHE, "Z64.npy"), Z)
    meta = {"sha256_features": sha(X), "sha256_pca": sha(Z), "pca": "PCA(64, random_state=0), one BLAS thread, every fourth training lesion"}
    json.dump(meta, open(os.path.join(OUTD, "prep.json"), "w"), indent=1)
    R.log(f"prep {meta}")


def free(q, T):
    """ψ̂_L on the grid with p̄ = min{q̂/s, 1}: psiL_curve with σ = q̂, which switches the second branch off."""
    from vr24_full_bootstrap import psiL_curve
    return psiL_curve(q, q, T)


def free_upper(q, T):
    from vr19_primary_bootstrap import S_FINE
    lq = R.logit(q); m1, m0 = T == 1, T == 0
    return np.array([R.logit(np.minimum(q / s, 1.0))[m1].mean() - lq[m0].mean() for s in S_FINE])


def context():
    from vr19_primary_bootstrap import arrays, SUPPORT_Q
    df, fold = R.load_isic(); fold = np.asarray(fold)
    X = np.load(os.path.join(CACHE, "X_image.npy")); Z = np.load(os.path.join(CACHE, "Z64.npy"))
    S = df.S.to_numpy()
    ix = {k: np.flatnonzero(fold == k) for k in ("train", "val", "test")}
    sig = np.load(os.path.join(R.MISS_RES, "vl_nuisance.npz"))["sigma"]
    trS = ix["train"][S[ix["train"]] == 1]
    sup = {str(q): sig >= float(np.quantile(sig[trS], q)) for q in SUPPORT_Q}     # a population definition, not a nuisance of the bound
    T = {c: R.SV.tertile(df, col).fillna(-1).to_numpy() for c, col in R.CONCEPTS.items()}
    return df, ix, X, Z, arrays(df, X), sig, sup, T


def one_rep(M, df, X, Z, A, tr, va, te, seed, sig, sup, Tfull, orig=None):
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.linear_model import LogisticRegression
    from vr19_primary_bootstrap import platt_fit
    from vr24_full_bootstrap import psiL_curve, iso_fit, tip
    from vr30_q_bootstrap import diagnostics
    Y = df.Y.to_numpy()
    m2 = M.train("erm_verified", A, tr, va, hid=HID, seed=seed)              # same order of fits as vr30.one_rep
    m0 = M.train("erm_y", A, tr, va, hid=HID, seed=seed)
    pv0 = M.predict(m0, X[va])["pD"]
    a0, b0 = platt_fit(R.logit(pv0), Y[va]); iso = iso_fit(pv0, Y[va])
    gb = HistGradientBoostingClassifier(max_depth=4, max_iter=400, learning_rate=0.05, random_state=seed % 1000).fit(Z[tr], Y[tr])
    ag, bg = platt_fit(R.logit(gb.predict_proba(Z[va])[:, 1]), Y[va])
    ute, inv = np.unique(te, return_inverse=True)
    p0 = M.predict(m0, X[ute])["pD"][inv]
    l0 = R.logit(p0); l2 = R.logit(M.predict(m2, X[ute])["pD"])[inv]
    lgt = R.logit(gb.predict_proba(Z[ute])[:, 1])[inv]
    qs = {"mlp_platt": 1 / (1 + np.exp(-(a0 * l0 + b0))), "mlp_iso": np.clip(iso.predict(p0), 1e-6, 1 - 1e-6),
          "gbm_platt": 1 / (1 + np.exp(-(ag * lgt + bg)))}
    sg = sig[te]; out = {"concepts": {}}
    for c, Tf in Tfull.items():
        T = Tf[te]
        r = {"d0": float(l0[T == 1].mean() - l0[T == 0].mean()), "d2": float(l2[T == 1].mean() - l2[T == 0].mean())}
        if c in PRIMARY:
            for k, q in qs.items():
                cf, cc = free(q, T), psiL_curve(q, sg, T)
                r[f"psiL_{k}"] = np.round(cf, 4).tolist()
                r[f"vs_common_{k}"] = {"tip_common": tip(cc), "same_sign_every_floor": bool(np.array_equal(cf > 0, cc > 0)),
                                       "max_abs_from_0.2": float(np.max(np.abs(cf - cc)[19:]))}
                if orig is not None:
                    r[f"psiU_{k}"] = np.round(free_upper(q, T), 4).tolist()
                    r[f"sup_{k}"] = {qn: np.round(free(q[msk[te]], T[msk[te]]), 4).tolist() for qn, msk in sup.items()}
        out["concepts"][c] = r
    if orig is not None:
        fb = lambda p: np.column_stack([np.log(np.clip(p, 1e-7, 1)), -np.log(np.clip(1 - p, 1e-7, 1))])
        qb = LogisticRegression(C=1e6, max_iter=3000).fit(fb(pv0), Y[va]).predict_proba(fb(p0))[:, 1]
        np.savez_compressed(orig, te=te.astype(np.int64), raw=p0.astype(np.float64), beta=qb, **{k: v.astype(np.float64) for k, v in qs.items()})
        Tt = {c: Tfull[c][te] for c in PRIMARY}
        out["diagnostics"] = {k: diagnostics(q, Y[te].astype(float), Tt) for k, q in (*qs.items(), ("mlp_raw", p0))}
    return out


def boot(start, end):
    import gpu_setup  # noqa: F401
    import vl_models as M
    df, ix, X, Z, A, sig, sup, Tfull = context()
    pid = df[R.SV.GROUP].to_numpy()
    by = {}
    for nm, i in (("tr", ix["train"]), ("va", ix["val"]), ("te", ix["test"])):
        ps = np.unique(pid[i]); by[nm] = (ps, {p: i[pid[i] == p] for p in ps})
    path = os.path.join(OUTD, f"image_{start}_{end}.json")
    res = json.load(open(path)) if os.path.exists(path) else {"family": "image", "bound": "min{q/s, 1}", "reps": {}}

    def save():
        json.dump(res, open(path + ".tmp", "w")); os.replace(path + ".tmp", path)
    for b in range(start, end):
        if str(b) in res["reps"]:
            continue
        if b < 0:
            tr, va, te = ix["train"], ix["val"], ix["test"]
        else:
            rng = np.random.default_rng(110_000 + b)
            tr, va, te = (np.concatenate([by[k][1][p] for p in rng.choice(by[k][0], len(by[k][0]))]) for k in ("tr", "va", "te"))
        seed = -b - 1 if b < 0 else b
        res["reps"][str(b)] = one_rep(M, df, X, Z, A, tr, va, te, seed, sig, sup, Tfull,
                                      os.path.join(OUTD, f"qhat_image_s{seed}.npz") if b < 0 else None)
        if b < 0 or b % 5 == 4 or b == end - 1:
            save()
        if b < 3 or b % 25 == 0:
            from vr24_full_bootstrap import tip
            c = res["reps"][str(b)]["concepts"]["color_variegation"]
            R.log(f"image rep {b}: d0 {c['d0']:+.3f} d2 {c['d2']:+.3f} s* " + " ".join(f"{k} {tip(c['psiL_' + k])}" for k in EST))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=["prep", "boot", "point", "summarize"])
    ap.add_argument("--start", type=int, default=0); ap.add_argument("--end", type=int, default=N_REP)
    a = ap.parse_args()
    if a.part == "prep":
        prep()
    elif a.part == "boot":
        boot(a.start, a.end)
    else:
        import vr59_summary as Q
        Q.point() if a.part == "point" else Q.summarize()


if __name__ == "__main__":
    main()
