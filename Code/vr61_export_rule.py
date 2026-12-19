#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR61 — The 2.5 mm export rule of the release (post-inspection; analysis lock, section 62).

The release exported automatically detected lesions only above 2.5 mm and manually tagged lesions of any size. Below 2.5 mm
every released lesion therefore carries a tag. This script repeats the main comparison on the released lesions with a maximum
diameter of at least 2.5 mm, where the size rule is the same for tagged and untagged lesions. Cut points, z-scores, patient
split and learner settings are unchanged.

Parts (run from Code/):
  counts                    tag, link and verification ratios, RR_Y and the verified-only log OR, with and without the small
                            lesions, 2,000 patient-cluster resamples -> Result/vr61/counts.json
  fixed                     stored test logits of the original fits on the test lesions of at least 2.5 mm (no refit)
                            -> Result/vr61/fixed.json
  boot --family F --start a --end b   M0, M2 and g-hat refitted on the lesions of at least 2.5 mm. b = -3..-1 are fits on the
                            original split (seeds 0-2); 0..999 resample training, validation and test patients with the
                            generator of vr30 (110,000 + b) and train with seed b -> Result/vr61/{F}_{a}_{b}.json
  summarize                 -> Result/vr61_export_rule.json
Durable run: setsid nohup bash supervise_vr61.sh
"""
from __future__ import annotations

import os
os.environ.setdefault("NUMPY_MADVISE_HUGEPAGE", "0")

import argparse
import glob
import json

import numpy as np

import vr_common as R

OUTD = os.path.join(R.RES, "vr61")
DIAM, CUT = "clin_size_long_diam_mm", 2.5
PRIMARY = ["color_variegation", "size", "lesion_skin_contrast"]
N_REP, A_B = 1000, 0.05 / 6


def dump(obj, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(obj, open(path + ".tmp", "w"), default=R.SV._np_default); os.replace(path + ".tmp", path)


def load():
    df, fold = R.load_isic()
    T = {c: R.SV.tertile(df, col).fillna(-1).to_numpy() for c, col in R.CONCEPTS.items()}
    return df, np.asarray(fold), T, df[DIAM].to_numpy() >= CUT


# ---------------------------------------------------------------------------------------------------------------- counts
def counts():
    df, fold, Tall, big = load()
    Y, S, F = df.Y.to_numpy(), df.S.to_numpy(), df.F.to_numpy()
    out = {"B": 2000, "cut_mm": CUT, "below": {}, "populations": {}}
    sm = ~big
    out["below"] = {"lesions": int(sm.sum()), "untagged": int((sm & (F == 0)).sum()), "linked": int((sm & (S == 1)).sum()),
                    "malignant": int((sm & (Y == 1)).sum()), "all_linked": int((S == 1).sum()), "all_malignant": int((Y == 1).sum()),
                    "min_diameter_untagged": float(df[DIAM][F == 0].min()),
                    "by_split": {k: {"lesions": int((sm & (fold == k)).sum()), "linked": int((sm & (fold == k) & (S == 1)).sum()),
                                     "malignant": int((sm & (fold == k) & (Y == 1)).sum())} for k in ("train", "val", "test")},
                    "by_tertile": {c: {str(t): {"lesions": int((sm & (T == t)).sum()), "malignant": int((sm & (T == t) & (Y == 1)).sum()),
                                                "linked_negative": int((sm & (T == t) & (S == 1) & (Y == 0)).sum()),
                                                "malignant_all": int(((T == t) & (Y == 1)).sum()),
                                                "linked_negative_all": int(((T == t) & (S == 1) & (Y == 0)).sum())} for t in (0, 1)} for c, T in Tall.items()}}
    ps, inv = np.unique(df[R.SV.GROUP].to_numpy(), return_inverse=True)
    rng = np.random.default_rng(61); W = np.array([np.bincount(rng.integers(0, len(ps), len(ps)), minlength=len(ps)) for _ in range(2000)], float)
    for nm, pop in (("all", np.ones(len(df), bool)), ("at_least_2.5", big)):
        po = {"lesions": int(pop.sum()), "linked": int((pop & (S == 1)).sum()), "malignant": int((pop & (Y == 1)).sum())}
        for c, T in Tall.items():
            ev = {"n": np.ones(len(df), bool), "y": Y == 1, "neg": Y == 0, "tag": (Y == 0) & (F == 1), "link": (Y == 0) & (S == 1)}
            K = {(k, t): np.bincount(inv, weights=(pop & (T == t) & e).astype(float), minlength=len(ps)) for k, e in ev.items() for t in (0, 1)}

            def stat(w):
                k = {q: v @ w for q, v in K.items()}
                tag = (k["tag", 1] / k["neg", 1]) / (k["tag", 0] / k["neg", 0]); link = (k["link", 1] / k["tag", 1]) / (k["link", 0] / k["tag", 0])
                rr = (k["y", 1] / k["n", 1]) / (k["y", 0] / k["n", 0])
                return tag, link, tag * link, rr, np.log((k["y", 1] / k["link", 1]) / (k["y", 0] / k["link", 0]))
            p = stat(np.ones(len(ps)))
            with np.errstate(divide="ignore", invalid="ignore"):
                bs = np.array([stat(w) for w in W])
            ok = np.isfinite(bs).all(1); grid = np.round(np.arange(0.05, 1.0001, 0.05), 2)
            joint = [int(np.sum((bs[ok, 3] * s > 1) & (bs[ok, 4] < 0))) for s in grid]
            po[c] = {"cells": {k + str(t): int(K[k, t].sum()) for k in ev for t in (0, 1)}, "n_determined": int(ok.sum()),
                     **{n: {"point": float(p[i]), "ci": np.percentile(bs[ok, i], [2.5, 97.5]).tolist()} for i, n in enumerate(("tag_ratio", "link_ratio", "B_V", "RR_Y", "log_or_verified"))},
                     "joint": dict(zip(map(str, grid), joint)), "threshold95": next((float(s) for s, j in zip(grid, joint) if j >= 0.95 * 2000), None)}
        out["populations"][nm] = po
    dump(out, os.path.join(OUTD, "counts.json"))
    R.log(json.dumps(out["below"])[:900])


# ----------------------------------------------------------------------------------------------------------------- fixed
def fixed():
    df, fold, Tall, big = load()
    h = np.load(os.path.join(R.RES, "closing_heads.npz")); te = h["test_idx"]
    pid = df[R.SV.GROUP].to_numpy()[te]; ps, inv = np.unique(pid, return_inverse=True)
    rng = np.random.default_rng(161); W = [np.bincount(rng.integers(0, len(ps), len(ps)), minlength=len(ps)).astype(float) for _ in range(2000)]
    out = {"test_lesions": int(len(te)), "kept": int(big[te].sum()), "families": {}}
    for fam in ("tabular", "image"):
        l = {m: np.mean([h[f"{fam}_{m}_s{s}"].astype(float) for s in range(3)], 0) for m in ("M0", "M2")}; fo = {}
        for c, Tf in Tall.items():
            T = np.where(big[te], Tf[te], -9); e = {"n": [int((T == t).sum()) for t in (0, 1)]}; bs = {}
            for m, v in l.items():
                num = [np.bincount(inv, weights=np.where(T == t, v, 0.0), minlength=len(ps)) for t in (0, 1)]
                den = [np.bincount(inv, weights=(T == t).astype(float), minlength=len(ps)) for t in (0, 1)]
                f = lambda w: num[1] @ w / (den[1] @ w) - num[0] @ w / (den[0] @ w)
                bs[m] = np.array([f(w) for w in W]); e[m] = {"point": float(f(np.ones(len(ps)))), "ci": np.percentile(bs[m], [2.5, 97.5]).tolist()}
            e["share_opposite"] = float(np.mean(bs["M0"] * bs["M2"] < 0)); fo[c] = e
        out["families"][fam] = fo
    dump(out, os.path.join(OUTD, "fixed.json"))


# ------------------------------------------------------------------------------------------------------------------ boot
def psi_lower(q, T):
    """Lower endpoint on the floor grid with the bound min{q/s, 1}, clipped as in vr59."""
    from vr24_full_bootstrap import psiL_curve
    return psiL_curve(q, q, T)


def gpu_batches(M):
    """Keep the arrays on the GPU and index them there. The values in every batch are the same as with the loader of vl_models;
    the fits with seeds 0 to 2 gave the same output with both loaders."""
    import torch
    cache = {}

    def to_t(arrs, idx, dev):
        ix = torch.as_tensor(np.asarray(idx), device=dev); out = {}
        for k, v in arrs.items():
            if id(v) not in cache:
                cache[id(v)] = torch.as_tensor(v, dtype=torch.float32, device=dev)
            out[k] = cache[id(v)][ix]
        return out
    M.to_t = to_t


def one_rep(M, X, hid, A, Ag, Y, S, tr, va, te, seed, Tall):
    from vr19_primary_bootstrap import platt_fit
    va2, vneg = va[S[va] == 1], va[Y[va] == 0]
    m2 = M.train("erm_verified", A, tr, va, hid=hid, seed=seed); m0 = M.train("erm_y", A, tr, va, hid=hid, seed=seed)
    mg = M.train("erm_verified", Ag, tr, va, hid=hid, seed=seed)
    a0, b0 = platt_fit(R.logit(M.predict(m0, X[va])["pD"]), Y[va]); a2, b2 = platt_fit(R.logit(M.predict(m2, X[va2])["pD"]), Y[va2])
    ag, bg = platt_fit(R.logit(M.predict(mg, X[vneg])["pD"]), S[vneg])
    ute, inv = np.unique(te, return_inverse=True); ute_x = X[ute]
    l0, l2, lg = (R.logit(M.predict(m, ute_x)["pD"])[inv].astype(np.float64) for m in (m0, m2, mg))
    gap = a0 * l0 + b0 - (a2 * l2 + b2); g = -np.log1p(np.exp(-(ag * lg + bg))); q = 1 / (1 + np.exp(-(a0 * l0 + b0)))
    out = {"platt": [a0, a2, ag], "n": [int(len(tr)), int((S[tr] == 1).sum()), int(Y[tr].sum()), int(len(te))], "concepts": {}}
    trn = tr[Y[tr] == 0]
    for c, Tf in Tall.items():
        T = Tf[te]; D = lambda v: float(v[T == 1].mean() - v[T == 0].mean()); u = Tf[trn]
        k = [S[trn][u == t].mean() for t in (0, 1)]
        out["concepts"][c] = {"d0": D(l0), "d2": D(l2), "gap": D(gap), "G": D(g), "logB": float(np.log(k[1] / k[0])) if min(k) > 0 else None}
        if c in PRIMARY:
            out["concepts"][c]["psiL"] = np.round(psi_lower(q, T), 4).tolist()
    return out


def boot(family, start, end):
    import gpu_setup  # noqa: F401
    import vl_models as M
    from vr19_primary_bootstrap import features, arrays
    df, fold, Tall, big = load()
    X, hid = features(df, family); A = arrays(df, X); Y, S = df.Y.to_numpy(), df.S.to_numpy()
    negm = (Y == 0).astype(np.float32); Ag = dict(A, Y=S.astype(np.float32), F=negm, S=negm)
    pid = df[R.SV.GROUP].to_numpy(); ix, by = {}, {}
    for k in ("train", "val", "test"):                       # patients as in vr30, then their lesions of at least 2.5 mm
        full = np.flatnonzero(fold == k); ps = np.unique(pid[full]); i = full[big[full]]
        ix[k] = i; by[k] = (ps, {p: i[pid[i] == p] for p in ps})
    gpu_batches(M)
    path = os.path.join(OUTD, f"{family}_{start}_{end}.json")
    res = json.load(open(path)) if os.path.exists(path) else {"family": family, "cut_mm": CUT, "reps": {}}
    for b in range(start, end):
        if str(b) in res["reps"]:
            continue
        if b < 0:
            tr, va, te = ix["train"], ix["val"], ix["test"]
        else:
            rng = np.random.default_rng(110_000 + b)
            tr, va, te = (np.concatenate([by[k][1][p] for p in rng.choice(by[k][0], len(by[k][0]))]) for k in ("train", "val", "test"))
        res["reps"][str(b)] = one_rep(M, X, hid, A, Ag, Y, S, tr, va, te, -b - 1 if b < 0 else b, Tall)
        if b < 0 or b % 5 == 4 or b == end - 1:
            dump(res, path)
        if b < 3 or b % 25 == 0:
            c = res["reps"][str(b)]["concepts"]; R.log(f"{family} rep {b}: " + " ".join(f"{k} {c[k]['d0']:+.2f}/{c[k]['d2']:+.2f}" for k in R.CONCEPTS))


# ------------------------------------------------------------------------------------------------------------- summarize
def summarize():
    from vr19_primary_bootstrap import S_FINE
    pct = lambda v, a: [float(np.percentile(v, 100 * a / 2)), float(np.percentile(v, 100 * (1 - a / 2)))]
    sep = lambda a, b: bool((a[0] > 0 and b[1] < 0) or (a[1] < 0 and b[0] > 0))
    tip = lambda cv: next((float(s) for s, v in zip(S_FINE, cv) if v > 0), None)
    out = {"cut_mm": CUT, "counts": json.load(open(os.path.join(OUTD, "counts.json"))), "fixed": json.load(open(os.path.join(OUTD, "fixed.json"))), "families": {}}
    for fam in ("tabular", "image"):
        reps = {}
        for f in glob.glob(os.path.join(OUTD, f"{fam}_*.json")):
            reps.update({int(k): v for k, v in json.load(open(f))["reps"].items()})
        o = [reps[b] for b in (-1, -2, -3)]; bs = sorted(b for b in reps if b >= 0); fo = {"B": len(bs), "n_original": o[0]["n"], "concepts": {}}
        eg, el = [], []
        for c in R.CONCEPTS:
            g = lambda k: np.array([reps[b]["concepts"][c][k] for b in bs], float); d0, d2, gap, G, lb = (g(k) for k in ("d0", "d2", "gap", "G", "logB"))
            e = {"M0": {"point": float(np.mean([x["concepts"][c]["d0"] for x in o])), "ci95": pct(d0, .05), "ci_bonf": pct(d0, A_B)},
                 "M2": {"point": float(np.mean([x["concepts"][c]["d2"] for x in o])), "ci95": pct(d2, .05), "ci_bonf": pct(d2, A_B)},
                 "gap_raw": {"ci95": pct(d0 - d2, .05)}, "n_opposite": int(np.sum(d0 * d2 < 0)),
                 "gap_cal": {"median": float(np.median(gap)), "ci95": pct(gap, .05)}, "G": {"median": float(np.median(G)), "ci95": pct(G, .05)},
                 "logB": {"median": float(np.nanmedian(lb)), "n_defined": int(np.isfinite(lb).sum())},
                 "sign_G": int(np.sum(G * gap > 0)), "sign_logB": int(np.sum(lb * gap > 0)),
                 "mae_G": float(np.mean(np.abs(G - gap))), "mae_logB": float(np.nanmean(np.abs(lb - gap)))}
            e["sep95"], e["sep_bonf"] = sep(e["M0"]["ci95"], e["M2"]["ci95"]), sep(e["M0"]["ci_bonf"], e["M2"]["ci_bonf"])
            rng = np.random.default_rng(6100); idx = rng.integers(0, len(bs), (2000, len(bs)))
            e["mc_reproduce_bonf"] = float(np.mean([sep(pct(d0[i], A_B), pct(d2[i], A_B)) == e["sep_bonf"] for i in idx]))
            e["mc_reproduce_95"] = float(np.mean([sep(pct(d0[i], .05), pct(d2[i], .05)) == e["sep95"] for i in idx]))
            eg.append(np.abs(G - gap)); el.append(np.abs(lb - gap))
            if c in PRIMARY:
                C = np.array([reps[b]["concepts"][c]["psiL"] for b in bs]); share = (C > 0).mean(0); ok = np.flatnonzero(share >= .95)
                J = (C > 0) & (d2 < 0)[:, None]
                e["psi"] = {"point_floor": tip(np.mean([x["concepts"][c]["psiL"] for x in o], 0)), "delta_q": float(np.mean([x["concepts"][c]["psiL"][-1] for x in o])),
                            "stability": float(S_FINE[ok[0]]) if len(ok) else None, "joint": {str(s): int(J[:, S_FINE.tolist().index(s)].sum()) for s in (0.3, 0.5, 0.7, 0.8, 0.9)}}
            fo["concepts"][c] = e
        eg, el = np.array(eg).mean(0), np.array(el).mean(0); ok = np.isfinite(el)
        fo["mae_G"], fo["mae_logB"], fo["n_G_closer"], fo["n_logB"] = float(eg.mean()), float(el[ok].mean()), int(np.sum(eg[ok] < el[ok])), int(ok.sum())
        out["families"][fam] = fo
    R.save_json(out, "vr61_export_rule.json")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("part", choices=["counts", "fixed", "boot", "summarize"])
    ap.add_argument("--family", choices=["tabular", "image"]); ap.add_argument("--start", type=int, default=0); ap.add_argument("--end", type=int, default=N_REP)
    a = ap.parse_args()
    {"counts": counts, "fixed": fixed, "summarize": summarize, "boot": lambda: boot(a.family, a.start, a.end)}[a.part]()
