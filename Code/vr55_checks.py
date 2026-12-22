#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR55 — Input consistency of the plug-in bound, same-replicate sign prediction, shared-validation size-matched control,
lighting and the rare-event tail of q̂ (post-inspection checks).

Parts (run from Code/):
  table2   Recompute the plug-in curves of vr30 on the SAME replicates (generator 110,000 + b, training seed b) and the same
           q̂ fits, with the second branch of p̄ built three ways: the common tabular σ̂ (reproduces vr30), σ̂ on the learner's
           own input (vr40_sigma.npz, raised to q̂ where it falls below it) and no second branch (p̄ = min{q̂/s, 1}).
             python3 vr55_checks.py table2 --family image --start -3 --end 1000      (lanes)
             python3 vr55_checks.py table2 --family tabular --start -3 --end 0       (original fits only)
           Original fits (b < 0) also save their test q̂ in Result/vr55/qhat_{family}_s{seed}.npz (not distributed).
  bridge   Rerun vr22 (generator 70,000 + b, seed b, 200 replicates) keeping the calibrated contrasts of M0 and M2 apart, so
           that the predicted M2 contrast Δ̂_M0 − Ĝ can be compared with Δ̂_M2 within each replicate.
             python3 vr55_checks.py bridge --family tabular --start 0 --end 200
  matched  Size-matched control (178 malignant, 320 recorded negatives) in which ONE validation set per replicate is shared by
           the three arms; two validation sources (random or biopsied recorded negatives); 20 replicates per family.
  lighting Learned contrasts of the original fits on cross-polarized and white-light test images (stored logits).
  tail     Rare-event tail of q̂ in the outer tertiles of color variegation (original fits, saved q̂).
  summarize  -> Result/vr55_checks.json
"""
from __future__ import annotations

import argparse
import glob
import json
import os

import numpy as np

import vr_common as R

OUTD = os.path.join(R.RES, "vr55")
EST = ("mlp_platt", "mlp_iso", "gbm_platt")
VARIANTS = ("common", "input", "floor")
PRIMARY = ["color_variegation", "size", "lesion_skin_contrast"]


# ----------------------------------------------------------------------------- table2
def t2_rep(M, df, X, Xg, hid, A, tr, va, te, seed, sig, sig_in, Tfull, sup_masks, save_q=None):
    from sklearn.ensemble import HistGradientBoostingClassifier
    from vr19_primary_bootstrap import platt_fit
    from vr24_full_bootstrap import psiL_curve, iso_fit
    Y = df.Y.to_numpy()
    # same order of fits as vr30.one_rep, so that the GPU stream and every seed match
    m2 = M.train("erm_verified", A, tr, va, hid=hid, seed=seed)
    m0 = M.train("erm_y", A, tr, va, hid=hid, seed=seed)
    pv0 = M.predict(m0, X[va])["pD"]
    a0, b0 = platt_fit(R.logit(pv0), Y[va]); iso = iso_fit(pv0, Y[va])
    gb = HistGradientBoostingClassifier(max_depth=4, max_iter=400, learning_rate=0.05, random_state=seed % 1000).fit(Xg[tr], Y[tr])
    lgv = R.logit(np.clip(gb.predict_proba(Xg[va])[:, 1], 1e-7, 1 - 1e-7)); ag, bg = platt_fit(lgv, Y[va])
    ute, inv = np.unique(te, return_inverse=True)
    p0 = M.predict(m0, X[ute])["pD"][inv]
    l0 = R.logit(p0); l2 = R.logit(M.predict(m2, X[ute])["pD"])[inv]
    lgt = R.logit(np.clip(gb.predict_proba(Xg[ute])[:, 1], 1e-7, 1 - 1e-7))[inv]
    qs = {"mlp_platt": 1 / (1 + np.exp(-(a0 * l0 + b0))), "mlp_iso": np.clip(iso.predict(p0), 1e-6, 1 - 1e-6),
          "gbm_platt": 1 / (1 + np.exp(-(ag * lgt + bg)))}
    if save_q is not None:
        np.savez_compressed(save_q, te=te.astype(np.int64), **{k: v.astype(np.float64) for k, v in qs.items()})
    sg_c, sg_i = sig[te], sig_in[te]
    sigs = {"common": lambda q: sg_c, "input": lambda q: np.maximum(sg_i, q), "floor": lambda q: q}
    out = {"concepts": {}, "q_gt_sigma_input": {k: float(np.mean(q > sg_i)) for k, q in qs.items()}}
    for c, Tf in Tfull.items():
        T = Tf[te]
        r = {"d0": float(l0[T == 1].mean() - l0[T == 0].mean()), "d2": float(l2[T == 1].mean() - l2[T == 0].mean())}
        if c in PRIMARY:
            for k, q in qs.items():
                r[f"qmax0_{k}"] = float(q[T == 0].max())
                for v, f in sigs.items():
                    sv = f(q)
                    r[f"psiL_{v}_{k}"] = np.round(psiL_curve(q, sv, T), 4).tolist()
                    if v != "common":
                        r[f"sup_{v}_{k}"] = {qn: np.round(psiL_curve(q[msk[te]], sv[msk[te]], T[msk[te]]), 4).tolist()
                                             for qn, msk in sup_masks.items()}
        out["concepts"][c] = r
    return out


def run_table2(family, start, end):
    import gpu_setup  # noqa: F401
    import vl_models as M
    from vr19_primary_bootstrap import features, arrays, SUPPORT_Q
    from vr30_q_bootstrap import gbm_input
    df, fold = R.load_isic()
    X, hid = features(df, family)
    A = arrays(df, X)
    S = df.S.to_numpy()
    tr_all, va_all, te_all = (np.flatnonzero(fold == k) for k in ("train", "val", "test"))
    Xg = gbm_input(df, X, family, tr_all)
    sig = np.load(os.path.join(R.MISS_RES, "vl_nuisance.npz"))["sigma"]
    sig_in = np.load(os.path.join(R.RES, "vr40_sigma.npz"))["mlp_tab" if family == "tabular" else "mlp_img"].astype(np.float64)
    thr = {str(qq): float(np.quantile(sig[tr_all[S[tr_all] == 1]], qq)) for qq in SUPPORT_Q}
    sup_masks = {k: sig >= v for k, v in thr.items()}     # support definition unchanged: common σ̂, as in vr30
    Tfull = {c: R.SV.tertile(df, col).fillna(-1).to_numpy() for c, col in R.CONCEPTS.items()}
    pid = df[R.SV.GROUP].to_numpy()
    by = {}
    for name, ix in (("tr", tr_all), ("va", va_all), ("te", te_all)):
        ps = np.unique(pid[ix]); by[name] = (ps, {p: ix[pid[ix] == p] for p in ps})
    os.makedirs(OUTD, exist_ok=True)
    path = os.path.join(OUTD, f"table2_{family}_{start}_{end}.json")
    res = json.load(open(path)) if os.path.exists(path) else {"family": family, "support_thresholds": thr, "reps": {}}
    for b in range(start, end):
        if str(b) in res["reps"]:
            continue
        if b < 0:
            tr, va, te = tr_all, va_all, te_all
        else:
            rng = np.random.default_rng(110_000 + b)
            tr, va, te = (np.concatenate([by[k][1][p] for p in rng.choice(by[k][0], len(by[k][0]))]) for k in ("tr", "va", "te"))
        seed = (-b - 1) if b < 0 else b
        save_q = os.path.join(OUTD, f"qhat_{family}_s{seed}.npz") if b < 0 else None
        res["reps"][str(b)] = t2_rep(M, df, X, Xg, hid, A, tr, va, te, seed, sig, sig_in, Tfull, sup_masks, save_q)
        json.dump(res, open(path + ".tmp", "w")); os.replace(path + ".tmp", path)
        if b % 25 == 0 or b < 0:
            c = res["reps"][str(b)]["concepts"]["color_variegation"]
            from vr24_full_bootstrap import tip
            R.log(f"table2 {family} rep {b}: d0 {c['d0']:+.3f} d2 {c['d2']:+.3f} s* platt common/input/floor "
                  f"{tip(c['psiL_common_mlp_platt'])}/{tip(c['psiL_input_mlp_platt'])}/{tip(c['psiL_floor_mlp_platt'])}")


def load_vr30(family):
    reps = {}
    for f in glob.glob(os.path.join(R.RES, "vr30", f"{family}_*.json")):
        reps.update(json.load(open(f))["reps"])
    return reps


def summarize_table2():
    from vr24_full_bootstrap import tip
    from vr19_primary_bootstrap import q95_floor, S_FINE
    out = {}
    for fam in ("tabular", "image"):
        reps = {}
        for f in glob.glob(os.path.join(OUTD, f"table2_{fam}_*.json")):
            reps.update(json.load(open(f))["reps"])
        if not reps:
            continue
        old = load_vr30(fam)
        origs = [reps[k] for k in sorted(reps, key=int) if int(k) < 0]
        boots = {k: reps[k] for k in reps if int(k) >= 0}
        # reproduction of vr30 on the common σ̂
        rep_chk = {"replicates_compared": 0, "max_abs_d0": 0.0, "max_abs_d2": 0.0, "max_abs_curve": 0.0, "tip_mismatch": 0}
        for k, r in reps.items():
            if k not in old:
                continue
            rep_chk["replicates_compared"] += 1
            for c in PRIMARY:
                o, n = old[k]["concepts"][c], r["concepts"][c]
                rep_chk["max_abs_d0"] = max(rep_chk["max_abs_d0"], abs(o["d0"] - n["d0"]))
                rep_chk["max_abs_d2"] = max(rep_chk["max_abs_d2"], abs(o["d2"] - n["d2"]))
                for e in EST:
                    a, bb = np.array(o[f"psiL_{e}"]), np.array(n[f"psiL_common_{e}"])
                    rep_chk["max_abs_curve"] = max(rep_chk["max_abs_curve"], float(np.max(np.abs(a - bb))))
                    rep_chk["tip_mismatch"] += int(not (tip(a) == tip(bb) or (np.isnan(tip(a)) and np.isnan(tip(bb)))))
        # reproduction of vr30 per estimator of q (the image gradient-boosting fit is not bit-reproducible)
        rep_est = {}
        for e in EST:
            pairs = [(np.array(old[k]["concepts"][c][f"psiL_{e}"]), np.array(r["concepts"][c][f"psiL_common_{e}"]))
                     for k, r in reps.items() if k in old for c in PRIMARY]
            rep_est[e] = {"pairs": len(pairs), "max_abs_curve": float(max(np.max(np.abs(a - b)) for a, b in pairs)) if pairs else None,
                          "tip_mismatch": int(sum(not (tip(a) == tip(b) or (np.isnan(tip(a)) and np.isnan(tip(b)))) for a, b in pairs))}
        rep_chk["by_estimator"] = rep_est
        # agreement of the tipping floor across the three σ̂ versions, replicate by replicate (originals and bootstrap)
        same = lambda a, b: a == b or (np.isnan(a) and np.isnan(b))
        agree = {"cases": 0, "input_eq_common": 0, "floor_eq_input": 0, "max_abs_curve_input_common": 0.0}
        for k, r in reps.items():
            for c in PRIMARY:
                for e in EST:
                    ci, cc, cf = (np.array(r["concepts"][c][f"psiL_{v}_{e}"]) for v in ("input", "common", "floor"))
                    agree["cases"] += 1
                    agree["input_eq_common"] += int(same(tip(ci), tip(cc)))
                    agree["floor_eq_input"] += int(same(tip(cf), tip(ci)))
                    agree["max_abs_curve_input_common"] = max(agree["max_abs_curve_input_common"], float(np.max(np.abs(ci - cc))))
        fo = {"B": len(boots), "reproduction_of_vr30": rep_chk, "variant_agreement": agree, "concepts": {}}
        keys = sorted(boots, key=int)
        for c in PRIMARY:
            ce = {}
            d2 = np.array([boots[k]["concepts"][c]["d2"] for k in keys]) if keys else np.array([])
            for e in EST:
                for v in VARIANTS:
                    nm = f"psiL_{v}_{e}"
                    mean_curve = np.mean([o["concepts"][c][nm] for o in origs], 0) if origs else None
                    ent = {"point": tip(mean_curve) if mean_curve is not None else None,
                           "qmax0_orig": float(np.mean([o["concepts"][c][f"qmax0_{e}"] for o in origs])) if origs else None}
                    if keys:
                        curves = np.array([boots[k]["concepts"][c][nm] for k in keys])
                        sp = np.array([tip(cv) for cv in curves])
                        lcb = tip(np.where(np.mean(curves > 0, axis=0) >= 0.95, 1.0, -1.0))
                        rng = np.random.default_rng(55_000 + 100 * PRIMARY.index(c) + 10 * EST.index(e) + VARIANTS.index(v))
                        B = len(keys); mc = []
                        for _ in range(500):
                            ix = rng.integers(0, B, B)
                            mc.append(tip(np.where(np.mean(curves[ix] > 0, axis=0) >= 0.95, 1.0, -1.0)))
                        mc = np.array(mc, float)
                        ent.update({"q95": q95_floor(sp), "lcb_floor": lcb,
                                    "lcb_floor_mc_range": ([float(np.nanpercentile(mc, 2.5)), float(np.nanpercentile(mc, 97.5))]
                                                           if np.isfinite(mc).any() else None),
                                    "lcb_floor_mc_undefined": float(np.mean(~np.isfinite(mc))),
                                    "joint_counts": {str(s): int(np.sum((curves[:, S_FINE.tolist().index(s)] > 0) & (d2 < 0)))
                                                     for s in (0.7, 0.8, 0.9)},
                                    "qmax0_ge_08": int(np.sum([boots[k]["concepts"][c][f"qmax0_{e}"] >= 0.8 for k in keys]))})
                        if v != "common":
                            sup = {}
                            for qn in boots[keys[0]]["concepts"][c][f"sup_{v}_{e}"]:
                                mcv = np.mean([o["concepts"][c][f"sup_{v}_{e}"][qn] for o in origs], 0)
                                sc = np.array([boots[k]["concepts"][c][f"sup_{v}_{e}"][qn] for k in keys])
                                sup[qn] = {"point": tip(mcv), "lcb_floor": tip(np.where(np.mean(sc > 0, axis=0) >= 0.95, 1.0, -1.0))}
                            ent["support"] = sup
                    elif v != "common":
                        ent["support"] = {qn: {"point": tip(np.mean([o["concepts"][c][f"sup_{v}_{e}"][qn] for o in origs], 0))}
                                          for qn in origs[0]["concepts"][c][f"sup_{v}_{e}"]}
                    ce[f"{v}|{e}"] = ent
            fo["concepts"][c] = ce
        if origs:
            fo["q_gt_sigma_input_orig"] = {e: float(np.mean([o["q_gt_sigma_input"][e] for o in origs])) for e in EST}
        out[fam] = fo
        R.log(f"table2 {fam}: B={len(boots)} reproduction {rep_chk}")
    return out


# ----------------------------------------------------------------------------- bridge
def run_bridge(family, start, end):
    import gpu_setup  # noqa: F401
    import vl_models as M
    from vr22_pointwise_bridge import features, platt
    df, fold = R.load_isic()
    Y, S = df.Y.to_numpy(), df.S.to_numpy()
    tr_all, va, te_all = (np.flatnonzero(fold == k) for k in ("train", "val", "test"))
    va2 = va[S[va] == 1]; vneg = va[Y[va] == 0]
    pid = df[R.SV.GROUP].to_numpy()
    trp, tep = np.unique(pid[tr_all]), np.unique(pid[te_all])
    tr_by = {p: tr_all[pid[tr_all] == p] for p in trp}; te_by = {p: te_all[pid[te_all] == p] for p in tep}
    Tall = {c: R.SV.tertile(df, col).fillna(-1).to_numpy() for c, col in R.CONCEPTS.items()}
    X, hid = features(df, family)
    n = len(df)
    base = dict(sigma=np.ones(n, np.float32), L=np.ones(n, np.float32), U=np.ones(n, np.float32), m=np.zeros(n, np.float32))
    A = dict(x=X, Y=Y.astype(np.float32), F=S.astype(np.float32), S=S.astype(np.float32), **base)
    negm = (Y == 0).astype(np.float32)
    Ag = dict(x=X, Y=S.astype(np.float32), F=negm, S=negm, **base)
    os.makedirs(OUTD, exist_ok=True)
    path = os.path.join(OUTD, f"bridge_{family}_{start}_{end}.json")
    res = json.load(open(path)) if os.path.exists(path) else {"family": family, "reps": {}}
    for b in range(start, end):
        if str(b) in res["reps"]:
            continue
        rng = np.random.default_rng(70_000 + b)           # as vr22: same patients, same seeds
        tr = np.concatenate([tr_by[p] for p in rng.choice(trp, len(trp))])
        te = np.concatenate([te_by[p] for p in rng.choice(tep, len(tep))])
        m0 = M.train("erm_y", A, tr, va, hid=hid, seed=b); m2 = M.train("erm_verified", A, tr, va, hid=hid, seed=b)
        mg = M.train("erm_verified", Ag, tr, va, hid=hid, seed=b)
        a0, b0 = platt(R.logit(M.predict(m0, X[va])["pD"]), Y[va])
        a2, b2 = platt(R.logit(M.predict(m2, X[va2])["pD"]), Y[va2])
        ag, bg = platt(R.logit(M.predict(mg, X[vneg])["pD"]), S[vneg])
        ute, inv = np.unique(te, return_inverse=True)
        r0 = R.logit(M.predict(m0, X[ute])["pD"])[inv]; r2 = R.logit(M.predict(m2, X[ute])["pD"])[inv]
        c0 = a0 * r0 + b0; c2 = a2 * r2 + b2
        lg = np.log(1 / (1 + np.exp(-((ag * R.logit(M.predict(mg, X[ute])["pD"]) + bg)[inv]))))
        conc = {}
        for c, Tf in Tall.items():
            T = Tf[te]
            dm = lambda v: float(v[T == 1].mean() - v[T == 0].mean())
            conc[c] = {"gap": dm(c0 - c2), "G": dm(lg), "d0_cal": dm(c0), "d2_cal": dm(c2), "d0_raw": dm(r0), "d2_raw": dm(r2)}
        res["reps"][str(b)] = {"platt": [float(a0), float(a2), float(ag)], "concepts": conc}
        json.dump(res, open(path + ".tmp", "w")); os.replace(path + ".tmp", path)
        if b % 20 == 0:
            cc = conc["color_variegation"]
            R.log(f"bridge {family} rep {b}: color d0 {cc['d0_cal']:+.2f} G {cc['G']:+.2f} pred M2 {cc['d0_cal'] - cc['G']:+.2f} "
                  f"obs M2 {cc['d2_cal']:+.2f}")


def summarize_bridge():
    old = json.load(open(os.path.join(R.RES, "vr22_pointwise_bridge.json.partial")))
    out = {}
    for fam in ("tabular", "image"):
        reps = {}
        for f in glob.glob(os.path.join(OUTD, f"bridge_{fam}_*.json")):
            reps.update(json.load(open(f))["reps"])
        if not reps:
            continue
        keys = sorted(reps, key=int)
        mx = 0.0
        for k in keys:
            o = old[fam][int(k)]["concepts"]
            for c in R.CONCEPTS:
                mx = max(mx, abs(o[c][0] - reps[k]["concepts"][c]["gap"]), abs(o[c][1] - reps[k]["concepts"][c]["G"]))
        fo = {"B": len(keys), "max_abs_diff_vs_vr22": mx, "concepts": {}}
        for c in R.CONCEPTS:
            a = {f: np.array([reps[k]["concepts"][c][f] for k in keys]) for f in ("gap", "G", "d0_cal", "d2_cal", "d0_raw", "d2_raw")}
            pred2 = a["d0_cal"] - a["G"]
            obs_rev = np.sign(a["d0_cal"]) != np.sign(a["d2_cal"])
            pred_rev = np.sign(a["d0_cal"]) != np.sign(pred2)
            q = lambda v: [float(np.median(v)), float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
            fo["concepts"][c] = {
                "pred_M2_cal": q(pred2), "obs_M2_cal": q(a["d2_cal"]), "obs_M0_cal": q(a["d0_cal"]),
                "gap_sign_agree": int(np.sum(np.sign(a["gap"]) == np.sign(a["G"]))),
                "M2_sign_correct": int(np.sum(np.sign(pred2) == np.sign(a["d2_cal"]))),
                "reversal_correct": int(np.sum(pred_rev == obs_rev)),
                "obs_reversals": int(obs_rev.sum()), "pred_reversals": int(pred_rev.sum()),
                "both_reversal": int(np.sum(pred_rev & obs_rev)),
                "raw_reversals": int(np.sum(np.sign(a["d0_raw"]) != np.sign(a["d2_raw"]))),
                "pred_M2_sign_of_median": float(np.sign(np.median(pred2)))}
        out[fam] = fo
        R.log(f"bridge {fam}: B={len(keys)} max diff vs vr22 {mx:.2e}; " +
              "; ".join(f"{c[:5]} M2 sign {v['M2_sign_correct']}/{len(keys)} rev {v['reversal_correct']}/{len(keys)}"
                        for c, v in fo["concepts"].items()))
    return out


# ----------------------------------------------------------------------------- matched
N_REP, N_MAL, N_BEN = 20, 178, 320


def run_matched():
    import gpu_setup  # noqa: F401
    import vl_models as M
    from vr12_claim_validation import features
    df, fold = R.load_isic()
    Y, S, F = df.Y.to_numpy(), df.S.to_numpy(), df.F.to_numpy()
    te = np.flatnonzero(fold == "test"); tr_all = np.flatnonzero(fold == "train"); va_all = np.flatnonzero(fold == "val")
    Tc = {c: R.SV.tertile(df, col).fillna(-1).to_numpy()[te] for c, col in R.CONCEPTS.items()}
    pools = {}
    for part, idx in (("train", tr_all), ("val", va_all)):
        pools[part] = {"mal": idx[Y[idx] == 1], "random": idx[Y[idx] == 0],
                       "tagged": idx[(Y[idx] == 0) & (F[idx] == 1) & (S[idx] == 0)], "biopsied": idx[(Y[idx] == 0) & (S[idx] == 1)]}
    nval_mal = int(round(0.8 * len(pools["val"]["mal"]))); nval_neg = int(round(0.8 * len(pools["val"]["biopsied"])))
    os.makedirs(OUTD, exist_ok=True)
    path = os.path.join(OUTD, "matched.json")
    res = json.load(open(path)) if os.path.exists(path) else {
        "design": {"n_rep": N_REP, "train_malignant": N_MAL, "train_negatives": N_BEN, "val_malignant": nval_mal,
                   "val_negatives": nval_neg, "pools_train": {k: int(len(v)) for k, v in pools["train"].items()},
                   "pools_val": {k: int(len(v)) for k, v in pools["val"].items()}}, "reps": {}}
    for kind, hid in (("tabular", 128), ("image", 256)):
        X = features(df, kind)
        for r in range(N_REP):
            key = f"{kind}|{r}"
            if key in res["reps"]:
                continue
            rng = np.random.default_rng(36_000 + r)          # same draws for both families
            mal_tr = rng.choice(pools["train"]["mal"], N_MAL, replace=False)
            mal_va = rng.choice(pools["val"]["mal"], nval_mal, replace=False)
            neg_va = {v: rng.choice(pools["val"][v], nval_neg, replace=False) for v in ("random", "biopsied")}
            neg_tr = {a: rng.choice(pools["train"][a], N_BEN, replace=False) for a in ("random", "tagged", "biopsied")}
            rr = {}
            for vsrc, nv in neg_va.items():
                for arm, nt in neg_tr.items():
                    sel = np.zeros(len(df), np.float32); sel[np.concatenate([mal_tr, nt, mal_va, nv])] = 1
                    arrs = dict(x=X, Y=Y.astype(np.float32), F=sel, S=sel, sigma=np.ones(len(df), np.float32),
                                L=np.ones(len(df), np.float32), U=np.ones(len(df), np.float32), m=np.zeros(len(df), np.float32))
                    mdl = M.train("erm_verified", arrs, tr_all, va_all, hid=hid, seed=r)
                    lg = R.logit(M.predict(mdl, X[te])["pD"])
                    rr[f"{arm}|{vsrc}"] = {c: float(lg[T == 1].mean() - lg[T == 0].mean()) for c, T in Tc.items()}
            res["reps"][key] = rr
            json.dump(res, open(path + ".tmp", "w")); os.replace(path + ".tmp", path)
            R.log(f"matched {kind} rep {r}: color " + " ".join(f"{k} {v['color_variegation']:+.2f}" for k, v in rr.items()))


def summarize_matched():
    path = os.path.join(OUTD, "matched.json")
    if not os.path.exists(path):
        return None
    res = json.load(open(path))
    out = {"design": res["design"], "families": {}}
    for kind in ("tabular", "image"):
        keys = [k for k in res["reps"] if k.startswith(kind + "|")]
        if len(keys) < N_REP:
            continue
        reps = [res["reps"][k] for k in sorted(keys, key=lambda s: int(s.split("|")[1]))]
        fo = {}
        for c in R.CONCEPTS:
            e = {}
            for cell in reps[0]:
                v = np.array([r[cell][c] for r in reps])
                e[cell] = {"mean": float(v.mean()), "q025": float(np.quantile(v, 0.025)), "q975": float(np.quantile(v, 0.975)),
                           "n_pos": int((v > 0).sum())}
            for vsrc in ("random", "biopsied"):
                for arm in ("tagged", "biopsied"):
                    d = np.array([r[f"{arm}|{vsrc}"][c] - r[f"random|{vsrc}"][c] for r in reps])
                    bs = np.random.default_rng(7).choice(d, (10_000, len(d))).mean(1)
                    e[f"effect_{arm}_vs_random|{vsrc}"] = {"mean": float(d.mean()), "ci": np.percentile(bs, [2.5, 97.5]).tolist(),
                                                           "n_neg": int((d < 0).sum()), "n_pos": int((d > 0).sum()),
                                                           "sign_change": int(np.sum((np.array([r[f'random|{vsrc}'][c] for r in reps]) > 0) &
                                                                                     (np.array([r[f'{arm}|{vsrc}'][c] for r in reps]) < 0)))}
            for arm in ("random", "tagged", "biopsied"):
                d = np.array([r[f"{arm}|biopsied"][c] - r[f"{arm}|random"][c] for r in reps])
                e[f"validation_effect|{arm}"] = {"mean": float(d.mean()), "n_neg": int((d < 0).sum())}
            fo[c] = e
        out["families"][kind] = fo
        R.log(f"matched {kind}: color " + "; ".join(f"{k} {v['mean']:+.2f} ({v['n_pos']}/20 pos)"
                                                     for k, v in fo["color_variegation"].items() if "|" in k and "effect" not in k
                                                     and "validation" not in k))
    return out


# ----------------------------------------------------------------------------- lighting
def lighting():
    df, fold = R.load_isic()
    heads = np.load(os.path.join(R.RES, "closing_heads.npz"))
    te = heads["test_idx"]
    pid = df[R.SV.GROUP].to_numpy()[te]
    light = df["tbp_tile_type"].to_numpy()[te]
    site = df["attribution"].to_numpy()[te]
    sites = sorted(df["attribution"].unique())
    site_no = {s: i + 1 for i, s in enumerate(sites)}             # alphabetical numbering, as in the supplementary site tables
    Y, S = df.Y.to_numpy(), df.S.to_numpy()
    cohort = {"white_by_site": {f"Site {site_no[s]}": int(((df.attribution == s) & (df.tbp_tile_type == "3D: white")).sum())
                                for s in sites},
              "xp_by_site": {f"Site {site_no[s]}": int(((df.attribution == s) & (df.tbp_tile_type == "3D: XP")).sum()) for s in sites},
              "verified_by_light": {lt: int(((df.tbp_tile_type == lt) & (df.S == 1)).sum()) for lt in ("3D: XP", "3D: white")},
              "malignant_by_light": {lt: int(((df.tbp_tile_type == lt) & (df.Y == 1)).sum()) for lt in ("3D: XP", "3D: white")},
              "patients_with_both": int((df.groupby(R.SV.GROUP)["tbp_tile_type"].nunique() > 1).sum())}
    lg = {(f, m): np.mean([heads[f"{f}_{m}_s{s}"] for s in range(3)], 0) for f in ("tabular", "image") for m in ("M0", "M2")}
    pops = {"all test": np.ones(len(te), bool), "cross-polarized": light == "3D: XP", "white light": light == "3D: white"}
    s5 = [s for s in sites if site_no[s] == 5][0]
    pops["Site 5, cross-polarized"] = (site == s5) & (light == "3D: XP")
    pops["Site 5, white light"] = (site == s5) & (light == "3D: white")
    rng = np.random.default_rng(36)
    out = {"cohort": cohort, "populations": {}}
    for nm, msk in pops.items():
        e = {}
        for c in PRIMARY:
            T = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()[te]
            k0, k1 = msk & (T == 0), msk & (T == 1)
            ent = {"lesions": [int(k0.sum()), int(k1.sum())], "patients": [int(len(np.unique(pid[k0]))), int(len(np.unique(pid[k1])))],
                   "malignant": [int(Y[te][k0].sum()), int(Y[te][k1].sum())], "verified": [int(S[te][k0].sum()), int(S[te][k1].sum())]}
            if k0.sum() >= 50 and k1.sum() >= 50:
                pats = np.unique(pid[msk]); pidx = {p: np.flatnonzero(msk & (pid == p)) for p in pats}
                boots = {fm: [] for fm in lg}
                for _ in range(2000):
                    ix = np.concatenate([pidx[p] for p in rng.choice(pats, len(pats))])
                    Tb = T[ix]
                    if (Tb == 0).sum() == 0 or (Tb == 1).sum() == 0:
                        continue
                    for fm, v in lg.items():
                        boots[fm].append(v[ix][Tb == 1].mean() - v[ix][Tb == 0].mean())
                for (f, m), v in lg.items():
                    bb = np.array(boots[(f, m)])
                    ent[f"{f}_{m}"] = [float(v[k1].mean() - v[k0].mean()), float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5))]
                for f in ("tabular", "image"):
                    b0, b2 = np.array(boots[(f, "M0")]), np.array(boots[(f, "M2")])
                    ent[f"{f}_opposite_share"] = float(np.mean(np.sign(b0) != np.sign(b2)))
            e[c] = ent
        out["populations"][nm] = e
        cc = e["color_variegation"]
        R.log(f"lighting {nm}: lesions {cc['lesions']} patients {cc['patients']} " +
              " ".join(f"{f}: {cc.get(f + '_M0', [None])[0]} / {cc.get(f + '_M2', [None])[0]}" for f in ("tabular", "image")))
    return out


# ----------------------------------------------------------------------------- tail
def tail():
    df, fold = R.load_isic()
    out = {}
    for fam in ("tabular", "image"):
        fs = sorted(glob.glob(os.path.join(OUTD, f"qhat_{fam}_s*.npz")))
        if len(fs) < 3:
            continue
        zs = [np.load(f) for f in fs]
        te = zs[0]["te"]
        Y = df.Y.to_numpy()[te]
        fo = {}
        for c in ("color_variegation", "size"):
            T = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()[te]
            ce = {}
            for e in EST:
                for t in (0, 1):
                    m = T == t
                    rows = []
                    Yt = Y[m]
                    for z in zs:
                        q = z[e][m]
                        lq = R.logit(np.clip(q, 1e-7, 1 - 1e-7))
                        tailm = q < 5e-4
                        lo = 1e-6 if e == "mlp_iso" else 1e-7
                        rows.append({"q_p001": float(np.quantile(q, 0.001)), "q_p01": float(np.quantile(q, 0.01)),
                                     "q_p05": float(np.quantile(q, 0.05)), "q_p50": float(np.quantile(q, 0.5)),
                                     "share_at_lower_clip": float(np.mean(q <= lo * 1.0001)),   # float32 storage puts the bound at 1e-6 ± 1.1e-13
                                     "share_below_5e-4": float(tailm.mean()), "mean_logit": float(lq.mean()),
                                     "tail_contribution": float(lq[tailm].sum() / m.sum()),
                                     "mean_inv_q": float(np.mean(1 / np.clip(q, 1e-7, None))),
                                     "expected": float(q.sum()), "expected_tail": float(q[tailm].sum()), "observed_tail": int(Yt[tailm].sum())})
                    ce[f"{e}|t{t}"] = {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
                    ce[f"{e}|t{t}"].update({"lesions": int((T == t).sum()), "observed": int(Y[T == t].sum())})
                ce[f"{e}|delta_q"] = ce[f"{e}|t1"]["mean_logit"] - ce[f"{e}|t0"]["mean_logit"]
                ce[f"{e}|delta_q_tail"] = ce[f"{e}|t1"]["tail_contribution"] - ce[f"{e}|t0"]["tail_contribution"]
            if fam == "tabular":                                   # isotonic lower bound: 1e-5, 1e-6 (fitted) and 1e-7
                for lo in (1e-5, 1e-6, 1e-7):
                    dq, inv = [], []
                    for z in zs:
                        q = np.where(z["mlp_iso"] <= 1e-6 * 1.0001, lo, np.maximum(z["mlp_iso"], lo))
                        lq = R.logit(np.clip(q, 1e-7, 1 - 1e-7))
                        dq.append(lq[T == 1].mean() - lq[T == 0].mean()); inv.append([np.mean(1 / q[T == t]) for t in (0, 1)])
                    ce[f"iso_lower_{lo:.0e}"] = {"delta_q": float(np.mean(dq)), "mean_inv_q": np.mean(inv, 0).tolist()}
            fo[c] = ce
        Yall = df.Y.to_numpy()[te]
        fo["logloss"] = {e: float(np.mean([np.mean(-(Yall * np.log(np.clip(z[e], 1e-7, 1 - 1e-7)) +
                                                     (1 - Yall) * np.log(1 - np.clip(z[e], 1e-7, 1 - 1e-7)))) for z in zs])) for e in EST}
        fo["iso_at_lower_all_test"] = float(np.mean([np.mean(z["mlp_iso"] <= (1e-6 if fam == "tabular" else 0) * 1.0001) for z in zs]))
        out[fam] = fo
        cc = fo["color_variegation"]
        R.log(f"tail {fam}: " + " ".join(f"{e} Δq {cc[e + '|delta_q']:+.2f} (tail {cc[e + '|delta_q_tail']:+.2f})" for e in EST))
    return out


def unclipped(t2):
    """At each plug-in point floor s, the lower-tertile lesions with q̂ ≥ s. Without the second branch, each makes p̄ = 1 and
    the unclipped lower endpoint −∞; clipping at 1 − 1e-7 caps its logit at 16.1. Reports their number per original fit and
    their contribution to the lower-stratum mean of logit p̄ (floor-only bound, clipped)."""
    df, _ = R.load_isic()
    out = {}
    for fam in ("tabular", "image"):
        fs = sorted(glob.glob(os.path.join(OUTD, f"qhat_{fam}_s*.npz")))
        if len(fs) < 3 or fam not in t2:
            continue
        zs = [np.load(f) for f in fs]
        te = zs[0]["te"]
        var = "common" if fam == "tabular" else "input"            # the σ̂ that Table 2 uses for this family
        fo = {}
        for c in ("color_variegation", "size"):
            m0 = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()[te] == 0
            for e in EST:
                sfl = t2[fam]["concepts"][c][f"{var}|{e}"]["point"]
                if sfl is None or sfl != sfl:
                    continue
                n_ge, contrib, qmax = [], [], []
                for z in zs:
                    q = z[e][m0]
                    U = np.clip(np.minimum(q / sfl, 1.0), 1e-7, 1 - 1e-7)
                    lg = np.log(U / (1 - U))
                    n_ge.append(int((q >= sfl).sum())); contrib.append(float(lg[q >= sfl].sum() / m0.sum())); qmax.append(float(q.max()))
                fo[f"{c}|{e}"] = {"floor": sfl, "n_q_ge_floor": n_ge, "contribution": contrib, "max_q_lower": qmax,
                                  "lower_lesions": int(m0.sum())}
        out[fam] = fo
    return out


def summarize():
    out = {"table2": summarize_table2(), "bridge": summarize_bridge(), "matched": summarize_matched(),
           "lighting": lighting(), "tail": tail()}
    out["unclipped"] = unclipped(out["table2"])
    df, _ = R.load_isic()
    out["fields"] = {"F": "lesion_id non-null", "S": "iddx_2 non-null", "Y": "target",
                     "F0S0": int(((df.F == 0) & (df.S == 0)).sum()), "F1S0": int(((df.F == 1) & (df.S == 0)).sum()),
                     "F0S1": int(((df.F == 0) & (df.S == 1)).sum()), "F1S1": int(((df.F == 1) & (df.S == 1)).sum())}
    R.save_json(out, "vr55_checks.json")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=["table2", "bridge", "matched", "lighting", "tail", "summarize"])
    ap.add_argument("--family"); ap.add_argument("--start", type=int, default=0); ap.add_argument("--end", type=int, default=1000)
    a = ap.parse_args()
    if a.part == "table2":
        run_table2(a.family, a.start, a.end)
    elif a.part == "bridge":
        run_bridge(a.family, a.start, a.end)
    elif a.part == "matched":
        run_matched()
    elif a.part == "lighting":
        print(json.dumps(lighting(), indent=1)[:4000])
    elif a.part == "tail":
        print(json.dumps(tail(), indent=1)[:4000])
    else:
        summarize()


if __name__ == "__main__":
    main()
