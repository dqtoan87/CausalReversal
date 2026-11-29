#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR54 — Scope checks on stored inputs and predictions. No learner is retrained except M0 in part (e).

(a) dose     Strength of the designed selection dose. For each primary concept, on the recorded-negative training pool,
             the inclusion probability ρ_η = min{1, κ_η exp(η z_k)} with 320 expected draws (as vr46). Reported: the ratio of
             mean inclusion probability between the upper and lower outer tertile, against the observed benign ratio
             B_V = g₁/g₀ of clinical verification among recorded negatives (training pool and whole cohort).
(b) patient  Concentration of the lesion-weighted contrast on patients (test population): lesions per patient, share of
             lesions from the most-imaged patients, overall and in each outer tertile. Patient-weighted contrast from the
             stored test logits of the original fits (closing_heads.npz, mean of seeds 0 to 2): each patient with lesions
             in a tertile contributes the mean logit of those lesions with equal weight. Leave-one-patient-out range of the
             lesion-weighted contrast.
(c) balance  Balance achieved by the weights of the overlap analysis (vr40): within each outer tertile, the supported
             lesions are weighted toward the full tertile on the five concepts (logistic model, weights capped at the 99th
             percentile). Reported per σ̂ and threshold: largest absolute standardized mean difference over the five concepts
             before and after weighting, and the effective sample size. Same for the contrast balanced on the other four
             concepts (inverse-probability weights between the two tertiles).
(d) site     Fixed six-site mixture of the marginal analysis (vr47 part b, same resampling weights): per floor, the
             number of determined resamples (no site dropped), the joint count among them and over all 2,000 resamples, and
             a Monte Carlo distribution of the 95 percent threshold from 2,000 resamples of the stored resample indicators.
(e) branch   Plug-in bound for color variegation with Platt q̂ (M0 refitted with seeds 0 to 2, as vr48): share of lower-
             tertile test lesions where the second branch q̂ + 1 − σ̂ is active at floors 0.3 to 1.0, for the common σ̂ and the
             input-matched σ̂; point floors with σ̂ raised to q̂, with the input-matched σ̂, and with the q-only bound
             min{q̂/s, 1}; the identity ψ_L = Δ̂_q + log s − R₀(s) on the first branch, with R₀ at the floor.
(f) proxy    Spearman correlation of the five image concept proxies of vl0_embed.py with the total-body-photography
             measurements on ISIC-2024, and the number of images without a valid lesion mask (ISIC-2024 and PAD-UFES-20).
(g) replicates  For the primary three-seed bootstrap (vr19 and vr39, as vr43): mean of the refitted contrast T* over the 5,000
             replicates with its Monte Carlo standard error, and the share of replicates with T*_M0 > 0 and with T*_M2 < 0.
(h) duplicates  Test lesions whose learner-input vector also occurs in another test lesion of a different outer tertile.
Out -> Result/vr54_scope_checks.json
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

import vr_common as R

PRIMARY = ("color_variegation", "size", "lesion_skin_contrast")
FLOORS = np.round(np.arange(0.40, 1.0001, 0.01), 2)


def part_dose(df, fold):
    from vr26_dose_poisson import poisson_probs
    Y, S = df.Y.to_numpy(), df.S.to_numpy()
    neg = np.flatnonzero((fold == "train") & (Y == 0))
    out = {}
    for c in PRIMARY:
        col = R.CONCEPTS[c]
        z = ((df[col] - df[col].mean()) / df[col].std()).fillna(0.0).to_numpy()
        T = R.SV.tertile(df, col).fillna(-1).to_numpy()
        e, eu, capped = {}, {}, {}
        for eta in (-1.0, -0.5, 0.5, 1.0):
            w = np.exp(eta * z[neg])
            p, _ = poisson_probs(w, 320)
            e[str(eta)] = float(p[T[neg] == 1].mean() / p[T[neg] == 0].mean())
            eu[str(eta)] = float(w[T[neg] == 1].mean() / w[T[neg] == 0].mean())   # uncapped exponential weights
            capped[str(eta)] = float(np.mean(p >= 1.0)); capped[f"n_{eta}"] = int(np.sum(p >= 1.0))
            assert e[str(eta)] <= eu[str(eta)] + 1e-9 if eta > 0 else e[str(eta)] >= eu[str(eta)] - 1e-9
        bv = lambda m: float(S[m & (T == 1)].mean() / S[m & (T == 0)].mean())
        negm = Y == 0
        out[c] = {"inclusion_ratio": e, "uncapped_ratio": eu, "share_capped": capped,
                  "B_V_train": bv(negm & (fold == "train")), "B_V_cohort": bv(negm)}
        R.log(f"(a) {c}: inclusion ratio {e}; B_V train {out[c]['B_V_train']:.2f}, cohort {out[c]['B_V_cohort']:.2f}")
    return out


def part_patient(df, fold):
    heads = np.load(os.path.join(R.RES, "closing_heads.npz"))
    te = heads["test_idx"]
    pid = df[R.SV.GROUP].to_numpy()[te]
    pats, pc = np.unique(pid, return_inverse=True)
    n = np.bincount(pc)
    srt = np.sort(n)[::-1]
    out = {"n_patients": int(len(pats)), "n_lesions": int(len(te)),
           "lesions_per_patient": {"median": float(np.median(n)), "q1": float(np.quantile(n, 0.25)),
                                   "q3": float(np.quantile(n, 0.75)), "max": int(n.max())},
           "share_top10_patients": float(srt[:10].sum() / n.sum()),
           "share_top10pct_patients": float(srt[:int(np.ceil(0.1 * len(pats)))].sum() / n.sum()), "concepts": {}}
    v43 = json.load(open(os.path.join(R.RES, "vr43_three_seed_primary.json")))["families"]
    for c in PRIMARY:
        T = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()[te]
        e = {}
        for t in (0, 1):
            nt = np.bincount(pc[T == t], minlength=len(pats))
            st = np.sort(nt)[::-1]
            e[f"t{t}"] = {"patients": int((nt > 0).sum()), "share_top10_patients": float(st[:10].sum() / nt.sum())}
        for fam in ("tabular", "image"):
            for m in ("M0", "M2"):
                lg = np.mean([heads[f"{fam}_{m}_s{s}"] for s in range(3)], 0)
                les = float(lg[T == 1].mean() - lg[T == 0].mean())
                pm = []
                for t in (0, 1):
                    k = T == t
                    sm = np.bincount(pc[k], weights=lg[k], minlength=len(pats)); ct = np.bincount(pc[k], minlength=len(pats))
                    pm.append((sm[ct > 0] / ct[ct > 0]).mean())
                # leave one patient out, lesion-weighted
                s1 = np.bincount(pc[T == 1], weights=lg[T == 1], minlength=len(pats)); c1 = np.bincount(pc[T == 1], minlength=len(pats))
                s0 = np.bincount(pc[T == 0], weights=lg[T == 0], minlength=len(pats)); c0 = np.bincount(pc[T == 0], minlength=len(pats))
                loo = (s1.sum() - s1) / (c1.sum() - c1) - (s0.sum() - s0) / (c0.sum() - c0)
                ref = v43[fam]["concepts"][c]["d0_orig" if m == "M0" else "d2_orig"]
                e[f"{fam}|{m}"] = {"lesion_weighted": les, "table1_point": ref, "patient_weighted": float(pm[1] - pm[0]),
                                   "leave_one_patient_out": [float(loo.min()), float(loo.max())]}
        out["concepts"][c] = e
        R.log(f"(b) {c}: " + "; ".join(f"{k} les {v['lesion_weighted']:+.2f} (T1 {v['table1_point']:+.2f}) pat {v['patient_weighted']:+.2f} "
                                       f"LOO [{v['leave_one_patient_out'][0]:+.2f}, {v['leave_one_patient_out'][1]:+.2f}]"
                                       for k, v in e.items() if "|" in k))
    return out


def part_balance(df, fold):
    from sklearn.linear_model import LogisticRegression
    from vr40_support_composition import sigmas, transport_weights, QS
    S = df.S.to_numpy()
    heads = np.load(os.path.join(R.RES, "closing_heads.npz")); te = heads["test_idx"]
    sig = sigmas(df, fold)
    tr = np.flatnonzero(fold == "train"); trS = tr[S[tr] == 1]
    Zc = {c: ((df[col] - df[col].mean()) / df[col].std()).fillna(0.0).to_numpy()[te] for c, col in R.CONCEPTS.items()}
    Z5 = np.column_stack([Zc[c] for c in R.CONCEPTS])
    ess = lambda w: float(w.sum() ** 2 / (w ** 2).sum()) if w.sum() > 0 else 0.0
    out = {"transport": {}, "balanced": {}}
    for c in ("color_variegation", "size"):
        T = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()[te]
        m = (T == 0) | (T == 1); Tm, Zm = T[m], Z5[m]
        for nm, sg in sig.items():
            for q in QS:
                sup = (sg[te] >= float(np.quantile(sg[trS], q)))[m]
                w = transport_weights(Tm, Zm, sup, np.ones(len(Tm)))
                e = {}
                for t in (0, 1):
                    k = Tm == t
                    mu, sd = Zm[k].mean(0), Zm[k].std(0)
                    before = np.abs((Zm[k & sup].mean(0) - mu) / sd)
                    after = np.abs((np.average(Zm[k], axis=0, weights=w[k]) - mu) / sd)
                    e[f"t{t}"] = {"n_full": int(k.sum()), "n_supported": int((k & sup).sum()),
                                  "max_smd_before": float(before.max()), "max_smd_after": float(after.max()),
                                  "ess": ess(w[k])}
                out["transport"][f"{c}|{nm}|{q}"] = e
        others = np.column_stack([Zc[o] for o in R.CONCEPTS if o != c])[m]
        ev = LogisticRegression(C=1.0, max_iter=500).fit(others, Tm).predict_proba(others)[:, 1]
        ev = np.clip(ev, 1e-3, 1 - 1e-3); wp = np.where(Tm == 1, 1 / ev, 1 / (1 - ev))
        pooled = np.sqrt((others[Tm == 1].var(0) + others[Tm == 0].var(0)) / 2)
        smd_b = np.abs(others[Tm == 1].mean(0) - others[Tm == 0].mean(0)) / pooled
        smd_a = np.abs(np.average(others[Tm == 1], axis=0, weights=wp[Tm == 1]) - np.average(others[Tm == 0], axis=0, weights=wp[Tm == 0])) / pooled
        out["balanced"][c] = {"max_smd_before": float(smd_b.max()), "max_smd_after": float(smd_a.max()),
                              "ess_t1": ess(wp[Tm == 1]), "ess_t0": ess(wp[Tm == 0]),
                              "n_t1": int((Tm == 1).sum()), "n_t0": int((Tm == 0).sum())}
        R.log(f"(c) {c}: balanced {out['balanced'][c]}; transport common 0.05 {out['transport'][f'{c}|nuisance|0.05']}")
    return out


def part_site(df):
    """Fixed six-site mixture: recompute the vr47 resamples and keep the per-resample statistics."""
    import vr47_counts_audit as V47
    rng = np.random.default_rng(47)
    Y, S = df.Y.to_numpy().astype(float), df.S.to_numpy().astype(float)
    site = df["attribution"].astype(str).to_numpy()
    sites = sorted(np.unique(site)); sidx = np.array([sites.index(x) for x in site])
    pid = df[R.SV.GROUP].to_numpy(); pats = np.unique(pid); pidx = {p: i for i, p in enumerate(pats)}
    pc = np.array([pidx[p] for p in pid])
    W = [np.ones(len(pats))] + [np.bincount(rng.integers(0, len(pats), len(pats)), minlength=len(pats)).astype(float) for _ in range(V47.B)]
    stored = json.load(open(os.path.join(R.RES, "vr47_counts_audit.json")))["site_common_weights"]
    out = {}
    mc = np.random.default_rng(540)
    for c in ("color_variegation", "size"):
        T = R.SV.tertile(df, R.CONCEPTS[c]).to_numpy()
        m = (T == 0) | (T == 1)
        sup = [g for g in range(len(sites)) if all((S * m * (sidx == g) * (T == t)).sum() > 0 for t in (0, 1))]
        wg = np.array([(m & (sidx == g)).sum() for g in range(len(sites))], float)
        rows = []
        for wp in W:
            wl = wp[pc] * m
            num = den = vn = vd = 0.0; dropped = 0
            for g in sup:
                k = sidx == g
                n1, n0 = (wl * k * (T == 1)).sum(), (wl * k * (T == 0)).sum()
                s1, s0 = (wl * k * (T == 1) * S).sum(), (wl * k * (T == 0) * S).sum()
                if min(n1, n0, s1, s0) == 0:
                    dropped += 1; continue
                num += wg[g] * (wl * k * (T == 1) * Y).sum() / n1; den += wg[g] * (wl * k * (T == 0) * Y).sum() / n0
                vn += wg[g] * (wl * k * (T == 1) * Y * S).sum() / s1; vd += wg[g] * (wl * k * (T == 0) * Y * S).sum() / s0
            rr = num / den if den > 0 else np.nan
            lrv = float(np.log(vn / vd)) if vn > 0 and vd > 0 else np.nan
            rows.append((rr, lrv, dropped))
        bs = np.array(rows[1:])
        det = np.isfinite(bs[:, 0]) & np.isfinite(bs[:, 1]) & (bs[:, 2] == 0)
        joint = lambda s: det & (bs[:, 0] * s > 1) & (bs[:, 1] < 0)
        counts = {f"{s:.2f}": {"determined": int(det.sum()), "joint": int(joint(s).sum())} for s in FLOORS}
        assert all(counts[k]["joint"] == stored[c]["joint_counts_fixed"].get(k, counts[k]["joint"]) for k in counts)
        J = np.array([joint(s) for s in FLOORS])                     # floors × resamples
        thr = []
        for _ in range(2000):
            i = mc.integers(0, J.shape[1], J.shape[1])
            fr = J[:, i].mean(1)
            ok = np.flatnonzero(fr >= 0.95)
            thr.append(float(FLOORS[ok[0]]) if len(ok) else np.nan)
        thr = np.array(thr)
        first = next((float(FLOORS[j]) for j in range(len(FLOORS)) if J[j].mean() >= 0.95), None)
        maxdet = max(v["joint"] for v in counts.values())
        out[c] = {"B": int(len(bs)), "determined": int(det.sum()), "undetermined": int((~det).sum()),
                  "max_joint": int(maxdet), "max_joint_among_determined_share": float(maxdet / det.sum()),
                  "threshold": first, "mc_threshold_reached_share": float(np.mean(np.isfinite(thr))),
                  "mc_threshold_quantiles": (np.nanpercentile(thr, [2.5, 50, 97.5]).tolist() if np.isfinite(thr).any() else None),
                  "point_log_rr_verified_std": float(rows[0][1]), "counts": counts}
        R.log(f"(d) {c}: determined {det.sum()}, max joint {maxdet}, threshold {first}, MC reached "
              f"{np.mean(np.isfinite(thr)):.3f}, quantiles {out[c]['mc_threshold_quantiles']}")
    return out


def part_branch(df, fold):
    import gpu_setup  # noqa: F401
    import vl_models as M
    from vr19_primary_bootstrap import features, arrays, platt_fit
    from vr24_full_bootstrap import psiL_curve, tip
    from vr19_primary_bootstrap import S_FINE
    Y = df.Y.to_numpy()
    tr, va, te = (np.flatnonzero(fold == k) for k in ("train", "val", "test"))
    sig_tab = np.load(os.path.join(R.MISS_RES, "vl_nuisance.npz"))["sigma"][te]
    sig_in = np.load(os.path.join(R.RES, "vr40_sigma.npz"))
    T = R.SV.tertile(df, R.CONCEPTS["color_variegation"]).fillna(-1).to_numpy()[te]
    out = {}
    for fam, sk in (("tabular", "mlp_tab"), ("image", "mlp_img")):
        X, hid = features(df, fam); A = arrays(df, X); sg_in = sig_in[sk][te]
        qs = []
        for seed in range(3):
            m0 = M.train("erm_y", A, tr, va, hid=hid, seed=seed)
            pv, pt = M.predict(m0, X[va])["pD"], M.predict(m0, X[te])["pD"]
            a, b = platt_fit(R.logit(pv), Y[va]); qs.append(1 / (1 + np.exp(-(a * R.logit(pt) + b))))
        cur = lambda f: np.mean([psiL_curve(q, f(q), T) for q in qs], 0)
        curves = {"primary": cur(lambda q: sig_tab), "sigma_raised_to_q": cur(lambda q: np.maximum(sig_tab, q)),
                  "sigma_input": cur(lambda q: sg_in), "sigma_input_raised": cur(lambda q: np.maximum(sg_in, q)),
                  "q_only": cur(lambda q: q)}
        floors = {k: tip(v) for k, v in curves.items()}
        lq = [np.log(np.clip(q, 1e-7, 1 - 1e-7) / (1 - np.clip(q, 1e-7, 1 - 1e-7))) for q in qs]
        dq = float(np.mean([l[T == 1].mean() - l[T == 0].mean() for l in lq]))
        s0 = floors["primary"]
        psi_at = lambda s: float(np.interp(s, S_FINE, curves["primary"]))
        R0 = dq + float(np.log(s0)) - psi_at(s0)                  # ψ_L = Δ̂_q + log s − R₀(s), read off the exact curve
        branch = {}
        for s in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.82, 0.9, 1.0):
            branch[f"{s:.2f}"] = {nm: float(np.mean([np.mean((q + 1 - sg < q / s)[T == 0]) for q in qs]))
                                  for nm, sg in (("sigma_common", sig_tab), ("sigma_input", sg_in))}
        out[fam] = {"floors": floors, "delta_q_hat": dq, "exp_minus_delta_q": float(np.exp(-dq)), "R0_at_floor": R0,
                    "psi_L_at_exp_minus_delta_q": psi_at(float(np.exp(-dq))), "psi_L_at_floor": psi_at(s0),
                    "second_branch_share_lower": branch,
                    "q_gt_sigma_common": float(np.mean([np.mean(q > sig_tab) for q in qs])),
                    "q_gt_sigma_input": float(np.mean([np.mean(q > sg_in) for q in qs]))}
        R.log(f"(e) {fam}: floors {floors}; Δq {dq:.3f}, exp(−Δq) {np.exp(-dq):.3f}, R0 {R0:.4f}; branch {branch}")
    return out


def part_proxy(df):
    from scipy.stats import spearmanr
    z = np.load(os.path.join(R.EMB, "isic2024.npz")); names = [str(x) for x in z["concept_names"]]; C = z["concepts"]
    assert [str(i) for i in z["ids"]] == df["isic_id"].astype(str).tolist()
    m = {"size": "size", "color_var": "color_variegation", "contrast": "lesion_skin_contrast", "asym": "asymmetry",
         "border": "border_irregularity"}
    out = {}
    for k, c in m.items():
        x = C[:, names.index(k)].astype(float); y = df[R.CONCEPTS[c]].to_numpy(float); ok = np.isfinite(x) & np.isfinite(y)
        out[k] = {"tbp_concept": c, "spearman": float(spearmanr(x[ok], y[ok]).correlation), "n": int(ok.sum()),
                  "mask_failures": int((~np.isfinite(x)).sum())}
    zp = np.load(os.path.join(R.EMB, "padufes.npz"))
    out["padufes_mask_failures"] = int(np.isnan(zp["concepts"]).any(1).sum()); out["padufes_images"] = int(len(zp["ids"]))
    R.log(f"(f) {out}")
    return out


def part_replicates():
    from vr43_three_seed_primary import load, EXTRA
    out = {}
    for fam in ("tabular", "image"):
        v19, ex, bs = load(fam)
        for c in R.CONCEPTS:
            d0 = np.array([np.mean([v19[b][c][0]] + [ex[f"{b}|{o}"][c]["d0"] for o in EXTRA]) for b in bs])
            d2 = np.array([np.mean([v19[b][c][1]] + [ex[f"{b}|{o}"][c]["d2"] for o in EXTRA]) for b in bs])
            out[f"{fam}|{c}"] = {"B": int(len(bs)), "mean_d0": float(d0.mean()), "mc_se_d0": float(d0.std(ddof=1) / np.sqrt(len(bs))),
                                 "mean_d2": float(d2.mean()), "mc_se_d2": float(d2.std(ddof=1) / np.sqrt(len(bs))),
                                 "share_d0_pos": float(np.mean(d0 > 0)), "share_d2_neg": float(np.mean(d2 < 0))}
            R.log(f"(g) {fam} {c}: {out[f'{fam}|{c}']}")
    return out


def part_duplicates(df, fold):
    from vr19_primary_bootstrap import features
    te = np.flatnonzero(fold == "test")
    out = {}
    for fam in ("tabular", "image"):
        X, _ = features(df, fam)
        Xt = np.ascontiguousarray(np.asarray(X[te], dtype=np.float32))
        keys = Xt.view(np.dtype((np.void, Xt.dtype.itemsize * Xt.shape[1]))).ravel()
        _, inv, cnt = np.unique(keys, return_inverse=True, return_counts=True)
        e = {"n_test": int(len(te)), "lesions_in_duplicate_groups": int(np.sum(cnt[inv] > 1))}
        for c in R.CONCEPTS:
            T = R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy()[te]
            bad = 0
            for g in np.flatnonzero(cnt > 1):
                tt = set(T[inv == g]) & {0, 1}
                bad += int(len(tt) > 1)
            e[c] = bad
        out[fam] = e
        R.log(f"(h) {fam}: {e}")
    return out


def main():
    df, fold = R.load_isic()
    path = os.path.join(R.RES, "vr54_scope_checks.json")
    out = json.load(open(path)) if os.path.exists(path) else {}
    parts = sys.argv[1:] or ["dose", "patient", "balance", "site", "branch", "proxy", "replicates", "duplicates"]
    fn = {"dose": lambda: part_dose(df, fold), "patient": lambda: part_patient(df, fold),
          "balance": lambda: part_balance(df, fold), "site": lambda: part_site(df), "branch": lambda: part_branch(df, fold), "proxy": lambda: part_proxy(df), "replicates": part_replicates,
          "duplicates": lambda: part_duplicates(df, fold)}
    for p in parts:
        out[p] = fn[p]()
        R.save_json(out, "vr54_scope_checks.json")


if __name__ == "__main__":
    main()
