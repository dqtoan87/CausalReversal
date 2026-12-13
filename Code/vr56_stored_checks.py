#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR56 — Post-inspection checks computed from stored outputs only (no refitting, no GPU).

  bridge   Same-replicate prediction of the calibrated M2 sign (Result/vr55/bridge_*.json, 50 replicates per family).
           Compares the offset rule sign(Δ̂_M0 − Ĝ_k) with two simple rules on the SAME replicates:
           sign(−Ĝ_k) (gap direction only) and sign(Δ̂_M0) (no offset), and reports the share of the majority M2 sign in
           each cell. Results are split by whether the calibrated M0 and M2 contrasts have opposite signs (observed
           reversal), crossed with whether sign(Δ̂_M0 − Ĝ_k) differs from sign(Δ̂_M0) (predicted reversal): fields rev_*.
           Signs are compared strictly; min_abs_* in "total" show that no contrast is zero.
  table2   Replicate-level comparison of the three σ̂ versions of Result/vr55/table2_*.json at the grid floor s = 0.8:
           indicator of a positive clipped plug-in lower endpoint and the joint event {ψ̂_L(0.8) > 0, Δ̂_M2 < 0}; monotonicity of every
           stored curve; where the curves of the versions differ most.
  matched  Size-matched control with a shared validation set (Result/vr55/matched.json). Within a replicate the malignant
           training draw, the training negatives of each arm, the malignant validation draw and the seed are shared by the two
           validation sources (vr55_checks.run_matched), so the change of the training-source effect between validation
           sources is a paired quantity. Percentile bootstrap over the 20 replicates, 10,000 resamples.

  python3 vr56_stored_checks.py            -> Result/vr56_stored_checks.json
"""
from __future__ import annotations

import glob
import json
import os

import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "Result")
D55 = os.path.join(RES, "vr55")
CONCEPTS = ["color_variegation", "size", "lesion_skin_contrast", "asymmetry", "border_irregularity"]
PRIMARY = CONCEPTS[:3]
EST = ("mlp_platt", "mlp_iso", "gbm_platt")
S_FINE = np.round(np.arange(0.01, 1.0001, 0.01), 2)
I08 = int(np.flatnonzero(np.isclose(S_FINE, 0.8))[0])


def tip(curve):
    pos = np.flatnonzero(np.asarray(curve) > 0)
    return float(S_FINE[pos[0]]) if len(pos) else np.nan


def load_reps(pattern):
    reps = {}
    for f in sorted(glob.glob(os.path.join(D55, pattern))):
        reps.update(json.load(open(f))["reps"])
    return reps


# ----------------------------------------------------------------------------- bridge
def bridge():
    out, tot = {}, {}
    for fam in ("tabular", "image"):
        reps = load_reps(f"bridge_{fam}_*.json")
        keys = sorted(reps, key=int)
        fo = {"B": len(keys), "concepts": {}}
        for c in CONCEPTS:
            a = {f: np.array([reps[k]["concepts"][c][f] for k in keys]) for f in ("gap", "G", "d0_cal", "d2_cal")}
            pred = a["d0_cal"] - a["G"]
            s2 = np.sign(a["d2_cal"])
            r_off = np.sign(pred) == s2
            r_negG = np.sign(-a["G"]) == s2
            r_m0 = np.sign(a["d0_cal"]) == s2
            opp = ~r_m0                                     # calibrated M0 and M2 of opposite sign
            prev = np.sign(pred) != np.sign(a["d0_cal"])    # reversal predicted by the offset rule
            miss = np.flatnonzero(~r_off)
            e = {"n": len(keys),
                 "M2_majority": int(max((s2 > 0).sum(), (s2 < 0).sum())),
                 "gap_sign_agree": int(np.sum(np.sign(a["gap"]) == np.sign(a["G"]))),
                 "offset_rule": int(r_off.sum()), "minus_G_rule": int(r_negG.sum()), "M0_sign_rule": int(r_m0.sum()),
                 "opposite": int(opp.sum()), "offset_rule_opposite": int(r_off[opp].sum()),
                 "minus_G_rule_opposite": int(r_negG[opp].sum()),
                 "same": int((~opp).sum()), "offset_rule_same": int(r_off[~opp].sum()),
                 "minus_G_rule_same": int(r_negG[~opp].sum()),
                 # observed reversal (sign of M0 ≠ sign of M2) against predicted reversal (sign of M0 ≠ sign of Δ̂_M0 − Ĝ_k)
                 "rev_both": int((opp & prev).sum()), "rev_observed_only": int((opp & ~prev).sum()),
                 "rev_neither": int((~opp & ~prev).sum()), "rev_predicted_only": int((~opp & prev).sum()),
                 "mean_pred_minus_obs_M2": float(np.mean(pred - a["d2_cal"])),
                 "min_abs_obs_M0": float(np.min(np.abs(a["d0_cal"]))),
                 "min_abs_obs_M2": float(np.min(np.abs(a["d2_cal"]))), "min_abs_pred_M2": float(np.min(np.abs(pred))),
                 "misses": [{"rep": int(keys[i]), "pred_M2": float(pred[i]), "obs_M2": float(a["d2_cal"][i]),
                             "obs_M0": float(a["d0_cal"][i]), "G": float(a["G"][i])} for i in miss]}
            fo["concepts"][c] = e
            for k, v in e.items():
                if isinstance(v, int):
                    tot[k] = tot.get(k, 0) + v
        out[fam] = fo
    allmiss = [m for f in out.values() for e in f["concepts"].values() for m in e["misses"]]
    tot["miss_pred_M2_range"] = [min(m["pred_M2"] for m in allmiss), max(m["pred_M2"] for m in allmiss)] if allmiss else None
    tot["miss_all_missed_reversal"] = all(np.sign(m["obs_M0"]) != np.sign(m["obs_M2"]) for m in allmiss)
    tot["miss_max_abs_pred_M2"] = max(abs(m["pred_M2"]) for m in allmiss) if allmiss else None
    for k in ("min_abs_obs_M0", "min_abs_obs_M2", "min_abs_pred_M2"):      # sign rule: strict, so no value may be zero
        tot[k] = min(e[k] for f in out.values() for e in f["concepts"].values())
    out["total"] = tot
    return out


# ----------------------------------------------------------------------------- table2
def table2():
    out = {}
    for fam in ("tabular", "image"):
        reps = load_reps(f"table2_{fam}_*.json")
        keys = sorted(reps, key=int)
        boots = [k for k in keys if int(k) >= 0]
        fo = {"original_fits": len(keys) - len(boots), "replicates": len(boots), "by_estimator": {}}
        nonmono, hi = 0, 0.0
        for e in EST:
            ent = {"cases": 0, "pos08_same": 0, "joint08_same": 0, "tip_same": 0,
                   "pos08_common": 0, "joint08_common": 0, "max_abs_diff": {}, "argmax_floor": {}}
            for v in ("input", "floor"):
                ent["max_abs_diff"][v] = 0.0
                ent["argmax_floor"][v] = None
            for k in keys:
                for c in PRIMARY:
                    r = reps[k]["concepts"][c]
                    cur = {v: np.array(r[f"psiL_{v}_{e}"]) for v in ("common", "input", "floor")}
                    for cv in cur.values():
                        nonmono += int(np.any(np.diff(cv) < -1e-9))
                    pos = {v: bool(cv[I08] > 0) for v, cv in cur.items()}
                    joint = {v: p and r["d2"] < 0 for v, p in pos.items()}
                    tips = {v: tip(cv) for v, cv in cur.items()}
                    ent["cases"] += 1
                    ent["pos08_same"] += int(len(set(pos.values())) == 1)
                    ent["joint08_same"] += int(len(set(joint.values())) == 1)
                    ent["tip_same"] += int(all((tips[v] == tips["common"]) or (np.isnan(tips[v]) and np.isnan(tips["common"]))
                                               for v in tips))
                    if int(k) >= 0:
                        ent["pos08_common"] += int(pos["common"])
                        ent["joint08_common"] += int(joint["common"])
                    for v in ("input", "floor"):
                        d = np.abs(cur[v] - cur["common"])
                        hi = max(hi, float(d[S_FINE >= 0.2].max()))
                        if d.max() > ent["max_abs_diff"][v]:
                            ent["max_abs_diff"][v] = float(d.max())
                            ent["argmax_floor"][v] = float(S_FINE[int(np.argmax(d))])
            fo["by_estimator"][e] = ent
        fo["nonmonotone_curves"] = nonmono
        fo["max_abs_diff_from_0.2"] = hi                    # largest difference from the common σ̂ at floors ≥ 0.2
        out[fam] = fo
    return out


# ----------------------------------------------------------------------------- matched
def matched():
    res = json.load(open(os.path.join(D55, "matched.json")))
    out = {"design": res["design"], "families": {}}
    rng = np.random.default_rng(56)
    for fam in ("tabular", "image"):
        keys = sorted([k for k in res["reps"] if k.startswith(fam + "|")], key=lambda s: int(s.split("|")[1]))
        reps = [res["reps"][k] for k in keys]
        idx = rng.integers(0, len(reps), (10_000, len(reps)))
        fo = {}
        for c in CONCEPTS:
            eff = {v: np.array([r[f"biopsied|{v}"][c] - r[f"random|{v}"][c] for r in reps]) for v in ("random", "biopsied")}
            inter = eff["biopsied"] - eff["random"]          # paired: same training draws and seed in both sources
            val_rand_arm = np.array([r["random|biopsied"][c] - r["random|random"][c] for r in reps])
            fo[c] = {"effect_random_val": float(eff["random"].mean()), "effect_biopsied_val": float(eff["biopsied"].mean()),
                     "difference": float(inter.mean()), "difference_ci": np.percentile(inter[idx].mean(1), [2.5, 97.5]).tolist(),
                     "difference_n_pos": int((inter > 0).sum()),
                     "validation_effect_random_arm": float(val_rand_arm.mean()),
                     "validation_effect_random_arm_ci": np.percentile(val_rand_arm[idx].mean(1), [2.5, 97.5]).tolist()}
        out["families"][fam] = fo
    return out


if __name__ == "__main__":
    out = {"bridge": bridge(), "table2": table2(), "matched": matched()}
    path = os.path.join(RES, "vr56_stored_checks.json")
    json.dump(out, open(path + ".tmp", "w"), indent=1)
    os.replace(path + ".tmp", path)
    t = out["bridge"]["total"]
    print(f"bridge: offset {t['offset_rule']}/500, -G {t['minus_G_rule']}/500, M0 sign {t['M0_sign_rule']}/500, "
          f"majority {t['M2_majority']}/500; opposite {t['opposite']}: offset {t['offset_rule_opposite']}, -G "
          f"{t['minus_G_rule_opposite']}; same {t['same']}: offset {t['offset_rule_same']}, -G {t['minus_G_rule_same']}; "
          f"misses pred M2 {t['miss_pred_M2_range']}, all missed reversals {t['miss_all_missed_reversal']}")
    for fam, fo in out["table2"].items():
        print(f"table2 {fam}: originals {fo['original_fits']} replicates {fo['replicates']} nonmonotone {fo['nonmonotone_curves']} "
              f"max diff from 0.2 {fo['max_abs_diff_from_0.2']:.4f}")
        for e, ent in fo["by_estimator"].items():
            print(f"   {e}: cases {ent['cases']} tip same {ent['tip_same']} pos08 same {ent['pos08_same']} joint08 same "
                  f"{ent['joint08_same']} | pos08 common {ent['pos08_common']} joint08 common {ent['joint08_common']} | "
                  f"max diff {ent['max_abs_diff']} at {ent['argmax_floor']}")
    for fam, fo in out["matched"]["families"].items():
        for c, e in fo.items():
            print(f"matched {fam} {c[:12]:12s}: effect rv {e['effect_random_val']:+.2f} bv {e['effect_biopsied_val']:+.2f} "
                  f"diff {e['difference']:+.2f} [{e['difference_ci'][0]:+.2f}, {e['difference_ci'][1]:+.2f}] "
                  f"pos {e['difference_n_pos']}/20; val effect random arm {e['validation_effect_random_arm']:+.2f} "
                  f"[{e['validation_effect_random_arm_ci'][0]:+.2f}, {e['validation_effect_random_arm_ci'][1]:+.2f}]")
    print("wrote", path)
