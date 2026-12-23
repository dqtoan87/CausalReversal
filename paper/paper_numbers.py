#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Numbers and tables of the main text, read from the stored JSON outputs. The prose lives in paper_src.md and refers to
a value by {{V:key}}, to a table by {{TABLE:key}} and to a supplementary table by {{T:key}}. check_claims() asserts the
qualitative statements of the text against the same outputs, so a changed result stops the build."""
import glob
import json
import math
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(HERE), "Result")
CL = {"color_variegation": "Color variegation", "size": "Size", "lesion_skin_contrast": "Lesion-skin contrast",
      "asymmetry": "Asymmetry", "border_irregularity": "Border irregularity"}
PRIMARY = ["color_variegation", "size", "lesion_skin_contrast"]
SECONDARY = ["asymmetry", "border_irregularity"]
FAMS = ("tabular", "image")
EST = ("mlp_platt", "mlp_iso", "gbm_platt")
EST_LAB = {"mlp_platt": "perceptron, Platt", "mlp_iso": "perceptron, isotonic", "gbm_platt": "gradient boosting, Platt"}
CO, SI, LS = PRIMARY
WORD = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine"}
_cache = {}


def J(n):
    if n not in _cache:
        with open(os.path.join(RES, n)) as fh:
            _cache[n] = json.load(fh)
    return _cache[n]


def s(x, d=2):
    return f"{x:+.{d}f}".replace("-", "−")


def u(x, d=2):
    return f"{x:.{d}f}".replace("-", "−")


def ci(a, d=2):
    return f"[{u(a[0], d)}, {u(a[1], d)}]"


def floor_(x):
    return "none" if x is None or x != x else u(x)


# ------------------------------------------------------------------ stored outputs
def prim(f, c):
    return J("vr43_three_seed_primary.json")["families"][f]["concepts"][c]


def allsplits(f, c):
    return J("vr47_counts_audit.json")["allsplits_mc"][f][c]


def restricted(f, c):
    d = J("vr61_export_rule.json")["families"][f]
    assert d["B"] == 1000
    return d["concepts"][c]


def dose(f, c, k, n=320):
    return J("vr60_stored_checks.json")["dose"][f"{f}|{c}|{n}"][k]


def pair(f, c):
    """Observed effect and the two predictions for the dose pair 0 to 1 (vr63)."""
    e = J("vr63_stored_checks.json")["dose_pairs"]["cells"][f"{f}|{c}"][2]
    assert e["pair"] == [0.0, 1.0]
    return e


def v30_mean_curves():
    """Seed-averaged curve of the lower endpoint of color variegation over the grid of floors, original fits of vr30/."""
    out = {}
    for f in FAMS:
        orig = {}
        for p in glob.glob(os.path.join(RES, "vr30", f"{f}_*.json")):
            with open(p) as fh:
                for r, v in json.load(fh)["reps"].items():
                    if int(r) < 0:
                        orig[r] = v["concepts"][CO]
        assert sorted(orig) == ["-1", "-2", "-3"]
        out[f] = {k: np.mean([o[f"psiL_{k}"] for o in orig.values()], 0) for k in EST}
    return out


def delta_q_vr30():
    """Contrast of mean logit q̂ of the fits of vr30/: the curve at a floor of one, where the upper bound equals q̂."""
    grid, v30, cv = J("vr30_q_bootstrap.json")["grid"], J("vr30_q_bootstrap.json")["families"], v30_mean_curves()
    d38 = J("vr38_logit_tail.json")["families"]; out = {}
    assert len(grid) == 100 and grid[-1] == 1.0
    for f in FAMS:
        out[f] = {}
        for k in EST:
            first = next((g for g, x in zip(grid, cv[f][k]) if x > 0), None)
            assert floor_(first) == floor_(v30[f]["concepts"][CO][k]["point"])
            assert abs(cv[f][k][-1] - d38[f][k]["contrast_logit"]) < 1e-4
            out[f][k] = float(cv[f][k][-1])
    return out


def psi_cell(f, c, k):
    """Table 2: tabular rows from vr30 (both branches, σ̂ on the tabular input), image rows from vr59 (floor-only bound)."""
    if f == "tabular":
        e = dict(J("vr30_q_bootstrap.json")["families"][f]["concepts"][c][k])
        if c == CO:
            e["delta_q"] = delta_q_vr30()[f][k]
        return e
    d = J("vr59_image_bounds.json")
    assert d["B"] == 1000 and d["bound"] == "min{q/s, 1}"
    return d["concepts"][c][k]


def logloss(f, k):
    d = J("vr30_q_bootstrap.json")["families"][f] if f == "tabular" else J("vr59_image_bounds.json")
    return d["diagnostics"][k]["logloss"]


# ------------------------------------------------------------------ tables
def label(sep, rep):
    return ("yes" if sep else "no") + ("" if rep >= 0.95 else ", unresolved")


def labels(f, c):
    """Separation at 0.42 and 99.58 percent: validation fixed; all splits resampled; all splits, lesions of at least 2.5 mm."""
    a, b, r = prim(f, c), allsplits(f, c), restricted(f, c)
    e = J("vr63_stored_checks.json")["endpoints"]["full"][f][c]
    assert (b["label"] == "Bonferroni") == e["separated"] and np.allclose(b["d0_bonf"], e["M0"])
    return (label(a["robust_bonf"], a["label_stability"]), label(b["label"] == "Bonferroni", b["reproduced"]),
            label(r["sep_bonf"], r["mc_reproduce_bonf"]))


def t_primary():
    out = ["| Concept, features | Δ_M0 [0.42, 99.58%] | Δ_M2 [0.42, 99.58%] | Δ_M0 − Δ_M2 [0.42, 99.58%] | Refits with opposite signs, of 5,000 | "
           "Separated, validation fixed | Separated, all splits resampled | Separated, all splits, lesions ≥ 2.5 mm |",
           "| --- | --- | --- | --- | ---: | --- | --- | --- |"]
    rc = J("vr60_stored_checks.json")["refit_center"]
    for f in FAMS:
        assert rc[f]["B"] == 5000
        for c in PRIMARY:
            e = prim(f, c); a, b, r = labels(f, c); g = rc[f][c]
            assert abs(g["M0"]["point"] - e["d0_orig"]) < 1e-9 and abs(g["M2"]["point"] - e["d2_orig"]) < 1e-9
            out.append(f"| {CL[c]}, {f} | {s(e['d0_orig'])} {ci(e['d0_ci_bonf'])} | {s(e['d2_orig'])} {ci(e['d2_ci_bonf'])} | "
                       f"{s(e['d0_orig'] - e['d2_orig'])} {ci(g['gap']['q_bonf'])} | {g['n_opposite']:,} | {a} | {b} | {r} |")
    return "\n".join(out)


def t_psi_est():
    out = ["| Features | Estimate of *q* | Δ̂_q | exp(−Δ̂_q) | Plug-in tipping floor *ŝ*∗ | Stability threshold *ŝ*₉₅ [Monte Carlo range] | "
           "Test log-loss |", "| --- | --- | ---: | ---: | ---: | --- | ---: |"]
    for f in FAMS:
        for k in EST:
            e = psi_cell(f, CO, k)
            lab = EST_LAB[k] + (", *q̂* ≥ 10⁻⁶" if k == "mlp_iso" else ", PCA-64" if (f, k) == ("image", "gbm_platt") else "")
            th = floor_(e["lcb_floor"]); r = e["lcb_floor_mc_range"]
            assert e["lcb_floor_mc_undefined"] == 0 or th == "none" or (f, k) == ("image", "gbm_platt")
            th += "" if th == "none" else f" [{u(r[0])}, " + ("none" if e["lcb_floor_mc_undefined"] > 0.025 else u(r[1])) + "]"
            out.append(f"| {f} | {lab} | {u(e['delta_q'])} | {np.exp(-e['delta_q']):.3f} | {floor_(e['point'])} | {th} | {logloss(f, k):.4f} |")
    return "\n".join(out)


TABLE = {"primary": t_primary, "psi_est": t_psi_est}


# ------------------------------------------------------------------ values
class Once(dict):
    """Values of the text by key; a key cannot be assigned twice, so that no number silently replaces another."""
    def __setitem__(self, k, x):
        assert k not in self, f"value key assigned twice: {k}"
        super().__setitem__(k, x)


def values():
    v = Once()
    v60, v61, v63, v64, v65 = (J(f"{n}.json") for n in ("vr60_stored_checks", "vr61_export_rule", "vr63_stored_checks", "vr64_stored_checks", "vr65_stored_checks"))
    cnt = J("vr61/counts.json"); full, big = v60["stages"]["cohort"], cnt["populations"]["at_least_2.5"]
    v["n_test"] = f"{J('vr54_scope_checks.json')['patient']['n_lesions']:,}"
    # primary comparisons
    for k, c in (("c", CO), ("s", SI)):
        e, r = prim("image", c), v60["refit_center"]["image"][c]
        v[f"i_{k}_M0"], v[f"i_{k}_M2"] = s(e["d0_orig"]), s(e["d2_orig"])
        v[f"i_{k}_lo30"] = s(allsplits("image", c)["d0_bonf"][0]); v[f"i_{k}_mean"] = s(r["M0"]["mean"])
    x = v60["refit_center"]["image"][SI]["M2"]["reflected"]; v["i_s_refl"] = f"[{u(x[0])}, {s(x[1])}]"
    w = J("vr9_closing.json")["families"]["head_image"]["concepts"][SI]["within_slope"]
    v["i_s_wp0"], v["i_s_wp2"] = s(w["M0"]), s(w["M2"])
    w = J("vr9_closing.json")["families"]["head_image"]["concepts"][SI]["slope"]; v["i_s_sl2"] = s(w["M2"])
    v["bi_opp"] = f"{v60['refit_center']['image']['border_irregularity']['n_opposite']:,}"; v["i_c_mc30"] = f"{round(100 * allsplits('image', CO)['reproduced'])}"
    v["gap_min"] = f"{min(v60['refit_center'][f][c]['gap']['n_sign_of_point'] for f in FAMS for c in CL):,}"
    v["t_c_mc"] = f"{round(100 * prim('tabular', CO)['label_stability'])}"
    # designed selection
    m = J("vr55_checks.json")["matched"]["families"]; vs = ("random", "biopsied")
    eff = [m[f][c][f"effect_biopsied_vs_random|{a}"]["mean"] for f in FAMS for c in (CO, SI) for a in vs]
    v["pool_min"], v["pool_max"] = u(min(eff)), u(max(eff))
    v["tag_s_neg"] = str(min(20 - m[f][SI][f"tagged|{a}"]["n_pos"] for f in FAMS for a in vs))
    ls = [m[f][LS][f"random|{a}"]["n_pos"] for f in FAMS for a in vs] + [round(20 * _arm(f, LS, "random")) for f in FAMS]
    v["lsc_min"], v["lsc_max"] = str(min(ls)), str(max(ls))
    for k, f in (("t", "tabular"), ("i", "image")):
        t = [dose(f, c, "tau(1,0)")["mean"] for c in PRIMARY]
        v[f"d01_{k}_min"], v[f"d01_{k}_max"] = u(min(t)), u(max(t))
    v["d01_hi"] = u(max(dose(f, c, "tau(1,0)")["ci"][1] for f in FAMS for c in PRIMARY))
    d54 = J("vr54_scope_checks.json")["dose"]
    for k, c in (("c", CO), ("s", SI)):
        v[f"bv_{k}"] = u(d54[c]["B_V_train"]); v[f"ir_{k}_05"] = u(d54[c]["inclusion_ratio"]["0.5"])
        v[f"ir_{k}_1"] = u(d54[c]["inclusion_ratio"]["1.0"], 0 if c == SI else 2)
    for k, f in (("t", "tabular"), ("i", "image")):
        v[f"s05_{k}"] = str(dose(f, SI, "tau(0.5,0)")["n_pos_to_neg"])
    v["cap_n"] = str(d54[SI]["share_capped"]["n_1.0"])
    v["c3000"] = str(dose("image", CO, "tau(1,-1)", 3000)["n_pos_to_neg"])
    # offset and count benchmark
    for k, f in (("t", "tabular"), ("i", "image")):
        b = v60["sign_benchmark"][f]; v[f"mae_{k}_G"], v[f"mae_{k}_B"] = u(b["mae_G"]["mean"]), u(b["mae_logB"]["mean"])
        p = J("vr22_pointwise_bridge.json")["families"][f]; v[f"slope_{k}"] = f"{u(p['pointwise_slope'])} {ci(p['pointwise_slope_ci'])}"
        q = pair(f, SI); v[f"dp_{k}_s_obs"], v[f"dp_{k}_s_off"] = u(q["observed"]), u(q["offset"])
        e = v64["closeness"][f]["without_size_0_to_1"]; v[f"cl_{k}_off"], v[f"cl_{k}_cnt"] = u(e["err_offset"]), u(e["err_count"])
    v["dp_s_cnt"] = u(pair("image", SI)["count"])
    v["cl_n"] = str(sum(v64["closeness"][f]["n_offset_closer"] for f in FAMS)); a = v64["aggregation"][SI][2]
    for k, g in (("te", "test"), ("tr", "train_pool")):
        v[f"ord_{k}"] = u(abs(a[g]["mean_of_log"] - a[g]["log_of_mean"]))
    for k, m in (("ml", "mean_of_log"), ("lm", "log_of_mean")):
        v[f"grp_{k}"] = u(abs(a["test"][m] - a["train_pool"][m]))
    for k, f in (("t", "tabular"), ("i", "image")):
        v[f"cl_{k}_w"] = WORD[v64["closeness"][f]["n_offset_closer"]]
    for k, e in v65["pools"].items():
        v[f"pl_{k}"] = u(100 * e["below_cut"] / e["lesions"], 1)
    v["bio_pat"] = str(v65["pools"]["biopsied"]["patients"]); assert v65["pools"]["biopsied"]["lesions"] == 400 and 320 * 320 / 400 == 256
    v["sign_min"] = str(_sign_min()); z = J("vr66_source_counts.json")["summary"]
    for k, f in (("t", "tabular"), ("i", "image")):
        e = z[f"{f}|primary|calibrated"]; v[f"src_{k}_o"], v[f"src_{k}_c"] = u(e["offset"]["mean_abs_err"]), u(e["count"]["mean_abs_err"])
    for w, a in (("c", "random"), ("b", "biopsied")):
        v[f"src_raw_{w}"] = WORD[12 - sum(z[f"{f}|primary|raw|{a}"]["offset_closer"] for f in FAMS)]
        for k, f in (("t", "tabular"), ("i", "image")):
            e = z[f"{f}|primary|raw|{a}"]; v[f"raw_{k}_{a[0]}_o"], v[f"raw_{k}_{a[0]}_c"] = u(e["offset"]["mean_abs_err"]), u(e["count"]["mean_abs_err"])
    # difference between the two inputs, tabular minus image features (vr68), and realized counts of the dose design
    z = J("vr68_family_contrast.json"); q = {"d": z["dose"]["total"], "c": z["dose_calibrated"]["total"], "g": z["gap"]["total"], "r": z["source"]["random"]["total"], "b": z["source"]["biopsied"]["total"]}
    for k, e in q.items():
        v[f"fam_{k}_o"], v[f"fam_{k}_z"] = u(e["mae_offset"]), u(e["mae_zero"])
    v["fam_d_n"], v["fam_c_n"], v["fam_g_q"] = WORD[q["d"]["offset_closer"]], WORD[q["c"]["offset_closer"]], ci(q["g"]["diff_q"])
    assert all(q[k]["mae_offset"] > q[k]["mae_zero"] for k in ("r", "b"))        # changed source: no difference is the closer prediction
    assert all(float(v[f"raw_t_{w}_o"]) > float(v[f"raw_t_{w}_c"]) for w in ("r", "b"))    # changed source, tabular: the offset is worse
    for k, f in (("t", "tabular"), ("i", "image")):
        v[f"cl_{k}_wc"] = WORD[z["dose_against_count"][f"{f}|calibrated"]["n_offset_closer"]]
    sl = {f: z["platt_slopes"][f"{f}|{SI}"]["1"] for f in FAMS}                 # calibrated scale at the strongest dose on size
    assert all(x["n_negative"] == 0 for k, e in z["platt_slopes"].items() for d, x in e.items() if (k.split("|")[1], d) != (SI, "1"))
    v["platt_neg"] = f"{sum(x['n_negative'] for x in sl.values())} of {sum(x['n'] for x in sl.values())}"
    lo = J("vr20_audit.json")["leave_one_site_out"]; order = sorted(lo["tabular"]); neg = [st for st in order if lo["image"][st][LS][0] < 0]
    assert sorted(lo["image"]) == order and [order.index(st) + 1 for st in neg] == [2, 6] and len({s(lo["image"][st][LS][0]) for st in neg}) == 1
    assert all(e[c][0] > 0 > e[c][1] for f in FAMS for e in lo[f].values() for c in (CO, SI)) and all(e[LS][0] > 0 for e in lo["tabular"].values())
    v["loso_ct"] = s(lo["image"][neg[0]][LS][0])
    n = [_counts46(f, c) for f in FAMS for c in PRIMARY]
    v["neg_lo"], v["neg_hi"] = str(min(min(x) for x in n)), str(max(max(x) for x in n)); v["bv_all_c"] = u(full[CO]["B_V"])
    # one-seed refits: validation fixed against all three splits resampled
    o1 = J("vr67_stored_checks.json")["one_seed"]
    for k, c in (("c", CO), ("s", SI)):
        e = o1[f"image|{c}"]; v[f"os_{k}_fix"], v[f"os_{k}_all"] = s(e["validation_fixed"]["M0_low"]), s(e["all_splits"]["M0_low"])
        b = [x["M0_low"] for x in e["blocks"]]; v[f"os_{k}_lo"], v[f"os_{k}_hi"] = s(min(b)), s(max(b))
    e = v64["same_fits"]["image"][CO]; v["gap_raw"], v["gap_cal"] = s(e["gap_raw"]), s(e["gap_calibrated"])
    for k, c in (("c", CO), ("s", SI), ("l", LS)):
        v[f"tag_{k}"], v[f"link_{k}"] = u(full[c]["ratio_tag"]), u(full[c]["ratio_link"])
    # restriction by the estimated propensity, learners fixed, σ̂ on each learner's own input
    o37 = J("vr37_overlap_sigma.json")
    for k, f, n in (("t", "tabular", "mlp_tab"), ("i", "image", "mlp_img")):
        for q in ("5", "10"):
            h = f"0.{q.zfill(2)}".rstrip("0"); v[f"own_{k}{q}"] = u(o37["contrasts"][f"{f}|{n}|{h}|{CO}"]["d0"])
            v[f"own_{k}{q}_n"] = str(round(100 * o37["thresholds"][f"{n}|{h}"]["retained"]))
    assert float(v["own_i10"].replace("−", "-")) == min(float(v[f"own_{k}{q}"].replace("−", "-")) for k in "ti" for q in ("5", "10")) and float(v["own_i5"].replace("−", "-")) == max(float(v[f"own_{k}{q}"].replace("−", "-")) for k in "ti" for q in ("5", "10"))
    assert int(v["own_t10_n"]) == min(int(v[f"own_{k}{q}_n"]) for k in "ti" for q in ("5", "10")) and int(v["own_i5_n"]) == max(int(v[f"own_{k}{q}_n"]) for k in "ti" for q in ("5", "10"))
    # restriction by diameter
    bl = cnt["below"]
    v["n_small"], v["small_linked"], v["small_mal"] = f"{bl['lesions']:,}", str(bl["linked"]), str(bl["malignant"])
    v["n_big"] = f"{big['lesions']:,}"
    for k, c in (("c", CO), ("s", SI)):
        e = restricted("image", c); v[f"r_i_{k}0"], v[f"r_i_{k}2"] = s(e["M0"]["point"]), s(e["M2"]["point"])
        z = v63["support"]["at_least_2.5"][c]; v[f"sup_{k}_n"], v[f"sup_{k}_p"] = (str(z[f"t0_y{y}"]["lesions"]) for y in (0, 1))
        e = v64["lower_tertile"][c]; v[f"sm_{k}"] = f"{e['n_lower_below']} of {e['n_lower']}"
    p = v65["protocols"]; v["pr_t0"], v["pr_t2"] = u(p["test_only"]["M0"]["max_abs"]), u(p["test_only"]["M2"]["max_abs"])
    v["pr_r0lo"], v["pr_r0hi"], v["pr_r2"] = u(p["refit"]["M0"]["min"]), u(p["refit"]["M0"]["max"]), u(p["refit"]["M2"]["max_abs"])
    lab = [labels(f, c) for f in FAMS for c in PRIMARY]
    v["n_sep30"], v["n_sep61"] = (WORD[sum(x[i] == "yes" for x in lab)] for i in (1, 2))
    v["m2_big"] = str(v63["support"]["at_least_2.5"]["all"]["lesions"])
    # PAD-UFES-20
    p = J("vr12_claim_validation.json")["pad_learner"]["families"]["image"]["color_var"]
    v["pad0"], v["pad2"] = (f"{s(p[k])} {ci(p[k + '_ci'])}" for k in ("M0", "M2"))
    # learner-scale disease target
    for k, f in (("t", "tabular"), ("i", "image")):
        a = {e: psi_cell(f, CO, e) for e in EST}; z = psi_cell(f, SI, "mlp_platt"); r = restricted(f, CO)["psi"]
        v[f"psi_{k}_pt"], v[f"psi_{k}_iso"], v[f"psi_{k}_gbm"] = (u(a[e]["point"]) for e in EST)
        v[f"psi_{k}_st"] = u(a["mlp_platt"]["lcb_floor"]); v[f"psi_{k}_s"] = u(z["point"]); v[f"psi_{k}_s_st"] = floor_(z["lcb_floor"])
        v[f"psi61_{k}_pt"], v[f"psi61_{k}_st"] = u(r["point_floor"]), u(r["stability"])
    r = {f: [psi_cell(f, CO, "mlp_platt")["support"][q]["point"] for q in ("0.01", "0.05", "0.1")] for f in FAMS}
    assert r["tabular"][0] == r["tabular"][0] and all(x != x for x in r["tabular"][1:]) and all(x > psi_cell("image", CO, "mlp_platt")["point"] for x in r["image"])
    v["psi_t_r1"], v["psi_i_r_min"] = u(r["tabular"][0]), u(min(r["image"]))
    t = J("vr55_checks.json")["tail"]["tabular"][CO]["mlp_platt|t0"]
    v["tail_share"], v["tail_ev"], v["tail_tot"] = str(round(100 * t["share_below_5e-4"])), u(t["expected_tail"], 1), u(t["expected"], 1)
    v["tail_part"], v["tail_mean"] = u(t["tail_contribution"]), u(t["mean_logit"])
    z = J("vr67_stored_checks.json")["semisynth"]["scenarios"]                # target, oracle set and endpoints on the clipped scale
    v["sim_null"], v["sim_neg"] = (str(z[x]["excludes_zero_oracle_contains"]) for x in ("null", "reversed"))
    v["sim_cov_pos"], v["sim_cov_null"], v["sim_cov_neg"] = (str(z[x]["covers"]) for x in ("aligned", "null", "reversed"))
    z = J("vr48_nuisance_audit.json")["families"]["tabular"]["s_star"]; v["iso_5"], v["iso_7"] = u(z["iso_1e-5"]), u(z["iso_1e-7"])
    assert u(z["iso_1e-6"]) == v["psi_t_iso"]
    v["iso_share"] = f"{100 * J('vr55_checks.json')['tail']['tabular']['iso_at_lower_all_test']:.1f}"
    # marginal association
    g = J("vr35_marginal_rr.json")["populations"]["cohort"][CO]; lo = bl["by_tertile"][CO]["0"]; rr = big[CO]["RR_Y"]
    v["rr_c"], v["lor_c"], v["rr_c_fl"] = u(g["rr_y"]), f"{u(g['log_or_verified'])} {ci(g['log_or_verified_ci95'])}", u(g["tipping"], 3)
    assert abs(g["tipping"] - 1 / g["rr_y"]) < 1e-12
    v["rr_c_th"] = u(_joint95(CO))
    v["low_all"], v["low_small"], v["low_big"] = str(lo["malignant_all"]), str(lo["malignant"]), str(lo["malignant_all"] - lo["malignant"])
    z = J("vr54_scope_checks.json")["site"]; v["site_c"], v["site_s"], v["site_s_th"] = f"{z[CO]['max_joint']:,}", f"{z[SI]['max_joint']:,}", u(z[SI]["threshold"])
    v["rr_big_c"], v["rr_big_c_fl"] = f"{u(rr['point'])} {ci(rr['ci'])}", u(1 / rr["point"], 3)
    lb = big[CO]["log_or_verified"]; v["lor_big_c"], v["rr_big_c_th"] = f"{u(lb['point'])} {ci(lb['ci'])}", u(big[CO]["threshold95"])
    assert float(v["rr_c_th"]) > g["tipping"] and big[CO]["threshold95"] > 1 / rr["point"]
    assert g["log_or_verified_ci95"][1] < 0 and big[CO]["log_or_verified"]["ci"][1] < 0 and g["rr_y"] > 1 and rr["point"] > 1
    # refit counts, sign rule within a replicate, sign of the designed contrast, label layers, tagged test lesions, set without a floor
    opp = [v60["refit_center"][f][c]["n_opposite"] for f in FAMS for c in PRIMARY]
    v["opp_lo"], v["opp_hi"] = f"{min(opp):,}", f"{max(opp):,}"
    b6 = J("vr56_stored_checks.json")["bridge"]; cells = [b6[f]["concepts"][c] for f in FAMS for c in CL]
    v["b48_n"], v["b48_hit"] = str(sum(e["n"] for e in cells)), str(sum(e["offset_rule"] for e in cells))
    v["b48_miss"] = str(sum(e["rev_observed_only"] for e in cells))
    assert sum(e["minus_G_rule"] for e in cells) == int(v["b48_n"]) and sum(e["rev_predicted_only"] for e in cells) == 0
    assert int(v["b48_n"]) - int(v["b48_hit"]) == int(v["b48_miss"]) and all(e["M2_majority"] == e["n"] == 50 for e in cells)
    e = dose("image", LS, "tau(1,0)"); v["ls_pn"], v["ls_neg0"] = str(e["n_pos_to_neg"]), WORD[20 - e["n_pos_at_reference"]]
    assert e["n_pos_to_neg"] == e["n_pos_at_reference"] and e["n_neg"] == 20
    v69 = J("vr69_stored_checks.json"); ds = v69["dose_sign"]; do, dc = ds["offset"], ds["count"]
    assert do["n_sign_matched"] == dc["n_sign_matched"] and do["n_cells"] == dc["n_cells"] and do["n_crossing"] == dc["n_crossing"]
    v["ds_n"], v["ds_off"], v["ds_cross"] = str(do["n_cells"]), str(do["n_sign_matched"]), WORD[do["n_crossing"]]
    v["ds_off_cross"], v["ds_cnt_false"] = WORD[do["n_crossing_predicted"]], WORD[dc["n_false_crossing"]]
    assert do["n_false_crossing"] == 0 and dc["n_crossing_predicted"] == dc["n_crossing"] and do["n_crossing"] - do["n_crossing_predicted"] == 2 == dc["n_false_crossing"]
    assert do["missed"] == ["image|color_variegation|0.5", "image|size|1"] and dc["missed"] == ["tabular|size|0.5", "image|size|0.5"]
    cell = lambda f, c, eta: next(r for r in ds["cells"][f"{f}|{c}"] if r["eta"] == eta)
    r = cell("image", SI, 1.0); v["ds_o1_p"], v["ds_o1_o"] = s(r["pred_offset"]), s(r["observed"])
    r = cell("image", CO, 0.5); v["ds_o2_p"], v["ds_o2_o"] = s(r["pred_offset"]), s(r["observed"])
    r = cell("tabular", SI, 0.5); v["ds_c1_p"], v["ds_c1_o"] = s(r["pred_count"]), s(r["observed"])
    ll = v69["label_layers"]["concepts"]
    for k, c in (("c", CO), ("s", SI), ("l", LS)):
        for a, name in (("all", "all"), ("tag", "tagged"), ("link", "linked")):
            v[f"ll_{k}_{a}"] = s(ll[c][name]["log_or"])
    assert all(ll[c]["all"]["ci95"][0] > 0 and ll[c]["linked"]["ci95"][1] < 0 for c in PRIMARY)
    assert all(ll[c]["tagged"]["ci95"][1] < 0 for c in (CO, LS)) and ll[SI]["tagged"]["ci95"][0] < 0 < ll[SI]["tagged"]["ci95"][1]
    o = J("vr16_mechanism.json")["overlap"]; fl = {f: o["families"][f]["flagged"] for f in FAMS}
    pc = lambda x: f"{100 * x:.1f}".rstrip("0").rstrip(".")
    v["tg_share"] = u(100 * o["fraction_retained"]["flagged"], 0)
    v["tg_t_c"], v["tg_t_l"] = s(fl["tabular"][CO]["M0"]), s(fl["tabular"][LS]["M0"])
    for k, f in (("t", "tabular"), ("i", "image")):
        v[f"tg_{k}_c_p"], v[f"tg_{k}_l_p"] = pc(fl[f][CO]["p_sign_differ"]), pc(fl[f][LS]["p_sign_differ"])
    assert all(fl["tabular"][c][m] < 0 for c in (CO, LS) for m in ("M0", "M2")) and fl["image"][CO]["M0"] > 0 > fl["image"][CO]["M2"]
    nf = v69["no_floor"]["cells"]
    for k, f in (("t", "tabular"), ("i", "image")):
        e = nf[f"{f}|{CO}|mlp_platt"]; v[f"nf_{k}"] = f"[{u(e['psiL'], 1)}, {u(e['psiU'], 1)}]"; v[f"nf_{k}_sh"] = u(100 * e["share_lower_bound_ge_0.99"], 1)
    assert all(e["psiL"] < -10 and e["psiU"] > 10 for e in nf.values())
    assert all(psi_cell(f, CO, e)["delta_q"] > 0 for f in FAMS for e in EST)                    # Table 2: every Δ̂_q positive
    # same-replicate sign of M2 by the count benchmark; fits behind the sign of the mean contrast at a designed dose
    v70 = J("vr70_stored_checks.json"); m2 = v70["m2_sign"]["total"]
    assert m2["n"] == int(v["b48_n"]) and m2["offset"]["sign_correct"] == int(v["b48_hit"]) and m2["offset"]["rev_observed_only"] == int(v["b48_miss"])
    v["m2c_hit"], v["m2c_miss"] = str(m2["count"]["sign_correct"]), WORD[m2["count"]["rev_observed_only"]]
    assert m2["count"]["rev_predicted_only"] == 0 == m2["offset"]["rev_predicted_only"] and m2["count"]["sign_correct"] > m2["offset"]["sign_correct"]
    dp = v70["dose_pairs"]; same = lambda x, y: (x > 0) == (y > 0)
    allc = [(f, c, r, cell(f, c, r["eta"])) for f in FAMS for c in PRIMARY for r in dp[f"{f}|{c}"]]; assert len(allc) == int(v["ds_n"])
    zero = [x for x in allc if x[2]["ci95"][0] < 0 < x[2]["ci95"][1]]; res = [x for x in allc if x not in zero]
    assert all(r["n_neg"] == 10 and r["eta"] == 0.5 for _, _, r, _ in zero) and all(r["n_neg"] != 10 for _, _, r, _ in res)
    v["ds_zero"], v["ds_res"] = WORD[len(zero)], str(len(res))
    hit = {k: sum(same(q[f"pred_{k}"], r["mean"]) for _, _, r, q in res) for k in ("offset", "count")}
    assert hit["offset"] == hit["count"] == len(res) - 1; v["ds_res_hit"] = str(hit["offset"])
    assert sum(not same(q["pred_offset"], r["mean"]) for _, _, r, q in zero) == 1 == sum(not same(q["pred_count"], r["mean"]) for _, _, r, q in zero)
    dcell = lambda f, c, eta: next(r for r in dp[f"{f}|{c}"] if r["eta"] == eta)
    v["ds_o1_neg"], v["ds_c1_neg"] = str(dcell("image", SI, 1.0)["n_neg"]), WORD[dcell("tabular", SI, 0.5)["n_neg"]]
    assert dcell("image", SI, 1.0)["n_neg"] == 20 and dcell("image", SI, 1.0)["ci95"][1] < 0 < dcell("tabular", SI, 0.5)["ci95"][0]
    nc = v70["no_floor_clip"]["cells"]
    for k, f in (("t", "tabular"), ("i", "image")):
        v[f"nf_{k}_clip"] = u(100 * nc[f"{f}|{CO}|mlp_platt"]["lower"]["share_clip_binds"], 1)
    # output scale of the observed gap (50 resamples per family); set without a floor with the bound capped at 0.99
    v71 = J("vr71_stored_checks.json"); gs = v71["gap_scale"]
    for k, f in (("t", "tabular"), ("i", "image")):
        for sc in ("raw", "cal"):
            v[f"gs_{k}_{sc}_o"], v[f"gs_{k}_{sc}_c"] = u(gs[f][sc]["mae_offset"]), u(gs[f][sc]["mae_count"])
        assert gs[f]["B"] == 50 and gs[f]["m2_sign_constant_in_every_cell"] and gs[f]["n_sign_minus_G"] == gs[f]["n_sign_minus_log_BV"] == 250
    v["gs_i_a0"], v["gs_i_a2"] = u(gs["image"]["platt_slope_median"]["M0"]), u(gs["image"]["platt_slope_median"]["M2"])
    gi, gt = gs["image"], gs["tabular"]
    assert gi["raw"]["mae_offset"] > gi["raw"]["mae_count"] and gi["cal"]["mae_offset"] < gi["cal"]["mae_count"]          # the order turns with the scale
    assert gt["raw"]["mae_offset"] > gt["raw"]["mae_count"] and gt["cal"]["mae_offset"] > gt["cal"]["mae_count"]
    cp = v71["no_floor_cap"]; assert cp["n_cap_contains_zero"] == cp["n"] == 18 and cp["cap"] == 0.99
    for k, f in (("t", "tabular"), ("i", "image")):
        e = cp["cells"][f"{f}|{CO}|mlp_platt"]; v[f"nf_{k}_cap"] = f"[{u(e['psiL_cap'], 1)}, {u(e['psiU_cap'], 1)}]"
        assert f"[{u(e['psiL'], 1)}, {u(e['psiU'], 1)}]" == v[f"nf_{k}"]
    # source of negatives: the paired effect by validation source, and the random arm of lesion-skin contrast by design
    md = J("vr56_stored_checks.json")["matched"]["families"]
    for k, f in (("t", "tabular"), ("i", "image")):
        for kc, c in (("c", CO), ("s", SI)):
            e = md[f][c]; assert e["difference"] > 0 and e["difference_ci"][0] > 0
            v[f"vd_{k}_{kc}"] = u(e["difference"]); v[f"vd_{k}_{kc}_ci"] = f"[{u(e['difference_ci'][0])}, {u(e['difference_ci'][1])}]"
    m55 = J("vr55_checks.json")["matched"]["families"]
    sh = [m55[f][LS][f"random|{a}"]["n_pos"] for f in FAMS for a in ("random", "biopsied")]
    own = {f: round(20 * _arm(f, LS, "random")) for f in FAMS}
    v["lsc_sh_min"], v["lsc_sh_max"], v["lsc_own_t"], v["lsc_own_i"] = str(min(sh)), str(max(sh)), str(own["tabular"]), str(own["image"])
    assert int(v["lsc_min"]) == min(sh + list(own.values())) and int(v["lsc_max"]) == max(sh + list(own.values())) and min(sh) > min(own.values())
    # reweighted M0 contrasts of color variegation among the retained test lesions (Tables S66 and S68)
    sp = J("vr40_support_composition.json")["support"]
    kk = {(f, n, q): sp[f"{f}|M0|{n}|{q}|{CO}"] for f in FAMS for n in ("mlp_tab", "mlp_img", "nuisance") for q in ("0.01", "0.05", "0.1")}
    flip = [x for x, e in kk.items() if (e["raw"] > 0) != (e["transported"] > 0)]
    v["rw_flip"], v["rw_n"] = WORD[len(flip)], str(len(kk)); assert len(flip) == 4 and len(kk) == 18 and all(x[1] != "mlp_img" for x in flip)
    own_in = [kk[f, n, q] for f, n in (("tabular", "mlp_tab"), ("image", "mlp_img")) for q in ("0.05", "0.1")]
    assert all(e["raw"] < 0 and e["transported"] < 0 and e["transported_ci"][1] < 0 for e in own_in)       # the four cells named in Section IV-D
    other = [kk[f, n, q] for f, n in (("tabular", "mlp_img"), ("image", "mlp_tab")) for q in ("0.01", "0.05", "0.1")]
    assert all(e["raw"] > 0 for e in other) and any(e["transported"] < 0 for e in other)                   # unweighted positive; not all after reweighting
    # plug-in tipping floor from the uncalibrated output of the same fits (Table S78)
    r25, r59 = J("vr25_psi_sensitivity.json")["families"]["tabular"][CO]["s_star"], J("vr59_image_points.json")["sensitivity"][CO]
    v["raw_t_pt"], v["raw_i_pt"] = u(r25["raw"]), u(r59["raw"])
    assert u(r25["platt"]) == v["psi_t_pt"] and u(r59["platt"]) == v["psi_i_pt"] and r59["raw"] < r59["platt"] - 0.3 and abs(r25["raw"] - r25["platt"]) < 0.02
    # what the records alone imply for the verification of malignant lesions; fitted risks above the cap of 0.99
    v72 = J("vr72_stored_checks.json"); fr = v72["floor_from_records"]
    for k, f in (("t", "tabular"), ("i", "image")):
        e = fr["cells"][f"{f}|{CO}|mlp_platt"]["lower"]; v[f"fr_{k}"] = u(100 * e["share_below_0.01"], 1); assert e["share_ge_point_floor"] < 0.001
    assert fr["summary"]["share_ge_point_floor_lower_max"] < 0.001 and fr["summary"]["share_below_0.01_lower_range"][0] > 0.98
    qa = v72["q_above_cap"]["summary"]
    assert qa["specifications_with_q_above_cap"] == 6 and qa["max_lesions_in_a_tertile"] == 3 and all(x.endswith("gbm_platt") for x in qa["specifications_with_q_above_cap_keys"])
    # set without a floor: the image gradient boosting saw 64 principal components only, so its three sets pair two inputs
    nfc = v69["no_floor"]["cells"]; mix = [x for x in nfc if x.startswith("image|") and x.endswith("|gbm_platt")]; same = [x for x in nfc if x not in mix]
    assert len(same) == 15 and len(mix) == 3 and all(nfc[x]["psiL"] < 0 < nfc[x]["psiU"] and cp["cells"][x]["cap_contains_zero"] for x in nfc)
    v["nf_same"], v["nf_mix"] = str(len(same)), WORD[len(mix)]
    pv = v72["prevalence"]; assert pv["n_recorded_positive"] == 393 and pv["n_lesions"] == 401059
    v["prev1"] = f"{100 * pv['positive_over_all']:.3f}"
    return v


def _counts46(f, c):
    with open(os.path.join(RES, "vr46", f"{f}_{c}_320.json")) as fh:
        d = json.load(fh)["reps"]
    assert len(d) == 20
    return [x for r in d.values() for x in r["n_neg"]]


def _sign_min():
    """Smallest number of the 200 joint resamples with the observed sign, over concepts, families and both predictions (vr60)."""
    return min(min(e["sign_logB"], e["sign_G"]) for f in FAMS for e in J("vr60_stored_checks.json")["sign_benchmark"][f]["concepts"].values())


def _fixed61(f, c):
    """Contrasts of the original learners on the test lesions of at least 2.5 mm (vr61, no refit)."""
    e = J("vr61_export_rule.json")["fixed"]["families"][f][c]
    return e["M0"]["point"], e["M2"]["point"]


def _arm(f, c, arm):
    """Share of positive replicates in the size-matched control with validation drawn per arm (vr12)."""
    return J("vr12_claim_validation.json")["size_matched"]["results"][f][arm][c]["frac_positive"]


def _sim(scenario, key):
    d = J("vr53_semisynth_target.json")["summary"]
    return sum(d[f"{g}|{f}|{scenario}"][key] for g in ("mlp", "gbm") for f in FAMS)


def _joint95(c):
    d = J("vr35_marginal_rr.json"); z = d["populations"]["cohort"][c]["joint_counts"]
    return min(float(k) for k, n in z.items() if n >= 0.95 * d["B"])


# ------------------------------------------------------------------ qualitative statements of the text
def check_claims():
    v60, v61, v63 = J("vr60_stored_checks.json"), J("vr61_export_rule.json"), J("vr63_stored_checks.json")
    cells = [(f, c) for f in FAMS for c in PRIMARY]; all10 = [(f, c) for f in FAMS for c in CL]
    # III-F: codings of indeterminate histopathology
    b51, pt51 = J("vr51_direct_indeterminate.json")["families"], J("vr51/points.json")
    for f, c in cells:
        a, b = b51[f]["concepts"][c]["clipped"], b51[f]["concepts"][c]["excluded"]
        assert a["bonf"] == b["bonf"] == prim(f, c)["robust_bonf"] and (a["reproduced"] < 0.95) == (b["reproduced"] < 0.95)
    assert all(pt51[f][k][c]["clip"] * pt51[f][k + "m"][c]["clip"] > 0 for f, c in all10 for k in ("M0", "M2"))
    # IV-A
    assert all(prim(f, c)["d0_orig"] * prim(f, c)["d2_orig"] < 0 for f, c in all10)
    assert J("vr43_three_seed_primary.json")["B"] == {"tabular": 5000, "image": 5000}
    lab = {x: labels(*x) for x in cells}
    assert [x for x in cells if lab[x][0] == "yes"] == [("image", CO), ("image", SI)]
    assert [x for x in cells if lab[x][0] == "yes, unresolved"] == [("tabular", CO)]
    no = [x for x in cells if lab[x][0] == "no"]
    assert len(no) == 3 and all(prim(*x)["d0_ci_bonf"][0] <= 0 for x in no)
    assert [x for x in cells if lab[x][1] == "yes"] == [("image", SI)] and [x for x in cells if lab[x][1] == "no, unresolved"] == [("image", CO)]
    assert all(prim(f, c)["d0_ci95"][0] < 0 < prim(f, c)["d0_ci95"][1] for f in FAMS for c in SECONDARY)
    sp = {f: J("vr19_primary_bootstrap.json")["families"][f]["concepts"] for f in FAMS}; cut = ("0.01", "0.05", "0.1")      # IV-D, restricted test subsets
    assert sum(sp[f][LS]["support"][q]["d0_orig"] < 0 for f in FAMS for q in cut) == 5 and all(sp[f][c]["support"][q]["d2_orig"] < 0 for f in FAMS for c in PRIMARY for q in cut)
    assert [q for q in cut if sp["tabular"][CO]["support"][q]["d0_orig"] < 0] == ["0.05", "0.1"] and all(sp["image"][CO]["support"][q]["d0_orig"] > 0 for q in cut)
    assert all(sp[f][SI]["support"][q]["d0_orig"] > 0 for f in FAMS for q in cut)
    rc = v60["refit_center"]
    assert all(rc[f][c]["gap"]["q_bonf"][0] > 0 or rc[f][c]["gap"]["q_bonf"][1] < 0 for f, c in all10)
    assert all(rc["image"][c]["M0"]["mean"] < rc["image"][c]["M0"]["point"] for c in PRIMARY)
    assert [x for x in cells if rc[x[0]][x[1]]["separated_reflected"]] == [("tabular", CO), ("image", CO), ("image", LS)]
    z = v63["refit_center"]["image"][SI]
    assert z["n_M0_pos_M2_neg"] == 5000 and z["M2"]["point_minus_median"] * 2 > 0.6 * (z["M2"]["point"] * 2 - z["M2"]["median"] + z["M2"]["median_to_lower"] - (z["M2"]["median"] + z["M2"]["upper_to_median"]))
    d62 = J("vr62_output_scale.json")["families"]; pt = lambda f, c, m, k: d62[f][c][m][k]["point"]
    assert all(pt(f, c, "M0", "median_logit") * pt(f, c, "M2", "median_logit") < 0 for f, c in all10)
    assert all(pt(f, c, "M0", "mean_prob") * pt(f, c, "M2", "mean_prob") < 0 for f, c in cells)
    assert all(pt(f, c, m, "mean_prob") > 0 for f in FAMS for c in SECONDARY for m in ("M0", "M2"))
    v9 = J("vr9_closing.json")["families"]; defs = ("tertile", "quartile", "quintile", "median", "slope", "within_slope", "rank_slope")
    assert len(v9) == 4 and all(v9[f]["concepts"][CO][k]["M0"] > 0 > v9[f]["concepts"][CO][k]["M2"] for f in v9 for k in defs)
    assert all(v9["head_image"]["concepts"][SI]["within_slope"][m] > 0 for m in ("M0", "M2"))
    pw = J("vr54_scope_checks.json")["patient"]
    assert pw["n_patients"] == 209
    for f, c in cells:
        for m, d in (("M0", "d0_orig"), ("M2", "d2_orig")):
            e = pw["concepts"][c][f"{f}|{m}"]; sg = np.sign(prim(f, c)[d])
            assert _first(e["patient_weighted"]) * sg > 0 and all(x * sg > 0 for x in _flat(e["leave_one_patient_out"]))
    # IV-B
    m = J("vr55_checks.json")["matched"]["families"]; vs = ("random", "biopsied")
    assert J("vr55_checks.json")["matched"]["design"]["n_rep"] == 20
    for f in FAMS:
        for c in (CO, SI):
            for a in vs:
                assert m[f][c][f"effect_biopsied_vs_random|{a}"]["sign_change"] == 20 and m[f][c][f"random|{a}"]["n_pos"] == 20 and m[f][c][f"biopsied|{a}"]["n_pos"] == 0
                assert m[f][CO][f"tagged|{a}"]["n_pos"] == m[f][LS][f"biopsied|{a}"]["n_pos"] == 0
            assert _arm(f, c, "random") == 1 and _arm(f, c, "verified") == 0
        assert _arm(f, CO, "flagged") == _arm(f, LS, "verified") == 0
    assert min(m[f][SI][f"tagged|{a}"]["n_pos"] for f in FAMS for a in vs) == 0
    t = {x: dose(*x, "tau(1,0)") for x in cells}
    assert all(dose(*x, "mean")["0.0"] > 0 for x in cells) and all(e["ci"][1] < 0 for e in t.values())
    assert sorted(e["n_pos_to_neg"] for e in t.values()) == [16, 20, 20, 20, 20, 20] and t["image", LS]["n_pos_at_reference"] == t["image", LS]["n_pos_to_neg"] == 16
    assert all(dose(*x, "tau(1,-1)")["n_pos_to_neg"] == 20 for x in cells)
    sp = J("vr46_dose_fixed_val.json")["families"]
    assert all(u(sp[f][f"{CO}|320"]["raw"]["spill_obs"][SI]) == u(sp[f][f"{SI}|320"]["raw"]["spill_obs"][SI]) for f in FAMS)
    d54 = J("vr54_scope_checks.json")["dose"]
    assert d54[CO]["inclusion_ratio"]["0.5"] < d54[CO]["B_V_train"] < d54[CO]["inclusion_ratio"]["1.0"] and d54[SI]["B_V_train"] < d54[SI]["inclusion_ratio"]["0.5"]
    assert all(dose(f, SI, "mean")["0.5"] > 0 > dose(f, SI, "mean")["1.0"] for f in FAMS)
    # IV-C
    v22, v33, b = J("vr22_pointwise_bridge.json")["families"], J("vr33_bridge_alt.json")["families"], v60["sign_benchmark"]
    assert all(v22[f]["concepts"][c]["sign_agreement_frac"] >= 0.975 for f, c in all10)
    assert all(v33[f][f"{k}|all"]["n_concepts_975"] == 5 for f in FAMS for k in ("mlp", "gbm"))
    assert all(b[f]["B"] == 200 for f in FAMS) and _sign_min() == 199
    assert all(pair(f, SI)["err_count"] > 4 and pair(f, SI)["err_offset"] < 0.2 for f in FAMS)
    v64 = J("vr64_stored_checks.json"); a = v64["aggregation"][SI][2]; z = v64["closeness"]
    assert a["pair"] == [0.0, 1.0] and u(a["test"]["mean_of_log"]) == u(pair("tabular", SI)["offset"]) and u(a["train_pool"]["log_of_mean"]) == u(pair("tabular", SI)["count"])
    z65 = J("vr65_stored_checks.json")["jensen"]; js = [g[k] for c in z65.values() for e in c.values() for g in e.values() for k in ("J_lower", "J_upper")]
    assert min(js) > -1e-9 and all(z65[SI]["1.0"][g]["J_lower"] < 0.01 for g in ("test", "train_pool"))
    assert all(e["observed"] < 0 and e["ci"][1] < 0 and e["offset"] < 0 for f in FAMS for c in PRIMARY for e in J("vr63_stored_checks.json")["dose_pairs"]["cells"][f"{f}|{c}"])
    assert all(abs(a["test"][k] - a["train_pool"][k]) < 0.3 for k in ("mean_of_log", "log_of_mean")) and all(a[g]["mean_of_log"] - a[g]["log_of_mean"] > 4.4 for g in ("test", "train_pool"))
    assert all(z[f]["n_cells"] == 9 for f in FAMS) and z["tabular"]["without_size_0_to_1"]["err_offset"] > z["tabular"]["without_size_0_to_1"]["err_count"]
    assert z["image"]["without_size_0_to_1"]["err_offset"] < z["image"]["without_size_0_to_1"]["err_count"]
    assert all(0.4 < v64["same_fits"]["image"][c]["gap_calibrated"] / v64["same_fits"]["image"][c]["gap_raw"] < 0.6 for c in PRIMARY)
    assert u(pair("tabular", SI)["count"]) == u(pair("image", SI)["count"])
    z = J("vr66_source_counts.json")["summary"]
    assert all(e[p]["same_sign"] == e["n_cells"] for e in z.values() for p in ("offset", "offset_calibrated_g", "count"))
    assert all(z[f"{f}|primary|calibrated"]["offset_closer"] == 3 and z[f"{f}|primary|calibrated"]["n_cells"] == 6 for f in FAMS)
    q = lambda f, sc, p: z[f"{f}|primary|{sc}"]["count"]["mean_abs_err"] < z[f"{f}|primary|{sc}"][p]["mean_abs_err"]
    assert all(q("tabular", sc, p) for sc in ("calibrated", "raw|random", "raw|biopsied") for p in ("offset", "offset_calibrated_g"))
    assert {q("image", sc, p) for sc in ("calibrated", "raw|random") for p in ("offset", "offset_calibrated_g")} == {True, False}
    assert q("image", "raw|random", "offset") and not q("image", "raw|biopsied", "offset")
    f68 = J("vr68_family_contrast.json"); d68 = f68["dose"]["total"]
    c68, k68 = f68["dose_calibrated"]["total"], f68["dose_against_count"]
    assert all(e["same_sign"] == e["n_cells"] == e["observed_negative"] == e["offset_negative"] == 9 and e["mae_offset"] < e["mae_zero"] for e in (d68, c68))
    assert all(r["observed"] < 0 for e in k68.values() for r in e["rows"]) and all(e["n_same_sign"] == 9 for e in k68.values())       # smaller in magnitude, not only larger
    assert d68["diff_ci"][1] < 0 and c68["diff_ci"][0] < 0 < c68["diff_ci"][1]                                                      # the advantage is clear on the raw logit only
    assert all(k68[f"{f}|raw"]["n_offset_closer"] == v64["closeness"][f]["n_offset_closer"] and abs(k68[f"{f}|raw"]["all"]["err_offset"] - v64["closeness"][f]["all"]["err_offset"]) < 1e-9 for f in FAMS)
    assert f68["gap"]["total"]["diff_q"][0] < 0 < f68["gap"]["total"]["diff_q"][1]
    assert all(e["total"]["mae_zero"] < min(e["total"]["mae_offset"], e["total"]["mae_offset_calibrated_g"]) for e in f68["source"].values())
    assert f68["gap"]["total"]["mae_offset"] < f68["gap"]["total"]["mae_zero"] and all(_counts46("tabular", c) == _counts46("image", c) for c in PRIMARY)
    st = v60["stages"]["cohort"]
    assert all(st[c]["ratio_tag"] > st[c]["ratio_link"] for c in PRIMARY)
    assert st[CO]["ratio_link_ci"][0] > 1 and st[SI]["ratio_link_ci"][0] > 1 and st[LS]["ratio_link_ci"][0] < 1 < st[LS]["ratio_link_ci"][1]
    # IV-D and VI
    assert labels("image", SI) == ("yes", "yes", "yes")
    v19, v37 = J("vr19_primary_bootstrap.json")["families"], J("vr37_overlap_sigma.json")["contrasts"]
    for q in ("0.01", "0.05", "0.1"):
        for f, c in cells:
            assert v19[f]["concepts"][c]["support"][q]["d2_ci95"][1] < 0
        for f in FAMS:
            a, b0 = v19[f]["concepts"][CO]["support"][q], prim(f, CO)["d0_orig"]
            assert a["d0_ci95"][0] <= 0 <= a["d0_ci95"][1] and a["d0_orig"] < b0
        assert v19["image"]["concepts"][SI]["support"][q]["d0_ci95"][0] > 0
    sep = [v37[f"{f}|{n}|{q}|{CO}"]["robust_95"] for f in FAMS for n in J("vr37_overlap_sigma.json")["estimators"] for q in ("0.01", "0.05", "0.1")]
    assert 0 < sum(sep) < len(sep)
    v40 = J("vr40_support_composition.json")["support"]
    for f, own, oth in (("tabular", "mlp_tab", "mlp_img"), ("image", "mlp_img", "mlp_tab")):
        assert all(v37[f"{f}|{own}|{q}|{CO}"]["d0_ci"][1] < 0 and v40[f"{f}|M0|{own}|{q}|{CO}"]["transported_ci"][1] < 0 for q in ("0.05", "0.1"))
        assert all(v37[f"{f}|{oth}|{q}|{CO}"]["d0_ci"][0] > 0 for q in ("0.01", "0.05", "0.1")) and v37[f"{f}|{own}|0.01|{CO}"]["robust_95"]
    assert abs(v9["head_image"]["concepts"][SI]["slope"]["M2"]) < 0.05
    sc = J("vr54_scope_checks.json")["site"]
    assert sc[CO]["B"] == 2000 and sc[CO]["threshold"] is None and sc[SI]["max_joint"] == 1900
    assert all(restricted(f, c)["M0"]["point"] * restricted(f, c)["M2"]["point"] < 0 and np.prod(_fixed61(f, c)) < 0 for f, c in all10)
    v65 = J("vr65_stored_checks.json"); p = v65["protocols"]
    for f, c in cells:
        e = p["cells"][f"{f}|{c}"]
        assert e["original_all_test"] == [prim(f, c)["d0_orig"], prim(f, c)["d2_orig"]] and e["original_test_big"] == list(_fixed61(f, c)) and e["refit_big"] == [restricted(f, c)[m]["point"] for m in ("M0", "M2")]
    assert p["refit"]["M0"]["min"] > 0 and p["test_only"]["M0"]["min"] > 0
    dm = v63["diameter"]
    assert dm["below"]["untagged"] == dm["missing"]["all"] == 0 and dm["min_untagged"] == 2.5
    assert dm["below"]["all"] == J("vr61/counts.json")["below"]["lesions"] and v63["support"]["at_least_2.5"]["all"]["lesions"] == v61["families"]["image"]["n_original"][1]
    lo = J("vr20_audit.json")["leave_one_site_out"]
    assert min(v[CO][0] for f in lo for v in lo[f].values()) > 0 > max(v[CO][1] for f in lo for v in lo[f].values())
    # IV-D
    p = J("vr12_claim_validation.json")["pad_learner"]["families"]
    assert len(p["clinical"]) == 6 and all(0 < x["M2"] < x["M0"] for x in p["clinical"].values()) and p["image"]["color_var"]["M2_ci"][0] > 0
    # IV-A, one seed: the label changes with the protocol, and the fixed-validation blocks stay separated but reach close to zero
    e = J("vr67_stored_checks.json")["one_seed"]; a = e[f"image|{CO}"]
    assert a["validation_fixed"]["B"] == 5000 and a["all_splits"]["B"] == 1000 and [x["B"] for x in a["blocks"]] == [1000] * 5
    assert a["validation_fixed"]["separated"] and not a["all_splits"]["separated"] and all(x["separated"] for x in a["blocks"]) and min(x["M0_low"] for x in a["blocks"]) < 0.05
    assert all(x["separated"] for k in ("validation_fixed", "all_splits") for x in [e[f"image|{SI}"][k]])
    assert u(a["all_splits"]["M0_low"]) == u(allsplits("image", CO)["d0_bonf"][0]) and u(a["validation_fixed"]["M0_low"]) == u(J("vr19_primary_bootstrap.json")["families"]["image"]["concepts"][CO]["d0_ci_bonf"][0])
    # IV-E and the marginal analysis of Section S7
    pl = {f: psi_cell(f, CO, "mlp_platt") for f in FAMS}
    assert u(pl["tabular"]["lcb_floor"]) == u(pl["image"]["lcb_floor"])
    assert floor_(psi_cell("tabular", SI, "mlp_platt")["lcb_floor"]) == "none" != floor_(psi_cell("image", SI, "mlp_platt")["lcb_floor"])
    for f in FAMS:
        r = restricted(f, CO)["psi"]
        assert r["point_floor"] < pl[f]["point"] and r["stability"] < pl[f]["lcb_floor"]
        for k in EST:
            e = psi_cell(f, CO, k); assert 0 < e["point"] - math.exp(-e["delta_q"]) < 0.0115
    z = J("vr67_stored_checks.json")["semisynth"]["scenarios"]
    assert all(z[x]["n_sets"] == 96 and z[x]["wrong"] == 0 and z[x]["covers_unclipped"] == _sim(x, "covers") for x in z) and z["null"]["oracle_excludes_zero"] == z["reversed"]["oracle_excludes_zero"] == 0
    assert all(_sim(x, "n_sets") == 96 for x in ("aligned", "null", "reversed")) and _sim("null", "oracle_excludes_zero") == _sim("reversed", "oracle_excludes_zero") == 0 and all(_sim(x, "wrong") == 0 for x in ("aligned", "null", "reversed"))
    assert J("vr28_psi_stress.json")["summary"]["adversarial|overstated"]["oracle_wrong"] == 0.2
    assert _joint95(CO) == _joint95(SI) and J("vr35_marginal_rr.json")["populations"]["cohort"][CO]["log_or_verified_ci95"][1] < 0
    assert u(J("vr54_scope_checks.json")["branch"]["tabular"]["floors"]["q_only"]) == u(pl["tabular"]["point"])
    c = J("vr61/counts.json")["populations"]["at_least_2.5"][SI]["log_or_verified"]["ci"]; assert c[0] < 0 < c[1]
    F = J("vr55_checks.json")["fields"]
    assert F["F0S1"] == 0 and F["F1S1"] == 1068 and F["F1S0"] + F["F1S1"] == 22058 and sum(F[k] for k in ("F0S0", "F1S0", "F0S1", "F1S1")) == 401059


def _flat(x):
    if isinstance(x, dict):
        return [z for k, y in x.items() if k not in ("B", "n", "patient", "min_patient", "max_patient") for z in _flat(y)]
    if isinstance(x, (list, tuple)):
        return [z for y in x for z in _flat(y)]
    return [x] if isinstance(x, (int, float)) and not isinstance(x, bool) else []


def _first(x):
    return _flat(x)[0]


def supp_numbers():
    """Supplementary table numbers from the order of the captions in supplementary_src.md, as in build_supplementary.py."""
    with open(os.path.join(HERE, "supplementary_src.md"), encoding="utf-8") as fh:
        order = re.findall(r"^\*\*TABLE \{\{T:(\w+)\}\}\.", fh.read(), flags=re.M)
    assert len(order) == len(set(order))
    return {k: f"S{i + 1}" for i, k in enumerate(order)}
