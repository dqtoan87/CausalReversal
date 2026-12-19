#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Sentences and tables of the main text that depend on results, generated from the JSON outputs so that no number
is typed by hand, and so that the wording follows the results. Used by build_paper.py through {{N:key}} and
{{TABLE:key}}."""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(HERE), "Result")
CL = {"color_variegation": "Color variegation", "size": "Size", "lesion_skin_contrast": "Lesion-skin contrast",
      "asymmetry": "Asymmetry", "border_irregularity": "Border irregularity"}
PRIMARY = ["color_variegation", "size", "lesion_skin_contrast"]
SECONDARY = ["asymmetry", "border_irregularity"]
FAMS = ("tabular", "image")


def J(n):
    return json.load(open(os.path.join(RES, n)))


def s(x, d=2):
    return f"{x:+.{d}f}".replace("-", "−")


def u(x, d=2):
    return f"{x:.{d}f}".replace("-", "−")


def ci(a, d=2):
    return f"[{u(a[0], d)}, {u(a[1], d)}]"


def lower(name):
    return name[0].lower() + name[1:]


def pct(x):
    return f"{round(100 * x)} percent"


def listing(items):
    items = list(items)
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


# ------------------------------------------------------------------ primary inference (vr19)
def _v19():
    return J("vr19_primary_bootstrap.json")


def _vp():
    """Suy luận chính của Table 1: bootstrap trung bình ba seed (vr43)."""
    return J("vr43_three_seed_primary.json")


def t_main_reversal():
    d = _vp()
    out = ["| Block | Concept | Features | Δ_M0 [interval] | Δ_M2 [interval] | Δ_M0 minus Δ_M2 [95% CI] | Same-sign resamples | Bonferroni sign-separated |",
           "| --- | --- | --- | --- | --- | --- | ---: | --- |"]
    for block, cs in (("Primary", PRIMARY), ("Secondary", SECONDARY)):
        for fam in FAMS:
            B = d["B"][fam]
            for c in cs:
                e = d["families"][fam]["concepts"][c]
                k0, k2 = ("d0_ci_bonf", "d2_ci_bonf") if block == "Primary" else ("d0_ci95", "d2_ci95")
                rob = e["robust_bonf"] if block == "Primary" else e["robust_95"]
                out.append(f"| {block} | {CL[c]} | {fam} | {s(e['d0_orig'])} {ci(e[k0])} | {s(e['d2_orig'])} {ci(e[k2])} | "
                           f"{s(e['d0_orig'] - e['d2_orig'])} {ci(e['diff_ci95'])} | {e['n_same_sign']:,} of {B:,} | "
                           f"{('unresolved (' + ('yes' if rob else 'no') + ' in the full set)') if block == 'Primary' and e['label_stability'] < 0.95 else ('yes' if rob else 'no')} |")
    return "\n".join(out)


def _robust_cells():
    d = _vp()
    return [(fam, c) for fam in FAMS for c in PRIMARY if d["families"][fam]["concepts"][c]["robust_bonf"]]


def B_primary():
    return f"{min(_vp()['B'].values()):,}"


def B19():
    return f"{min(_v19()['B'].values()):,}"


def mc_sentence():
    a = J("vr29_bootstrap_audit.json")["families"]
    st = [a[f][c]["label_stability"] for f in FAMS for c in PRIMARY]
    se = [v for f in FAMS for c in PRIMARY for v in a[f][c]["mc_se_endpoints"].values()]
    return (f"Resampling the replicates themselves, the Monte Carlo standard error of the Bonferroni endpoints was at most {u(max(se))}, "
            f"and each robustness label was reproduced in at least {pct(min(st))} of resamples.")


def val_sentence():
    d19, d24 = _v19(), _v24()
    lab = lambda e: (e["robust_bonf"], e["robust_95"])
    same = all(lab(d19["families"][f]["concepts"][c]) == lab(d24["families"][f]["concepts"][c]) for f in FAMS for c in CL)
    return ("With validation patients also resampled, every robustness label in Table 1 was unchanged." if same else
            "With validation patients also resampled, some robustness labels changed (Supplementary Section S6).")


def abs_robust():
    rc = _robust_cells()
    col = [f for f, c in rc if c == "color_variegation"]
    if len(col) == 2:
        return ", robustly after multiplicity adjustment in both primary learner families"
    if len(col) == 1:
        return f", robustly after multiplicity adjustment with {col[0]} features"
    return ", although the reversal was not robust after multiplicity adjustment"


def _unresolved():
    d = _vp()
    return [(f, c, d["families"][f]["concepts"][c]["label_stability"]) for f in FAMS for c in PRIMARY
            if d["families"][f]["concepts"][c]["label_stability"] < 0.95]


def abs_inference():
    """Câu tóm tắt về suy luận chính, sinh từ vr43 (nhãn chính), vr30 (lấy lại cả val) và kiểm toán Monte Carlo."""
    d30 = _v30()
    ur = {(f, c) for f, c, _ in _unresolved()}
    rc = _robust_cells()
    nm = lambda f, c: f"{f.replace('image', 'image-feature').replace('tabular', 'tabular-feature')} {lower(CL[c])}"
    every = [(f, c) for f, c in rc if (f, c) not in ur and d30["families"][f]["concepts"][c]["robust_bonf"]]
    fixed = [(f, c) for f, c in rc if (f, c) not in ur and not d30["families"][f]["concepts"][c]["robust_bonf"]]
    parts = []
    if every:
        parts.append(listing([nm(f, c) for f, c in every]) + " under every resampling scheme")
    if fixed:
        parts.append(listing([nm(f, c) for f, c in fixed]) + " with validation fixed")
    txt = ("Within a post-inspection family of six comparisons, Bonferroni-adjusted intervals separated the signs for "
           + " and for ".join(parts))
    if ur:
        txt += ". " + (lambda x: x[0].upper() + x[1:])(listing([nm(f, c) for f, c in ur])) + " was unresolved under Monte Carlo error"
    return txt + "."


def tau_sentence():
    d = _v46()
    c = {f: [d[f][f"{k}|320"]["raw"] for k in PRIMARY] for f in FAMS}
    hi_ci = max(x["tau_ci95"][1] for f in FAMS for x in c[f])
    assert hi_ci < 0
    t_ = (min(x["tau_hat"] for x in c["tabular"]), max(x["tau_hat"] for x in c["tabular"]))
    i_ = (min(x["tau_hat"] for x in c["image"]), max(x["tau_hat"] for x in c["image"]))
    return (f"The estimated training-selection effect τ̂_k(1, −1) of Section III-B was between {s(t_[0])} and {s(t_[1])} with "
            f"tabular features and between {s(i_[0])} and {s(i_[1])} with image features, and every 95 percent interval lay below "
            f"{s(hi_ci)}. These intervals are bootstrap intervals over the 20 paired replicates, conditional on the fixed cohort, split, "
            f"validation set and test population, so they describe the algorithmic randomness ω and not patient sampling "
            f"(Supplementary Section S6).")


def mc_rule():
    return ("Because the Bonferroni endpoints lie far in the tails, we resampled the stored replicates 2,000 times. We call a label "
            "resolved at the Monte Carlo resolution when at least 95 percent of these resamples reproduce it.")


def mc_text():
    d = _vp()
    se = max(v for f in FAMS for c in PRIMARY for v in d["families"][f]["concepts"][c]["mc_se_endpoints"])
    ok = [d["families"][f]["concepts"][c]["label_stability"] for f in FAMS for c in PRIMARY
          if d["families"][f]["concepts"][c]["label_stability"] >= 0.95]
    word = {5: "five", 6: "six", 4: "four"}
    return (f"The Monte Carlo standard error of the Bonferroni endpoints was at most {u(se)}, and the other {word[len(ok)]} "
            f"primary labels were reproduced in " + ("every Monte Carlo resample." if min(ok) == 1 else f"at least {pct(min(ok))} of Monte Carlo resamples."))


def table1_mc():
    d = _vp()
    se = max(v for f in FAMS for c in PRIMARY for v in d["families"][f]["concepts"][c]["mc_se_endpoints"])
    ur = _unresolved()
    ok = [d["families"][f]["concepts"][c]["label_stability"] for f in FAMS for c in PRIMARY
          if d["families"][f]["concepts"][c]["label_stability"] >= 0.95]
    txt = (f"Resampling the stored replicates, the Monte Carlo standard error of the endpoints was at most {u(se)}, and "
           f"{len(ok)} of the 6 primary labels were reproduced in " + ("every" if min(ok) == 1 else f"at least {pct(min(ok))} of the") + " Monte Carlo resample" + ("" if min(ok) == 1 else "s"))
    if ur:
        txt += ("; the label of " + listing([f"{lower(CL[c])} with {f} features ({pct(v)})" for f, c, v in ur])
                + " is marked unresolved at this Monte Carlo resolution")
    return txt + " (Supplementary Section S6)."


def jb_sentence():
    d = _vp(); d19 = _v19()
    B = min(d["B"].values())
    ur = _unresolved(); urk = {(f, c) for f, c, _ in ur}
    rc = [x for x in _robust_cells() if x not in urk]
    assert rc
    word = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}
    cells = (listing([lower(CL[c]) for _, c in rc]) + f", both with {rc[0][0]} features" if len(rc) == 2 and rc[0][0] == rc[1][0]
             else listing([f"{lower(CL[c])} with {f} features" for f, c in rc]))
    txt = [f"The primary rule uses {B:,} joint resamples per family of the three-seed average. Under it, {word[len(rc)]} of the six "
           f"primary cells showed a Bonferroni sign-separated learner reversal with a resolved label: {cells}."]
    nrest = 6 - len(rc) - len(ur)
    if nrest:
        txt.append(f"In {word[nrest]} other cells, whose labels were also resolved, the Bonferroni interval of Δ_M0 reached zero once "
                   f"training variability was included.")
    for f, c, v in ur:
        e = d["families"][f]["concepts"][c]
        txt.append(f"The remaining cell, {lower(CL[c])} with {f} features, sits on the boundary. Its lower Bonferroni endpoint of Δ_M0 "
                   f"was {s(e['d0_ci_bonf'][0])}, so the two intervals {'were' if e['robust_bonf'] else 'were not'} sign-separated in the "
                   f"full set of replicates. Yet this label was reproduced in only {pct(v)} of Monte Carlo resamples, and we report it as "
                   f"unresolved.")
    se = max(v for f in FAMS for c in PRIMARY for v in d["families"][f]["concepts"][c]["mc_se_endpoints"])
    ok = [d["families"][f]["concepts"][c]["label_stability"] for f in FAMS for c in PRIMARY if d["families"][f]["concepts"][c]["label_stability"] >= 0.95]
    txt.append(f"The other {word[len(ok)]} labels were reproduced in " + ("every" if min(ok) == 1 else f"at least {pct(min(ok))} of the")
               + f" Monte Carlo resample{'' if min(ok) == 1 else 's'}, and the Monte Carlo standard error of the endpoints was at most {u(se)}.")
    gaps = sum(1 for f in FAMS for c in CL
               if (lambda e: e["diff_ci95"][0] > 0 or e["diff_ci95"][1] < 0)(d["families"][f]["concepts"][c]))
    txt.append(f"The gap Δ_M0 − Δ_M2 was more stable than the full reversal: its 95 percent interval excluded zero in "
               + ("all 10" if gaps == 10 else f"{gaps} of the 10") + " primary and secondary cells.")
    return " ".join(txt)


def _v24():
    return J("vr24_full_bootstrap.json")


def _v25():
    return J("vr25_psi_sensitivity.json")


def _nn(x):
    return None if x is None or x != x else x


def abs_sstar():
    d = _v24()
    v = [_nn(d["families"][f]["concepts"]["color_variegation"]["s_star_platt"]["lcb_floor"]) for f in FAMS]
    assert all(x is not None for x in v), "sàn cận dưới không xác định; sửa câu tóm tắt"
    return u(max(v))


def psi_sentence():
    d19, d24, d25 = _v19(), _v24(), _v25()
    c = "color_variegation"
    pt = {f: d24["families"][f]["concepts"][c]["s_star_platt"]["orig_mean_curve"] for f in FAMS}
    q95 = {f: d19["families"][f]["concepts"][c]["s_pos_q95"] for f in FAMS}
    lcb = {f: d24["families"][f]["concepts"][c]["s_star_platt"]["lcb_floor"] for f in FAMS}
    jt = {f: d24["families"][f]["concepts"][c]["s_star_platt"]["joint_psiL_pos_and_d2_neg"]["0.8"] for f in FAMS}
    B = min(d19["B"].values())
    txt = [f"For color variegation, with the Platt-calibrated M0 as the estimate of *q*, the lower endpoint of the plug-in set became "
           f"positive at a floor of {u(pt['tabular'])} with tabular features and {u(pt['image'])} with image features.",
           f"Across {B:,} joint resamples of training and test patients, the 95th percentile of this plug-in tipping floor was "
           f"{u(q95['tabular'])} and {u(q95['image'])}. When validation patients were also resampled, the smallest floor at which the "
           f"one-sided 95 percent percentile bound of ψ_L was positive was " + (f"{u(lcb['tabular'])} in both families." if lcb['tabular'] == lcb['image']
           else f"{u(lcb['tabular'])} and {u(lcb['image'])}."),
           f"At a floor of 0.8, ψ_L was positive and Δ_M2 negative in the same resample, which is the disease-relative reversal, in "
           + (f"{pct(jt['tabular'])} of these resamples in both families." if round(100 * jt['tabular']) == round(100 * jt['image'])
            else f"{pct(jt['tabular'])} and {pct(jt['image'])} of these resamples.")]
    ss = {f: d25["families"][f][c]["s_star"] for f in FAMS}
    cal = {f: [ss[f][k] for k in ("platt", "iso", "beta", "sigma_learner", "winsor")] for f in FAMS}
    txt.append(f"The tipping floor depends on how *q* is estimated. Across Platt, isotonic and beta calibration, a propensity model on "
               f"the learner's input for σ and winsorized tails, it ranged from {u(min(cal['tabular']))} to {u(max(cal['tabular']))} with "
               f"tabular features and from {u(min(cal['image']))} to {u(max(cal['image']))} with image features. A gradient-boosting "
               f"estimate of *q* on the same input raised it to {u(ss['tabular']['altq'])} and {u(ss['image']['altq'])}, and the "
               f"uncalibrated image learner, which is overconfident, lowered it to {u(ss['image']['raw'])}.")
    sup = {f: [_nn(d24["families"][f]["concepts"][c]["s_star_support"][q]["orig"]) for q in ("0.01", "0.05", "0.1")] for f in FAMS}
    def fmt(v):
        got = [(q, x) for q, x in zip(("1st", "5th", "10th"), v) if x is not None]
        miss = [q for q, x in zip(("1st", "5th", "10th"), v) if x is None]
        a = listing([u(x) for _, x in got]) + " at the " + listing([q for q, _ in got]) + (" percentile threshold" if len(got) == 1 else " percentile thresholds") if got else ""
        b = "was not reached below one at the " + listing(miss) if miss else ""
        return a + (" and " + b if a and b else b)
    txt.append(f"Restricted to the region supported by verified training lesions, the tipping floor rose to {fmt(sup['tabular'])} with "
               f"tabular features, and to {fmt(sup['image'])} with image features.")
    tw = {f: d25["families"][f][c]["two_floor"]["0.01"]["boundary_s_low_by_s_high"]["0.9"] for f in FAMS}
    share = d25["low_share"]["0.01"]
    txt.append(f"The floor need not be uniform, however. If malignant verification had a floor of 0.9 elsewhere, a floor of "
               f"{u(tw['tabular'])} with tabular features and {u(tw['image'])} with image features sufficed among the {pct(share)} of test "
               f"lesions below the 1st percentile threshold.")
    txt.append("Above such floors, the negative contrast learned by M2 is a disease-relative reversal on the learner's scale. "
               "The floors are assumption-indexed and estimator-dependent thresholds, not quantities this cohort identifies.")
    return " ".join(txt)


def _ret():
    return J("vr45_support_retention.json")["retained"]


def _ord(q):
    n = round(100 * float(q))
    return f"{n}{'st' if n % 10 == 1 and n != 11 else 'th'}"


def support_sentence():
    d = _v19()
    ret = _ret()
    qs = sorted(ret, key=float)
    n_m2 = n_cells = 0
    shrink, m0zero = [], 0
    for fam in FAMS:
        for c in PRIMARY:
            e = d["families"][fam]["concepts"][c]
            for q in qs:
                v = e["support"][q]; n_cells += 1
                n_m2 += v["d2_ci95"][1] < 0
                shrink.append(v["d0_orig"] < e["d0_orig"])
                m0zero += v["d0_ci95"][0] <= 0
    return (f"Under the common tabular estimate, whose thresholds kept {listing([f'{round(100 * ret[q])}' for q in qs])} percent of "
            f"test lesions, joint intervals are available: the M2 contrast stayed below zero in {n_m2} of the {n_cells} combinations "
            f"of primary comparison and threshold, whereas the M0 contrast was smaller than on the full population in {sum(shrink)} and "
            f"its interval reached zero in {m0zero} (Table 2 and Supplementary Section S6).")


# ------------------------------------------------------------------ dose and arms (vr21)
def _v21():
    return J("vr21_dose_calibrated.json")


def _v26():
    return J("vr26_dose_poisson.json")


def dose_sentence():
    d = _v26(); d21 = _v21()
    cc = {f: d["families"][f]["dose"] for f in FAMS}
    rat = {f: [cc[f][k]["concepts"][k]["ratio"] for k in PRIMARY] for f in FAMS}
    col = {f: cc[f]["color_variegation"]["concepts"]["color_variegation"] for f in FAMS}
    txt = [f"For η from −1 to 1, the calibrated contrast of the selected concept fell at {u(min(rat['tabular']))} to "
           f"{u(max(rat['tabular']))} times the predicted rate with tabular features and at {u(min(rat['image']))} to "
           f"{u(max(rat['image']))} times with image features, over the three primary concepts.",
           f"For color variegation the falls were {u(-col['tabular']['obs_slope'])} per unit dose "
           f"{ci([-x for x in col['tabular']['obs_range95'][::-1]])} and {u(-col['image']['obs_slope'])} "
           f"{ci([-x for x in col['image']['obs_range95'][::-1]])}, against {u(-col['tabular']['pred_slope'])} and "
           f"{u(-col['image']['pred_slope'])} predicted from each learner's input."]
    lc = {f: {n: d["families"][f]["learning_curve"][n]["concepts"]["color_variegation"]["ratio"] for n in ("320", "1000", "3000")} for f in FAMS}
    mono = lc["tabular"]["320"] > lc["tabular"]["1000"] > lc["tabular"]["3000"]
    assert mono, "độ vượt của learner bảng không giảm đơn điệu; sửa câu"
    txt.append(f"With tabular features the excess shrank as more recorded negatives were selected, to a ratio of "
               f"{u(lc['tabular']['1000'])} with 1,000 and {u(lc['tabular']['3000'])} with 3,000, which points to a finite-sample effect "
               f"rather than a failure of the identity. With image features the ratio was {u(lc['image']['1000'])} and "
               f"{u(lc['image']['3000'])}, with no trend.")
    dev = col["image"]["pred_range95"][1] - col["image"]["pred_range95"][0]
    assert max(abs(cc["image"][k]["concepts"][k]["pred2_slope"] - cc["image"][k]["concepts"][k]["pred_slope"]) for k in PRIMARY) < 0.01
    txt.append(f"The image prediction rests on a regression of the concept on the image features. Refitting it on resampled "
               f"training patients moved the predicted slope within a range of {u(dev)}, and the variance term of the Gaussian "
               f"approximation changed it by less than 0.01. Treating the concept as fully visible would have predicted a fall of "
               f"{u(-d21['families']['image']['dose']['color_variegation']['predicted_slope_zk'])}, twice the observed one.")
    n_cross = sum(1 for f in FAMS for k in PRIMARY if cc[f][k]["crossing"] is not None)
    ag = sum(cc[f][k]["spillover_sign_agreement"] for f in FAMS for k in PRIMARY)
    txt.append(f"The calibrated contrast of the selected concept crossed zero in {n_cross} of 6 combinations of concept and family, and "
               f"the contrasts of all five concepts moved in the direction predicted from their association with the selected one in "
               f"{ag} of 30 cases.")
    return " ".join(txt)


def abs_dose():
    d = _v26()
    r = [d["families"][f]["dose"][k]["concepts"][k]["ratio"] for f in FAMS for k in PRIMARY]
    return f"{u(min(r))} to {u(max(r))}"


def contrib_dose():
    d = _v26()
    r = [d["families"][f]["dose"][k]["concepts"][k]["ratio"] for f in FAMS for k in PRIMARY]
    return pct(max(abs(x - 1) for x in r))


def arms_sentence():
    d = _v21()
    cells = [(f, a) for f in FAMS for a in ("ver", "flag")]
    ag = sum(d["families"][f]["arms"][a]["summary"]["sign_agreement"] for f, a in cells)
    mad = {(f, a): d["families"][f]["arms"][a]["summary"]["mean_abs_diff"] for f, a in cells}
    lab = {"ver": "verified", "flag": "flagged"}
    lo, hi = min(mad, key=mad.get), max(mad, key=mad.get)
    return (f"Proposition 1 predicted the sign of the shift from the random arm in {ag} of {5 * len(cells)} cases, with mean "
            f"absolute differences in size from {u(mad[lo])} to {u(mad[hi])}.")


# ------------------------------------------------------------------ pointwise bridge (vr22)
def _v22():
    return J("vr22_pointwise_bridge.json")


def bridge_sentence():
    d = _v22(); e = J("vr27_bridge_eiv.json")["families"]
    t_, i_ = d["families"]["tabular"], d["families"]["image"]
    sg = lambda f: sum(1 for c in CL if f["concepts"][c]["sign_agreement_frac"] >= 0.975)
    return (f"Lesion by lesion, the calibrated logit gap between M0 and M2 rose with the calibrated log propensity log ĝ, with "
            f"least-squares slope {u(t_['pointwise_slope'])} {ci(t_['pointwise_slope_ci'])} for tabular features and "
            f"{u(i_['pointwise_slope'])} {ci(i_['pointwise_slope_ci'])} for image features and median R² of {u(t_['pointwise_r2'])} "
            f"and {u(i_['pointwise_r2'])}. Because log ĝ is estimated, these slopes are attenuated. With a second propensity model "
            f"fitted on disjoint training patients as an instrument, the slope was {u(e['tabular']['iv']['median'])} "
            f"{ci(e['tabular']['iv']['ci95'])} and {u(e['image']['iv']['median'])} {ci(e['image']['iv']['ci95'])}, against 1 for "
            f"Bayes-optimal learners. The regression is thus an association diagnostic. After correction both point estimates "
            f"exceeded one, in line with the excess response of tabular learners in the dose experiment. For concept contrasts, the predicted gap had the observed sign in at least "
            f"97.5 percent of {d['B']} joint resamples for {sg(t_)} of 5 concepts with tabular features and {sg(i_)} of 5 with image "
            f"features.")


# ------------------------------------------------------------------ sites (vr20) and simulation (vr23)
def site_sentence():
    a = J("vr20_audit.json")
    h = a["site_heterogeneity"]["color_variegation"]
    assert h["range"][0] > 0, "log B_V không dương ở mọi cơ sở; sửa câu"
    txt = (f"The verified-benign contrast log *B*_V for color variegation was positive in all {h['k']} acquisition sites where it "
           f"could be estimated. Its pooled value was {u(h['pooled_DL'])} {ci(h['pooled_ci'])}, with substantial heterogeneity "
           f"(I² = {u(h['I2'])}). Two further sites were not estimable (Supplementary Section S6).")
    if "leave_one_site_out" in a:
        lo = a["leave_one_site_out"]
        mn0 = min(v["color_variegation"][0] for f in lo for v in lo[f].values())
        mx2 = max(v["color_variegation"][1] for f in lo for v in lo[f].values())
        keep = mn0 > 0 and mx2 < 0
        assert keep
        txt += " Removing any single site left both signs unchanged."
    return txt


def psi_sim_sentence():
    v = J("vr23_psi_sim.json")["summary"]["valid_floor"]
    st = J("vr28_psi_stress.json")["summary"]
    est_cov = [v["plugin_covers"]] + [st[f"{sc}|valid"][f"{m}_covers"] for sc in ("base", "adversarial") for m in ("gbm", "mlp_platt")]
    wrong_valid = max(st[f"{sc}|valid"][f"{m}_wrong"] for sc in ("base", "adversarial") for m in ("oracle", "gbm", "mlp_platt"))
    wrong_valid = max(wrong_valid, v["oracle_wrong_sign"], v["plugin_wrong_sign"])
    adv = st["adversarial|overstated"]
    w_or, w_est = adv["oracle_wrong"], max(adv["gbm_wrong"], adv["mlp_platt_wrong"])
    assert wrong_valid == 0, "có chứng nhận sai dấu dưới sàn hợp lệ; sửa câu"
    return (f"In simulation with a valid floor, the identified set of Proposition 2 contained the true disease target in "
            f"{pct(st['base|valid']['oracle_covers'])} of settings when built from true nuisances and in {round(100 * min(est_cov))} to "
            f"{pct(max(est_cov))} when built from estimated ones, including a perceptron with Platt calibration, and no setting certified "
            f"the wrong sign. With an overstated floor, in an adversarial design where malignant verification rose steeply with concepts "
            f"whose disease effect was zero or negative, the set certified the wrong sign in {pct(w_or)} of settings from true nuisances "
            f"and in up to {pct(w_est)} from estimated ones. The conclusions about disease therefore depend on the floor holding.")


# ------------------------------------------------------------------ Table 2 rows
def table2_rows():
    rows = []
    d21 = _v21()
    rows.append(table2_dose_rows())
    for fam in FAMS:
        a = d21["families"][fam]["arms"]["ver"]["summary"]
        rows.append(f"| Verified against random recorded negatives, predicted shift | {fam}; five concepts | "
                    f"sign {a['sign_agreement']} of 5; calibration slope {u(a['calibration_slope'])} |")
    d22 = _v22()
    for fam in FAMS:
        f = d22["families"][fam]
        ev = J("vr27_bridge_eiv.json")["families"][fam]["iv"]
        ol = J("vr27_bridge_eiv.json")["families"][fam]["ols"]
        rows.append(f"| Proposition 1, lesion-level gap on log ĝ | {fam}; calibrated; least squares in 200 joint resamples; split-sample diagnostic in 100 other resamples, least squares on log ĝ_A / instrumented | "
                    f"{u(f['pointwise_slope'])} {ci(f['pointwise_slope_ci'])}; {u(ol['median'])} {ci(ol['ci95'])} / {u(ev['median'])} {ci(ev['ci95'])} |")
    d19 = _v19()
    for fam in FAMS:
        e = d19["families"][fam]["concepts"]["color_variegation"]["support"]
        cells = "; ".join(f"{_ord(q)} percentile {s(v['d0_orig'])} against {s(v['d2_orig'])}"
                          for q, v in sorted(e.items(), key=lambda z: float(z[0])))
        rows.append(f"| Overlap sensitivity, color variegation, common tabular σ̂ | {fam}; Δ_M0 against Δ_M2 | {cells} |")
    rows.append("| PAD-UFES-20 learners | six symptoms / image color | 6 of 6 attenuated, P(signs differ) at most 0.04 / +2.06 [1.47, 2.84] to +0.70 [0.22, 1.23] |")
    return "\n".join(rows)



# ------------------------------------------------------------------ round five: estimators of q (vr30), marginal (vr35), subsampling (vr36)
EST = ("mlp_platt", "mlp_iso", "gbm_platt")
EST_LAB = {"mlp_platt": "perceptron, Platt", "mlp_iso": "perceptron, isotonic", "gbm_platt": "gradient boosting, Platt"}


def _v30():
    return J("vr30_q_bootstrap.json")


def _fl(x):
    return "none" if x is None or x != x else u(x)


def B30():
    return f"{min(_v30()['B'].values()):,}"


def val_sentence():
    d19, d30 = _v19(), _v30()
    lab = lambda e: (e["robust_bonf"], e["robust_95"])
    same = all(lab(d19["families"][f]["concepts"][c]) == lab(d30["families"][f]["concepts"][c]) for f in FAMS for c in CL)
    return (f"With validation patients also resampled, in {B30()} replicates per family, every robustness label in Table 1 was unchanged." if same else
            "With validation patients also resampled, some robustness labels changed (Supplementary Section S6).")


def subsample_sentence():
    d = J("vr36_subsample.json")["families"]; d19 = _v19()
    lab = lambda e: 2 if e["robust_bonf"] else (1 if e["robust_95"] else 0)
    down = [f"{lower(CL[c])} with {f} features" for f in FAMS for c in PRIMARY if lab(d[f][c]) < lab(d19["families"][f]["concepts"][c])]
    txt = f"Subsampling half of the patients without replacement, in {d['tabular']['B']} replicates per family, "
    txt += "reversed no bootstrap-robust label." if not down else "lost the label for " + listing(down) + "."
    return txt + (" We use it only as this check, because its rescaling assumes a root-n rate that fitted networks need not follow "
                  "(Supplementary Section S6).")

def psi_primary_sentence():
    e = {f: _v30()["families"][f]["concepts"]["color_variegation"]["mlp_platt"] for f in FAMS}
    B = {f: _v30()["B"][f] for f in FAMS}
    lf = (f"{_fl(e['tabular']['lcb_floor'])} for both targets" if e['tabular']['lcb_floor'] == e['image']['lcb_floor']
          else f"{_fl(e['tabular']['lcb_floor'])} and {_fl(e['image']['lcb_floor'])}")
    return (f"With the primary plug-in, the Platt-calibrated M0, the lower endpoint for color variegation became positive at a floor of "
            f"{u(e['tabular']['point'])} for the tabular-input target and {u(e['image']['point'])} for the image-feature target. Resampling "
            f"training, validation and test patients together, the bootstrap stability threshold was {lf}, with Monte Carlo ranges of {ci(e['tabular']['lcb_floor_mc_range'])} and "
            f"{ci(e['image']['lcb_floor_mc_range'])}, for this specification of *q* only. It is not a confidence bound for the floor or for ψ. At a floor of 0.8, ψ_L was positive and Δ_M2 negative "
            f"in the same replicate in {e['tabular']['joint_counts']['0.8']:,} and {e['image']['joint_counts']['0.8']:,} of {B['tabular']:,} "
            f"replicates.")


def psi_est_sentence():
    d = _v30()["families"]; d25 = _v25()["families"]
    pt = {f: {k: d[f]["concepts"]["color_variegation"][k]["point"] for k in EST} for f in FAMS}
    lb = {f: {k: d[f]["concepts"]["color_variegation"][k]["lcb_floor"] for k in EST} for f in FAMS}
    ll = {f: {k: d[f]["diagnostics"][k]["logloss"] for k in EST} for f in FAMS}
    low = {f: {k: d[f]["diagnostics"][k]["bins"][0]["n"] for k in EST} for f in FAMS}
    npos = sum(d["tabular"]["diagnostics"]["mlp_platt"]["pos_by_tertile"]["color_variegation"])
    best = {f: min(ll[f], key=ll[f].get) for f in FAMS}
    nm = {"mlp_platt": "Platt", "mlp_iso": "isotonic", "gbm_platt": "Platt"}
    assert all(max(ll[f], key=ll[f].get) == "gbm_platt" for f in FAMS), "gradient boosting không phải tệ nhất; sửa câu"
    assert all(best[f] != "gbm_platt" for f in FAMS)
    other = {f: [u(d25[f]["color_variegation"]["s_star"][k]) for k in ("beta", "sigma_learner", "winsor")] for f in FAMS}
    return (f"The plug-in tipping floor moved with the estimator of *q* far more than with sampling (Table 2). The point floor for the tabular-input "
            f"target was {u(pt['tabular']['mlp_iso'])} with isotonic calibration and {u(pt['tabular']['gbm_platt'])} with gradient boosting, "
            f"against {u(pt['tabular']['mlp_platt'])} with Platt calibration, and {u(pt['image']['mlp_iso'])} and {u(pt['image']['gbm_platt'])} "
            f"against {u(pt['image']['mlp_platt'])} for the image-feature target. With only {npos} malignant test lesions in the outer tertiles of color variegation, held-out fit cannot settle between the "
            f"two calibrations of the perceptron in the low-risk region that dominates ψ_L (Supplementary Section S7).")

def psi_support_sentence():
    d = _v30()["families"]; tw = _v25()
    sup = {f: [_nn(d[f]["concepts"]["color_variegation"]["mlp_platt"]["support"][q]["point"]) for q in ("0.01", "0.05", "0.1")] for f in FAMS}
    def fmt(v):
        got = [(q, x) for q, x in zip(("1st", "5th", "10th"), v) if x is not None]
        miss = [q for q, x in zip(("1st", "5th", "10th"), v) if x is None]
        a = (listing([u(x) for _, x in got]) + " at the " + listing([q for q, _ in got]) + (" percentile threshold" if len(got) == 1 else " percentile thresholds")) if got else ""
        b = "was not reached below one at the " + listing(miss) if miss else ""
        return a + (" and " + b if a and b else b)
    w = {f: tw["families"][f]["color_variegation"]["two_floor"]["0.01"]["boundary_s_low_by_s_high"]["0.9"] for f in FAMS}
    return (f"Within the region supported by verified training lesions the primary point floor rose to {fmt(sup['tabular'])} for the tabular-input "
            f"target, and to {fmt(sup['image'])} for the image-feature target. The floor need not be uniform. If malignant verification had a "
            f"floor of 0.9 elsewhere, a floor of {u(w['tabular'])} for the tabular-input target and {u(w['image'])} for the image-feature target sufficed among the {pct(tw['low_share']['0.01'])} of test "
            f"lesions below the 1st percentile threshold.")


def rr_sentence():
    d = J("vr35_marginal_rr.json")["populations"]
    c, tst = d["cohort"]["color_variegation"], d["test"]["color_variegation"]
    return (f"A companion estimand, the marginal risk ratio of disease between the outer tertiles of color variegation, needs only a floor on "
            f"the average malignant verification within each tertile and no model of *q*. From counts on the whole cohort, the recorded-label "
            f"ratio was {u(c['rr_y'])} {ci(c['rr_y_ci95'])}, so a positive sign is identified above a floor of {u(c['tipping'])}, or "
            f"{_fl(c['tipping_one_sided'])} with the 5th percentile of the ratio over patient-cluster resamples. On the test population alone the "
            f"interval was wider, {ci(tst['rr_y_ci95'])}. Among verified lesions the recorded-label log odds ratio was "
            f"{s(c['log_or_verified'])} {ci(c['log_or_verified_ci95'])}, the verified-only reversal of Lemma 1 at the level of the association. "
            f"This estimand is on a different scale and does not validate ψ.")


def t_psi_est():
    d = _v30()
    out = ["| Features | Estimate of *q* | Plug-in point tipping floor | Bootstrap stability threshold [Monte Carlo range] | Joint count at 0.8 | Test log-loss |",
           "| --- | --- | ---: | --- | ---: | ---: |"]
    for f in FAMS:
        for k in EST:
            e = d["families"][f]["concepts"]["color_variegation"][k]
            mc = ci(e["lcb_floor_mc_range"]) if (e["lcb_floor_mc_range"] and _nn(e["lcb_floor"]) is not None) else ""
            out.append(f"| {f} | {EST_LAB[k]} | {_fl(e['point'])} | {(_fl(e['lcb_floor']) + ' ' + mc).strip()} | {e['joint_counts']['0.8']:,} of {d['B'][f]:,} | "
                       f"{d['families'][f]['diagnostics'][k]['logloss']:.4f} |")
    return "\n".join(out)




# ------------------------------------------------------------------ dose with two nuisance specifications (vr32)
def _v32():
    return J("vr32_dose_nuisance.json")["families"]


def _v46():
    return J("vr46_dose_fixed_val.json")["families"]


def _lc_tab():
    d = _v46()["tabular"]
    return {n: d[f"color_variegation|{n}"]["pred"] for n in ("320", "1000", "3000")}


def _tab_converges():
    return False


def abs_dose2():
    return ", at a rate approaching the prediction for tabular features as samples grew" if _tab_converges() else ""


def contrib_dose2():
    return "; with tabular features the rate approaches the predicted one as the training sample grows" if _tab_converges() else ""


def overshoot_detail():
    lc = _lc_tab(); d = _v32()["tabular"]
    r320 = [d[f"{k}|320"]["pred"]["exact"]["ratio"] for k in PRIMARY]
    return (f" by {round(100 * (min(r320) - 1))} to {round(100 * (max(r320) - 1))} percent, and the excess for color variegation fell to "
            f"{round(100 * (lc['3000']['ratio'] - 1))} percent with 3,000")


def _cross(curve):
    e = np.array([-1.0, -0.5, 0.0, 0.5, 1.0]); m = np.asarray(curve)
    return any(m[i] * m[i + 1] <= 0 for i in range(len(m) - 1))


def dose_sentence():
    d = _v46()
    c = {f: {k: d[f][f"{k}|320"] for k in PRIMARY} for f in FAMS}
    tau = {f: [c[f][k]["raw"]["tau_hat"] for k in PRIMARY] for f in FAMS}
    hi_ci = max(c[f][k]["raw"]["tau_ci95"][1] for f in FAMS for k in PRIMARY)
    assert hi_ci < 0
    ncross = sum(c[f][k]["raw"]["crosses_zero"] for f in FAMS for k in PRIMARY)
    nsc = sum(c[f][k]["raw"]["n_sign_change"] for f in FAMS for k in PRIMARY)
    ag = sum(c[f][k]["pred"]["spill_sign_agreement_raw"] for f in FAMS for k in PRIMARY)
    rat = [c[f][k]["pred"]["ratio_raw"] for f in FAMS for k in PRIMARY]
    lc = {f: {n: d[f][f"color_variegation|{n}"] for n in ("1000", "3000")} for f in FAMS}
    big = lc["image"]["3000"]["raw"]
    assert not big["crosses_zero"] and big["tau_ci95"][1] < 0
    lcr = [lc[f][n]["pred"]["ratio_raw"] for f in FAMS for n in ("1000", "3000")]
    return (f"The main result is the training-selection effect τ of Section III-B. With 320 selected recorded negatives, close to "
            f"the training size of the biopsy-only regime, τ̂_k(1, −1) of the selected concept ranged from {s(min(tau['tabular']))} to "
            f"{s(max(tau['tabular']))} with tabular features. With image features it ranged from {s(min(tau['image']))} to "
            f"{s(max(tau['image']))}, and every 95 percent interval lay below {s(hi_ci)}. These are bootstrap intervals over the 20 paired replicates, "
            f"conditional on the cohort, patient split and test population. They average over the algorithmic randomness ω, including "
            f"the validation-set draw used for early stopping, and do not reflect patient sampling. At this size, the mean contrast of the "
            f"selected concept crossed zero in {ncross} of 6 combinations of concept and family. Within the same replicate, it changed "
            f"sign in {nsc} of {20 * 6} replicates. The contrasts of the five concepts moved in the predicted direction in {ag} of "
            f"the 30 combinations of family, selected concept and responding concept.\n\n"
            f"Whether a contrast crosses zero also depends on its baseline value and on the dose range. With 3,000 selected recorded "
            f"negatives, color variegation with image features had τ̂ = {s(big['tau_hat'])} {ci(big['tau_ci95'])}, yet its mean contrast "
            f"did not cross zero and changed sign in only {big['n_sign_change']} of 20 replicates. The raw-logit slopes pointed in the "
            f"direction of the Bayes-optimal training-distribution shift. Their sizes were also close to it in this implementation, at "
            f"{u(min(rat))} to {u(max(rat))} times the prediction with 320 recorded negatives and {u(min(lcr))} to {u(max(lcr))} times "
            f"with 1,000 or 3,000. Raw finite-network logits need not equal the Bayes-optimal log-odds of the selected training "
            f"distribution, so these ratios are descriptive and do not test the magnitude predicted by Proposition 1. In short, the paired "
            f"experiment identifies the finite-pipeline effect τ, and Proposition 1 separately predicts the direction of the matching "
            f"Bayes-optimal shift. Their numerical agreement is a diagnostic, not an identification result (Supplementary Section S6).")



def table2_dose_rows():
    d = _v46(); rows = []
    for f in FAMS:
        rat = [d[f][f"{k}|320"]["pred"]["ratio_raw"] for k in PRIMARY]
        tau = [d[f][f"{k}|320"]["raw"] for k in PRIMARY]
        nsc = sum(x["n_sign_change"] for x in tau)
        rows.append(f"| Selection dose on training only; replicate-specific validation shared across doses | {f}; 320 selected recorded negatives; three primary concepts"
                    f"{'' if f == 'tabular' else ', ridge conditional mean'} | τ̂(1, −1) {s(min(x['tau_hat'] for x in tau))} to "
                    f"{s(max(x['tau_hat'] for x in tau))}; sign change in {nsc} of 60 replicates; descriptive slope ratio {u(min(rat))} to {u(max(rat))} |")
    for f in FAMS:
        cells = []
        for n in ("1000", "3000"):
            c = d[f][f"color_variegation|{n}"]
            cells.append(f"{int(n):,}: τ̂ {s(c['raw']['tau_hat'])} {ci(c['raw']['tau_ci95'])}, sign change in {c['raw']['n_sign_change']} of 20, "
                         f"mean {'crosses' if c['raw']['crosses_zero'] else 'does not cross'} zero, ratio {u(c['pred']['ratio_raw'])}")
        rows.append(f"| Selection dose, learning curve | {f}; color variegation | " + "; ".join(cells) + " |")
    return "\n".join(rows)


def bridge_sentence():
    d = _v22(); a = J("vr33_bridge_alt.json")["families"]; sm = J("vr34_semisynth.json")["families"]
    t_, i_ = d["families"]["tabular"], d["families"]["image"]
    sg = {k: sum(a[f][k]["n_concepts_975"] for f in FAMS) for k in ("mlp|all", "gbm|all")}
    cal = {k: [a[f][k]["concept_calibration"] for f in FAMS] for k in ("mlp|all", "gbm|all")}
    bs = {f: sm[f]["summary"]["bridge_slope"]["median"] for f in FAMS}; bg = {f: sm[f]["summary"]["bridge_slope_gbm"]["median"] for f in FAMS}
    return (f"Proposition 1 is exact only for Bayes-optimal learners, so for trained networks we examine direction first. With a perceptron "
            f"for ĝ, the predicted concept-level gap had the observed sign in at least 97.5 percent of joint resamples in {sg['mlp|all']} "
            f"of 10 combinations of concept and family. With gradient boosting, it did so in {sg['gbm|all']} of 10. Magnitude depended on the "
            f"propensity model, with calibration slopes of observed on predicted gap of {u(min(cal['mlp|all']))} to {u(max(cal['mlp|all']))} "
            f"and {u(min(cal['gbm|all']))} to {u(max(cal['gbm|all']))}. Lesion by lesion, the calibrated logit gap rose with log ĝ with slope "
            f"{u(t_['pointwise_slope'])} {ci(t_['pointwise_slope_ci'])} and {u(i_['pointwise_slope'])} {ci(i_['pointwise_slope_ci'])}. Even where the "
            f"identity holds exactly, in a semi-synthetic design, these slopes ranged from {u(min(list(bs.values()) + list(bg.values())))} "
            f"to {u(max(list(bs.values()) + list(bg.values())))} across propensity models (Supplementary Section S2). Direction thus agreed across propensity models, while size agreed only for some.")

def psi_sim_sentence():
    v = J("vr23_psi_sim.json")["summary"]["valid_floor"]
    st = J("vr28_psi_stress.json")["summary"]
    sms = [J("vr34_semisynth.json")["families"], J("vr34_semisynth_gbm.json")["families"]]
    wrong_valid = max([st[f"{sc}|valid"][f"{m}_wrong"] for sc in ("base", "adversarial") for m in ("oracle", "gbm", "mlp_platt")] + [v["oracle_wrong_sign"], v["plugin_wrong_sign"]])
    assert wrong_valid == 0, "có chứng nhận sai dấu dưới sàn hợp lệ; sửa câu"
    adv = st["adversarial|overstated"]
    ks = ("mlp_platt", "mlp_iso", "gbm_platt")
    cov = [sm[f]["summary"][k]["covers"] for sm in sms for f in FAMS for k in ks]
    wr = max(sm[f]["summary"][k]["wrong"] for sm in sms for f in FAMS for k in ks)
    gcov = [sms[1][f]["summary"]["gbm_platt"]["covers"] for f in FAMS]
    bias = [sm[f]["summary"][k]["bias_L"] for sm in sms for f in FAMS for k in ks]
    return (f"In synthetic populations no construction of the set certified the wrong sign under a valid floor, whereas an overstated floor "
            f"did in {pct(adv['oracle_wrong'])} of adversarial settings even with true nuisances. In semi-synthetic designs on the ISIC-2024 "
            f"inputs, with disease risk built from the perceptron or from gradient boosting, the share of settings in which the plug-in set "
            f"at the true floor contained the true target was {round(100 * min(cov))} to "
            f"{pct(max(cov))} across the three estimators of *q*, and {'none' if wr == 0 else f'up to {pct(wr)}'} certified the wrong sign. "
            f"Gradient boosting had the lowest containment, {round(100 * min(gcov))} to {pct(max(gcov))}, even when disease risk was built "
            f"from gradient boosting, and the plug-in ψ_L mostly lay below its oracle value, with mean differences from {s(min(bias))} to "
            f"{s(max(bias))} (Supplementary Section S2).")

def val_sentence():
    d19, d30 = _v19(), _v30()
    B = min(d30["B"].values())
    lab = lambda e: "Bonferroni" if e["robust_bonf"] else ("95" if e["robust_95"] else "no")
    ch = [(f, c, lab(d19["families"][f]["concepts"][c]), lab(d30["families"][f]["concepts"][c])) for f in FAMS for c in CL
          if lab(d19["families"][f]["concepts"][c]) != lab(d30["families"][f]["concepts"][c])]
    if not ch:
        return f"With validation patients also resampled, in {B:,} replicates per family, every robustness label in Table 1 was unchanged."
    desc = []
    for f, c, a, b in ch:
        e = d30["families"][f]["concepts"][c]
        desc.append(f"{lower(CL[c])} with {f} features" + (" was robust at the 95 percent level only" if (a, b) == ("Bonferroni", "95") else f" changed from {a} to {b}"))
    return (f"With validation patients also resampled, in {B:,} replicates per family, " + listing(desc) +
            ", because the Bonferroni interval of Δ_M0 then reached zero. Every other label was unchanged.")


def abs_robust():
    d19, d30 = _v19(), _v30(); d36 = J("vr36_subsample.json")["families"]
    c = "color_variegation"
    r95 = all(d19["families"][f]["concepts"][c]["robust_95"] and d30["families"][f]["concepts"][c]["robust_95"] and d36[f][c]["robust_95"] for f in FAMS)
    return (". Their intervals lay on opposite sides of zero at the 95 percent level in both feature families under every resampling scheme"
            if r95 else "")

def _joint_floor(jc, B):
    ok = [float(k) for k, v in sorted(jc.items(), key=lambda z: float(z[0])) if v >= 0.95 * B]
    return ok[0] if ok else None


def rr_sentence():
    d = J("vr35_marginal_rr.json"); B = d["B"]; d = d["populations"]
    c, tst = d["cohort"]["color_variegation"], d["test"]["color_variegation"]
    fc, ft = _joint_floor(c["joint_counts"], B), _joint_floor(tst["joint_counts"], B)
    k = f"{fc:.2f}"
    return (f"A second disease-relative result lives on the scale of the marginal association. It needs no model of *q* and only a floor "
            f"on the average malignant verification within each tertile, and it uses counts alone, so we compute it on the whole cohort. It "
            f"is a companion estimand on a different scale and population from ψ, not a check of ψ or Δ_M2. For color variegation the "
            f"recorded-label risk ratio between the outer tertiles was {u(c['rr_y'])} {ci(c['rr_y_ci95'])}, whereas among verified lesions the "
            f"recorded-label log odds ratio was {s(c['log_or_verified'])} {ci(c['log_or_verified_ci95'])}. The disease association was "
            f"identified as positive while the verified-only association was negative in {c['joint_counts'][k]:,} of {B:,} patient-cluster "
            f"resamples at a floor of {k}, the smallest floor reaching 95 percent. On the test population alone the ratio was "
            f"{u(tst['rr_y'])} {ci(tst['rr_y_ci95'])} and that floor {_fl(ft)}.")

def tail_sentence():
    d = J("vr38_logit_tail.json")["families"]["tabular"]
    pl, iso, gb = d["mlp_platt"], d["mlp_iso"], d["gbm_platt"]
    return (f"The dependence has a mechanism. Calibration constrains the expected number of events, not the mean of logit *q* in the "
            f"steep low-risk tail. In the lower tertile of color variegation with tabular features, Platt and isotonic calibration expected "
            f"{pl['0']['sum_q']:.1f} and {iso['0']['sum_q']:.1f} events against {pl['0']['observed']} observed, yet their mean logit *q* differed "
            f"by {abs(pl['0']['mean_logit_q'] - iso['0']['mean_logit_q']):.2f}. Gradient boosting missed even the tertile-level contrast, "
            f"expecting {gb['0']['sum_q']:.1f} and {gb['1']['sum_q']:.1f} events against {gb['0']['observed']} and {gb['1']['observed']}. The "
            f"logit-scale target is therefore weakly estimable in the rare-event tail.")

def abs_primary():
    d19, d30 = _v19(), _v30()
    both = [c for c in PRIMARY for f in ("image",) if d19["families"][f]["concepts"][c]["robust_bonf"] and d30["families"][f]["concepts"][c]["robust_bonf"]]
    fixed = [c for c in PRIMARY for f in ("image",) if d19["families"][f]["concepts"][c]["robust_bonf"] and not d30["families"][f]["concepts"][c]["robust_bonf"]]
    assert both == ["size"] and fixed == ["color_variegation"], "nhãn Bonferroni đổi; sửa câu tóm tắt"
    assert not any(d19["families"]["tabular"]["concepts"][c]["robust_bonf"] for c in PRIMARY)
    return ("After multiplicity adjustment the tertile-based reversal was robust for image-feature size under all resampling schemes, "
            "and for image-feature color variegation only with the validation set fixed")


def sigma_sentence():
    d = J("vr37_overlap_sigma.json")
    sw = [d["membership"][f"{nm}|{q}"]["switched"] for nm in ("mlp_tab", "mlp_img") for q in ("0.01", "0.05", "0.1")]
    assert all(v["m2_below"] for v in d["contrasts"].values())
    rob = lambda kind, nm: sum(d["contrasts"][f"{kind}|{nm}|{q}|color_variegation"]["robust_95"] for q in ("0.01", "0.05", "0.1"))
    rr = [rob(k, nm) for k in FAMS for nm in d["estimators"]]
    return (f"Support is itself estimated. With perceptrons trained on the tabular or on the image features as other estimates of σ, "
            f"{round(100 * min(sw))} to {pct(max(sw))} of test lesions changed membership. Under one test-patient bootstrap conditional on the "
            f"fitted learners, M2 stayed below zero in every combination, whereas the reversal of color variegation stayed robust at "
            f"{min(rr)} to {max(rr)} of the three thresholds depending on the estimate and family (Supplementary Section S6).")

def resample_sentence():
    """Nhãn của các phép lấy lại khác so với nhãn chính của Table 1; kiểm tra một seed (vr19), lấy lại cả val (vr30), lấy mẫu con (vr36)."""
    dp, d30, d19 = _vp(), _v30(), _v19(); d36 = J("vr36_subsample.json")["families"]
    lab = lambda e: "Bonferroni" if e["robust_bonf"] else ("95" if e["robust_95"] else "no")
    rank = {"no": 0, "95": 1, "Bonferroni": 2}
    ch = [(f, c) for f in FAMS for c in CL if lab(dp["families"][f]["concepts"][c]) != lab(d30["families"][f]["concepts"][c])]
    assert all(rank[lab(d30["families"][f]["concepts"][c])] < rank[lab(dp["families"][f]["concepts"][c])] for f, c in ch)
    down = [1 for f in FAMS for c in PRIMARY if (d36[f][c]["robust_bonf"], d36[f][c]["robust_95"]) < (dp["families"][f]["concepts"][c]["robust_bonf"], dp["families"][f]["concepts"][c]["robust_95"])]
    assert not down
    diff = [(f, c) for f in FAMS for c in CL
            if (dp["families"][f]["concepts"][c]["robust_bonf"], dp["families"][f]["concepts"][c]["robust_95"])
            != (d19["families"][f]["concepts"][c]["robust_bonf"], d19["families"][f]["concepts"][c]["robust_95"])]
    a = J("vr29_bootstrap_audit.json")["families"]
    se19 = max(v for f in FAMS for c in PRIMARY for v in a[f][c]["mc_se_endpoints"].values())
    txt = [f"Three checks vary the resampling. The {B19()}-replicate one-seed analysis targets the randomized one-seed training "
           f"procedure and had Monte Carlo standard errors of at most {u(se19)}."]
    if diff:
        txt.append("It agreed on every label except " + listing([f"{lower(CL[c])} with {f} features" for f, c in diff])
                   + ", whose one-seed Bonferroni interval of Δ_M0 was "
                   + listing([ci(d19['families'][f]['concepts'][c]['d0_ci_bonf']) for f, c in diff]) + ".")
    else:
        txt.append("It agreed on every label.")
    txt.append(f"Resampling validation patients as well, in {min(d30['B'].values()):,} one-seed replicates per family, "
               + ("changed no label." if not ch else "changed only the labels of "
                  + (f"{lower(CL[ch[0][1]])} with " + listing([f for f, _ in ch]) + " features" if len({c for _, c in ch}) == 1
                     else listing([f"{lower(CL[c])} with {f} features" for f, c in ch]))
                  + ": their Bonferroni intervals of Δ_M0 then reached zero."))
    txt.append("Half-sampling patients without replacement reversed no label, and we use it only as this check (Supplementary Section S6).")
    return " ".join(txt)


def abs_floor():
    d = J("vr30_q_bootstrap.json")["families"]
    v = [d[f]["concepts"]["color_variegation"][k]["point"] for f in FAMS for k in ("mlp_platt", "mlp_iso", "gbm_platt")]
    v = [x for x in v if x == x]
    return u(min(v)), u(max(v))


# ------------------------------------------------------------------ vòng 7
def _floor_rng(f):
    d = J("vr30_q_bootstrap.json")["families"][f]["concepts"]["color_variegation"]
    v = [d[k]["point"] for k in ("mlp_platt", "mlp_iso", "gbm_platt") if d[k]["point"] == d[k]["point"]]
    return f"{u(min(v))} to {u(max(v))}"


def abs_boot():
    d = J("vr30_q_bootstrap.json")["families"]
    v = [d[f]["concepts"]["color_variegation"][k]["lcb_floor"] for f in FAMS for k in ("mlp_platt", "mlp_iso", "gbm_platt")]
    fin = [x for x in v if x is not None and x == x]
    assert len(fin) < len(v), "mọi ước lượng đều có sàn bootstrap; sửa câu"
    return u(min(fin))


def _marg():
    d = J("vr35_marginal_rr.json"); B = d["B"]; c = d["populations"]["cohort"]["color_variegation"]
    return c, B, _joint_floor(c["joint_counts"], B)


def abs_marg_floor():
    c, B, fc = _marg()
    assert c["B_V"] > 2 * c["A_max95"], "B_V không lớn hơn nhiều so với A tối đa; sửa câu tóm tắt"
    return pct(fc)


def size_defs_sentence():
    d = J("vr9_closing.json")["families"]
    img = d["head_image"]["concepts"]["size"]
    col_ok = all(d[f]["concepts"]["color_variegation"][h]["M0"] > 0 > d[f]["concepts"]["color_variegation"][h]["M2"]
                 for f in ("head_tabular", "head_image", "lp", "ft")
                 for h in ("tertile", "quartile", "quintile", "median", "slope", "within_slope", "rank_slope"))
    assert col_ok and img["within_slope"]["M2"] > 0
    return (f"The two concepts are robust along different axes. Size with image features is the strongest multiplicity-adjusted result "
            f"but rests on the tertile definition: with slope definitions its M2 contrast was {s(img['slope']['M2'])} and, within "
            f"patients, {s(img['within_slope']['M2'])}. Color variegation reversed under all seven concept definitions in all four "
            f"families (Supplementary Section S4).")


def sigma_sentence():
    d = J("vr37_overlap_sigma.json"); qs = ("0.01", "0.05", "0.1")
    own = {"tabular": "mlp_tab", "image": "mlp_img"}
    ret = [d["thresholds"][f"{own[f]}|{q}"]["retained"] for f in FAMS for q in qs]
    assert all(v["m2_below"] for v in d["contrasts"].values())
    c = {f: [d["contrasts"][f"{f}|{own[f]}|{q}|color_variegation"] for q in qs] for f in FAMS}
    assert all(c[f][0]["robust_95"] and c[f][0]["d0"] > 0 and all(x["d0"] < 0 for x in c[f][1:]) for f in FAMS)
    assert all(d["contrasts"][f"image|{nm}|{q}|size"]["robust_95"] for nm in d["estimators"] for q in qs)
    neg = [x["d0"] for f in FAMS for x in c[f][1:]]
    return (f"With the input-matched estimate, which kept {round(100 * min(ret))} to {pct(max(ret))} of test lesions, M2 stayed below "
            f"zero throughout in test-patient intervals conditional on the fitted learners, whereas the M0 contrast of color variegation "
            f"was positive at the 1st percentile threshold but between {s(min(neg))} and {s(max(neg))} at the 5th and 10th. Size with image "
            f"features kept 95 percent intervals on opposite sides of zero at every threshold under every estimate of σ.")


def tail_sentence():
    d = J("vr38_logit_tail.json")["families"]["tabular"]
    pl, iso = d["mlp_platt"], d["mlp_iso"]
    return (f"Calibration approximately matches aggregate event risk, a sum of *q*. It does not match the mean of logit *q*, which is "
            f"steep near zero. In the lower tertile of color variegation with tabular features, Platt and isotonic calibration expected "
            f"{pl['0']['sum_q']:.1f} and {iso['0']['sum_q']:.1f} events against {pl['0']['observed']} observed. Yet their mean logit *q* "
            f"differed by {abs(pl['0']['mean_logit_q'] - iso['0']['mean_logit_q']):.2f} (Supplementary Section S7). In the rare-event "
            f"tail, the logit-scale target is therefore empirically unstable to the estimator of *q*.")


def psi_est_sentence():
    d = _v30()["families"]
    pt = {f: {k: d[f]["concepts"]["color_variegation"][k]["point"] for k in EST} for f in FAMS}
    lb = {f: {k: d[f]["concepts"]["color_variegation"][k]["lcb_floor"] for k in EST} for f in FAMS}
    ll = {f: {k: d[f]["diagnostics"][k]["logloss"] for k in EST} for f in FAMS}
    npos = sum(d["tabular"]["diagnostics"]["mlp_platt"]["pos_by_tertile"]["color_variegation"])
    assert all(max(ll[f], key=ll[f].get) == "gbm_platt" for f in FAMS), "gradient boosting không phải tệ nhất; sửa câu"
    assert lb["image"]["gbm_platt"] is None or lb["image"]["gbm_platt"] != lb["image"]["gbm_platt"]
    return (f"The plug-in tipping floor moved with the estimator of *q* far more than with sampling (Table 2). For the tabular-input "
            f"target, the point floor was {u(pt['tabular']['mlp_iso'])} with isotonic calibration and {u(pt['tabular']['gbm_platt'])} with "
            f"gradient boosting, against {u(pt['tabular']['mlp_platt'])} with Platt calibration. For the image-feature target, it was "
            f"{u(pt['image']['mlp_iso'])} and {u(pt['image']['gbm_platt'])} against {u(pt['image']['mlp_platt'])}. With "
            f"gradient boosting for the image-feature target, no floor up to one made "
            f"ψ_L positive in 95 percent of replicates, so nuisance uncertainty cannot be summarized by one threshold. Gradient boosting had the poorest calibration of "
            f"tertile-level event counts among the three and the most conservative tipping behavior (Supplementary Section S7). We "
            f"report it as a sensitivity specification rather than privileging any nuisance model.")


def psi_support_sentence():
    d = _v30()["families"]; tw = _v25()
    sup = {f: [_nn(d[f]["concepts"]["color_variegation"]["mlp_platt"]["support"][q]["point"]) for q in ("0.01", "0.05", "0.1")] for f in FAMS}
    def fmt(v):
        got = [(q, x) for q, x in zip(("1st", "5th", "10th"), v) if x is not None]
        miss = [q for q, x in zip(("1st", "5th", "10th"), v) if x is None]
        a = (listing([u(x) for _, x in got]) + " at the " + listing([q for q, _ in got]) + (" percentile threshold" if len(got) == 1 else " percentile thresholds")) if got else ""
        b = "was not reached below one at the " + listing(miss) if miss else ""
        return a + (" and " + b if a and b else b)
    w = {f: tw["families"][f]["color_variegation"]["two_floor"]["0.01"]["boundary_s_low_by_s_high"]["0.9"] for f in FAMS}
    return (f"Within the region supported by verified training lesions the primary point floor rose to {fmt(sup['tabular'])} for the tabular-input "
            f"target, and to {fmt(sup['image'])} for the image-feature target. An exploratory analysis with two floors is in Supplementary Section S7.")


def psi_sim_sentence():
    v = J("vr23_psi_sim.json")["summary"]["valid_floor"]
    st = J("vr28_psi_stress.json")["summary"]
    sms = [J("vr34_semisynth.json")["families"], J("vr34_semisynth_gbm.json")["families"]]
    lo = J("vr34_semisynth_local.json")["families"]
    wrong_valid = max([st[f"{sc}|valid"][f"{m}_wrong"] for sc in ("base", "adversarial") for m in ("oracle", "gbm", "mlp_platt")] + [v["oracle_wrong_sign"], v["plugin_wrong_sign"]])
    assert wrong_valid == 0, "có chứng nhận sai dấu dưới sàn hợp lệ; sửa câu"
    adv = st["adversarial|overstated"]
    ks = ("mlp_platt", "mlp_iso", "gbm_platt")
    cov = [sm[f]["summary"][k]["covers"] for sm in sms for f in FAMS for k in ks]
    wr = max(sm[f]["summary"][k]["wrong"] for sm in sms for f in FAMS for k in ks)
    bias = [sm[f]["summary"][k]["bias_L"] for sm in sms for f in FAMS for k in ks]
    assert wr == 0 and all("summary" in lo[f] for f in FAMS)
    lc_or = [lo[f]["summary"]["oracle"]["covers"] for f in FAMS]
    lw = max([lo[f]["summary"]["oracle"]["wrong"] for f in FAMS] + [lo[f]["summary"][k]["wrong"] for f in FAMS for k in ks])
    assert lw == 0
    return (f"Proposition 2 identifies a population set, but its plug-in estimate need not be reliable. An overstated floor "
            f"certified the wrong sign in {pct(adv['oracle_wrong'])} of adversarial synthetic settings even with true nuisances. "
            f"In semi-synthetic designs on the ISIC-2024 inputs, disease risk was built from the perceptron or from gradient boosting. "
            f"No false-sign certification occurred at the true floor. However, the plug-in sets contained the true target in only "
            f"{round(100 * min(cov))} to {pct(max(cov))} of settings. Their lower endpoints were mostly below the oracle ones (mean "
            f"differences {s(min(bias))} to {s(max(bias))}), so they have no demonstrated nominal coverage. In one design, the floor "
            f"failed only among the 30 percent of lesions with the lowest verification propensity. There, even the oracle set contained the true target in only "
            f"{round(100 * min(lc_or))} to {pct(max(lc_or))} of settings (Supplementary Section S2).")


def rr_sentence():
    c, B, fc = _marg()
    tst = J("vr35_marginal_rr.json")["populations"]["test"]["color_variegation"]
    ft = _joint_floor(tst["joint_counts"], B)
    k = f"{fc:.2f}"
    assert c["verified_negative_count"] == B
    return (f"This analysis is neither an estimator nor a check of ψ, and it does not validate Proposition 2. It uses the whole "
            f"cohort rather than the learner's evaluation population. It asks a different question: whether the disease "
            f"association between the outer tertiles has the sign opposite to the verified-only association. Because RR_Y = RR_D·*A* "
            f"exactly (Supplementary Section S1), the disease risk ratio exceeds one when *A* < RR_Y. A floor π₀¹ ≥ *s*_T on the "
            f"average malignant verification in the lower tertile alone gives *A* ≤ 1/*s*_T. The analysis uses counts only. For "
            f"color variegation RR_Y was {u(c['rr_y'])} {ci(c['rr_y_ci95'])}, whereas the verified-only log odds ratio was "
            f"{s(c['log_or_verified'])} {ci(c['log_or_verified_ci95'])}. The marginal association reversal held in "
            f"{c['joint_counts'][k]:,} of {B:,} patient-cluster resamples at a lower-tertile floor of {k}. This is the 95 percent resampling "
            f"stability threshold on a grid of step 0.05. On the continuous *A* scale, it corresponds to about {u(c['A_max95'])}. "
            f"This threshold is not a confidence bound for the floor, and nothing controls error for the choice of concept and analysis, "
            f"both made after the primary results had been seen. On the test population alone the threshold was {_fl(ft)}.")


def seed_sentence():
    d = J("vr39_seed_variance.json")["families"]; d19 = _v19()["families"]
    n = min(d[f]["n_reps"] for f in FAMS)
    same = all(d[f]["concepts"][c]["avg3"]["robust_bonf"] == d[f]["concepts"][c]["single"]["robust_bonf"] == d19[f]["concepts"][c]["robust_bonf"]
               and d[f]["concepts"][c]["avg3"]["robust_95"] == d[f]["concepts"][c]["single"]["robust_95"] == d19[f]["concepts"][c]["robust_95"]
               for f in FAMS for c in PRIMARY)
    assert same, "nhãn trung bình ba seed khác; sửa câu"
    return (f"Refitting the first {n:,} replicates per family with three seeds and "
            f"bootstrapping the three-seed average, as the point estimate is computed, gave the same labels as the primary analysis in all six primary cells, so the conclusions do not depend on this approximation "
            f"(Supplementary Section S6).")


def composition_sentence():
    d = J("vr40_support_composition.json"); qs = ("0.01", "0.05", "0.1"); ests = ("nuisance", "mlp_tab", "mlp_img")
    c = "color_variegation"
    full = {f: d["full"][f"{f}|M0|{c}"]["est"] for f in FAMS}
    tr0 = {f: [d["support"][f"{f}|M0|{nm}|{q}|{c}"]["transported"] for nm in ests for q in qs] for f in FAMS}
    tr2 = [d["support"][f"{f}|M2|{nm}|{q}|{c}"]["transported"] for f in FAMS for nm in ests for q in qs]
    assert all(max(tr0[f]) < full[f] for f in FAMS) and max(tr2) < 0
    return (f"Restriction also changes the composition of each tertile. Reweighting the supported lesions of each tertile to the "
            f"full-population distribution of the five measured concepts did not restore the M0 contrast of color variegation in any of the nine "
            f"settings: it ranged from {s(min(tr0['tabular']))} to "
            f"{s(max(tr0['tabular']))} with tabular and from {s(min(tr0['image']))} to {s(max(tr0['image']))} with image features, "
            f"against {s(full['tabular'])} and {s(full['image'])} on the full population, whereas the reweighted M2 contrast stayed "
            f"between {s(min(tr2))} and {s(max(tr2))} (Supplementary Section S6). The loss of the color learner reversal in "
            f"better-supported regions coincided with a smaller M0 contrast among lesions that are more likely to be verified.")


def partial_sentence():
    d = J("vr40_support_composition.json")["partial_full"]
    v = {f: d[f"{f}|M2|color_variegation"]["est"] for f in FAMS}
    return (f"The tertile contrast is marginal over the other concepts; balancing the tertiles on the other four concepts moved the M2 "
            f"contrast of color variegation to {s(v['tabular'])} with tabular and {s(v['image'])} with image features, so the contrast "
            f"is not the effect of one concept with the others held fixed (Supplementary Section S6).")


def local_sentence():
    lo = J("vr34_semisynth_local.json")["families"]
    lc = [lo[f]["summary"]["oracle"]["covers"] for f in FAMS]
    assert max(lc) < 0.8
    return ("A floor that fails only where verification is rarest lowered even the oracle containment (Section IV-F). The "
            "two-floor analysis of Supplementary Section S7 parameterizes this assumption more flexibly without testing it.")


def site_sentence_marg():
    d = J("vr41_marginal_site.json")["concepts"]["color_variegation"]
    st = d["standardized"]; lo = [v["joint_floor"] for v in d["loso"].values()]
    est = [v for v in d["by_site"].values() if v["rr_y"] is not None]
    npos_or = sum(1 for v in est if v["log_or_verified"] is not None and v["log_or_verified"] > 0)
    nmiss = len(d["by_site"]) - len(est)
    big = sorted(d["by_site"].values(), key=lambda v: -sum(v["n_pos"]))[:2]
    word = {1: "one", 2: "two", 3: "three"}
    w6 = {5: "five", 6: "six", 7: "seven"}
    return (f"Under a common lower-tertile floor assumed to hold within every observed site, the site-standardized whole-cohort "
            f"threshold was {u(st['joint_floor'])}. Leaving out one site at a time, it ranged from {u(min(lo))} to {u(max(lo))}. "
            f"This is a mixture estimand for the observed sites, not evidence of a reversal that holds in each site. Site-specific RR_Y "
            f"ranged from {u(min(v['rr_y'] for v in est))} to {u(max(v['rr_y'] for v in est))} across the {w6[len(est)]} estimable sites. "
            f"The two sites with the most malignant lesions had {u(big[0]['rr_y'])} and {u(big[1]['rr_y'])}, implying point floors of "
            f"{u(big[0]['floor'])} and {u(big[1]['floor'])}. {word[nmiss].capitalize()} site could not be estimated, and in {word[npos_or]} "
            f"site the verified-only log odds ratio was positive (Supplementary Section S7).")


def benchmark_sentence():
    d = J("vr41_marginal_site.json")["concepts"]["color_variegation"]["logit_benchmark"]
    c = J("vr35_marginal_rr.json")["populations"]["cohort"]["color_variegation"]
    return (f"Whether such a floor is plausible depends on how appearance dependence is transported from benign to malignant "
            f"verification, which the data cannot identify. The crude whole-cohort benign ratio *B*_V was {u(c['B_V'])} {ci(c['B_V_ci95'])}. On a "
            f"ratio scale this would exceed every *A* compatible with π₀¹ above {u(d['ratio_ceiling_p0'])}. With the same logit gradient, "
            f"log *B*_V, *A* stays below {u(d['A_max95'])} once π₀¹ ≥ {u(d['p0_threshold'])} (Supplementary Fig. S3). Both are "
            f"benchmarks, not estimates of *A*.")



def balanced_sentence():
    d = J("vr40_support_composition.json")["partial_full"]
    g = lambda f, m, c: d[f"{f}|{m}|{c}"]
    sep = lambda f, c: (g(f, "M0", c)["ci"][0] > 0 and g(f, "M2", c)["ci"][1] < 0)
    assert sep("tabular", "color_variegation") and not sep("image", "size") and not sep("image", "color_variegation")
    return (f"Balancing the tertiles on the other four measured concepts changes the estimand. This removed the reversal of size "
            f"with image features (M0 {s(g('image', 'M0', 'size')['est'])}, M2 {s(g('image', 'M2', 'size')['est'])}) and nearly that of "
            f"color variegation with image features (M2 {s(g('image', 'M2', 'color_variegation')['est'])}). Color variegation "
            f"with tabular features kept separated signs. These intervals condition on the fitted learners and are not part of the "
            f"primary joint-bootstrap multiplicity analysis (Supplementary Section S6).")


def sharp_sentence():
    d = J("vr42_sharp_weighted.json")["isic"]
    c = "color_variegation"
    tb, im = d[f"tabular|{c}"], d[f"image|{c}"]
    assert tb["sharp_plugin"]["s_star"] == tb["tertile_formula"]["s_star"] and im["sharp_plugin"]["s_star"] < im["tertile_formula"]["s_star"]
    return ("For the image-feature target, these floors come from the outer stratum formula. An exploratory estimated-weight "
            "approximation to the sharp set gave narrower bounds. Its finite-sample validity was not established, so it is not "
            "used for certification (Supplementary Section S7).")


def overlap_paragraph():
    d37 = J("vr37_overlap_sigma.json"); qs = ("0.01", "0.05", "0.1")
    own = {"tabular": "mlp_tab", "image": "mlp_img"}
    ret = [d37["thresholds"][f"{own[f]}|{q}"]["retained"] for f in FAMS for q in qs]
    assert all(v["m2_below"] for v in d37["contrasts"].values())
    c = {f: [d37["contrasts"][f"{f}|{own[f]}|{q}|color_variegation"] for q in qs] for f in FAMS}
    assert all(c[f][0]["d0"] > 0 and all(x["d0"] < 0 for x in c[f][1:]) for f in FAMS)
    assert all(d37["contrasts"][f"image|{nm}|{q}|size"]["robust_95"] for nm in d37["estimators"] for q in qs)
    neg = [x["d0"] for f in FAMS for x in c[f][1:]]
    d = _v19(); rt = _ret(); qq = sorted(rt, key=float)
    n_m2 = n_cells = m0zero = 0
    for fam in FAMS:
        for k in PRIMARY:
            for q in qq:
                v = d["families"][fam]["concepts"][k]["support"][q]; n_cells += 1
                n_m2 += v["d2_ci95"][1] < 0; m0zero += v["d0_ci95"][0] <= 0
    d40 = J("vr40_support_composition.json"); ests = ("nuisance", "mlp_tab", "mlp_img"); cc = "color_variegation"
    full = {f: d40["full"][f"{f}|M0|{cc}"]["est"] for f in FAMS}
    tr0 = [d40["support"][f"{f}|M0|{nm}|{q}|{cc}"]["transported"] for f in FAMS for nm in ests for q in qs]
    tr2 = [d40["support"][f"{f}|M2|{nm}|{q}|{cc}"]["transported"] for f in FAMS for nm in ests for q in qs]
    assert max(tr2) < 0 and all(max(d40["support"][f"{f}|M0|{nm}|{q}|{cc}"]["transported"] for nm in ests for q in qs) < full[f] for f in FAMS)
    return (f"M2 learns from verified lesions but is evaluated on the whole test population, which could force extrapolation. We "
            f"therefore restricted the test population to lesions whose estimated verification propensity σ̂ reached the 1st, 5th "
            f"or 10th percentile among verified training lesions. The theory-matched σ̂ is fitted on each learner's own input, as in "
            f"Proposition 2, and kept {round(100 * min(ret))} to {pct(max(ret))} of test lesions. A second σ̂ on the tabular features "
            f"gives a common support that admits joint intervals. The M2 contrast stayed below zero throughout. Its joint intervals "
            f"were below zero in {n_m2} of {n_cells} combinations of primary comparison and threshold. Size with image features kept "
            f"95 percent intervals on opposite sides of zero at every threshold under every estimate of σ. The M0 contrast of color "
            f"variegation fell instead. With the input-matched σ̂, it was between {s(min(neg))} and {s(max(neg))} at the 5th and 10th "
            f"thresholds. Under the common support, the joint interval of M0 reached zero in {m0zero} of {n_cells} combinations. "
            f"Standardizing the supported lesions on the five measured concepts did not restore it. It ranged from {s(min(tr0))} to "
            f"{s(max(tr0))}, against {s(full['tabular'])} and {s(full['image'])} on the full population, while the standardized M2 "
            f"contrast stayed between {s(min(tr2))} and {s(max(tr2))}. In better-supported regions, the loss of the color learner "
            f"reversal thus coincided with a smaller M0 contrast among lesions more likely to be verified. The restriction changes the "
            f"evaluation population and does not identify why. The full-population learner reversal describes the held-out test "
            f"population, and the thresholds are a sensitivity analysis, not a proof of positivity (Supplementary Section S6).")

NUM = {"overlap_paragraph": overlap_paragraph, "sharp_sentence": sharp_sentence, "balanced_sentence": balanced_sentence, "composition_sentence": composition_sentence, "partial_sentence": partial_sentence, "local_sentence": local_sentence, "site_sentence_marg": site_sentence_marg, "benchmark_sentence": benchmark_sentence, "floor_tab": lambda: _floor_rng("tabular"), "floor_img": lambda: _floor_rng("image"), "abs_boot": abs_boot, "size_defs_sentence": size_defs_sentence, "seed_sentence": seed_sentence, "resample_sentence": resample_sentence, "sigma_sentence": sigma_sentence, "abs_primary": lambda: abs_primary(), "abs_marg_floor": abs_marg_floor, "tail_sentence": tail_sentence, "concl_dose": lambda: ", and with tabular features at a rate that approached the predicted one as the training sample grew" if _tab_converges() else "", "abs_dose2": abs_dose2, "contrib_dose2": contrib_dose2, "overshoot_detail": overshoot_detail, "abs_floor_lo": lambda: abs_floor()[0], "abs_floor_hi": lambda: abs_floor()[1], "B30": B30, "subsample_sentence": subsample_sentence, "psi_primary_sentence": psi_primary_sentence, "psi_est_sentence": psi_est_sentence, "psi_support_sentence": psi_support_sentence, "val_sentence": val_sentence, "rr_sentence": rr_sentence, "B_primary": B_primary, "B19": B19, "mc_sentence": mc_sentence, "abs_dose": abs_dose, "contrib_dose": contrib_dose, "abs_robust": abs_robust, "abs_sstar": abs_sstar, "jb_sentence": jb_sentence, "mc_rule": mc_rule, "abs_inference": abs_inference, "tau_sentence": tau_sentence, "table1_mc": table1_mc, "mc_text": mc_text, "psi_sentence": psi_sentence,
       "support_sentence": support_sentence, "dose_sentence": dose_sentence, "arms_sentence": arms_sentence,
       "bridge_sentence": bridge_sentence, "site_sentence": site_sentence, "psi_sim_sentence": psi_sim_sentence,
       "table2_rows": table2_rows}
TABLE = {"main_reversal": t_main_reversal, "psi_est": t_psi_est}


# ---------------------------------------------------------------------------------------------------------------------
# Revision: exact bounds, nuisance inputs, expected dose counts, site weights and Monte Carlo resolution (vr47, vr48).
# Each function below replaces an earlier one of the same name or adds a new placeholder.
# ---------------------------------------------------------------------------------------------------------------------
import glob as _glob


def nuis_sentence():
    d = J("vr48_nuisance_audit.json")["families"]
    assert all(d[f]["s_star"]["platt"] == d[f]["s_star"]["platt_sigma_input"] for f in FAMS)
    mx = max(v["share_lower_tertile_second_branch"] for f in FAMS for v in d[f]["branch"].values())
    assert mx < 0.0001 + 1e-12
    return ("For the image-feature target this σ̂ is not on the learner's input. It enters only through the second branch of *p̄*, "
            "which was active for at most 0.01 percent of lower-tertile test lesions at the point tipping floor. An input-matched σ̂ "
            "left the tipping floors unchanged (Supplementary Section S7).")


def _labels(e):
    return "Bonferroni" if e["robust_bonf"] else ("95" if e["robust_95"] else "no")


def resample_sentence():
    dp, d30, d19 = _vp(), _v30(), _v19(); d47 = J("vr47_counts_audit.json")["allsplits_mc"]
    a = J("vr29_bootstrap_audit.json")["families"]
    se19 = max(v for f in FAMS for c in PRIMARY for v in a[f][c]["mc_se_endpoints"].values())
    diff19 = [(f, c) for f in FAMS for c in CL if _labels(dp["families"][f]["concepts"][c]) != _labels(d19["families"][f]["concepts"][c])]
    assert diff19 == [("tabular", "color_variegation")]
    for f in FAMS:
        for c in PRIMARY:
            assert {"Bonferroni": "Bonferroni", "95": "95", "no": "no"}[d47[f][c]["label"]] == _labels(d30["families"][f]["concepts"][c])
    ch = [(f, c) for f in FAMS for c in PRIMARY if _labels(d30["families"][f]["concepts"][c]) != _labels(d19["families"][f]["concepts"][c])]
    assert ch == [("image", "color_variegation")]
    e = d47["image"]["color_variegation"]
    assert e["reproduced"] < 0.95 and all(d47[f][c]["reproduced"] >= 0.95 for f in FAMS for c in PRIMARY if (f, c) not in ch)
    d36 = J("vr36_subsample.json")["families"]
    sep = [(f, c) for f in FAMS for c in PRIMARY if dp["families"][f]["concepts"][c]["robust_bonf"] or _labels(d19["families"][f]["concepts"][c]) == "Bonferroni"]
    assert all(d36[f][c]["robust_bonf"] for f, c in sep)
    return (f"Three checks vary the resampling. The {B19()}-replicate one-seed analysis targets the randomized one-seed training "
            f"procedure and had Monte Carlo standard errors of at most {u(se19)}. It agreed on every label except color variegation "
            f"with tabular features, whose one-seed Bonferroni interval of Δ_M0 was "
            f"{ci(d19['families']['tabular']['concepts']['color_variegation']['d0_ci_bonf'])}. A second check also resampled "
            f"validation patients, independently within each split, in {min(d30['B'].values()):,} one-seed replicates per family. "
            f"Against the one-seed check, it changed only the label of color variegation with image features, from Bonferroni to "
            f"95 percent only. This change is not resolved. The lower Bonferroni endpoint of Δ_M0 was {s(e['d0_bonf'][0])}, each "
            f"Bonferroni tail held about four replicates, and the new label was reproduced in only {pct(e['reproduced'])} of "
            f"Monte Carlo resamples. Half-sampling patients without replacement kept every bootstrap sign-separated cell separated, "
            f"and we use it only as this check (Supplementary Section S6).")


def size_defs_sentence():
    d = J("vr9_closing.json")["families"]
    img = d["head_image"]["concepts"]["size"]
    H = ("tertile", "quartile", "quintile", "median", "slope", "within_slope", "rank_slope")
    ok = lambda c: all(d[f]["concepts"][c][h]["M0"] > 0 > d[f]["concepts"][c][h]["M2"] for f in ("head_tabular", "head_image", "lp", "ft") for h in H)
    assert ok("color_variegation") and ok("lesion_skin_contrast") and not ok("size") and img["within_slope"]["M2"] > 0
    return (f"The two concepts are robust along different axes. Size with image features is the strongest multiplicity-adjusted result "
            f"but rests on the tertile definition: with slope definitions its M2 contrast was {s(img['slope']['M2'])} and, within "
            f"patients, {s(img['within_slope']['M2'])}. Color variegation and lesion-skin contrast kept opposite point-estimate signs "
            f"under all seven concept definitions in all four families. These are point estimates conditional on the fitted models "
            f"(Supplementary Section S4).")


def arms_sentence():
    d = _v21()
    cells = [(f, a) for f in FAMS for a in ("ver", "flag")]
    ag = sum(d["families"][f]["arms"][a]["summary"]["sign_agreement"] for f, a in cells)
    mad = [d["families"][f]["arms"][a]["summary"]["mean_abs_diff"] for f, a in cells]
    return (f"Proposition 1 predicted the sign of the shift from the random arm in {ag} of {5 * len(cells)} combinations of arm, family "
            f"and concept. Across the four combinations of arm and family, the mean absolute difference between observed and "
            f"predicted shifts ranged from {u(min(mad))} to {u(max(mad))}.")


def _dose_reps():
    out = {}
    for p in _glob.glob(os.path.join(os.path.dirname(HERE), "Result", "vr46", "*_320.json")):
        x = json.load(open(p)); k = x["concept"]
        M = np.array([[r[k] for r in x["reps"][i]["raw"]] for i in x["reps"]])
        n = np.array([x["reps"][i]["n_neg"] for i in x["reps"]])
        out[(x["family"], k)] = (M, n)
    assert len(out) == 6
    return out


_dose_sentence_old = dose_sentence


def dose_sentence():
    txt = _dose_sentence_old()
    R_ = _dose_reps()
    nmin = min(int(n.min()) for _, n in R_.values()); nmax = max(int(n.max()) for _, n in R_.values())
    mono_mean = all(np.all(np.diff(M.mean(0)) < 0) for M, _ in R_.values())
    sh = [float(np.mean(np.all(np.diff(M, axis=1) < 0, axis=1))) for M, _ in R_.values()]
    assert mono_mean
    a = ("With 320 selected recorded negatives, close to the training size of the biopsy-only regime, τ̂_k(1, −1) of the selected "
         "concept ranged from")
    assert a in txt
    txt = txt.replace(a, f"The design fixes 320 recorded negatives in expectation; realized counts ranged from {nmin} to {nmax} per fit. "
                         "At this size, close to the training size of the biopsy-only regime, τ̂_k(1, −1), the paired difference between "
                         "the two extreme doses, of the selected concept ranged from")
    b = ", and every 95 percent interval lay below "
    assert b in txt
    txt = txt.replace(b, ", and every upper 95 percent endpoint was at most ")
    c = "At this size, the mean contrast of the selected concept crossed zero in"
    assert c in txt
    txt = txt.replace(c, f"The mean contrast of the selected concept decreased at each of the four steps between doses in 6 of 6 "
                         f"combinations, and within single replicates it did so in {round(100 * min(sh))} to {pct(max(sh))} of replicates. "
                         f"The mean contrast crossed zero in")
    txt = txt.replace("With 3,000 selected recorded negatives", "With 3,000 expected recorded negatives")
    txt = txt.replace("times the prediction with 320 recorded negatives", "times the prediction with 320 expected recorded negatives")
    return txt


_table2_dose_rows_old = table2_dose_rows


def table2_dose_rows():
    return _table2_dose_rows_old().replace("320 selected recorded negatives", "320 expected recorded negatives")


_table2_rows_old = table2_rows


def table2_rows():
    t = _table2_rows_old()
    old = "6 of 6 attenuated, P(signs differ) at most 0.04"
    assert old in t
    return t.replace(old, "smaller M2 point contrast in 6 of 6 symptoms, each with opposite signs in at most 4 percent of resamples")


def bridge_sentence():
    d = _v22(); a = J("vr33_bridge_alt.json")["families"]
    sms = [J("vr34_semisynth.json")["families"], J("vr34_semisynth_gbm.json")["families"]]
    t_, i_ = d["families"]["tabular"], d["families"]["image"]
    sg = {k: sum(a[f][k]["n_concepts_975"] for f in FAMS) for k in ("mlp|all", "gbm|all")}
    cal = {k: [a[f][k]["concept_calibration"] for f in FAMS] for k in ("mlp|all", "gbm|all")}
    est = [sm[f]["summary"][k]["median"] for sm in sms for f in FAMS for k in ("bridge_slope", "bridge_slope_gbm")]
    tru = [sm[f]["summary"]["bridge_slope"]["true_g_median"] for sm in sms for f in FAMS]
    return (f"Proposition 1 is exact only for Bayes-optimal learners, so for trained networks we examine direction first. With a perceptron "
            f"for ĝ, the predicted concept-level gap had the observed sign in at least 97.5 percent of joint resamples in {sg['mlp|all']} "
            f"of 10 combinations of concept and family. With gradient boosting, it did so in {sg['gbm|all']} of 10. Magnitude depended on the "
            f"propensity model, with calibration slopes of observed on predicted gap of {u(min(cal['mlp|all']))} to {u(max(cal['mlp|all']))} "
            f"and {u(min(cal['gbm|all']))} to {u(max(cal['gbm|all']))}. Lesion by lesion, the calibrated logit gap rose with log ĝ with slope "
            f"{u(t_['pointwise_slope'])} {ci(t_['pointwise_slope_ci'])} and {u(i_['pointwise_slope'])} {ci(i_['pointwise_slope_ci'])}. In "
            f"semi-synthetic designs where the identity holds exactly, the median slopes ranged from {u(min(est))} to {u(max(est))} across "
            f"the two designs and two propensity models, and from {u(min(tru))} to {u(max(tru))} on the true log *g* (Supplementary "
            f"Section S2). Direction thus agreed across propensity models, while size agreed only for some. These results hold for the "
            f"five concepts and two learner families examined.")


def site_sentence():
    a = J("vr20_audit.json")
    h = a["site_heterogeneity"]["color_variegation"]
    assert h["range"][0] > 0
    lo = a["leave_one_site_out"]
    assert min(v["color_variegation"][0] for f in lo for v in lo[f].values()) > 0 > max(v["color_variegation"][1] for f in lo for v in lo[f].values())
    return (f"Between the outer tertiles of color variegation, the adjusted log odds ratio of verification among recorded negatives "
            f"was positive in all {h['k']} acquisition sites where it could be estimated. It approximates log *B*_V when verification is "
            f"rare. Its pooled value was {u(h['pooled_DL'])} {ci(h['pooled_ci'])}, with substantial heterogeneity (I² = {u(h['I2'])}). "
            f"Two further sites were not estimable. Leaving out one site at a time and retraining kept the signs of both color "
            f"variegation contrasts in both families (Supplementary Section S6).")


_overlap_old = overlap_paragraph


def overlap_paragraph():
    t = _overlap_old()
    d37 = J("vr37_overlap_sigma.json")["contrasts"]; d40 = J("vr40_support_composition.json")["support"]
    qs = ("0.01", "0.05", "0.1")
    raw = [d37[f"tabular|mlp_img|{q}|color_variegation"]["d0"] for q in qs]
    tr = [d40[f"tabular|M0|mlp_img|{q}|color_variegation"]["transported"] for q in qs]
    assert min(raw) > 0 and min(tr) > 0
    old = ("In better-supported regions, the loss of the color learner reversal thus coincided with a smaller M0 contrast among "
           "lesions more likely to be verified.")
    assert old in t
    return t.replace(old, f"Under the common and input-matched σ̂, the loss of the color learner reversal in better-supported regions "
                          f"thus coincided with a smaller M0 contrast among lesions more likely to be verified. This is not universal. "
                          f"With σ̂ fitted on image features, the tabular-feature M0 contrast stayed between {s(min(raw))} and "
                          f"{s(max(raw))}, and between {s(min(tr))} and {s(max(tr))} after standardization.")


def sharp_sentence():
    d = J("vr42_sharp_weighted.json")["isic"]
    c = "color_variegation"
    tb, im = d[f"tabular|{c}"], d[f"image|{c}"]
    assert tb["sharp_plugin"]["s_star"] == tb["tertile_formula"]["s_star"] and im["sharp_plugin"]["s_star"] < im["tertile_formula"]["s_star"]
    return ("For the image-feature target, these floors come from the outer stratum formula. An exploratory estimated-weight "
            "approximation to the sharp set gave narrower bounds. Its finite-sample validity was not established, so we do not use it "
            "to report a sign (Supplementary Section S7).")


def _dq():
    d = J("vr38_logit_tail.json")["families"]
    return {f: {k: d[f][k]["1"]["mean_logit_q"] - d[f][k]["0"]["mean_logit_q"] for k in EST} for f in FAMS}


def psi_est_sentence():
    d = _v30()["families"]
    pt = {f: {k: d[f]["concepts"]["color_variegation"][k]["point"] for k in EST} for f in FAMS}
    ll = {f: {k: d[f]["diagnostics"][k]["logloss"] for k in EST} for f in FAMS}
    assert all(max(ll[f], key=ll[f].get) == "gbm_platt" for f in FAMS)
    dq = _dq()
    assert all(abs(np.exp(-dq[f][k]) - pt[f][k]) < 0.03 for f in FAMS for k in EST)
    return (f"The plug-in tipping floor also moved with the estimator of *q* (Table 2). For the tabular-input target, the point floor "
            f"was {u(pt['tabular']['mlp_iso'])} with isotonic calibration and {u(pt['tabular']['gbm_platt'])} with gradient boosting, "
            f"against {u(pt['tabular']['mlp_platt'])} with Platt calibration. For the image-feature target, it was "
            f"{u(pt['image']['mlp_iso'])} and {u(pt['image']['gbm_platt'])} against {u(pt['image']['mlp_platt'])}. Each point floor lies "
            f"within 0.03 of exp(−Δ_q), computed from the mean logit *q* in the two strata. This approximation explains the point "
            f"estimates, and the floors themselves come from the exact bound. With gradient boosting for the image-feature target, no "
            f"floor up to one made ψ_L positive in 95 percent of replicates, so nuisance uncertainty cannot be summarized by one "
            f"threshold. Gradient boosting had the poorest calibration of tertile-level event counts among the three and the most "
            f"conservative tipping behavior (Supplementary Section S7). We report it as a sensitivity specification rather than "
            f"privileging any nuisance model.")


def tail_sentence():
    d = J("vr38_logit_tail.json")["families"]["tabular"]
    pl, iso = d["mlp_platt"], d["mlp_iso"]
    a = J("vr48_nuisance_audit.json")["families"]
    t = a["tabular"]
    assert a["image"]["stats_mean_over_seeds"]["iso_at_lower"] == 0
    return (f"Calibration approximately matches aggregate event risk, a sum of *q*. It does not match the mean of logit *q*, which is "
            f"steep near zero. In the lower tertile of color variegation with tabular features, Platt and isotonic calibration expected "
            f"{pl['0']['sum_q']:.1f} and {iso['0']['sum_q']:.1f} events against {pl['0']['observed']} observed. Yet their mean logit *q* "
            f"differed by {abs(pl['0']['mean_logit_q'] - iso['0']['mean_logit_q']):.2f}. Isotonic calibration put {pct(t['stats_mean_over_seeds']['iso_at_lower'])} "
            f"of tabular test lesions at its lower bound of 10⁻⁶. Moving that bound to 10⁻⁵ or 10⁻⁷ moved the point floor from "
            f"{u(t['s_star']['iso_1e-6'])} to {u(t['s_star']['iso_1e-5'])} or {u(t['s_star']['iso_1e-7'])} (Supplementary Section S7). "
            f"In the rare-event tail, the logit-scale target is therefore empirically unstable to the estimator of *q*.")


def t_psi_est():
    d = _v30(); dq = _dq()
    out = ["| Features | Estimate of *q* | Δ_q | exp(−Δ_q) | Plug-in point tipping floor | Bootstrap stability threshold [Monte Carlo range] | Joint count at 0.8 | Test log-loss |",
           "| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |"]
    for f in FAMS:
        for k in EST:
            e = d["families"][f]["concepts"]["color_variegation"][k]
            mc = ci(e["lcb_floor_mc_range"]) if (e["lcb_floor_mc_range"] and _nn(e["lcb_floor"]) is not None) else ""
            out.append(f"| {f} | {EST_LAB[k]} | {u(dq[f][k])} | {u(np.exp(-dq[f][k]))} | {_fl(e['point'])} | {(_fl(e['lcb_floor']) + ' ' + mc).strip()} | "
                       f"{e['joint_counts']['0.8']:,} of {d['B'][f]:,} | {d['families'][f]['diagnostics'][k]['logloss']:.4f} |")
    return "\n".join(out)


def psi_sim_sentence():
    st = J("vr28_psi_stress.json")["summary"]
    sms = [J("vr34_semisynth.json")["families"], J("vr34_semisynth_gbm.json")["families"]]
    lo = J("vr34_semisynth_local.json")["families"]
    ks = ("mlp_platt", "mlp_iso", "gbm_platt")
    adv = st["adversarial|overstated"]
    cov = [sm[f]["summary"][k]["covers"] for sm in sms for f in FAMS for k in ks]
    assert max(sm[f]["summary"][k]["wrong"] for sm in sms for f in FAMS for k in ks) == 0
    bias = [sm[f]["summary"][k]["bias_L"] for sm in sms for f in FAMS for k in ks]
    lc_or = [lo[f]["summary"]["oracle"]["covers"] for f in FAMS]
    return (f"Proposition 2 identifies a population set, but its plug-in estimate need not be reliable. With an overstated floor, "
            f"even the oracle set excluded zero on the wrong side in {pct(adv['oracle_wrong'])} of adversarial synthetic settings. "
            f"In semi-synthetic designs on the ISIC-2024 inputs, disease risk was built from the perceptron or from gradient boosting. "
            f"At the true floor, no plug-in reported a sign opposite to a true target beyond ±0.05. Pooling the 24 settings of each "
            f"combination of design, family and estimator of *q*, the plug-in sets contained the true target in {round(100 * min(cov))} "
            f"to {pct(max(cov))} of settings; single scenarios ranged from 50 to 100 percent. Where the true target was positive, the "
            f"plug-in lower endpoint became positive in 38 to 100 percent of settings. Lower endpoints were mostly below the oracle ones "
            f"(mean differences {s(min(bias))} to {s(max(bias))}), so the plug-in has no demonstrated nominal coverage. In one design, the "
            f"floor failed only among the 30 percent of lesions with the lowest verification propensity. There, even the oracle set "
            f"contained the true target in only {round(100 * min(lc_or))} to {pct(max(lc_or))} of settings (Supplementary Section S2).")


_rr_old = rr_sentence


def rr_sentence():
    t = _rr_old()
    v = J("vr47_counts_audit.json")["fig4_paths"]
    sz = J("vr35_marginal_rr.json")["populations"]["cohort"]["size"]
    c, B, fc = _marg()
    assert _joint_floor(sz["joint_counts"], B) == fc
    br = max(v[k]["floor_branch_active_above"] for k in v)
    assert br < 0.01
    t = t.replace(" The analysis uses counts only.", "")
    t = t.replace(" On the test population alone", " Size had the same whole-cohort threshold. On the test population alone")
    return t + (f" The floor branch of the bound was active at every floor above {br:.3f}, so "
                f"[*s*_T·RR_Y, RR_Y/*s*_T] is the sharp interval for RR_D here (Supplementary Section S1).")


def site_sentence_marg():
    d = J("vr41_marginal_site.json")["concepts"]["color_variegation"]
    w = J("vr47_counts_audit.json")["site_common_weights"]["color_variegation"]
    lo = {k: v["joint_floor"] for k, v in d["loso"].items()}
    est = [v for v in d["by_site"].values() if v["rr_y"] is not None]
    allsites = list(d["by_site"].values())
    tot = sum(sum(v["n_pos"]) for v in allsites)
    big = sorted(allsites, key=lambda v: -sum(v["n_pos"]))[:2]
    share = sum(sum(v["n_pos"]) for v in big) / tot
    npos_or = sum(1 for v in est if v["log_or_verified"] is not None and v["log_or_verified"] > 0)
    assert npos_or == 1 and len(w["excluded_sites"]) == 1 and w["log_rr_verified_std_ci95"][1] < 0
    return (f"With the same site weights on both sides, over the {len(w['supported_sites'])} sites with verified lesions in both "
            f"tertiles, the standardized RR_Y was {u(w['rr_y_std'])} {ci(w['rr_y_std_ci95'])}. The standardized verified-only log risk "
            f"ratio was {s(w['log_rr_verified_std'])} {ci(w['log_rr_verified_std_ci95'])}, and the threshold was {u(w['joint_floor'])}. "
            f"This is a mixture estimand for the observed sites, not evidence of a reversal in each site. The two sites with the most "
            f"malignant lesions held {pct(share)} of those in the outer tertiles. Their own RR_Y were {u(big[0]['rr_y'])} and "
            f"{u(big[1]['rr_y'])}, implying point floors of {u(big[0]['floor'])} and {u(big[1]['floor'])}, against "
            f"{u(1 / J('vr35_marginal_rr.json')['populations']['cohort']['color_variegation']['rr_y'])} for the whole cohort. With the "
            f"verified-only side pooled by Mantel-Haenszel, leaving out one site at a time moved the threshold in both directions, "
            f"from {u(min(lo.values()))} to {u(max(lo.values()))}. In one site the verified-only log odds ratio was positive (Supplementary Section S7).")


NUM.update({"nuis_sentence": nuis_sentence, "resample_sentence": resample_sentence, "size_defs_sentence": size_defs_sentence,
            "arms_sentence": arms_sentence, "dose_sentence": dose_sentence, "table2_rows": table2_rows,
            "bridge_sentence": bridge_sentence, "site_sentence": site_sentence, "overlap_paragraph": overlap_paragraph,
            "sharp_sentence": sharp_sentence, "psi_est_sentence": psi_est_sentence, "tail_sentence": tail_sentence,
            "psi_sim_sentence": psi_sim_sentence, "rr_sentence": rr_sentence, "site_sentence_marg": site_sentence_marg})
TABLE.update({"psi_est": t_psi_est})


# Shorter versions of long Results sentences (same numbers, fewer repeated caveats).
_dose_sentence_rev = dose_sentence


def dose_sentence():
    t = _dose_sentence_rev()
    a = t.index(" Raw finite-network logits need not equal")
    b = t.index("(Supplementary Section S6).", a) + len("(Supplementary Section S6).")
    return t[:a] + " These ratios are descriptive, as Section III-C explains (Supplementary Section S6)." + t[b:]


_rr_rev = rr_sentence


def rr_sentence():
    t = _rr_rev()
    old = ("This analysis is neither an estimator nor a check of ψ, and it does not validate Proposition 2. It uses the whole "
           "cohort rather than the learner's evaluation population. It asks a different question: whether the disease "
           "association between the outer tertiles has the sign opposite to the verified-only association.")
    assert old in t
    return t.replace(old, "This analysis is separate from ψ and does not validate Proposition 2. It uses counts from the whole cohort "
                          "and asks whether the disease association between the outer tertiles has the sign opposite to the "
                          "verified-only association.")


_overlap_rev = overlap_paragraph


def overlap_paragraph():
    t = _overlap_rev()
    old = ("The restriction changes the evaluation population and does not identify why. The full-population learner reversal "
           "describes the held-out test population, and the thresholds are a sensitivity analysis, not a proof of positivity")
    assert old in t
    return t.replace(old, "The restriction changes the evaluation population, so it is a sensitivity analysis and does not identify why")


_psi_est_rev = psi_est_sentence


def psi_est_sentence():
    t = _psi_est_rev()
    old = ("Gradient boosting had the poorest calibration of tertile-level event counts among the three and the most conservative "
           "tipping behavior (Supplementary Section S7). We report it as a sensitivity specification rather than privileging any "
           "nuisance model.")
    assert old in t
    return t.replace(old, "Gradient boosting fitted worst of the three, and we report it as a sensitivity specification rather than "
                          "privileging any nuisance model (Supplementary Section S7).")


NUM.update({"dose_sentence": dose_sentence, "rr_sentence": rr_sentence, "overlap_paragraph": overlap_paragraph,
            "psi_est_sentence": psi_est_sentence})


# Second revision: indeterminate histopathology, fixed site mixture, dose endpoints, calibrated and raw gap scales.

def nuis_sentence():
    d = J("vr48_nuisance_audit.json")["families"]
    assert all(d[f]["s_star"]["platt"] == d[f]["s_star"]["platt_sigma_input"] for f in FAMS)
    mx = max(v["share_lower_tertile_second_branch"] for f in FAMS for v in d[f]["branch"].values())
    assert mx < 0.0001 + 1e-12
    return ("For the image-feature target this σ̂ is not on the learner's input. It enters only through the second branch of *p̄*, "
            "which was active for at most 0.01 percent of lower-tertile test lesions at the point tipping floor. For color "
            "variegation, an input-matched σ̂ left the point floors unchanged; we did not repeat this check in the bootstrap "
            "(Supplementary Section S7).")


def size_defs_sentence():
    d = J("vr9_closing.json")["families"]
    img = d["head_image"]["concepts"]["size"]
    H = ("tertile", "quartile", "quintile", "median", "slope", "within_slope", "rank_slope")
    F4 = ("head_tabular", "head_image", "lp", "ft")
    ok = lambda c: all(d[f]["concepts"][c][h]["M0"] > 0 > d[f]["concepts"][c][h]["M2"] for f in F4 for h in H)
    near = [d[f]["concepts"]["lesion_skin_contrast"][h]["M0"] for f in F4 for h in H if abs(d[f]["concepts"]["lesion_skin_contrast"][h]["M0"]) < 0.02]
    near_c = [d[f]["concepts"]["color_variegation"][h]["M0"] for f in F4 for h in H if abs(d[f]["concepts"]["color_variegation"][h]["M0"]) < 0.02]
    assert ok("color_variegation") and ok("lesion_skin_contrast") and len(near) == 2 and not near_c and img["within_slope"]["M2"] > 0
    return (f"The two concepts are robust along different axes. Size with image features is the strongest multiplicity-adjusted result "
            f"but rests on the tertile definition: with slope definitions its M2 contrast was {s(img['slope']['M2'])} and, within "
            f"patients, {s(img['within_slope']['M2'])}. Color variegation kept opposite point-estimate signs under all seven concept "
            f"definitions in all four families. Lesion-skin contrast did too, but two of its M0 estimates, both with median splits, "
            f"were {s(min(near), 3)} and {s(max(near), 3)}, with intervals that included zero. These are point estimates conditional "
            f"on the fitted models (Supplementary Section S4).")


_dose_sentence_rev2 = dose_sentence


def dose_sentence():
    t = _dose_sentence_rev2()
    d = _v46()
    mb = {(f, k): d[f][f"{k}|320"]["raw"]["mean_by_eta"] for f in FAMS for k in PRIMARY}
    lo = [v[0] for v in mb.values()]; hi = [v[-1] for v in mb.values()]
    assert min(lo) > 0 and max(hi) < 0
    small = min(hi, key=abs)
    old = "Within the same replicate, it changed sign in 120 of 120 replicates."
    assert old in t
    nsc = [d[f][f"{k}|320"]["raw"]["n_sign_change"] for f in FAMS for k in PRIMARY]
    assert all(n == 20 for n in nsc)
    return t.replace(old, f"Mean raw contrasts ranged from {s(min(lo))} to {s(max(lo))} at η = −1 and from {s(min(hi))} to "
                          f"{s(max(hi))} at η = +1, the closest to zero being {s(small)} for size with image features. Within a "
                          f"replicate, the contrast changed sign between the two extreme doses in 20 of 20 replicates in each of the "
                          f"six combinations.")


def bridge_sentence():
    d = _v22(); a = J("vr33_bridge_alt.json")["families"]; dp = _vp()
    sms = [J("vr34_semisynth.json")["families"], J("vr34_semisynth_gbm.json")["families"]]
    t_, i_ = d["families"]["tabular"], d["families"]["image"]
    sg = {k: sum(a[f][k]["n_concepts_975"] for f in FAMS) for k in ("mlp|all", "gbm|all")}
    cal = {k: [a[f][k]["concept_calibration"] for f in FAMS] for k in ("mlp|all", "gbm|all")}
    est = [sm[f]["summary"][k]["median"] for sm in sms for f in FAMS for k in ("bridge_slope", "bridge_slope_gbm")]
    tru = [sm[f]["summary"]["bridge_slope"]["true_g_median"] for sm in sms for f in FAMS]
    raw_ok = 0
    for f in FAMS:
        for c in CL:
            pr = d["families"][f]["concepts"][c]["predicted"]; e = dp["families"][f]["concepts"][c]["diff_ci95"]
            raw_ok += (pr > 0 and e[0] > 0) or (pr < 0 and e[1] < 0)
    return (f"Proposition 1 is exact only for Bayes-optimal learners, so for trained networks we compare predicted and observed "
            f"directions. Here the gap is computed from Platt-calibrated logits on the full test population. With a perceptron for ĝ, "
            f"the predicted concept-level gap had the observed sign in at least 97.5 percent of joint resamples in {sg['mlp|all']} of "
            f"10 combinations of concept and family; with gradient boosting, in {sg['gbm|all']} of 10. On the raw scale of Table 1, "
            f"the 95 percent interval of the gap excluded zero with the predicted sign in {raw_ok} of 10 cells. The ten cells share "
            f"patients and include correlated concepts, so these counts describe agreement and are not independent tests. Magnitude "
            f"depended on the propensity model, with calibration slopes of observed on predicted gap of {u(min(cal['mlp|all']))} to "
            f"{u(max(cal['mlp|all']))} and {u(min(cal['gbm|all']))} to {u(max(cal['gbm|all']))}. Lesion by lesion, the calibrated logit "
            f"gap rose with log ĝ with slope {u(t_['pointwise_slope'])} {ci(t_['pointwise_slope_ci'])} and {u(i_['pointwise_slope'])} "
            f"{ci(i_['pointwise_slope_ci'])}. In semi-synthetic designs where the identity holds exactly, the median slopes ranged from "
            f"{u(min(est))} to {u(max(est))}, and from {u(min(tru))} to {u(max(tru))} on the true log *g* (Supplementary Section S2).")


def site_sentence():
    a = J("vr20_audit.json")
    h = a["site_heterogeneity"]["color_variegation"]
    assert h["range"][0] > 0
    lo = a["leave_one_site_out"]
    assert min(v["color_variegation"][0] for f in lo for v in lo[f].values()) > 0 > max(v["color_variegation"][1] for f in lo for v in lo[f].values())
    return (f"Between the outer tertiles of color variegation, the log odds ratio of verification among recorded negatives, adjusted "
            f"for sex, body site and skin tone, was positive in all {h['k']} acquisition sites where it could be estimated. Its "
            f"site-pooled value was {u(h['pooled_DL'])} {ci(h['pooled_ci'])}, with substantial heterogeneity (I² = {u(h['I2'])}). This "
            f"is a conditional log odds ratio, not the crude ratio *B*_V. Leaving out one site at a time and retraining kept the signs "
            f"of both color variegation contrasts in both families (Supplementary Section S6).")


def marg_paragraph():
    c, B, fc = _marg()
    v35 = J("vr35_marginal_rr.json")["populations"]
    tst = _joint_floor(v35["test"]["color_variegation"]["joint_counts"], B)
    sz = _joint_floor(v35["cohort"]["size"]["joint_counts"], B)
    d49 = J("vr49_indeterminate.json")["codings"]
    alt = [d49[f"cohort|{k}|{cc}"] for k in ("exclude", "malign") for cc in ("color_variegation", "size")]
    assert all(e["log_or_verified_ci95"][1] < 0 and e["rr"] > 1 for e in alt)
    fl = [e["joint_floor"] for e in alt]
    w = J("vr47_counts_audit.json")["site_common_weights"]
    wc, ws = w["color_variegation"], w["size"]
    assert wc["joint_floor_fixed"] is None and sz == fc and len(wc["supported_sites"]) == 6
    big = sorted(J("vr41_marginal_site.json")["concepts"]["color_variegation"]["by_site"].values(), key=lambda v: -sum(v["n_pos"]))[:2]
    return (f"This post-inspection analysis concerns the marginal disease association between the outer tertiles and uses "
            f"whole-cohort counts. Because RR_Y = RR_D·*A* exactly, RR_D > 1 when *A* < RR_Y. A floor π₀¹ ≥ *s*_T on malignant "
            f"verification in the lower tertile gives *A* ≤ 1/*s*_T and RR_D ≥ *s*_T·RR_Y; a two-sided interval needs the floor "
            f"in both tertiles (Supplementary Section S1). For color variegation RR_Y was {u(c['rr_y'])} {ci(c['rr_y_ci95'])}, and the "
            f"verified-only log odds ratio was {s(c['log_or_verified'])} {ci(c['log_or_verified_ci95'])}. Both signs held together in "
            f"at least 95 percent of {B:,} patient-cluster resamples once the lower-tertile floor reached {fc:.2f}, and for size at the "
            f"same floor. This is a resampling threshold, not a confidence bound, and the concept and analysis were chosen after the "
            f"primary results had been seen. On the test population alone the threshold was {_fl(tst)}. Coding indeterminate "
            f"histopathology as unverified or as malignant kept both signs, with whole-cohort thresholds from {min(fl):.2f} to "
            f"{max(fl):.2f}. Sites weaken the result. The two sites with the most malignant lesions would need floors of "
            f"{u(big[0]['floor'])} and {u(big[1]['floor'])} on their own. A standardized mixture of the six sites "
            f"reached 95 percent at {u(wc['joint_floor'])} only when a resample dropped sites without verified lesions in a tertile; "
            f"with the six-site mixture fixed, color variegation reached at most {pct(max(wc['joint_counts_fixed'].values()) / B)} and "
            f"size reached 95 percent at {u(ws['joint_floor_fixed'])} (Supplementary Section S7). The crude benign ratio *B*_V was "
            f"{u(c['B_V'])} {ci(c['B_V_ci95'])}, a benchmark for *A* rather than an estimate of it (Supplementary Fig. S3).")


def psi_sim_sentence():
    st = J("vr28_psi_stress.json")["summary"]
    sms = [J("vr34_semisynth.json")["families"], J("vr34_semisynth_gbm.json")["families"]]
    lo = J("vr34_semisynth_local.json")["families"]
    ks = ("mlp_platt", "mlp_iso", "gbm_platt")
    cov = [sm[f]["summary"][k]["covers"] for sm in sms for f in FAMS for k in ks]
    assert max(sm[f]["summary"][k]["wrong"] for sm in sms for f in FAMS for k in ks) == 0
    lc_or = [lo[f]["summary"]["oracle"]["covers"] for f in FAMS]
    return (f"In simulation, an overstated floor made even the oracle set exclude zero on the wrong side in "
            f"{pct(st['adversarial|overstated']['oracle_wrong'])} of adversarial settings. In semi-synthetic designs on the ISIC-2024 "
            f"inputs, no wrong sign was observed at the true floor, but the plug-in sets contained the true target in {round(100 * min(cov))} "
            f"to {pct(max(cov))} of settings per design, family and estimator. Their lower endpoints were mostly below the oracle ones, "
            f"yet up to 0.23 above them when the target was negative. A floor that failed only where verification is rarest left the "
            f"oracle set containing the target in {round(100 * min(lc_or))} to {pct(max(lc_or))} of settings (Supplementary Section S2).")


def tail_sentence():
    d = J("vr38_logit_tail.json")["families"]["tabular"]
    pl, iso = d["mlp_platt"], d["mlp_iso"]
    a = J("vr48_nuisance_audit.json")
    t = a["families"]["tabular"]
    assert a["families"]["image"]["stats_mean_over_seeds"]["iso_at_lower"] == 0 and a["iso_zero"]["all"]["below"] < 0.0001
    return (f"Calibration approximately matches aggregate event risk, a sum of *q*, but not the mean of logit *q*, which is steep "
            f"near zero. In the lower tertile of color variegation with tabular features, Platt and isotonic calibration expected "
            f"{pl['0']['sum_q']:.1f} and {iso['0']['sum_q']:.1f} events against {pl['0']['observed']} observed, yet their mean logit *q* "
            f"differed by {abs(pl['0']['mean_logit_q'] - iso['0']['mean_logit_q']):.2f}. Isotonic calibration put "
            f"{pct(t['stats_mean_over_seeds']['iso_at_lower'])} of tabular test lesions at its lower bound of 10⁻⁶, almost all of them "
            f"exact zeros of the fit. Moving the bound to 10⁻⁵ or 10⁻⁷ moved the point floor from {u(t['s_star']['iso_1e-6'])} to "
            f"{u(t['s_star']['iso_1e-5'])} or {u(t['s_star']['iso_1e-7'])}, so that row of Table 2 is regularized by clipping. The "
            f"logit scale amplifies the rare-event tail, and the specifications of *q* express that tail differently.")


_t_psi_est_rev = t_psi_est


def t_psi_est():
    t = _t_psi_est_rev()
    old = "| tabular | perceptron, isotonic |"
    assert t.count(old) == 1
    return t.replace(old, "| tabular | perceptron, isotonic, clipped at 10⁻⁶ |")


NUM.update({"nuis_sentence": nuis_sentence, "size_defs_sentence": size_defs_sentence, "dose_sentence": dose_sentence,
            "bridge_sentence": bridge_sentence, "site_sentence": site_sentence, "marg_paragraph": marg_paragraph,
            "psi_sim_sentence": psi_sim_sentence, "tail_sentence": tail_sentence})
TABLE.update({"psi_est": t_psi_est})


_dose_sentence_rev3 = dose_sentence


def dose_sentence():
    t = _dose_sentence_rev3()
    old = (" These are bootstrap intervals over the 20 paired replicates, conditional on the cohort, patient split and test population. "
           "They average over the algorithmic randomness ω, including the validation-set draw used for early stopping, and do not "
           "reflect patient sampling.")
    assert old in t
    return t.replace(old, " Intervals are bootstrap intervals over the 20 paired replicates and do not reflect patient sampling.")


_bridge_rev = bridge_sentence


def bridge_sentence():
    t = _bridge_rev()
    a = t.index(" In semi-synthetic designs where the identity holds exactly")
    return t[:a] + " Even where the identity holds exactly, in semi-synthetic designs, trained learners did not attain slope one (Supplementary Section S2)."


NUM.update({"dose_sentence": dose_sentence, "bridge_sentence": bridge_sentence})


_psi_est_rev2 = psi_est_sentence


def psi_est_sentence():
    t = _psi_est_rev2()
    for old, new in (("Each point floor lies within 0.03 of exp(−Δ_q), computed from the mean logit *q* in the two strata. This approximation "
                      "explains the point estimates, and the floors themselves come from the exact bound.",
                      "Each point floor lies within 0.03 of exp(−Δ_q), which explains the differences; the floors themselves use the exact bound."),
                     ("With gradient boosting for the image-feature target, no floor up to one made ψ_L positive in 95 percent of replicates, "
                      "so nuisance uncertainty cannot be summarized by one threshold. ",
                      "With gradient boosting for the image-feature target, no floor up to one reached the 95 percent rule. ")):
        assert old in t, old[:50]
        t = t.replace(old, new)
    return t


_balanced_old = balanced_sentence


def balanced_sentence():
    t = _balanced_old()
    old = (" Color variegation with tabular features kept separated signs. These intervals condition on the fitted learners and are "
           "not part of the primary joint-bootstrap multiplicity analysis (Supplementary Section S6).")
    assert old in t
    return t.replace(old, " Color variegation with tabular features kept separated signs (Supplementary Section S6, intervals conditional on the fitted learners).")


NUM.update({"psi_est_sentence": psi_est_sentence, "balanced_sentence": balanced_sentence})


# Third revision: output measure, validation filter, marginal scope.

def clip_sentence():
    d = J("vr50_logit_clip.json")["families"]
    assert all(d[f]["M2"]["share_at_cap"] == 0 for f in FAMS) and d["tabular"]["M0"]["share_at_cap"] < 0.002
    im = d["image"]["M0"]; cc = im["contrasts"]
    assert all(cc[c]["clipped"] * cc[c]["direct"] > 0 and abs(cc[c]["direct"]) > abs(cc[c]["clipped"]) for c in cc)
    for f in FAMS:
        for c, x in d[f]["M0"]["contrasts"].items():
            assert x["clipped"] * x["direct"] > 0
    dif = [abs(cc[c]["direct"] - cc[c]["clipped"]) for c in cc]
    lo = cc["color_variegation"]["share_at_cap_lower"]; up = cc["color_variegation"]["share_at_cap_upper"]
    return (f"The logit cap of Section III-B binds only for M0 with image features, at {pct(im['share_at_cap'])} of test lesions, more often in the "
            f"lower tertile of color variegation ({pct(lo)}) than in the upper one ({pct(up)}). With the direct network logits, all "
            f"five contrasts kept their signs and moved away from zero by {u(min(dif))} to {u(max(dif))} (Supplementary Section S6).")


_marg_rev = marg_paragraph


def marg_paragraph():
    t = _marg_rev()
    v35 = J("vr35_marginal_rr.json")
    B = v35["B"]
    assert _joint_floor(v35["populations"]["test"]["size"]["joint_counts"], B) is None
    rep = [("This post-inspection analysis concerns the marginal disease association between the outer tertiles and uses "
            "whole-cohort counts.",
            "The learner-scale floor of Section IV-F concerns mean log odds on the test population. This post-inspection "
            "analysis instead concerns the marginal disease association, a ratio of mean risks between the outer tertiles, "
            "and uses crude pooled whole-cohort counts."),
           ("; a two-sided interval needs the floor in both tertiles (Supplementary Section S1).",
            ". A two-sided interval with this floor uses it in both tertiles; without an upper-tertile floor the observed law "
            "still bounds the upper-tertile risk by *q*₁ + 1 − σ₁ (Supplementary Section S1)."),
           ("On the test population alone the threshold was ", "On the test population alone, the threshold for color variegation was "),
           ("Coding indeterminate histopathology as unverified or as malignant kept both signs, with whole-cohort thresholds from",
            "There, size did not reach the 95 percent rule at any floor. Coding indeterminate histopathology as unverified or as "
            "malignant kept both signs, with whole-cohort thresholds for color variegation and size from"),
           ("The two sites with the most malignant lesions would need floors of",
            "At the two sites with the most malignant lesions, the sufficient point floors for color variegation were")]
    for a, b in rep:
        assert a in t, a[:40]
        t = t.replace(a, b)
    return t


NUM.update({"clip_sentence": clip_sentence, "marg_paragraph": marg_paragraph})


_marg_rev2 = marg_paragraph


def marg_paragraph():
    t = _marg_rev2()
    d49 = J("vr49_indeterminate.json")["codings"]
    fl = {d49[f"cohort|{k}|{c}"]["joint_floor"] for k in ("dataset", "exclude", "malign") for c in ("color_variegation", "size")}
    a = t.index("Coding indeterminate histopathology"); b = t.index("Sites weaken the result.")
    if len(fl) == 1:
        new = (f"Coding indeterminate histopathology as unverified or as malignant kept both signs and the whole-cohort threshold of "
               f"{fl.pop():.2f} for color variegation and size. ")
    else:
        new = (f"Coding indeterminate histopathology as unverified or as malignant kept both signs, with whole-cohort thresholds for "
               f"color variegation and size from {min(fl):.2f} to {max(fl):.2f}. ")
    return t[:a] + new + t[b:]


NUM.update({"marg_paragraph": marg_paragraph})


# vr51: primary bootstrap on direct logits, and M2 without indeterminate biopsies, on the same 5,000 three-seed replicates.

def _v51():
    d = J("vr51_direct_indeterminate.json")["families"]
    v43 = _vp()["families"]
    for f in FAMS:
        assert d[f]["B"] == 5000 and d[f]["max_reproduction_error"] < 1e-4
        for c in CL:
            assert d[f]["concepts"][c]["clipped"]["bonf"] == v43[f]["concepts"][c]["robust_bonf"]
    return d


_clip_rev = clip_sentence


def clip_sentence():
    t = _clip_rev()
    d = _v51()
    im = d["image"]["concepts"]
    assert all(im[c]["direct"]["bonf"] == im[c]["clipped"]["bonf"] for c in CL)
    assert all(im[c]["direct"]["reproduced"] >= 0.95 for c in PRIMARY if im[c]["direct"]["bonf"])
    e = im["color_variegation"]["direct"]["d0_ci_bonf"]
    old = " (Supplementary Section S6)."
    assert t.endswith(old)
    return (t[: -len(old)] + ". Refitting the primary three-seed bootstrap with direct logits on the same 5,000 replicates left "
            f"every label unchanged; the Bonferroni interval of Δ_M0 for color variegation with image features widened to {ci(e)} "
            "(Supplementary Section S6).")


def indet_sentence():
    d = _v51()
    pts = J("vr51/points.json")
    for f in FAMS:
        for c in CL:
            e = d[f]["concepts"][c]
            assert e["excluded"]["bonf"] == e["clipped"]["bonf"]
            assert e["excluded"]["diff_ci95"][0] > 0 or e["excluded"]["diff_ci95"][1] < 0
            for k in ("M2x", "M2m"):
                assert pts[f][k][c]["clip"] * pts[f]["M2"][c]["clip"] > 0
            assert pts[f]["M0m"][c]["clip"] * pts[f]["M0"][c]["clip"] > 0
    return ("Retraining M2 without the indeterminate lesions, on the same 5,000 bootstrap replicates, left every sign and every "
            "Bonferroni label unchanged, and counting them as malignant in both learners kept every sign of the original fits.")


NUM.update({"clip_sentence": clip_sentence, "indet_sentence": indet_sentence})


# Fourth revision: Bayes versus empirical contrasts, scope of the refit checks.

def _vr51_full_error():
    import glob as G
    err = 0.0
    for fam in FAMS:
        reps = {}
        for f in G.glob(os.path.join(os.path.dirname(HERE), "Result", "vr51", f"{fam}_*.json")):
            reps.update(json.load(open(f))["reps"])
        v19 = {}
        for f in G.glob(os.path.join(os.path.dirname(HERE), "Result", "vr19", f"{fam}_*.json")):
            for k, v in json.load(open(f))["reps"].items():
                if int(k) >= 0:
                    v19[int(k)] = v["concepts"]
        v39 = {}
        for f in G.glob(os.path.join(os.path.dirname(HERE), "Result", "vr39", f"{fam}_*.json")):
            v39.update(json.load(open(f))["reps"])
        for key, r in reps.items():
            b, o = map(int, key.split("|")); st = v19[b] if o == 0 else v39[key]
            for c in st:
                err = max(err, abs(r["M2"][c]["clip"] - st[c]["d2"]))
                if "M0" in r:
                    err = max(err, abs(r["M0"][c]["clip"] - st[c]["d0"]))
    return err


def clip_sentence():
    d = J("vr50_logit_clip.json")["families"]
    im = d["image"]["M0"]; cc = im["contrasts"]
    assert all(d[f]["M2"]["share_at_cap"] == 0 for f in FAMS)
    assert all(cc[c]["clipped"] * cc[c]["direct"] > 0 and abs(cc[c]["direct"]) > abs(cc[c]["clipped"]) for c in cc)
    dif = [abs(cc[c]["direct"] - cc[c]["clipped"]) for c in cc]
    lo = cc["color_variegation"]["share_at_cap_lower"]; up = cc["color_variegation"]["share_at_cap_upper"]
    v = _v51()["image"]["concepts"]
    assert all(v[c]["direct"]["bonf"] == v[c]["clipped"]["bonf"] for c in CL)
    err = _vr51_full_error(); assert err < 2e-5
    return (f"The logit cap of Section III-B binds mainly for M0 with image features, at {pct(im['share_at_cap'])} of test lesions, "
            f"more often in the lower tertile of color variegation ({pct(lo)}) than in the upper one ({pct(up)}); with tabular "
            f"features it binds for {100 * d['tabular']['M0']['share_at_cap']:.2f} percent and never for M2. In refits with seeds 0 to "
            f"2, direct network logits kept all five image-feature contrasts of M0 on the same side of zero and moved them away from "
            f"zero by {u(min(dif))} to {u(max(dif))}. Refitting the image-feature primary bootstrap with direct logits on the same "
            f"5,000 three-seed replicates left every label unchanged, and the Bonferroni interval of Δ_M0 for color variegation "
            f"widened to {ci(v['color_variegation']['direct']['d0_ci_bonf'])} (Supplementary Section S6).")


def indet_sentence():
    t = _v51()
    assert t["tabular"]["concepts"]["color_variegation"]["excluded"]["reproduced"] < 0.95
    return ("Retraining M2 without the indeterminate lesions, on the same 5,000 bootstrap replicates, left the sign of every point "
            "estimate and every Bonferroni label unchanged, with color variegation for tabular features still unresolved. Counting "
            "them as malignant in both learners kept the sign of every point estimate of the original fits.")


_psi_est_rev3 = psi_est_sentence


def psi_est_sentence():
    return _psi_est_rev3().replace("exp(−Δ_q)", "exp(−Δ̂_q)")


_t_psi_est_rev2 = t_psi_est


def t_psi_est():
    return _t_psi_est_rev2().replace("| Δ_q | exp(−Δ_q) |", "| Δ̂_q | exp(−Δ̂_q) |")


NUM.update({"clip_sentence": clip_sentence, "indet_sentence": indet_sentence, "psi_est_sentence": psi_est_sentence})
TABLE.update({"psi_est": t_psi_est})


def _semi_null():
    """Plug-in sets that exclude zero when the designed target is zero (semi-synthetic, true floor)."""
    rows = [r for fn in ("vr34_semisynth.json", "vr34_semisynth_gbm.json") for f in FAMS
            for r in J(fn)["families"][f]["rows"] if r["scenario"] == "null"]
    assert max(abs(r["psi"]) for r in rows) < 1e-5
    cert = [(r, k) for r in rows for k in ("mlp_platt", "mlp_iso", "gbm_platt") if r["est"][k]["certifies"]]
    return {"n": 3 * len(rows), "cert": len(cert), "settings": len(rows) // 4,
            "pos": sum(r["est"][k]["L"] > 0 for r, k in cert), "neg": sum(r["est"][k]["U"] < 0 for r, k in cert),
            "oracle": sum(r["oracle_L"] > 0 or r["oracle_U"] < 0 for r in rows)}


def psi_sim_sentence():
    st = J("vr28_psi_stress.json")["summary"]
    sms = [J("vr34_semisynth.json")["families"], J("vr34_semisynth_gbm.json")["families"]]
    lo = J("vr34_semisynth_local.json")["families"]
    ks = ("mlp_platt", "mlp_iso", "gbm_platt")
    cov = [sm[f]["summary"][k]["covers"] for sm in sms for f in FAMS for k in ks]
    assert max(sm[f]["summary"][k]["wrong"] for sm in sms for f in FAMS for k in ks) == 0
    lc_or = [lo[f]["summary"]["oracle"]["covers"] for f in FAMS]
    z = _semi_null()
    assert z["oracle"] == 0 and z["pos"] > 0 and z["neg"] > 0
    return (f"In simulation, an overstated floor made even the oracle set exclude zero on the wrong side in "
            f"{pct(st['adversarial|overstated']['oracle_wrong'])} of adversarial settings. In semi-synthetic designs on the ISIC-2024 "
            f"inputs, sets were evaluated at the true floor. No plug-in set excluded zero on the side opposite to a true target with "
            f"|ψ| > 0.05. When the true target was zero, however, {z['cert']} of {z['n']} plug-in sets excluded zero, on either side "
            f"({z['settings']} settings per design, family and estimator of *q*; the three estimators share each simulated draw). No "
            f"oracle set did. A plug-in sign near zero can therefore come from the estimate of *q* alone. The plug-in sets contained the true target in {round(100 * min(cov))} "
            f"to {pct(max(cov))} of settings per design, family and estimator. Their lower endpoints were mostly below the oracle ones, "
            f"yet up to 0.23 above them when the target was negative. A floor that failed only where verification is rarest left the "
            f"oracle set containing the target in {round(100 * min(lc_or))} to {pct(max(lc_or))} of settings (Supplementary Section S2).")


NUM.update({"psi_sim_sentence": psi_sim_sentence})


_t_main_rev29 = t_main_reversal


def t_main_reversal():
    rows = _t_main_rev29().split("\n")
    out = []
    for r in rows:
        if r.startswith("| Secondary |"):
            cells = r.split(" | ")
            cells[-1] = "outside the family |"
            r = " | ".join(cells)
        out.append(r)
    return "\n".join(out)


TABLE.update({"main_reversal": t_main_reversal})


_resample_rev29 = resample_sentence


def _half_opposite():
    """Half-sampling replicates (vr36) in which Δ_M0 > 0 > Δ_M2, per family and primary concept."""
    import glob as _g
    out = {}
    for f in FAMS:
        reps = {}
        for fn in _g.glob(os.path.join(RES, "vr36", f"{f}_*.json")):
            reps.update(json.load(open(fn))["reps"])
        reps = {k: v for k, v in reps.items() if int(k) >= 0}
        out[f] = {c: (sum(v[c][0] > 0 > v[c][1] for v in reps.values()), len(reps)) for c in PRIMARY}
    return out


def resample_sentence():
    t = _resample_rev29()
    old = ("Half-sampling patients without replacement kept every bootstrap sign-separated cell separated, "
           "and we use it only as this check (Supplementary Section S6).")
    assert t.endswith(old)
    h = _half_opposite()["image"]
    assert h["color_variegation"][0] == h["color_variegation"][1] and h["size"][0] == h["size"][1]
    return t[:-len(old)] + (
        f"A third, descriptive check refitted both learners on half of the training and test patients, drawn without "
        f"replacement, in {h['size'][1]} subsamples per family. Its intervals have no nominal coverage. With image features, "
        f"Δ_M0 > 0 > Δ_M2 held in all {h['size'][1]} subsamples for color variegation and for size. The multiplicity-adjusted "
        f"labels rest on the bootstrap alone (Supplementary Section S6).")


NUM.update({"resample_sentence": resample_sentence})


# review round: unclipped semi-synthetic target (vr53), shorter IV-F and IV-G

def _v53():
    d = J("vr53_semisynth_target.json")
    sm = d["summary"]
    key = lambda g, f, sc: sm[f"{g}|{f}|{sc}"]
    tot = lambda sc, k: sum(key(g, f, sc)[k] for g in ("mlp", "gbm") for f in FAMS)
    rep = max(d["designs"][g][f]["max_reproduction_error"] for g in ("mlp", "gbm") for f in FAMS)
    clip_psi = max(key(g, f, sc)["clip_effect_psi_max"] for g in ("mlp", "gbm") for f in FAMS for sc in ("aligned", "null", "reversed"))
    clip_or = max(key(g, f, sc)["clip_effect_oracle_max"] for g in ("mlp", "gbm") for f in FAMS for sc in ("aligned", "null", "reversed"))
    dU = [x for g in ("mlp", "gbm") for f in FAMS for x in key(g, f, "reversed")["same_side_dU"]]
    return dict(sm=sm, key=key, tot=tot, rep=rep, clip_psi=clip_psi, clip_or=clip_or, dU=dU,
                n=tot("null", "n_sets"))


def psi_sim_sentence():
    st = J("vr28_psi_stress.json")["summary"]
    lo = J("vr34_semisynth_local.json")["families"]
    lc_or = [lo[f]["summary"]["oracle"]["covers"] for f in FAMS]
    v = _v53(); tot = v["tot"]
    assert all(tot(sc, "wrong") == 0 for sc in ("aligned", "null", "reversed"))
    assert tot("null", "oracle_excludes_zero") == 0 and tot("reversed", "oracle_excludes_zero") == 0
    assert tot("reversed", "same_side_oracle0") == tot("reversed", "excludes_zero")
    assert v["n"] == tot("aligned", "n_sets") == tot("reversed", "n_sets")
    return (f"In simulation, an overstated floor made even the oracle set exclude zero on the wrong side in "
            f"{pct(st['adversarial|overstated']['oracle_wrong'])} of adversarial settings. In semi-synthetic designs on the ISIC-2024 "
            f"inputs, sets were evaluated at the true floor against ψ on the unclipped scale, with {v['n']} plug-in sets per target "
            f"scenario (Supplementary Section S2). No plug-in set excluded zero on the side opposite to a target with |ψ| > 0.05. "
            f"Plug-in sets did exclude zero where the oracle set did not: {tot('null', 'null_exclusion')} with a zero target, on "
            f"either side, and {tot('reversed', 'same_side_oracle0')} with a negative target, all below zero. These sets use both "
            f"estimated nuisances, *q̂* and σ̂. With a positive target, the plug-in tipping floor was below the oracle one in "
            f"{tot('aligned', 'tip_lower')} of {v['n']} sets and above it in {tot('aligned', 'tip_higher')}; with a zero target it was "
            f"below in {tot('null', 'tip_lower')}. A plug-in floor such as those of Table 2 was thus mostly conservative in these designs, "
            f"but it can also understate the floor required with known nuisances. A floor that failed only where verification is rarest left the oracle set "
            f"containing the target in {round(100 * min(lc_or))} to {pct(max(lc_or))} of settings.")


def tail_sentence():
    t = J("vr48_nuisance_audit.json")["families"]["tabular"]
    return (f"Calibration approximately matches aggregate event risk, a sum of *q*, but not the mean of logit *q*, which is steep "
            f"near zero. Isotonic calibration also put {pct(t['stats_mean_over_seeds']['iso_at_lower'])} of tabular test lesions at "
            f"its lower bound of 10⁻⁶, so that row of Table 2 is regularized by clipping (Supplementary Section S7).")


_marg_rev3 = marg_paragraph


def marg_paragraph():
    import re as _re
    t = _marg_rev3()
    drop = ["A two-sided interval with this floor uses it in both tertiles;", "Coding indeterminate histopathology",
            "At the two sites with the most malignant lesions", "The crude benign ratio"]
    m = _re.search(r"with the six-site mixture fixed, color variegation reached at most (\d+) percent and size reached 95 percent "
                   r"at ([\d.]+) \(Supplementary Section S7\)\.", t)
    assert m
    sents = _re.split(r"(?<=[.)])\s+(?=[A-Z])", t)
    sents = [s for s in sents if not s.startswith("S3).")]
    keep = []
    for s in sents:
        if any(s.startswith(d) for d in drop):
            continue
        if s.startswith("A standardized mixture of the six sites"):
            s = (f"With the six-site mixture fixed, color variegation never reached the 95 percent rule, its joint frequency peaking "
                 f"at {m.group(1)} percent, and size reached it at {m.group(2)}.")
        keep.append(s)
    assert len(keep) == len(sents) - len(drop)
    keep.append("Supplementary Section S7 reports the bounds, site-level floors, other codings of indeterminate histopathology and "
                "the benign-ratio benchmark for *A*.")
    return " ".join(keep)


NUM.update({"psi_sim_sentence": psi_sim_sentence, "tail_sentence": tail_sentence, "marg_paragraph": marg_paragraph})


# scope of estimands, sampling designs, plug-in and site results (vr54)

def _v54():
    return J("vr54_scope_checks.json")


_jb_rev31 = jb_sentence


def jb_sentence():
    t = _jb_rev31()
    a = "reached zero once training variability was included."
    assert t.count(a) == 1
    t = t.replace(a, a + " Lesion-skin contrast had opposite point signs in both families, but its intervals did not separate them.")
    b = "and the Monte Carlo standard error of the endpoints was at most 0.07."
    assert t.count(b) == 1
    return t.replace(b, b + " These checks measure Monte Carlo error given the stored replicates. They do not assess the coverage of the "
                         "percentile bootstrap or the dependence on the validation set.")


_dose_rev31 = dose_sentence


def dose_sentence():
    t = _dose_rev31()
    a = "The design fixes 320 recorded negatives in expectation; realized counts ranged from 282 to 360 per fit."
    assert t.count(a) == 1
    t = t.replace(a, "The design fixes 320 recorded negatives in expectation. Realized counts ranged from 282 to 360 per fit, so "
                     "training sets held 460 to 538 lesions, and τ includes the variation in training size that each rule produces.")
    d = _v54()["dose"]
    c = d["color_variegation"]
    b = "These ratios are descriptive, as Section III-C explains (Supplementary Section S6)."
    assert t.endswith(b)
    return t[:-len(b)] + (
        f"These ratios are descriptive, as Section III-C explains. At η = 0.5 and η = 1, the inclusion probability was "
        f"{c['inclusion_ratio']['0.5']:.1f} and {c['inclusion_ratio']['1.0']:.1f} times higher in the upper than in the lower outer "
        f"tertile of color variegation. Among recorded negatives of the training pool, clinical verification had a ratio *B*_V of "
        f"{c['B_V_train']:.1f}. This compares one aggregate, not which lesions are selected within a tertile (Supplementary Section S6).")


_bridge_rev31 = bridge_sentence


def bridge_sentence():
    t = _bridge_rev31()
    a = "so these counts describe agreement and are not independent tests."
    assert t.count(a) == 1
    return t.replace(a, "so these counts describe agreement within the cohort and are not independent tests. No prediction was locked "
                        "before the learners were inspected.")


_overlap_rev31 = overlap_paragraph


def overlap_paragraph():
    t = _overlap_rev31()
    a = "We therefore restricted the test population to lesions whose estimated verification propensity σ̂"
    assert t.count(a) == 1
    t = t.replace(a, "We therefore applied an estimated verification-propensity restriction: the test population was limited to "
                     "lesions whose σ̂")
    tb = _v54()["balance"]["transport"]
    keys = [k for k in tb if k.startswith("color_variegation|")]
    worst = {k: max(tb[k][t_]["max_smd_after"] for t_ in ("t0", "t1")) for k in keys}
    good = [k for k in keys if worst[k] <= 0.115]
    bad = [k for k in keys if k not in good]
    assert len(keys) == 9 and all(k.split("|")[1] in ("nuisance", "mlp_tab") for k in bad)
    ess_bad = min(min(tb[k][t_]["ess"] for t_ in ("t0", "t1")) for k in bad)
    b = "while the standardized M2 contrast stayed between −1.25 and −0.65."
    assert t.count(b) == 1
    t = t.replace(b, b + f" The weights balanced the five concepts within each tertile in {len(good)} of the 9 settings for color "
                         f"variegation, with largest standardized differences of at most {max(worst[k] for k in good):.2f}. In the "
                         f"other {['', 'one', 'two', 'three', 'four'][len(bad)]}, all with a σ̂ on the tabular features, differences of {min(worst[k] for k in bad):.2f} to "
                         f"{max(worst[k] for k in bad):.2f} remained, with as few as {ess_bad:,.0f} effective lesions, so those values "
                         f"are sensitivity values only.")
    return t


_psi_est_rev31 = psi_est_sentence


def psi_est_sentence():
    import numpy as _np
    t = _psi_est_rev31()
    a = "Each point floor lies within 0.03 of exp(−Δ̂_q), which explains the differences; the floors themselves use the exact bound."
    assert t.count(a) == 1
    dq = _dq(); d = _v30()
    gap = [d["families"][f]["concepts"]["color_variegation"][k]["point"] - _np.exp(-dq[f][k]) for f in FAMS for k in EST]
    assert min(gap) > 0 and max(gap) < 0.02
    br = _v54()["branch"]
    assert all(len(set(br[f]["floors"].values())) == 1 for f in FAMS)
    assert all(v[s] == 0 for f in FAMS for k, v in br[f]["second_branch_share_lower"].items() if float(k) >= 0.6 for s in v)
    t = t.replace(a, f"Each point floor lies {min(gap):.3f} to {max(gap):.3f} above exp(−Δ̂_q), as the identity of Section III-E "
                     f"implies on a grid of step 0.01, so the differences in Δ̂_q explain the differences in the floors. With Platt "
                     f"calibration, raising σ̂ to *q̂*, using the input-matched σ̂ or dropping the second branch of *p̄* left the point "
                     f"floors at {br['tabular']['floors']['primary']:.2f} and {br['image']['floors']['primary']:.2f}. The second branch "
                     f"was inactive in the lower tertile at every floor from 0.6 to 1, which includes the stability threshold.")
    return t


_psi_primary_rev31 = psi_primary_sentence


def psi_primary_sentence():
    t = _psi_primary_rev31()
    v = _v30()["families"]
    sup = {f: [v[f]["concepts"]["color_variegation"]["mlp_platt"]["support"][q]["point"] for q in ("0.01", "0.05", "0.1")] for f in FAMS}
    fl = lambda x: "above one" if _nn(x) is None else f"{x:.2f}"
    lst = lambda xs: f"{fl(xs[0])}, {fl(xs[1])} and {fl(xs[2])}"
    return t + (f" On the supported subsets of Section IV-D, the Platt point floor rose to {lst(sup['tabular'])} "
                f"for the tabular-input target and to {lst(sup['image'])} for the image-feature target at the "
                f"1st, 5th and 10th percentiles (Supplementary Section S6). These floors describe a changed evaluation population; "
                f"they do not locate the lesions that decide the disease sign.")


def psi_sim_sentence():
    st = J("vr28_psi_stress.json")["summary"]
    lo = J("vr34_semisynth_local.json")["families"]
    lc_or = [lo[f]["summary"]["oracle"]["covers"] for f in FAMS]
    v = _v53(); tot = v["tot"]
    assert all(tot(sc, "wrong") == 0 for sc in ("aligned", "null", "reversed"))
    assert tot("null", "oracle_excludes_zero") == 0 and tot("reversed", "oracle_excludes_zero") == 0
    n = v["n"]
    return (f"In semi-synthetic designs on the ISIC-2024 inputs, point plug-in sets were compared with oracle sets at the true "
            f"floor, with {n} plug-in sets per target scenario and ψ on the unclipped scale (Supplementary Section S2). When the true "
            f"ψ was zero, {tot('null', 'null_exclusion')} of {n} plug-in sets excluded zero, {tot('null', 'null_pos')} above it and "
            f"{tot('null', 'null_neg')} below it, against 0 of {n} oracle sets. With ψ = −0.3, {tot('reversed', 'same_side_oracle0')} "
            f"plug-in sets excluded zero below it while every oracle set contained zero. No plug-in set excluded zero on the side "
            f"opposite to the targets of +0.6 or −0.3. With the positive target, the plug-in tipping floor was above the oracle one "
            f"in {tot('aligned', 'tip_higher')} of {n} sets and below it in {tot('aligned', 'tip_lower')}; with the zero target it was "
            f"below in {tot('null', 'tip_lower')}. These sets use both *q̂* and σ̂. The simulations evaluate point sets only. They do "
            f"not calibrate the stability threshold or the joint counts of Table 2, which remain descriptive resampling statistics. "
            f"With an overstated floor, even the oracle set excluded zero on the wrong side in "
            f"{pct(st['adversarial|overstated']['oracle_wrong'])} of adversarial synthetic settings, and a floor that failed only where "
            f"verification is rarest left the oracle set containing the target in {round(100 * min(lc_or))} to {pct(max(lc_or))} of "
            f"settings.")


_marg_rev31 = marg_paragraph


def marg_paragraph():
    t = _marg_rev31()
    s = _v54()["site"]
    c, z = s["color_variegation"], s["size"]
    assert c["max_joint"] == c["determined"] and c["threshold"] is None and z["threshold"] == 0.72
    a = (f"With the six-site mixture fixed, color variegation never reached the 95 percent rule, its joint frequency peaking at "
         f"{round(100 * c['max_joint'] / c['B'])} percent, and size reached it at 0.72.")
    assert t.count(a) == 1, t
    new = (f"With the six-site mixture fixed and a floor in every site, {c['undetermined']} of {c['B']:,} resamples for color "
           f"variegation lacked verified lesions in a tertile of some site and could not be computed. Every one of the other "
           f"{c['determined']:,} met both signs at a high enough floor, so the 95 percent rule failed through undetermined resamples, "
           f"not through a sign. Size reached the rule at 0.72 with {z['max_joint']:,} of {z['B']:,}, exactly at the boundary, and "
           f"{round(100 * z['mc_threshold_reached_share'])} percent of Monte Carlo resamples of the stored indicators reached it at all.")
    return t.replace(a, new).replace("Sites weaken the result. ", "Sites make the result sensitive. ")


NUM.update({"jb_sentence": jb_sentence, "dose_sentence": dose_sentence, "bridge_sentence": bridge_sentence,
            "overlap_paragraph": overlap_paragraph, "psi_est_sentence": psi_est_sentence,
            "psi_primary_sentence": psi_primary_sentence, "psi_sim_sentence": psi_sim_sentence, "marg_paragraph": marg_paragraph})


_mc_rule_rev31 = mc_rule


def mc_rule():
    return _mc_rule_rev31() + " Resolution concerns Monte Carlo error given the stored replicates, not the coverage of the bootstrap."


NUM.update({"mc_rule": mc_rule})


def balanced_sentence():
    d = J("vr40_support_composition.json")["partial_full"]
    b = _v54()["balance"]["balanced"]
    g = lambda f, m, c: d[f"{f}|{m}|{c}"]["est"]
    ess = [min(b[c]["ess_t0"], b[c]["ess_t1"]) for c in ("color_variegation", "size")]
    return (f"Balancing the tertiles on the other four measured concepts changes the estimand. Its weights left large imbalance, "
            f"with largest standardized differences of {b['color_variegation']['max_smd_after']:.2f} for color variegation and "
            f"{b['size']['max_smd_after']:.2f} for size and {min(ess):,.0f} to {max(ess):,.0f} effective lesions in the lower tertile. "
            f"The balanced values, such as M0 {s(g('image', 'M0', 'size'))} and M2 {s(g('image', 'M2', 'size'))} for size with image "
            f"features, are therefore not interpretable as balanced contrasts (Supplementary Section S6).")


def patient_sentence():
    p = _v54()["patient"]
    lp = p["lesions_per_patient"]
    signs = all((v["patient_weighted"] > 0) == (v["lesion_weighted"] > 0) and (v["leave_one_patient_out"][0] > 0) == (v["lesion_weighted"] > 0)
                and (v["leave_one_patient_out"][1] > 0) == (v["lesion_weighted"] > 0)
                for c in p["concepts"].values() for k, v in c.items() if "|" in k)
    assert signs
    return (f"Test patients contributed a median of {lp['median']:.0f} lesions (interquartile range {lp['q1']:.0f} to {lp['q3']:.0f}), "
            f"and the ten most-imaged patients {pct(p['share_top10_patients'])} of test lesions. Weighting patients equally, or leaving "
            f"out any one patient, kept the sign of all twelve primary point estimates (Supplementary Section S6).")


NUM.update({"balanced_sentence": balanced_sentence, "patient_sentence": patient_sentence})


_arms_rev31 = arms_sentence


def arms_sentence():
    t = _arms_rev31()
    a = "in 20 of 20 combinations of arm, family and concept."
    assert t.count(a) == 1
    return t.replace(a, "in 20 of 20 combinations of 2 arms, 2 families and 5 concepts, in a separate run with calibrated learners "
                        "and 10 replicates per arm (Supplementary Section S6).")


NUM.update({"arms_sentence": arms_sentence})


# shortening of Section IV: drop sentences whose content is reported in the supplement

import re as _re31


def _drop(text, prefixes, repl=()):
    sents = _re31.split(r"(?<=[.)])\s+(?=[A-Z*(Δ])", text)
    for p in prefixes:
        assert sum(s_.startswith(p) for s_ in sents) == 1, p
    out = [s_ for s_ in sents if not any(s_.startswith(p) for p in prefixes)]
    t = " ".join(out)
    for a, b in repl:
        assert t.count(a) == 1, a
        t = t.replace(a, b)
    return t


_clip_short = clip_sentence


def clip_sentence():
    t = _clip_short()
    assert "11 percent of test lesions" in t and "left every label unchanged" in t
    return ("The logit cap of Section III-B binds mainly for M0 with image features, at 11 percent of test lesions. Refitting the "
            "image-feature primary bootstrap with direct network logits left every label unchanged (Supplementary Section S6).")


_resample_short = resample_sentence


def resample_sentence():
    return _drop(_resample_short(), ["The lower Bonferroni endpoint of Δ_M0 was"],
                 [("targets the randomized one-seed training procedure and had Monte Carlo standard errors of at most 0.06. It agreed",
                   "agreed"),
                  ("This change is not resolved.", "This change is not resolved: the new label was reproduced in only 57 percent of Monte Carlo resamples.")])


_balanced_short = balanced_sentence


def balanced_sentence():
    return ("Balancing the tertiles on the other four measured concepts changes the estimand, and its weights left large imbalance, "
            "so we do not interpret those values (Supplementary Section S6).")


_arms_short = arms_sentence


def arms_sentence():
    return _drop(_arms_short(), ["Across the four combinations of arm and family"])


_dose_short = dose_sentence


def dose_sentence():
    t = _dose_short()
    t = _drop(t, ["The raw-logit slopes pointed", "These ratios are descriptive, as Section III-C explains.", "At η = 0.5 and η = 1",
                  "Among recorded negatives of the training pool", "This compares one aggregate"],
              [("Their sizes were also close to it in this implementation, at ", "Observed raw-logit slopes were "),
               ("times with 1,000 or 3,000.", "times with 1,000 or 3,000, a descriptive comparison (Supplementary Section S6).")])
    return t


_overlap_short = overlap_paragraph


def overlap_paragraph():
    return _drop(_overlap_short(), ["This is not universal."],
                 [("The theory-matched σ̂ is fitted on each learner's own input, as in Proposition 2, and kept 19 to 73 percent of test lesions. A second σ̂ on the tabular features gives a common support that admits joint intervals.",
                   "σ̂ was fitted either on each learner's own input (input-matched σ̂), keeping 19 to 73 percent of test lesions, or on the tabular features (common σ̂), which gives a common support that admits joint intervals."),
                  ("The M2 contrast stayed below zero throughout. Its joint intervals were below zero", "The M2 contrast stayed below zero throughout, with joint intervals below zero"),
                  ("With σ̂ fitted on image features, the tabular-feature M0 contrast", "This is not universal: with σ̂ fitted on image features, the tabular-feature M0 contrast")])


_psi_primary_short = psi_primary_sentence


def psi_primary_sentence():
    return _psi_primary_short()


_sharp_short = sharp_sentence


def sharp_sentence():
    t = _sharp_short()
    assert "estimated-weight" in t
    return "For the image-feature target, these floors come from the outer stratum formula (Supplementary Section S7)."


NUM.update({"clip_sentence": clip_sentence, "resample_sentence": resample_sentence, "balanced_sentence": balanced_sentence,
            "arms_sentence": arms_sentence, "dose_sentence": dose_sentence, "overlap_paragraph": overlap_paragraph,
            "psi_primary_sentence": psi_primary_sentence, "sharp_sentence": sharp_sentence})


_site_short = site_sentence


def site_sentence():
    t = _site_short()
    assert "all 5 acquisition sites" in t
    return ("Between the outer tertiles of color variegation, the adjusted log odds ratio of verification among recorded negatives "
            "was positive in all 5 acquisition sites where it could be estimated, with substantial heterogeneity. Leaving out one "
            "site at a time and retraining kept the signs of both color variegation contrasts in both families (Supplementary "
            "Section S6).")


NUM.update({"site_sentence": site_sentence})


def indet_sentence():
    t = _v51()
    assert t["tabular"]["concepts"]["color_variegation"]["excluded"]["reproduced"] < 0.95
    return ("Retraining M2 without the indeterminate lesions kept every Bonferroni label, and counting them as malignant kept the "
            "sign of every point estimate (Supplementary Section S6).")


NUM.update({"indet_sentence": indet_sentence})


_nuis_short = nuis_sentence


def nuis_sentence():
    t = _nuis_short()
    assert "not on the learner's input" in t
    return ("For the image-feature target this σ̂ is not on the learner's input. It enters only through the second branch of *p̄*, "
            "whose role Section IV-F checks.")


NUM.update({"nuis_sentence": nuis_sentence})


_jb_final = jb_sentence


def jb_sentence():
    return _drop(_jb_final(), ["These checks measure Monte Carlo error given the stored replicates.", "They do not assess the coverage"])


def sharp_sentence():
    return "For the image-feature target, all these floors come from the outer stratum formula (Supplementary Section S7)."


_psi_est_final = psi_est_sentence


def psi_est_sentence():
    t = _psi_est_final()
    a = "at every floor from 0.6 to 1, which includes the stability threshold."
    assert t.count(a) == 1
    return t.replace(a, "at every floor from 0.6 to 1, a range that includes the stability threshold of 0.82.")


NUM.update({"jb_sentence": jb_sentence, "sharp_sentence": sharp_sentence, "psi_est_sentence": psi_est_sentence})


_size_defs_final = size_defs_sentence


def size_defs_sentence():
    t = _size_defs_final()
    a = "is the strongest multiplicity-adjusted result"
    assert t.count(a) == 1
    return t.replace(a, "is the strongest result under the nominal adjustment")


NUM.update({"size_defs_sentence": size_defs_sentence})


_resample_final = resample_sentence


def resample_sentence():
    t = _resample_final()
    a = "The multiplicity-adjusted labels rest on the bootstrap alone"
    assert t.count(a) == 1
    return t.replace(a, "The nominal Bonferroni labels rest on the bootstrap alone")


NUM.update({"resample_sentence": resample_sentence})


# scope of the disease analyses: evaluation law, original fits against replicates, oracle units, site denominators

_psi_primary_32 = psi_primary_sentence


def psi_primary_sentence():
    t = _psi_primary_32()
    v = _v30()["families"]
    sup = {f: [v[f]["concepts"]["color_variegation"]["mlp_platt"]["support"][q]["point"] for q in ("0.01", "0.05", "0.1")] for f in FAMS}
    assert _nn(sup["tabular"][0]) is not None and _nn(sup["tabular"][1]) is None and _nn(sup["tabular"][2]) is None
    assert all(_nn(x) is not None for x in sup["image"])
    i = t.index("On the supported subsets of Section IV-D"); j = t.index("(Supplementary Section S6).", i) + len("(Supplementary Section S6).")
    new = (f"On the supported subsets of Section IV-D, the Platt point floor for the tabular-input target rose to "
           f"{sup['tabular'][0]:.2f} at the 1st percentile, and no floor up to one gave a positive lower endpoint at the 5th and 10th. "
           f"For the image-feature target it rose to {sup['image'][0]:.2f}, {sup['image'][1]:.2f} and {sup['image'][2]:.2f} "
           f"(Supplementary Section S6).")
    t = t[:i] + new + t[j:]
    a = "in the same replicate in"
    assert t.count(a) == 1
    return t.replace(a, "in the same one-seed replicate, with σ̂ fixed, in")


def sharp_sentence():
    return ("For the image-feature target, the stratum formula is sharp for the test-sample target and an outer set for a "
            "population target (Section III-E).")


_psi_est_32 = psi_est_sentence


def psi_est_sentence():
    t = _psi_est_32()
    br = _v54()["branch"]
    mx = max(v[k] for f in FAMS for v in br[f]["second_branch_share_lower"].values() for k in v)
    for a, b in (("as the identity of Section III-E implies on a grid of step 0.01, so the differences in Δ̂_q explain the differences in the floors.",
                  f"consistent with the identity of Section III-E: on the original fits the second branch was active for at most "
                  f"{100 * mx:.2f} percent of lower-tertile lesions at any floor. The differences in Δ̂_q therefore explain the differences in the floors."),
                 ("With Platt calibration, raising σ̂", "On the original Platt fits, raising σ̂"),
                 ("The second branch was inactive in the lower tertile at every floor from 0.6 to 1, a range that includes the stability threshold of 0.82.",
                  "The second branch was inactive in the lower tertile at every floor from 0.6 to 1. The stability threshold of 0.82 keeps the common σ̂, and branch activity was not recounted within replicates.")):
        assert t.count(a) == 1, a
        t = t.replace(a, b)
    return t


def psi_sim_sentence():
    st = J("vr28_psi_stress.json")["summary"]
    lo = J("vr34_semisynth_local.json")["families"]
    lc_or = [lo[f]["summary"]["oracle"]["covers"] for f in FAMS]
    v = _v53(); tot = v["tot"]; sm = v["sm"]
    G = [(g, f) for g in ("mlp", "gbm") for f in FAMS]
    rng_ = lambda sc: (min(sm[f"{g}|{f}|{sc}"]["psi_unclipped_range"][0] for g, f in G), max(sm[f"{g}|{f}|{sc}"]["psi_unclipped_range"][1] for g, f in G))
    z0, z1 = rng_("null"); a0, a1 = rng_("aligned"); r0, r1 = rng_("reversed")
    tol = max(abs(z0), abs(z1))
    no = tot("null", "n_oracle")
    assert no == 32 and tot("null", "oracle_excludes_zero") == 0 and tot("reversed", "oracle_excludes_zero") == 0
    assert all(tot(sc, "wrong") == 0 for sc in ("aligned", "null", "reversed"))
    n = v["n"]
    return (f"In semi-synthetic designs on the ISIC-2024 inputs, point plug-in sets were compared with oracle sets at the true floor, "
            f"with ψ on the unclipped scale (Supplementary Section S2). Each target scenario has {no} settings, each with one oracle set "
            f"shared by three estimates of *q*, so {n} plug-in sets. With ψ near zero (|ψ| < {np.ceil(tol * 1000) / 1000:.3f}), "
            f"{tot('null', 'null_exclusion')} of {n} plug-in sets excluded zero, {tot('null', 'null_pos')} above it and "
            f"{tot('null', 'null_neg')} below it, and none of the {no} oracle sets did. With ψ between {s(r0)} and {s(r1)}, "
            f"{tot('reversed', 'same_side_oracle0')} plug-in sets excluded zero below it while all {no} oracle sets contained zero. "
            f"No plug-in set excluded zero on the side opposite to a target near +0.6 or −0.3. With the positive target, the plug-in "
            f"tipping floor was above the oracle one in {tot('aligned', 'tip_higher')} of {n} sets and below it in "
            f"{tot('aligned', 'tip_lower')}; with the near-zero target it was below in {tot('null', 'tip_lower')}. These sets use both "
            f"*q̂* and σ̂. The simulations evaluate point sets only and do not calibrate the stability threshold or the joint counts of "
            f"Table 2. With an overstated floor, even the oracle set excluded zero on the wrong side in "
            f"{pct(st['adversarial|overstated']['oracle_wrong'])} of adversarial synthetic settings, and a floor that failed only where "
            f"verification is rarest left the oracle set containing the target in {round(100 * min(lc_or))} to {pct(max(lc_or))} of settings.")


_marg_32 = marg_paragraph


def marg_paragraph():
    t = _marg_32()
    c = _v54()["site"]["color_variegation"]
    full = min((float(k) for k, v in c["counts"].items() if v["joint"] == v["determined"]))
    a = (f"Every one of the other {c['determined']:,} met both signs at a high enough floor, so the 95 percent rule failed through "
         f"undetermined resamples, not through a sign.")
    assert t.count(a) == 1
    return t.replace(a, f"All {c['determined']:,} computable resamples met both signs from a floor of {full:.2f}. The criterion counts all "
                        f"{c['B']:,} resamples, so the largest joint frequency was {100 * c['max_joint'] / c['B']:.0f} percent and the rule "
                        f"was not met. Sparse verified cells in some sites limit this analysis.")


NUM.update({"psi_primary_sentence": psi_primary_sentence, "sharp_sentence": sharp_sentence, "psi_est_sentence": psi_est_sentence,
            "psi_sim_sentence": psi_sim_sentence, "marg_paragraph": marg_paragraph})


# Table 1 as resampling quantiles of the refitted contrast T*

_t_main_33 = t_main_reversal


def t_main_reversal():
    t = _t_main_33()
    a = "| Δ_M0 minus Δ_M2 [95% CI] |"
    assert t.count(a) == 1
    return t.replace(a, "| Δ_M0 minus Δ_M2 [95% quantile interval] |")


_jb_33 = jb_sentence


def jb_sentence():
    r = J("vr54_scope_checks.json")["replicates"]
    v = _vp()["families"]
    cells = [(f, c) for f in FAMS for c in PRIMARY]
    assert all((r[f"{f}|{c}"]["mean_d0"] > 0) == (v[f]["concepts"][c]["d0_orig"] > 0) and
               (r[f"{f}|{c}"]["mean_d2"] > 0) == (v[f]["concepts"][c]["d2_orig"] > 0) for f, c in cells)
    se = max(max(r[f"{f}|{c}"]["mc_se_d0"], r[f"{f}|{c}"]["mc_se_d2"]) for f, c in cells)
    return _jb_33() + (f" The mean refitted contrast over the replicates had the sign of the point estimate in all six primary cells "
                       f"for both learners, with Monte Carlo standard errors of at most {se:.3f}.")


TABLE.update({"main_reversal": t_main_reversal})
NUM.update({"jb_sentence": jb_sentence})


_psi_est_33 = psi_est_sentence


def psi_est_sentence():
    t = _psi_est_33()
    i = t.index("Each point floor lies"); j = t.index("The stability threshold of 0.82 keeps the common σ̂, and branch activity was not recounted within replicates.")
    j += len("The stability threshold of 0.82 keeps the common σ̂, and branch activity was not recounted within replicates.")
    dq = _dq(); d = _v30()
    gap = [d["families"][f]["concepts"]["color_variegation"][k]["point"] - np.exp(-dq[f][k]) for f in FAMS for k in EST]
    br = _v54()["branch"]
    mx = max(v[k] for f in FAMS for v in br[f]["second_branch_share_lower"].values() for k in v)
    new = (f"Across the six rows, each point floor lies {min(gap):.3f} to {max(gap):.3f} above exp(−Δ̂_q), a numerical pattern that "
           f"matches the identity of Section III-E. The branch check behind it covers color variegation with the original Platt fits "
           f"over floors 0.3 to 1. There the second branch was active for at most {100 * mx:.2f} percent of lower-tertile lesions, and "
           f"raising σ̂ to *q̂*, using the input-matched σ̂ or dropping the second branch left the point floors at "
           f"{br['tabular']['floors']['primary']:.2f} and {br['image']['floors']['primary']:.2f}. The check does not cover the other "
           f"estimators, the isotonic floor of 0.28 or the bootstrap replicates, and the image-feature bounds use the common tabular σ̂.")
    return t[:i] + new + t[j:]


NUM.update({"psi_est_sentence": psi_est_sentence})


_dose_33 = dose_sentence


def dose_sentence():
    t = _dose_33()
    v = _v46()
    mb = lambda f, k: v[f][f"{k}|320"]["raw"]["mean_by_eta"]
    sz = {f: mb(f, "size") for f in FAMS}; co = {f: mb(f, "color_variegation") for f in FAMS}; ls = {f: mb(f, "lesion_skin_contrast") for f in FAMS}
    assert all(sz[f][3] > 0 > sz[f][4] for f in FAMS) and all(ls[f][3] < 0 for f in FAMS)
    nc = _v54()["dose"]["size"]["share_capped"]["n_1.0"]
    a = "Whether a contrast crosses zero also depends on its baseline value and on the dose range."
    assert t.count(a) == 1
    return t.replace(a, a + (f" The sign changes occur at different doses. At η = 0.5 the mean size contrast was still "
                             f"{s(sz['tabular'][3])} and {s(sz['image'][3])} in the two families, and it turned negative only at η = 1 "
                             f"({s(sz['tabular'][4])} and {s(sz['image'][4])}), where {nc} of the 320 expected recorded negatives entered "
                             f"with probability one. At η = 0.5, color variegation was close to zero ({s(co['tabular'][3])} and "
                             f"{s(co['image'][3])}), and lesion-skin contrast was already negative ({s(ls['tabular'][3])} and "
                             f"{s(ls['image'][3])})."))


NUM.update({"dose_sentence": dose_sentence})


_size_defs_33 = size_defs_sentence


def size_defs_sentence():
    t = _size_defs_33()
    a = "Size with image features is the strongest result under the nominal adjustment but rests on the tertile definition: with slope definitions its M2 contrast was −0.02 and, within patients, +0.01."
    assert t.count(a) == 1, t
    return t.replace(a, "The Bonferroni-level labels apply to the outer-tertile contrast. For size with image features, the point signs stayed "
                        "opposite under the quartile, quintile, median and rank-slope definitions, but not under the ordinary slope (M2 −0.02) "
                        "or the within-patient slope (+0.01).")


_overlap_33 = overlap_paragraph


def overlap_paragraph():
    t = _overlap_33()
    a = "Size with image features kept 95 percent intervals on opposite sides of zero at every threshold under every estimate of σ."
    assert t.count(a) == 1
    t = t.replace(a, "Size with image features kept 95 percent intervals on opposite sides of zero at every threshold under every estimate "
                     "of σ: joint intervals under the common σ̂ and test-patient intervals conditional on the fitted learners otherwise.")
    b = "M2 learns from verified lesions but is evaluated on the whole test population, which could force extrapolation."
    assert t.count(b) == 1
    return t.replace(b, b + " A threshold on σ̂ does not ensure that both classes are present, because σ = *q* + (1 − *q*)*g* can be "
                            "large while *g* is small.")


NUM.update({"size_defs_sentence": size_defs_sentence, "overlap_paragraph": overlap_paragraph})


_overlap_33b = overlap_paragraph


def overlap_paragraph():
    t = _overlap_33b()
    a = "the loss of the color learner reversal in better-supported regions thus coincided"
    assert t.count(a) == 1
    return t.replace(a, "the loss of the color learner reversal in the restricted populations thus coincided")


NUM.update({"overlap_paragraph": overlap_paragraph})


_dose_33b = dose_sentence


def dose_sentence():
    return _drop(_dose_33b(), ["Observed raw-logit slopes were"])


_overlap_33c = overlap_paragraph


def overlap_paragraph():
    t = _overlap_33c()
    return _drop(t, ["It ranged from −0.82 to +1.00", "Under the common and input-matched σ̂, the loss"],
                 [("Standardizing the supported lesions on the five measured concepts did not restore it.",
                   "Standardizing the supported lesions on the five measured concepts did not restore it (Supplementary Section S6).")])


NUM.update({"dose_sentence": dose_sentence, "overlap_paragraph": overlap_paragraph})


_overlap_33d = overlap_paragraph


def overlap_paragraph():
    t = _overlap_33d()
    i = t.index("This is not universal:"); j = t.index("after standardization.", i) + len("after standardization.")
    s_ = t[i:j]; t = t[:i] + t[j + 1:]
    a = "Under the common support, the joint interval of M0 reached zero in 15 of 18 combinations."
    assert t.count(a) == 1
    return t.replace(a, a + " " + s_)


NUM.update({"overlap_paragraph": overlap_paragraph})


_overlap_33e = overlap_paragraph


def overlap_paragraph():
    t = _overlap_33e()
    a = "Standardizing the supported lesions on the five measured concepts did not restore it (Supplementary Section S6)."
    assert t.count(a) == 1
    return t.replace(a, "Standardizing the supported lesions on the five measured concepts did not restore the M0 contrast of color "
                        "variegation (Supplementary Section S6).")


NUM.update({"overlap_paragraph": overlap_paragraph})


# restricted analysis: refitted against fixed-learner intervals; common support wording

def _fixed_color_sep():
    import importlib.util, os as _os
    spec = importlib.util.spec_from_file_location("bsupp", _os.path.join(HERE, "build_supplementary.py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    rows = [r for r in m.t_sigma37().split("\n")[2:]]
    col = [r.split("|")[8].strip().split(" / ")[0] for r in rows]
    return sum(c == "yes" for c in col), len(col)


_overlap_34 = overlap_paragraph


def overlap_paragraph():
    t = _overlap_34()
    k, n = _fixed_color_sep()
    a = "Under the common support, the joint interval of M0 reached zero in 15 of 18 combinations."
    assert t.count(a) == 1
    t = t.replace(a, "Under the common restriction, the refitted joint interval of M0 reached zero in 15 of 18 combinations. With the "
                     f"learners held fixed and only test patients resampled, the 95 percent intervals still separated the color signs in "
                     f"{k} of {n} settings; this conditions on the fitted learners and answers a different question.")
    b = "or on the tabular features (common σ̂), which gives a common support that admits joint intervals."
    assert t.count(b) == 1
    return t.replace(b, "or on the tabular features (common σ̂), which gives a common restriction for both families that admits joint intervals.")


NUM.update({"overlap_paragraph": overlap_paragraph})


_t_main_34 = t_main_reversal


def t_main_reversal():
    t = _t_main_34()
    for a, b in (("| Δ_M0 [interval] | Δ_M2 [interval] |", "| Δ_M0 [resampling quantile interval] | Δ_M2 [resampling quantile interval] |"),):
        assert t.count(a) == 1
        t = t.replace(a, b)
    return t


TABLE.update({"main_reversal": t_main_reversal})


# Interval names state the quantile level and the resampling source; size definitions described by point sign.
def _swap(t, pairs):
    for a, b in pairs:
        assert t.count(a) == 1, (a, t)
        t = t.replace(a, b)
    return t


_jb_35, _resample_35, _bridge_35, _size_defs_35 = jb_sentence, resample_sentence, bridge_sentence, size_defs_sentence


def jb_sentence():
    return _swap(_jb_35(), [
        ("the Bonferroni interval of Δ_M0 reached zero", "the Bonferroni-level resampling quantile interval of Δ_M0 reached zero"),
        ("its 95 percent interval excluded zero", "its 95 percent resampling quantile interval excluded zero")])


def resample_sentence():
    return _swap(_resample_35(), [("one-seed Bonferroni interval of Δ_M0", "one-seed Bonferroni-level quantile interval of Δ_M0")])


def bridge_sentence():
    return _swap(_bridge_35(), [("the 95 percent interval of the gap excluded zero",
                                 "the 95 percent resampling quantile interval of the gap excluded zero")])


def size_defs_sentence():
    return _swap(_size_defs_35(), [(
        "For size with image features, the point signs stayed opposite under the quartile, quintile, median and rank-slope "
        "definitions, but not under the ordinary slope (M2 −0.02) or the within-patient slope (+0.01).",
        "For size with image features, the point estimates kept opposite signs under the quartile, quintile, median, rank-slope "
        "and ordinary-slope definitions, although the ordinary-slope M2 estimate was close to zero (+0.78 and −0.02). Under the "
        "within-patient slope both were positive (+0.66 and +0.01).")])


NUM.update({"jb_sentence": jb_sentence, "resample_sentence": resample_sentence, "bridge_sentence": bridge_sentence,
            "size_defs_sentence": size_defs_sentence})


# =====================================================================================================================
# Descriptive quantile labels; observed versus designed reversal; shared-validation size-matched control; same-replicate
# prediction of the M2 sign; capture lighting; σ̂ on the learner's own input for the image rows of Table 2; tail of q̂.
# New results come from Code/vr55_checks.py (Result/vr55_checks.json).

PENDING = "[PENDING vr55]"


def _v55():
    p = os.path.join(RES, "vr55_checks.json")
    return json.load(open(p)) if os.path.exists(p) else None


def _stab(key):
    """Supplementary table number, from the order of the table captions in supplementary_src.md (as build_supplementary)."""
    import re as _re
    src = open(os.path.join(HERE, "supplementary_src.md"), encoding="utf-8").read()
    order = _re.findall(r"^\*\*TABLE \{\{T:(\w+)\}\}\.", src, flags=_re.M)
    return f"S{order.index(key) + 1}"


_LABEL36 = [("Bonferroni sign-separated", "quantile-separated"),
            ("Bonferroni-level resampling quantile interval", "0.42 to 99.58 percent resampling quantile interval"),
            ("one-seed Bonferroni-level quantile interval", "one-seed 0.42 to 99.58 percent quantile interval"),
            ("lower Bonferroni endpoint", "lower 0.42 percent endpoint"),
            ("from Bonferroni to 95 percent only", "from quantile-separated to separated only at the 2.5 and 97.5 percent quantiles"),
            ("This change is not resolved: the new label was reproduced", "This label is unresolved: it was reproduced"),
            ("The nominal Bonferroni labels rest on the bootstrap alone", "The quantile-separation labels rest on the bootstrap alone"),
            ("The Bonferroni-level labels apply to the outer-tertile contrast.", "The quantile-separation labels apply to the outer-tertile contrast."),
            ("Because the Bonferroni endpoints lie far in the tails", "Because the 0.42 and 99.58 percent endpoints lie far in the tails")]


def _relabel(f):
    def g():
        t = f()
        for a, b in _LABEL36:
            t = t.replace(a, b)
        assert "Bonferroni" not in t, t
        return t
    return g


for _k in ("jb_sentence", "resample_sentence", "size_defs_sentence", "mc_rule", "clip_sentence", "balanced_sentence",
           "patient_sentence"):
    NUM[_k] = _relabel(NUM[_k])

_t_main_35 = TABLE["main_reversal"]


def t_main_reversal():
    t = _t_main_35()
    a = "| Bonferroni sign-separated |"
    assert t.count(a) == 1 and t.count("Bonferroni") == 1
    return t.replace(a, "| Quantile-separated at 0.42 and 99.58% |")


TABLE.update({"main_reversal": t_main_reversal})


def indet_sentence():
    return (f"Retraining M2 without the indeterminate lesions kept every quantile-separation label (Supplementary Table "
            f"{_stab('vr51')}), and counting them as malignant kept the sign of every point estimate (Supplementary Table "
            f"{_stab('vr51p')}).")


def nuis_sentence():
    return ("We replace σ by an estimate on the same input, held fixed in every bootstrap replicate: one out-of-fold "
            "gradient-boosting model for tabular features and, for image features, a perceptron on the image features, "
            "Platt-calibrated and averaged over three seeds. The bootstrap stability threshold is therefore conditional on σ̂.")


# ---- size-matched control with a shared validation set (vr55 matched)
def _mt():
    v = _v55()
    return None if v is None or not v.get("matched") or set(v["matched"]["families"]) != set(FAMS) else v["matched"]


def _mt_summary():
    m = _mt()
    if m is None:
        return None
    cells = [(f, c, vs) for f in FAMS for c in ("color_variegation", "size") for vs in ("random", "biopsied")]
    eff = [m["families"][f][c][f"effect_biopsied_vs_random|{vs}"] for f, c, vs in cells]
    pos_r = [m["families"][f][c][f"random|{vs}"]["n_pos"] for f, c, vs in cells]
    neg_b = [20 - m["families"][f][c][f"biopsied|{vs}"]["n_pos"] for f, c, vs in cells]
    sc = [e["sign_change"] for e in eff]
    return {"n_neg": [e["n_neg"] for e in eff], "mean": [e["mean"] for e in eff], "hi": [e["ci"][1] for e in eff],
            "pos_r": pos_r, "neg_b": neg_b, "sc": sc, "m": m}


def matched_paragraph():
    z = _mt_summary()
    head = ("A size-matched control drew 178 of the 222 recorded-positive training lesions and 320 recorded negatives per replicate, 80 percent "
            "of the training lesions of M2, so every arm had the class composition of M2. In the version fixed by the analysis "
            "lock, each arm also drew its own validation set. With random recorded negatives, the contrasts of color "
            "variegation and size were positive in 20 of 20 replicates in both families; with biopsied ones they were "
            "negative in 20 of 20. A post-inspection version shared the recorded-positive lesions, validation set and seed across "
            "arms within each of 20 replicates, so the arms differed only in the source of their training negatives. ")
    if z is None:
        return head + PENDING
    assert min(z["n_neg"]) == 20 and max(z["hi"]) < 0 and min(z["sc"]) == max(z["sc"]) == 20
    m = z["m"]
    tag_ok = all(m["families"][f]["color_variegation"][f"tagged|{vs}"]["n_pos"] == 0 for f in FAMS for vs in ("random", "biopsied"))
    assert tag_ok
    return head + (
        f"Replacing random by biopsied training negatives then changed both contrasts from positive to negative in 20 of 20 "
        f"replicates, in both families and with random or biopsied validation negatives. The mean paired effects ranged "
        f"from {u(min(z['mean']))} to {u(max(z['mean']))}. Manually tagged training negatives without linked histopathology "
        f"also gave negative color contrasts in every replicate. This effect of the source of training negatives is "
        f"identified by design within the released cohort, at matched size and class composition. The biopsied arms reuse "
        f"most of the same 400 biopsied lesions, so the replicates describe variability given that pool. It is not the M0–M2 "
        f"comparison, which also changes training size and class balance. " + _lsc_sentence())


def _lsc_sentence():
    """Lesion-skin contrast: the random arm is not positive in every replicate in most versions of the control."""
    old = J("vr12_claim_validation.json")["size_matched"]["results"]
    new = _mt()["families"]
    npos = ([int(round(20 * old[f]["random"]["lesion_skin_contrast"]["frac_positive"])) for f in FAMS]
            + [new[f]["lesion_skin_contrast"][f"random|{vs}"]["n_pos"] for f in FAMS for vs in ("random", "biopsied")])
    weak = [n for n in npos if n < 20]
    return (f"For lesion-skin contrast, the random arm was positive in only {min(weak)} to {max(weak)} of 20 replicates in "
            f"{len(weak)} of the {len(npos)} combinations of family, version and validation source, so the control separates "
            f"size from selection less clearly there (Supplementary Tables {_stab('size_matched')} and {_stab('matched55')}).")


def abs_matched():
    return ("In a post-inspection control, arms matched in training size and class composition and sharing their validation "
            "set retained the reversals of color variegation and size."
            if _mt_summary() is not None else PENDING)


def intro_matched():
    return ("Both reversals persist when training sets are matched in size and class composition, also in a post-inspection "
            "version in which the arms share their validation set and differ only in the source of their training negatives." if _mt_summary() is not None
            else PENDING)


def disc_matched():
    return (", also when the arms shared their validation set and differed only in the source of their training negatives. "
            "In that design, replacing random by biopsied training negatives is a designed change of the training rule whose "
            "effect is identified within the cohort" if _mt_summary() is not None else PENDING)


NUM.update({"indet_sentence": indet_sentence, "nuis_sentence": nuis_sentence, "matched_paragraph": matched_paragraph,
            "abs_matched": abs_matched, "intro_matched": intro_matched, "disc_matched": disc_matched})


# ---- strength of the designed dose next to the sign change (vr54 dose)
_dose_35 = NUM["dose_sentence"]


def dose_sentence():
    t = _dose_35()
    a = "At this size, close to the training size of the biopsy-only regime, τ̂_k(1, −1)"
    assert t.count(a) == 1
    t = t.replace(a, "At this size, τ̂_k(1, −1)")
    d = J("vr54_scope_checks.json")["dose"]
    sz = d["size"]
    a = "where 213 of the 320 expected recorded negatives entered with probability one."
    assert t.count(a) == 1 and sz["share_capped"]["n_1.0"] == 213
    for c in ("color_variegation", "lesion_skin_contrast"):
        assert d[c]["inclusion_ratio"]["0.5"] < d[c]["B_V_train"] < d[c]["inclusion_ratio"]["1.0"]
    assert sz["inclusion_ratio"]["0.5"] > sz["B_V_train"]
    return t.replace(a, a + (
        f" That rule selected strongly on size. The ratio of mean inclusion probability between the upper and lower size "
        f"tertiles was {sz['inclusion_ratio']['0.5']:.2f} at η = 0.5 and {sz['inclusion_ratio']['1.0']:.0f} at η = 1, against "
        f"a release-level verification ratio *B*_V of {sz['B_V_train']:.2f} among training recorded negatives. For color "
        f"variegation and lesion-skin contrast, *B*_V lay between the ratios at η = 0.5 and η = 1 (Supplementary Table "
        f"{_stab('dose54')})."))


# ---- verification-propensity-restricted analysis: what was refitted, under which σ̂
_overlap_35 = NUM["overlap_paragraph"]


def overlap_paragraph():
    return _swap(_overlap_35(), [
        ("With the input-matched σ̂, it was between −0.82 and −0.29 at the 5th and 10th thresholds.",
         "With the input-matched σ̂ and the learners held fixed, it was between −0.82 and −0.29 at the 5th and 10th thresholds, "
         "the same sign as M2."),
        ("Under the common restriction, the refitted joint interval of M0 reached zero in 15 of 18 combinations.",
         "The joint bootstrap refitted the learners only under the common restriction, with σ̂ and the thresholds fixed. There "
         "the joint interval of M0 reached zero in 15 of 18 combinations of primary comparison and threshold."),
        ("With the learners held fixed and only test patients resampled, the 95 percent intervals still separated the color "
         "signs in 10 of 18 settings; this conditions on the fitted learners and answers a different question.",
         "With the learners held fixed and only test patients resampled, the 95 percent intervals still separated the color "
         "signs in 10 of 18 settings of family, threshold and estimate of σ; this answers a different question.")])


# ---- capture lighting and capture selection (vr55 lighting)
def _light():
    v = _v55()
    return None if v is None else v["lighting"]


def site_sentence_36():
    t = NUM_site_35()
    L = _light()
    if L is None:
        return t + " " + PENDING
    xp, wh = L["populations"]["cross-polarized"]["color_variegation"], L["populations"]["white light"]["color_variegation"]
    for e in (xp, wh):
        assert all(e[f"{f}_M0"][0] > 0 > e[f"{f}_M2"][0] for f in FAMS)
    pw = L["cohort"]["white_by_site"]
    w5 = pw["Site 5"] / sum(pw.values())
    return t + (
        f" In a post-inspection check conditional on the fitted learners, the color contrasts kept opposite signs under each "
        f"capture lighting, with M0 positive and M2 negative in both families. This held under cross-polarized light "
        f"({max(xp['patients'])} test patients) and under white light ({max(wh['patients'])} patients). The M0 contrast was "
        f"smaller under white light ({s(wh['tabular_M0'][0])} and {s(wh['image_M0'][0])}, against {s(xp['tabular_M0'][0])} and "
        f"{s(xp['image_M0'][0])}), and {round(100 * w5)} percent of white-light images came from Site 5, so lighting and site cannot be "
        f"separated (Supplementary Table {_stab('light55')}).")


NUM_site_35 = NUM["site_sentence"]


def threat_light():
    return ("Color measurements depend on capture lighting, which was largely confounded with site, and the release chose "
            "captures with the tag and the pathology link (Section IV-C).")


NUM.update({"dose_sentence": dose_sentence, "overlap_paragraph": overlap_paragraph, "site_sentence": site_sentence_36,
            "threat_light": threat_light})


# ---- Table 2 keeps the common tabular σ̂ (vr30); vr55 reruns the image replicates with σ̂ on each learner's input as a check
def _t2():
    v = _v55()
    if v is None or not v.get("table2") or "image" not in v["table2"]:
        return None
    t = v["table2"]["image"]
    return t if t["B"] >= 200 else None


def _tail():
    v = _v55()
    return None if v is None or not v.get("tail") else v["tail"]


def nuis_sentence():
    return ("We replace σ by one out-of-fold gradient-boosting estimate on the tabular features, held fixed in every bootstrap "
            "replicate, so the bootstrap stability threshold is conditional on σ̂. For image features this common σ̂ is not "
            "on the learner's input. We therefore repeated the computation with σ̂ from a perceptron on each learner's own "
            "input, Platt-calibrated, averaged over three seeds and raised to *q̂* where it was smaller, and with the second "
            "branch of *p̄* removed (Section IV-F and Supplementary Section S7).")


def psi_primary_sentence():
    d = _v30()["families"]
    tc, ts = d["tabular"]["concepts"]["color_variegation"]["mlp_platt"], d["tabular"]["concepts"]["size"]["mlp_platt"]
    ic, isz = d["image"]["concepts"]["color_variegation"]["mlp_platt"], d["image"]["concepts"]["size"]["mlp_platt"]
    B = _v30()["B"]["tabular"]
    assert _v30()["B"]["image"] == B
    sup_t = [tc["support"][q]["point"] for q in ("0.01", "0.05", "0.1")]
    sup_c = [ic["support"][q]["point"] for q in ("0.01", "0.05", "0.1")]
    sup_s = [isz["support"][q]["point"] for q in ("0.01", "0.05", "0.1")]
    assert _nn(sup_t[0]) is not None and _nn(sup_t[1]) is None and _nn(sup_t[2]) is None
    assert all(_nn(x) is not None for x in sup_c + sup_s) and _nn(ts["lcb_floor"]) is None
    return (
        f"With the primary plug-in, the Platt-calibrated M0, the lower endpoint for color variegation became positive at a floor "
        f"of {u(tc['point'])} for the tabular-input target and {u(ic['point'])} for the image-feature target. Resampling "
        f"training, validation and test patients together, the bootstrap stability threshold was {_fl(tc['lcb_floor'])} and "
        f"{_fl(ic['lcb_floor'])}, with Monte Carlo ranges of {ci(tc['lcb_floor_mc_range'])} and {ci(ic['lcb_floor_mc_range'])}, "
        f"for this specification of *q* only. It is not a confidence bound for the floor or for ψ. At a floor of 0.8, ψ_L was "
        f"positive and Δ_M2 negative in the same one-seed replicate, with σ̂ fixed, in {tc['joint_counts']['0.8']:,} and "
        f"{ic['joint_counts']['0.8']:,} of {B:,} replicates. On the supported subsets of Section IV-D, the Platt point floor for "
        f"the tabular-input target rose to {u(sup_t[0])} at the 1st percentile, and no floor up to one gave a positive lower "
        f"endpoint at the 5th and 10th. For the image-feature target it rose to {', '.join(_fl(x) for x in sup_c)}. These "
        f"floors describe a changed evaluation population; they do not locate the lesions that decide the disease sign. Color "
        f"variegation was chosen as the worked example after inspection. For size with image features, the Platt plug-in "
        f"tipping floor was {_fl(isz['point'])} on the full test population and {', '.join(_fl(x) for x in sup_s)} on the "
        f"supported subsets, with a stability threshold of {_fl(isz['lcb_floor'])}. With tabular features it was "
        f"{_fl(ts['point'])}, and no floor up to one met the 95 percent rule (Supplementary Section S7).")


def sharp_sentence():
    return ("All of these are plug-in tipping floors on the test population. They are not sharp floors: on the test sample, "
            "sharpness needs oracle values of *q* and σ at the test inputs, and for a population image-feature target the "
            "stratum formula is an outer set (Section III-E).")


def _variant_check():
    """Point floors of the original fits and every replicate-level floor agree across the three versions of σ̂."""
    v = _v55()["table2"]
    for f in FAMS:
        ag = v[f]["variant_agreement"]
        assert ag["input_eq_common"] == ag["cases"] and ag["floor_eq_input"] == ag["cases"], (f, ag)
        for c, ce in v[f]["concepts"].items():
            for k in EST:
                assert len({_fl(ce[f"{w}|{k}"]["point"]) for w in ("common", "input", "floor")}) == 1, (f, c, k)
                if not (f == "image" and k == "gbm_platt"):   # the image gradient-boosting fit is not bit-reproducible
                    assert _fl(ce[f"common|{k}"]["point"]) == _fl(_v30()["families"][f]["concepts"][c][k]["point"]), (f, c, k)
    return v["image"]["B"]


def psi_est_sentence():
    if _t2() is None or _v55().get("unclipped") is None:
        return PENDING
    d = {f: _v30()["families"][f]["concepts"]["color_variegation"] for f in FAMS}
    dq = _dq()
    gaps = [d[f][k]["point"] - np.exp(-dq[f][k]) for f in FAMS for k in EST]
    assert min(gaps) > 0
    B = _variant_check()
    uc = _v55()["unclipped"]
    rows = [uc[f][f"color_variegation|{k}"] for f in FAMS for k in EST]
    n_max = max(max(r["n_q_ge_floor"]) for r in rows)
    img_mlp0 = all(max(uc["image"][f"color_variegation|{k}"]["n_q_ge_floor"]) == 0 for k in ("mlp_platt", "mlp_iso"))
    cmax = max(max(r["contribution"]) for r in rows)
    return (
        f"The plug-in tipping floor also moved with the estimator of *q* (Table 2). For the tabular-input target, the point "
        f"floor was {u(d['tabular']['mlp_iso']['point'])} with isotonic calibration and {u(d['tabular']['gbm_platt']['point'])} "
        f"with gradient boosting, against {u(d['tabular']['mlp_platt']['point'])} with Platt calibration. For the "
        f"image-feature target, it was {u(d['image']['mlp_iso']['point'])} and {u(d['image']['gbm_platt']['point'])} against "
        f"{u(d['image']['mlp_platt']['point'])}. Across the six rows, each point floor lies {min(gaps):.3f} to {max(gaps):.3f} "
        f"above exp(−Δ̂_q), a numerical pattern that matches the identity of Section III-E. With σ̂ from a perceptron on each "
        f"learner's own input, or with the second branch of *p̄* removed, every point floor was unchanged. In {B:,} bootstrap "
        f"replicates for image features, run again with the same seeds, the three versions also gave the same tipping floor in "
        f"every replicate, primary concept and estimator of *q*. At the point floors, at most {n_max} lower-tertile lesions per fit had "
        f"*q̂* ≥ *s*" + (", none in the image-feature perceptron rows" if img_mlp0 else "") +
        f". Without the second branch each would make the unclipped lower endpoint −∞; with the clipping of Section III-E "
        f"they add at most {cmax:.3f} to the lower-stratum mean, so these floors belong to the clipped plug-in (Supplementary "
        f"Table {_stab('t2check55')}). With gradient boosting for the image-feature target, no floor up to one gave both signs "
        f"in 95 percent of bootstrap replicates. Gradient boosting fitted worst of the three, and we report it as a sensitivity specification rather "
        f"than privileging any nuisance model.")


def tail_sentence():
    tl = _tail()
    if tl is None:
        return PENDING
    t0 = tl["tabular"]["color_variegation"]["mlp_platt|t0"]
    t48 = J("vr48_nuisance_audit.json")["families"]["tabular"]["s_star"]
    return (
        f"Calibration approximately matches aggregate event risk, a sum of *q*, but not the mean of logit *q*, which is steep "
        f"near zero. With Platt calibration and tabular features, {pct(t0['share_below_5e-4'])} of lower-tertile lesions had "
        f"*q̂* < 5 × 10⁻⁴. They held {t0['expected_tail']:.1f} of the {t0['expected']:.1f} expected events, yet contributed "
        f"{u(t0['tail_contribution'])} of the stratum mean logit of {u(t0['mean_logit'])} (Supplementary Table "
        f"{_stab('tail55')}). Isotonic calibration put "
        f"{pct(tl['tabular']['iso_at_lower_all_test'])} of tabular test lesions at its lower bound of 10⁻⁶, and refitting it with "
        f"bounds of 10⁻⁵ or 10⁻⁷ moved the plug-in tipping floor from {u(t48['iso_1e-6'])} to {u(t48['iso_1e-5'])} or "
        f"{u(t48['iso_1e-7'])} (Supplementary Table {_stab('nuis48')}). This instability of the plug-in in the rare-event "
        f"tail is an estimation problem. It is distinct from the width of the oracle set, which the floor fixes and more data "
        f"do not shrink.")


NUM.update({"psi_primary_sentence": psi_primary_sentence, "sharp_sentence": sharp_sentence,
            "psi_est_sentence": psi_est_sentence, "tail_sentence": tail_sentence, "nuis_sentence": nuis_sentence})


# ---- marginal analysis: point floors beside the 95 percent joint resampling thresholds; pooling of sites (P1-05)
def _marg_vals():
    d = J("vr35_marginal_rr.json")
    B = d["B"]
    jf = lambda jc: next((float(k) for k, v in sorted(jc.items(), key=lambda z: float(z[0])) if v >= 0.95 * B), None)
    c, t = d["populations"]["cohort"]["color_variegation"], d["populations"]["test"]["color_variegation"]
    st = J("vr41_marginal_site.json")["concepts"]["color_variegation"]["by_site"]
    big = sorted(st.values(), key=lambda v: -v["n_pos"][0])[:2]
    return {"pc": c["tipping"], "pt": t["tipping"], "jc": jf(c["joint_counts"]), "jt": jf(t["joint_counts"]),
            "n0": c["n_pos"][0], "big_n0": sum(v["n_pos"][0] for v in big), "big_rr": [v["rr_y"] for v in big]}


_marg_35 = NUM["marg_paragraph"]


def marg_paragraph():
    m = _marg_vals()
    rr = sorted(m["big_rr"], reverse=True)
    assert m["n0"] == 118 and m["big_n0"] == 100
    return _swap(_marg_35(), [
        ("and the verified-only log odds ratio was −0.93 [−1.26, −0.57]. Both signs held together in at least 95 percent of "
         "2,000 patient-cluster resamples once the lower-tertile floor reached 0.65, and for size at the same floor. This is a "
         "resampling threshold, not a confidence bound,",
         f"and the verified-only log odds ratio was −0.93 [−1.26, −0.57]. At the point estimates, RR_D > 1 needs a floor above "
         f"1/RR_Y = {m['pc']:.2f}. The 95 percent joint resampling threshold, the smallest floor at which both signs held "
         f"together in at least 95 percent of 2,000 patient-cluster resamples, was {m['jc']:.2f}, for size as well. It is not a "
         f"confidence bound,"),
        ("On the test population alone, the threshold for color variegation was 0.95.",
         f"On the test population alone, the point floor for color variegation was {m['pt']:.2f} and the threshold "
         f"{m['jt']:.2f}."),
        ("Sites make the result sensitive.",
         f"The pooled result depends on how sites are combined. Two sites hold {m['big_n0']} of the {m['n0']} recorded positives "
         f"in the lower tertile, with RR_Y of {rr[0]:.2f} and {rr[1]:.2f}. A fixed mixture of the six sites with recorded positives "
         f"in the lower tertile is a sensitivity analysis for this site structure, and it changes the target population.")])


def disc_marg():
    m = _marg_vals()
    return (f"In the post-inspection marginal analysis of color variegation with crude pooled counts, the 95 percent joint "
            f"resampling threshold for the marginal association reversal was {m['jc']:.2f} in the whole cohort and {m['jt']:.2f} "
            f"in the test population. Under the same floor assumption, the point estimates needed floors above 1/RR_Y = "
            f"{m['pc']:.2f} and {m['pt']:.2f}. "
            f"With the six-site mixture fixed, color variegation did not meet the resampling criterion, and size met it only "
            f"at the boundary. These thresholds show how the association depends on the population, the pooling of sites and "
            f"the floor; they do not validate transport to a new site.")


def disc_overlap():
    import re as _re
    t = NUM["overlap_paragraph"]()
    assert _re.search(r"it was between −[\d.]+ and −[\d.]+ at the 5th and 10th thresholds", t)
    return ("For color variegation, we do not claim a reversal that stays quantile-separated after refitting on "
            "verification-propensity-restricted subsets. On subsets restricted by the common tabular σ̂, the only restriction "
            "with refitted learners, the intervals of the M0 contrast reached zero, and with "
            "σ̂ fitted on each learner's own input the fixed-learner M0 contrast was itself negative at two thresholds "
            "(Section IV-D). These subsets change the evaluation population, so they do not show that M2 extrapolated on the "
            "full population.")


NUM.update({"marg_paragraph": marg_paragraph, "disc_marg": disc_marg, "disc_overlap": disc_overlap})


# ---- same-replicate prediction of the M2 sign (vr55 bridge, first 50 of the 200 vr22 replicates per family)
def _br():
    v = _v55()
    if v is None or not v.get("bridge") or set(v["bridge"]) != set(FAMS) or min(v["bridge"][f]["B"] for f in FAMS) < 50:
        return None
    return v["bridge"]


def _br_counts():
    b = _br()
    cells = [(f, c) for f in FAMS for c in CL]
    B = b[FAMS[0]]["B"]
    assert all(b[f]["B"] == B for f in FAMS)
    m2 = [b[f]["concepts"][c]["M2_sign_correct"] for f, c in cells]
    rv = [b[f]["concepts"][c]["reversal_correct"] for f, c in cells]
    return {"B": B, "m2": m2, "rv": rv, "tot": B * len(cells), "cells": cells, "b": b}


def bridge_extra():
    if _br() is None:
        return PENDING
    z = _br_counts()
    worst = sorted(zip(z["m2"], z["cells"]))[0]
    wf, wc = worst[1]
    med = z["b"][wf]["concepts"][wc]["obs_M2_cal"][0]
    return (f"In the first {z['B']} of these resamples per family, run again with the same seeds, we also predicted the "
            f"calibrated M2 contrast within each replicate as the calibrated M0 contrast minus *G*_k estimated with ĝ. "
            f"The predicted sign matched that of the fitted M2 contrast in {sum(z['m2']):,} of {z['tot']:,} replicate-cell "
            f"pairs, {min(z['m2'])} to {max(z['m2'])} of {z['B']} per cell. The weakest cell was {lower(CL[wc])} with {wf} "
            f"features, whose median M2 contrast was {s(med)} (Supplementary Table {_stab('bridge55')}).")


_bridge_r36 = NUM["bridge_sentence"]


def bridge_sentence():
    return _bridge_r36() + " " + bridge_extra()


def intro_bridge():
    if _br() is None:
        return PENDING
    z = _br_counts()
    assert z["rv"] == z["m2"]
    return (f"For trained networks it is a predicted direction of the gap, which we compare within the cohort. Within joint "
            f"resamples, the M0 contrast minus the predicted gap had the sign of the M2 contrast in "
            f"{round(100 * sum(z['m2']) / z['tot'])} percent of {z['tot']} combinations of resample, family and concept "
            f"(Section IV-C).")


def disc_bridge():
    if _br() is None:
        return PENDING
    z = _br_counts()
    return (f"In {z['B']} joint resamples per family, subtracting the predicted gap from the M0 contrast gave the sign of the "
            f"M2 contrast in {round(100 * sum(z['m2']) / z['tot'])} percent of combinations of resample, family and concept.")


def concl_bridge():
    if _br() is None:
        return PENDING
    z = _br_counts()
    return (f"Estimated with ĝ, its predicted gap direction held for the trained learners. In joint resamples, it gave the "
            f"sign of the M2 contrast in {round(100 * sum(z['m2']) / z['tot'])} percent of combinations of resample, family "
            f"and concept.")


NUM.update({"bridge_sentence": bridge_sentence, "intro_bridge": intro_bridge, "disc_bridge": disc_bridge,
            "concl_bridge": concl_bridge})


# ---- Table 2 note: reproducibility of the image gradient-boosting row (vr55 rerun)
def t2_rerun_note():
    v = _v55()
    if v is None or not v.get("table2") or "image" not in v["table2"]:
        return PENDING
    c = v["table2"]["image"]["concepts"]["color_variegation"]["common|gbm_platt"]["point"]
    old = _v30()["families"]["image"]["concepts"]["color_variegation"]["gbm_platt"]["point"]
    assert c != old
    return (f"The gradient-boosting fit on image features was not bit-reproducible: a second run with the same code and seeds gave "
            f"a point floor of {u(c)} instead of {u(old)} (Supplementary Table {_stab('t2check55')}).")


NUM.update({"t2_rerun_note": t2_rerun_note})


# ---- Table 2 header names the resampled splits (P2-04)
_t_psi_est_r36 = TABLE["psi_est"]


def t_psi_est():
    t = _t_psi_est_r36()
    a = "| Bootstrap stability threshold [Monte Carlo range] |"
    assert t.count(a) == 1
    return t.replace(a, "| Stability threshold, one-seed replicates, all three splits resampled [Monte Carlo range] |")


TABLE.update({"psi_est": t_psi_est})


# ---- sentence splits (short sentences, one idea each)
def _split_wrap(key, pairs, regex=()):
    import re as _re
    f0 = NUM[key]

    def g():
        t = f0()
        for a, b in pairs:
            assert t.count(a) == 1, (key, a)
            t = t.replace(a, b)
        for a, b in regex:
            t, n = _re.subn(a, b, t)
            assert n == 1, (key, a)
        return t
    NUM[key] = g


_split_wrap("tail_sentence", [(", and refitting it with bounds of", ". Refitting it with bounds of")])
_split_wrap("dose_sentence", [(" in the two families, and it turned negative only at η = 1", " in the two families. It turned negative only at η = 1"),
                              ("), where ", "). At that dose, ")])
_split_wrap("nuis_sentence", [("We therefore repeated the computation with σ̂ from a perceptron on each learner's own input, Platt-calibrated, "
                               "averaged over three seeds and raised to *q̂* where it was smaller, and with the second branch of *p̄* removed "
                               "(Section IV-F and Supplementary Section S7).",
                               "We therefore repeated the computation in two ways (Section IV-F and Supplementary Section S7). One used σ̂ from a "
                               "perceptron on each learner's own input, Platt-calibrated, averaged over three seeds and raised to *q̂* where it "
                               "was smaller. The other removed the second branch of *p̄*.")])
_split_wrap("matched_paragraph", [(", so the control separates size from selection less clearly there",
                                   ". The control therefore separates size from selection less clearly there")])
_split_wrap("psi_sim_sentence", [(", and a floor that failed only where verification is rarest left",
                                  ". A floor that failed only where verification is rarest left")])
_split_wrap("psi_primary_sentence", [(", and no floor up to one gave a positive lower endpoint at the 5th and 10th.",
                                      ". At the 5th and 10th, no floor up to one gave a positive lower endpoint.")])
_split_wrap("bridge_sentence", [("; with gradient boosting, in 10 of 10.", ". With gradient boosting it did so in 10 of 10.")])
_split_wrap("arms_sentence", [(", in a separate run with calibrated learners", ". This used a separate run with calibrated learners")])
_split_wrap("disc_overlap", [("the intervals of the M0 contrast reached zero, and with σ̂ fitted",
                              "the intervals of the M0 contrast reached zero. With σ̂ fitted"),
                             ("own input the fixed-learner M0 contrast", "own input, the fixed-learner M0 contrast")])
_split_wrap("overlap_paragraph", [("estimate of σ; this answers a different question.", "estimate of σ. This answers a different question.")], regex=[(r"σ̂ was fitted either on each learner's own input \(input-matched σ̂\), keeping ([\d]+ to [\d]+) "
                                             r"percent of test lesions, or on the tabular features \(common σ̂\), which gives a common "
                                             r"restriction for both families that admits joint intervals\.",
                                             r"σ̂ was fitted either on each learner's own input (input-matched σ̂) or on the tabular features "
                                             r"(common σ̂). The input-matched σ̂ kept \1 percent of test lesions. The common σ̂ gives one "
                                             r"restriction for both families and admits joint intervals.")])
_split_wrap("sharp_sentence", [], regex=[(r"All of these are plug-in tipping floors on the test population\. They are not sharp floors: .*\(Section III-E\)\.",
                                          "All of these are plug-in tipping floors on the test population, not sharp floors (Section III-E).")])
_split_wrap("marg_paragraph", [], regex=[(
    r"With the six-site mixture fixed and a floor in every site, ([\d,]+) of ([\d,]+) resamples for color variegation lacked verified "
    r"lesions in a tertile of some site and could not be computed\. All ([\d,]+) computable resamples met both signs from a floor of "
    r"([\d.]+)\. The criterion counts all [\d,]+ resamples, so the largest joint frequency was (\d+) percent and the rule was not met\. "
    r"Sparse verified cells in some sites limit this analysis\. Size reached the rule at ([\d.]+) with ([\d,]+) of [\d,]+, exactly at the "
    r"boundary, and (\d+) percent of Monte Carlo resamples of the stored indicators reached it at all\.",
    r"With the six-site mixture fixed and a floor in every site, \1 of \2 resamples for color variegation could not be computed, because "
    r"some site lacked verified lesions in a tertile. All \3 others met both signs from a floor of \4. The criterion counts all \2 "
    r"resamples, so the largest joint frequency was \5 percent and the 95 percent criterion was not met. Size met it at \6 with \7 of \2, exactly at "
    r"the boundary, and only \8 percent of Monte Carlo resamples of the resample indicators met it at all.")])
_split_wrap("overlap_paragraph", [], regex=[(
    r"\(Supplementary Section S6\)\. The weights balanced the five concepts within each tertile in (\d+) of the (\d+) settings for color "
    r"variegation, with largest standardized differences of at most ([\d.]+)\. In the other three, all with a σ̂ on the tabular features, "
    r"differences of ([\d.]+) to ([\d.]+) remained, with as few as (\d+) effective lesions, so those values are sensitivity values only\. "
    r"The restriction changes the evaluation population, so it is a sensitivity analysis and does not identify why \(Supplementary Section S6\)\.",
    r"(Supplementary Section S6). In 3 of the \2 settings, all with a σ̂ on the tabular features, standardized concept differences of \4 to \5 remained after weighting, so those values "
    r"are sensitivity values only. The restriction changes the evaluation population, so it is a sensitivity analysis and does not "
    r"identify why.")])


def disc_marg():
    return ("In the post-inspection marginal analysis, the reversal of color variegation relative to disease depended on the floor, "
            "the population and the pooling of sites (Section IV-G). It does not validate transport to a new site.")


NUM["disc_marg"] = disc_marg
_split_wrap("overlap_paragraph", [("of family, threshold and estimate of σ. This answers a different question. This is not universal:",
                                   "of family, threshold and estimate of σ. This conditions on the fitted learners and answers a different "
                                   "question. The fall of the M0 contrast was not universal:")])
_split_wrap("psi_primary_sentence", [("and no floor up to one met the 95 percent rule",
                                      "and no floor up to one gave both signs in 95 percent of bootstrap replicates")])
_split_wrap("marg_paragraph", [("There, size did not reach the 95 percent rule at any floor.",
                                "There, size did not reach the threshold at any floor.")])


# ---- sign-prediction baselines, σ̂ versions at s = 0.8, validation source of the matched control, tail (vr56, vr55)
def _v56():
    return J("vr56_stored_checks.json")


def intro_bridge():
    t = _v56()["bridge"]["total"]
    assert t["gap_sign_agree"] == t["n"]
    return ("For trained networks it is a predicted direction of the gap, which we compare within the cohort. In joint resamples, "
            "the predicted gap had the observed sign in at least 97.5 percent of resamples for all ten combinations of family and "
            "concept (Section IV-C).")


def _bridge_m2():
    b = _v56()["bridge"]; t = b["total"]
    assert t["M2_majority"] == t["minus_G_rule"] == t["n"] and t["offset_rule_same"] == t["same"] and t["miss_all_missed_reversal"]
    nmiss = t["n"] - t["offset_rule"]
    worst = max(((f, c, e["n"] - e["offset_rule"]) for f in ("tabular", "image") for c, e in b[f]["concepts"].items()), key=lambda z: z[2])
    assert worst[:2] == ("tabular", "size")
    hi = max(abs(x) for x in t["miss_pred_M2_range"])
    return (f"In the first 50 of these resamples per family, run again with the same seeds, we also predicted the calibrated M2 "
            f"contrast in each replicate as the calibrated M0 contrast minus Ĝ_k. Its sign matched that of the fitted M2 contrast in "
            f"{t['offset_rule']} of {t['n']} replicate-cell pairs. This agreement says little beyond the direction of the gap. The M2 sign "
            f"was the same in all 50 replicates of every cell, so the sign of −Ĝ_k alone matched it in {t['minus_G_rule']} of {t['n']}. "
            f"The calibrated M0 and M2 contrasts had opposite signs in {t['opposite']} pairs. The prediction reproduced "
            f"{t['offset_rule_opposite']} of these reversals and predicted no reversal in the other {t['same']}. In all {nmiss} misses, "
            f"{worst[2]} of them for size with tabular features, the predicted M2 contrast stayed on the side of the M0 contrast, within "
            f"{hi:.2f} of zero (Supplementary Table S40).")


_bridge_sentence_r37 = NUM["bridge_sentence"]


def bridge_sentence_r37():
    import re as _re
    t, n = _re.subn(r"In the first 50 of these resamples per family, run again with the same seeds,.*\(Supplementary Table S40\)\.",
                    lambda m: _bridge_m2(), _bridge_sentence_r37())
    assert n == 1
    return t


def concl_bridge():
    t = _v56()["bridge"]["total"]
    assert t["M2_majority"] == t["n"]
    return ("Estimated with ĝ, it gave the direction of the learner gap in at least 97.5 percent of joint resamples for every "
            "concept and family. In the 50 replicates per family where we also predicted the sign of the M2 contrast, that sign never "
            "varied within a cell. These replicates therefore could not show whether the offset predicts when a learner crosses zero.")


def t2_rerun_note():
    v = J("vr55_checks.json")["table2"]["image"]["concepts"]["color_variegation"]["common|gbm_platt"]["point"]
    o = J("vr30_q_bootstrap.json")["families"]["image"]["concepts"]["color_variegation"]["gbm_platt"]["point"]
    return (f"For gradient boosting on image features, the table shows the stored run, with a point floor of {u(o)}. A second run "
            f"with the same code and seeds gave {u(v)} (Supplementary Table S59). These are two observed runs, not an interval.")


def _sigma_check():
    t2 = _v56()["table2"]
    for f in ("tabular", "image"):
        for e in t2[f]["by_estimator"].values():
            assert e["tip_same"] == e["pos08_same"] == e["joint08_same"] == e["cases"]
        assert t2[f]["nonmonotone_curves"] == 0
    hi = max(t2[f]["max_abs_diff_from_0.2"] for f in t2)
    mx = max(max(e["max_abs_diff"].values()) for f in t2 for e in t2[f]["by_estimator"].values())
    assert mx < 0.3 and hi < 0.005                         # full detail in Supplementary Section S7
    return "Each stored curve increases with the floor, so the three versions also gave the same sign of ψ̂_L at a floor of 0.8."


def math_ceil3(x):
    import math
    return f"{math.ceil(x * 1000) / 1000:.3f}"


_split_wrap("psi_est_sentence", [
    ("primary concept and estimator of *q*. At the point floors,", "primary concept and estimator of *q*. " + "{SIGMA} At the point floors,"),
    ("With gradient boosting for the image-feature target, no floor up to one gave both signs in 95 percent of bootstrap replicates.",
     "With gradient boosting for the image-feature target, no floor up to one gave a positive lower endpoint in 95 percent of "
     "bootstrap replicates.")])
_psi_est_r37 = NUM["psi_est_sentence"]
NUM["psi_est_sentence"] = lambda: _psi_est_r37().replace("{SIGMA}", _sigma_check())
_split_wrap("psi_primary_sentence", [("and no floor up to one gave both signs in 95 percent of bootstrap replicates",
                                      "and no floor up to one gave a positive lower endpoint in 95 percent of bootstrap replicates")])


def _tail_parts():
    T = J("vr55_checks.json")["tail"]
    a, b = T["tabular"]["color_variegation"], T["image"]["color_variegation"]
    return (f"Lesions in this range contributed {s(a['mlp_platt|delta_q_tail'])} to Δ̂_q = {u(a['mlp_platt|delta_q'])}, and with image "
            f"features {s(b['mlp_platt|delta_q_tail'])} to {u(b['mlp_platt|delta_q'])}. These parts weight the range by its share of "
            f"each tertile, so they are not contrasts within a risk range. The sign of Δ̂_q, and with it the plug-in floor, is thus "
            f"set where the data hold few events.")


_split_wrap("tail_sentence", [
    ("(Supplementary Table S62). Isotonic", "(Supplementary Table S62). {TAIL} Isotonic"),
    ("This instability of the plug-in in the rare-event tail is an estimation problem. It is distinct from the width of the oracle set",
     "The data carry little information on *q* in this tail, so a better calibration alone cannot settle the sign. This limit is "
     "distinct from the width of the oracle set")])
_tail_r37 = NUM["tail_sentence"]
NUM["tail_sentence"] = lambda: _tail_r37().replace("{TAIL}", _tail_parts())


def _val_source():
    m = _v56()["matched"]["families"]
    d = [m[f][c]["difference"] for f in ("tabular", "image") for c in ("color_variegation", "size")]
    assert min(d) > 0
    return (f"With biopsied validation negatives, these effects were {u(min(d))} to {u(max(d))} smaller in magnitude than with random "
            f"ones in the same replicates, so we report τ_pool(*v*) for each validation source *v*.")


_split_wrap("matched_paragraph", [("The mean paired effects ranged from −1.97 to −0.68.",
                                   "The mean paired effects ranged from −1.97 to −0.68. {VAL}")])
_matched_r37 = NUM["matched_paragraph"]
NUM["matched_paragraph"] = lambda: _matched_r37().replace("{VAL}", _val_source())
_split_wrap("dose_sentence", [("yet its mean contrast did not cross zero and changed sign in only 8 of 20 replicates.",
                               "yet its mean contrast did not cross zero and changed sign in only 8 of 20 replicates. That "
                               "configuration also used 1,041 validation negatives and larger batches, so it does not isolate the "
                               "training size.")])

NUM.update({"intro_bridge": intro_bridge, "bridge_sentence": bridge_sentence_r37, "concl_bridge": concl_bridge,
            "t2_rerun_note": t2_rerun_note})

_table2_rows_r37 = table2_rows


def table2_rows():
    t = _table2_rows_r37()
    assert t.count("| Selection dose, learning curve |") == 2
    t = t.replace("| Selection dose, learning curve |",
                  "| Selection dose with more recorded negatives; validation negatives and batch size also change |")
    m = J("vr55_checks.json")["matched"]["families"]
    rows = []
    for f in ("tabular", "image"):
        cells = []
        for c, lab in (("color_variegation", "color variegation"), ("size", "size")):
            e = m[f][c]
            ef = [e[f"effect_biopsied_vs_random|{v}"] for v in ("random", "biopsied")]
            assert all(x["sign_change"] == 20 for x in ef)
            cells.append(f"{lab} {s(ef[0]['mean'])} {ci(ef[0]['ci'])} / {s(ef[1]['mean'])} {ci(ef[1]['ci'])}")
        rows.append(f"| Size-matched control with a shared validation set, τ_pool(*v*), biopsied − random training negatives | {f}; "
                    f"random / biopsied validation negatives | " + "; ".join(cells) + "; positive random arm and negative biopsied "
                    "arm in 20 of 20 replicates in each |")
    return "\n".join(rows) + "\n" + t


# ---- shorter wording (same numbers)
_split_wrap("psi_sim_sentence", [
    ("point plug-in sets were compared with oracle sets at the true floor, with ψ on the unclipped scale (Supplementary Section S2). "
     "Each target scenario has 32 settings, each with one oracle set shared by three estimates of *q*, so 96 plug-in sets. ",
     "we compared 96 point plug-in sets, from 32 settings and three estimates of *q*, with the oracle set at the true floor "
     "(Supplementary Section S2). "),
    ("10 of 96 plug-in sets excluded zero, 7 above it and 3 below it, and none of the 32 oracle sets did.",
     "10 plug-in sets excluded zero, 7 above and 3 below, and no oracle set did."),
    ("11 plug-in sets excluded zero below it while all 32 oracle sets contained zero.",
     "11 plug-in sets excluded zero below it while every oracle set contained zero."),
    ("the plug-in tipping floor was above the oracle one in 86 of 96 sets and below it in 9; with the near-zero target it was below in 32. "
     "These sets use both *q̂* and σ̂. The simulations evaluate point sets only and do not calibrate the stability threshold",
     "the plug-in tipping floor exceeded the oracle one in 86 of 96 sets; with the near-zero target it was lower in 32. "
     "The simulations evaluate point sets only, not the stability threshold"),
    ("in 20 percent of adversarial synthetic settings.", "in 20 percent of adversarial settings.")])
_split_wrap("psi_est_sentence", [
    ("At the point floors, at most 9 lower-tertile lesions per fit had *q̂* ≥ *s*, none in the image-feature perceptron rows. Without the "
     "second branch each would make the unclipped lower endpoint −∞; with the clipping of Section III-E they add at most 0.005 to the "
     "lower-stratum mean, so these floors belong to the clipped plug-in (Supplementary Table S59).",
     "At the point floors, at most 9 lower-tertile lesions per fit had *q̂* ≥ *s*. Clipping caps their part of the lower-stratum mean "
     "at 0.005, so these are floors of the clipped plug-in (Supplementary Table S59).")])
_split_wrap("dose_sentence", [
    (", and within single replicates it did so in 50 to 90 percent of replicates.", "."),
    ("Whether a contrast crosses zero also depends on its baseline value and on the dose range. The sign changes occur at different doses. ",
     "Whether a contrast crosses zero also depends on its baseline value and on the dose range. "),
    (" At η = 0.5, color variegation was close to zero (+0.03 and −0.03), and lesion-skin contrast was already negative (−0.66 and −1.01).", "")])
_split_wrap("matched_paragraph", [
    (" Manually tagged training negatives without linked histopathology also gave negative color contrasts in every replicate.", "")])
_split_wrap("disc_matched", [(" In that design, replacing random by biopsied training negatives is a designed change of the training rule "
                              "whose effect is identified within the cohort", "")])
_split_wrap("size_defs_sentence", [("Lesion-skin contrast did too, but two of its M0 estimates, both with median splits, were +0.003 and "
                                    "+0.012, with intervals that included zero.",
                                    "Lesion-skin contrast did too, with two M0 estimates near zero.")])
_split_wrap("site_sentence", [], regex=[(
    r"the color contrasts kept opposite signs under each capture lighting, with M0 positive and M2 negative in both families\. This held "
    r"under cross-polarized light \((\d+) test patients\) and under white light \((\d+) patients\)\. The M0 contrast was smaller under "
    r"white light \([^)]*\), and (\d+) percent of white-light images came from Site 5, so lighting and site cannot be separated",
    r"M0 was positive and M2 negative for color variegation in both families under cross-polarized light (\1 test patients) and under "
    r"white light (\2 patients). Lighting and site cannot be separated, because \3 percent of white-light images came from Site 5")])
_split_wrap("overlap_paragraph", [], regex=[(
    r"Standardizing the supported lesions on the five measured concepts did not restore the M0 contrast of color variegation "
    r"\(Supplementary Section S6\)\. In 3 of the 9 settings, all with a σ̂ on the tabular features, standardized concept differences of "
    r"[\d.]+ to [\d.]+ remained after weighting, so those values are sensitivity values only\.",
    r"Standardizing the supported lesions on the five measured concepts did not restore the M0 contrast of color variegation, although "
    r"balance stayed poor in 3 of the 9 settings (Supplementary Section S6).")])
_split_wrap("dose_sentence", [("so training sets held 460 to 538 lesions, and τ includes the variation in training size that each rule produces.",
                               "so training sets held 460 to 538 lesions.")])
_split_wrap("disc_matched", [("training negatives.", "training negatives")])


# ---- reversal cross-tabulation, pairing of validation sources, indicator at s = 0.8, clipped tail (vr56, vr55)
def _rev_counts():
    t = _v56()["bridge"]["total"]
    assert t["rev_both"] == t["offset_rule_opposite"] and t["rev_neither"] == t["offset_rule_same"] == t["same"]
    assert t["rev_predicted_only"] == 0 and t["rev_both"] + t["rev_observed_only"] == t["opposite"]
    assert min(t["min_abs_obs_M0"], t["min_abs_obs_M2"], t["min_abs_pred_M2"]) > 0
    return t


def _rev_sentence():
    t = _rev_counts()
    return (f"The prediction found {t['rev_both']} of these {t['opposite']} reversals, and it correctly predicted no reversal in all "
            f"{t['rev_neither']} pairs without one.")


_split_wrap("bridge_sentence", [], regex=[(r"The prediction reproduced \d+ of these reversals and predicted no reversal in the other \d+\.",
                                           lambda m: _rev_sentence())])
_split_wrap("intro_matched", [("Both reversals persist", "The color variegation and size reversals persist")])
_split_wrap("matched_paragraph", [("smaller in magnitude than with random ones in the same replicates, so we report τ_pool(*v*) for each "
                                   "validation source *v*.",
                                   "smaller in magnitude than with random ones. The two validation sources share every other draw and "
                                   "the seed of a replicate, so this difference is paired. We therefore report τ_pool(*v*) for each "
                                   "validation source *v*.")])


def _clip_part():
    uc = J("vr55_checks.json")["unclipped"]
    mx = max(max(z["contribution"]) for f in uc.values() for z in f.values())
    nmax = max(max(z["n_q_ge_floor"]) for f in uc.values() for z in f.values())
    assert nmax == 9 and 0.005 < mx < 0.0055
    return f"{mx:.4f}"


_split_wrap("psi_est_sentence", [
    ("the three versions also gave the same tipping floor in every replicate, primary concept and estimator of *q*. "
     "Each stored curve increases with the floor, so the three versions also gave the same sign of ψ̂_L at a floor of 0.8.",
     "the three versions, which share *q̂* within a replicate, gave the same tipping floor in every replicate, primary concept and "
     "estimator of *q*. They also agreed on whether the lower endpoint was positive at a floor of 0.8."),
    ("Clipping caps their part of the lower-stratum mean at 0.005,", "After clipping, their part of the lower-stratum mean was at most {CLIP},")])
_psi_est_r38 = NUM["psi_est_sentence"]
NUM["psi_est_sentence"] = lambda: _psi_est_r38().replace("{CLIP}", _clip_part())
_split_wrap("dose_sentence", [], regex=[(r", the closest to zero being [−+][\d.]+ for size with image features\.", ".")])
_split_wrap("disc_overlap", [], regex=[(r"verification-propensity-restricted subsets\. On subsets restricted by the common tabular σ̂, the only "
                                        r"restriction with refitted learners, the intervals of the M0 contrast reached zero\. With σ̂ fitted on "
                                        r"each learner's own input, the fixed-learner M0 contrast was itself negative at two thresholds "
                                        r"\(Section IV-D\)\.",
                                        "verification-propensity-restricted subsets (Section IV-D).")])


# ---- quantity entering log ĝ and its clip, same-fit pairing of Δ̂_q and floor, M2-sign wording, Monte Carlo detail (vr57, vr55, vr38)
def _g57():
    d = J("vr57_g_support.json")["fits"]
    fits = [d[f"{f}|{sd}"] for f in FAMS for sd in (0, 1, 2)]
    assert all(r[L]["zero_share"] == 0 and r[L]["upper_clip_share"] == 0 for r in fits for L in ("mlp", "gbm"))
    assert all(r["gbm"]["lower_clip_share"] == 0 for r in fits)
    sh = {f: [d[f"{f}|{sd}"]["mlp"]["lower_clip_share"] for sd in (0, 1, 2)] for f in FAMS}
    sg = lambda x: 1 if x > 0 else -1
    assert all(len({sg(c[f"G|{k}"]) for k in ("1e-09", "1e-07", "1e-05")}) == 1
               for r in fits for L in ("mlp", "gbm") for c in r[L]["concepts"].values())
    return sh


def _g57_sentence():
    sh = _g57()
    assert max(sh["image"]) < 0.06 and max(sh["tabular"]) < 0.00025
    return ("ĝ is a perceptron or gradient-boosting model of *S* among recorded negatives. Its probability is clipped to "
            "[10⁻⁷, 1 − 10⁻⁷] and Platt-calibrated, so log ĝ is finite at every test input. A finite log ĝ does not show that "
            "*g* > 0 there, so the counts below are a plug-in diagnostic. The predicted gap Ĝ_k is "
            "*G*_k of Section III-C with ĝ in place of *g*. Clipping at 10⁻⁹ or 10⁻⁵ "
            "instead left the sign of every Ĝ_k unchanged on the original split (Supplementary Section S6).")


def _s42_sentence():
    a = J("vr33_bridge_alt.json")["families"]
    sup = {(f, k): a[f][f"{k}|support"]["n_concepts_975"] for f in FAMS for k in ("mlp", "gbm")}
    assert sup[("tabular", "mlp")] == 4 and all(v == 5 for key, v in sup.items() if key != ("tabular", "mlp"))
    return ("On the test subset supported by the common σ̂ at its 1st percentile, a different evaluation population, the "
            "tabular perceptron agreed for 4 of 5 concepts and the other three settings for 5 of 5 (Supplementary Table S42).")


def intro_bridge():
    t = _v56()["bridge"]["total"]
    assert t["gap_sign_agree"] == t["n"]
    return ("For trained networks it is a predicted direction of the gap, which we compare within the cohort. In a post-inspection "
            "plug-in diagnostic on the full test population, the predicted gap had the observed sign in at least 97.5 percent of "
            "joint resamples for all five concepts, with the tabular and with the image-feature perceptron (Section IV-C).")


def concl_bridge():
    t = _v56()["bridge"]["total"]
    assert t["M2_majority"] == t["n"]
    return ("In a post-inspection check with ĝ on the full test population, it gave the direction of the learner gap in at least "
            "97.5 percent of joint resamples for all five concepts in both frozen-feature families. In the 50 replicates per family where we also predicted "
            "the sign of the M2 contrast, that sign never varied within a cell. These replicates could not test a prediction of a "
            "change in the M2 sign itself between resamples. The offset is supported here as a diagnostic of the direction of the gap.")


NUM.update({"intro_bridge": intro_bridge, "concl_bridge": concl_bridge})
_split_wrap("bridge_sentence", [
    ("Here the gap is computed from Platt-calibrated logits on the full test population.",
     "Here the gap is computed from Platt-calibrated logits on the full test population. {G57}"),
    ("The M2 sign was the same in all 50 replicates of every cell, so the sign of −Ĝ_k alone matched it in 500 of 500.",
     "The M2 sign was the same in all 50 replicates of every cell. The sign of −Ĝ_k alone also matched it in 500 of 500 pairs.")],
    regex=[(r"With gradient boosting it did so in 10 of 10\.", "With gradient boosting it did so in 10 of 10. {S42}")])
_bridge_r39 = NUM["bridge_sentence"]
NUM["bridge_sentence"] = lambda: _bridge_r39().replace("{G57}", _g57_sentence()).replace("{S42}", _s42_sentence())


def _same_fit_gaps():
    v = J("vr55_checks.json"); d38 = J("vr38_logit_tail.json")["families"]; v30 = _v30()["families"]
    gaps = []
    for f in FAMS:
        for k in EST:
            fl = v["table2"][f]["concepts"]["color_variegation"][f"common|{k}"]["point"]
            dq = v["tail"][f]["color_variegation"][f"{k}|delta_q"]
            if not (f == "image" and k == "gbm_platt"):   # the rerun reproduced Δ̂_q of the refit and the floor of Table 2
                assert abs(dq - d38[f][k]["contrast_logit"]) < 1e-4
                assert _fl(fl) == _fl(v30[f]["concepts"]["color_variegation"][k]["point"])
            gaps.append(fl - np.exp(-dq))
    assert min(gaps) > 0
    return gaps


def _gap_text(m):
    g = _same_fit_gaps()
    return (f"With Δ̂_q and the floor taken from the same fit, each point floor lies {min(g):.3f} to {max(g):.3f} above "
            f"exp(−Δ̂_q). This is a numerical pattern of the clipped plug-in curve. It does not apply the identity of Section "
            f"III-E, which needs *q̂*/*s* active throughout the lower tertile.")


_split_wrap("psi_est_sentence", [], regex=[(r"Across the six rows, each point floor lies [\d.]+ to [\d.]+ above exp\(−Δ̂_q\), a "
                                            r"numerical pattern that matches the identity of Section III-E\.", _gap_text)])


def t2_rerun_note():
    v = J("vr55_checks.json")
    fl = v["table2"]["image"]["concepts"]["color_variegation"]["common|gbm_platt"]["point"]
    dq = v["tail"]["image"]["color_variegation"]["gbm_platt|delta_q"]
    o = _v30()["families"]["image"]["concepts"]["color_variegation"]["gbm_platt"]["point"]
    _same_fit_gaps()
    return (f"Δ̂_q comes from a refit of *q̂* with the same seeds. The image-feature gradient-boosting fit is not bit-reproducible, "
            f"so its row pairs the stored floor, {u(o)}, with Δ̂_q from the refit. A third run gave Δ̂_q = {u(dq)} and a point floor "
            f"of {u(fl)} from one fit (Supplementary Tables S59 and S62). In the other rows, that run reproduced both Δ̂_q and the floor "
            f"shown.")


NUM.update({"t2_rerun_note": t2_rerun_note})
_split_wrap("jb_sentence", [
    ("The other five labels were reproduced in every Monte Carlo resample, and the Monte Carlo standard error of the endpoints "
     "was at most 0.07.", "The other five labels were reproduced in every Monte Carlo resample (Supplementary Table S24)."),
    (" The mean refitted contrast over the replicates had the sign of the point estimate in all six primary cells for both "
     "learners, with Monte Carlo standard errors of at most 0.007.", "")])


# ---- Table 2: Δ̂_q read from the same stored fits as the floor (vr30 per-fit curves at s = 1, where p̄ = q̂ since σ̂ < 1)
def _v30_mean_curves():
    out = {}
    for f in FAMS:
        origs = {}
        for p in _glob.glob(os.path.join(RES, "vr30", f"{f}_*.json")):
            with open(p) as fh:
                for r, v in json.load(fh)["reps"].items():
                    if int(r) < 0:
                        origs[r] = v["concepts"]["color_variegation"]
        assert sorted(origs) == ["-1", "-2", "-3"]
        out[f] = {k: np.mean([o[f"psiL_{k}"] for o in origs.values()], 0) for k in EST}
    return out


_dq_vr38 = _dq


def _dq():
    grid = _v30()["grid"]; v30 = _v30()["families"]; c = _v30_mean_curves(); d38 = _dq_vr38()
    assert len(grid) == 100 and grid[-1] == 1.0
    out = {}
    for f in FAMS:
        out[f] = {}
        for k in EST:
            cv = c[f][k]
            pos = [s for s, x in zip(grid, cv) if x > 0]
            assert _fl(pos[0] if pos else None) == _fl(v30[f]["concepts"]["color_variegation"][k]["point"])
            assert abs(cv[-1] - d38[f][k]) < 1e-4            # independent refit (vr38) of the mean logit of q̂
            out[f][k] = float(cv[-1])
    return out


def _same_fit_gaps():
    v30 = _v30()["families"]; dq = _dq()
    gaps = [v30[f]["concepts"]["color_variegation"][k]["point"] - np.exp(-dq[f][k]) for f in FAMS for k in EST]
    # curve values are stored to four decimals, so a seed mean is off by at most 5e-5; the rounded range must not move
    assert all(f"{x - 5e-5:.3f}" == f"{x + 5e-5:.3f}" for x in (min(gaps), max(gaps)))
    assert min(gaps) > 0
    return gaps


def _rerun55():
    v = J("vr55_checks.json"); v30 = _v30()["families"]; dq = _dq(); rows = {}
    for f in FAMS:
        for k in EST:
            fl = v["table2"][f]["concepts"]["color_variegation"][f"common|{k}"]["point"]
            d = v["tail"][f]["color_variegation"][f"{k}|delta_q"]
            rows[(f, k)] = (fl, d, abs(d - dq[f][k]), _fl(fl) == _fl(v30[f]["concepts"]["color_variegation"][k]["point"]))
    other = [r for key, r in rows.items() if key != ("image", "gbm_platt")]
    assert all(r[3] and r[2] < 1e-4 for r in other)
    fl, d, diff, same = rows[("image", "gbm_platt")]
    assert not same and diff > 0.01
    return fl, d, fl - np.exp(-d)


def _gap_text(m):
    g = _same_fit_gaps()
    return (f"In each row of Table 2, the point floor lies {min(g):.3f} to {max(g):.3f} above exp(−Δ̂_q), with both taken from the "
            f"same fits. This is a numerical pattern of the clipped plug-in curve. It does not apply the identity of Section "
            f"III-E, which needs *q̂*/*s* active throughout the lower tertile.")


_split_wrap("psi_est_sentence", [], regex=[(r"With Δ̂_q and the floor taken from the same fit, each point floor lies [\d.]+ to "
                                            r"[\d.]+ above exp\(−Δ̂_q\)\. This is a numerical pattern of the clipped plug-in curve\. "
                                            r"It does not apply the identity of Section III-E, which needs \*q̂\*/\*s\* active "
                                            r"throughout the lower tertile\.", _gap_text)])


def t2_rerun_note():
    fl, d, gap = _rerun55()
    lo, hi = min(_same_fit_gaps()), max(_same_fit_gaps())
    assert lo < gap < hi
    return (f"A refit with the same code and seeds reproduced Δ̂_q within 10⁻⁴ and the point floor in five rows (Supplementary "
            f"Tables S59 and S62). The image-feature gradient-boosting fit is not bit-reproducible, and for that row the refit gave Δ̂_q = {u(d)} and a "
            f"point floor of {u(fl)}, which lies {gap:.3f} above exp(−Δ̂_q).")


NUM.update({"t2_rerun_note": t2_rerun_note})


# ---- reversal as opposite nonzero signs; the same-sign count of Table 1 has no zero contrast to classify (vr19, vr39, vr43)
def _same_sign_check():
    s43 = J("vr43_three_seed_primary.json"); extra = (100_000, 200_000); n_min = np.inf
    for fam in FAMS:
        v19, ex = {}, {}
        for p in _glob.glob(os.path.join(RES, "vr19", f"{fam}_*.json")):
            with open(p) as fh:
                for r, v in json.load(fh)["reps"].items():
                    if int(r) >= 0:
                        v19[int(r)] = {c: (x["d0"], x["d2"]) for c, x in v["concepts"].items()}
        for p in _glob.glob(os.path.join(RES, "vr39", f"{fam}_*.json")):
            with open(p) as fh:
                ex.update(json.load(fh)["reps"])
        bs = sorted(b for b in v19 if all(f"{b}|{o}" in ex for o in extra))
        assert len(bs) == s43["B"][fam] == 5000
        for c, e in s43["families"][fam]["concepts"].items():
            d0 = np.array([np.mean([v19[b][c][0]] + [ex[f"{b}|{o}"][c]["d0"] for o in extra]) for b in bs])
            d2 = np.array([np.mean([v19[b][c][1]] + [ex[f"{b}|{o}"][c]["d2"] for o in extra]) for b in bs])
            n_min = min(n_min, np.abs(d0).min(), np.abs(d2).min())
            assert int(np.sum(d0 * d2 > 0)) == int(np.sum(np.sign(d0) == np.sign(d2))) == e["n_same_sign"]
    assert n_min > 0
    return "No resampled contrast was exactly zero, so a same-sign resample has Δ_M0·Δ_M2 > 0."


_same_sign_check()


# ---- the oracle-set width is fixed by the observed-data law, the evaluation law and the floor (P2-03 wording)
_split_wrap("tail_sentence", [
    ("This limit is distinct from the width of the oracle set, which the floor fixes and more data do not shrink.",
     "This limit is distinct from the width of the oracle set. For a given observed-data law, evaluation law and verification "
     "floor, that width does not shrink with more data alone.")])


# ---- shorter Section IV-A: Monte Carlo and patient-weight detail kept in Supplementary Section S6 (P2-06)
_split_wrap("jb_sentence", [
    ("Its lower 0.42 percent endpoint of Δ_M0 was +0.01, so the two intervals were sign-separated in the full set of replicates. "
     "Yet this label was reproduced in only 72 percent of Monte Carlo resamples, and we report it as unresolved. The other five "
     "labels were reproduced in every Monte Carlo resample (Supplementary Table S24).",
     "Its lower endpoint of Δ_M0 was +0.01, but this label was reproduced in only 72 percent of Monte Carlo resamples, so we "
     "report it as unresolved (Supplementary Table S24).")])
_split_wrap("patient_sentence", [
    ("Test patients contributed a median of 240 lesions (interquartile range 97 to 472), and the ten most-imaged patients 23 "
     "percent of test lesions. Weighting patients equally,", "Weighting patients equally,")])


# ---- Table 2: exp(−Δ̂_q) to three decimals, so the floor gaps can be recomputed; the two refits named with their scope (vr38, vr55)
_t_psi_est_r40 = TABLE["psi_est"]


def t_psi_est():
    t = _t_psi_est_r40(); dq = _dq(); v30 = _v30()["families"]
    lines, done, gaps = t.split("\n"), set(), []
    for i, line in enumerate(lines):
        c = line.split(" | ")
        for f in FAMS:
            for k in EST:
                if c[0] == f"| {f}" and c[1].startswith(EST_LAB[k]) and (k != "mlp_platt" or c[1] == EST_LAB[k]):
                    assert c[2] == u(dq[f][k]) and c[3] == u(np.exp(-dq[f][k])) and (f, k) not in done
                    c[3] = f"{np.exp(-dq[f][k]):.3f}"; lines[i] = " | ".join(c); done.add((f, k))
                    gaps.append(float(c[4]) - float(c[3]))
    assert len(done) == 6
    g = _same_fit_gaps()                       # the printed values give the same range as the unrounded ones
    assert f"{min(gaps):.3f}" == f"{min(g):.3f}" and f"{max(gaps):.3f}" == f"{max(g):.3f}"
    return "\n".join(lines)


TABLE.update({"psi_est": t_psi_est})


def t2_rerun_note():
    fl, d, gap = _rerun55()
    return (f"A refit of *q̂* alone with the same seeds matched Δ̂_q within 10⁻⁴ in all six "
            f"rows (Supplementary Table S61). The refit with three versions of σ̂ matched Δ̂_q within 10⁻⁴ and the point floor in five rows "
            f"(Supplementary Tables S59 and S62). The image-feature gradient-boosting fit is not bit-reproducible, and for that row "
            f"this refit gave Δ̂_q = {d:.3f} and a point floor of {u(fl)}.")


NUM.update({"t2_rerun_note": t2_rerun_note})


def _lower_n():
    uc = _v55()["unclipped"]
    n = {uc[f][f"color_variegation|{k}"]["lower_lesions"] for f in FAMS for k in EST}
    d38 = J("vr38_logit_tail.json")["families"]
    assert n == {d38[f][k]["0"]["n"] for f in FAMS for k in EST} and len(n) == 1
    return n.pop()


_split_wrap("psi_est_sentence", [
    ("With σ̂ from a perceptron on each learner's own input, or with the second branch of *p̄* removed, every point floor was unchanged.",
     "We refitted the original models with the same seeds and held *q̂* fixed across the primary computation and its two "
     "variants of Section III-E. "
     "All three gave the same point floors (Supplementary Table S59)."),
    ("At the point floors, at most 9 lower-tertile lesions per fit had *q̂* ≥ *s*.",
     "At the point floors of this refit, at most 9 of the {LOWN} lower-tertile lesions per fit had *q̂* ≥ *s*.")])
_psi_est_r41 = NUM["psi_est_sentence"]
NUM["psi_est_sentence"] = lambda: _psi_est_r41().replace("{LOWN}", f"{_lower_n():,}")
_split_wrap("nuis_sentence", [("We therefore repeated the computation in two ways (Section IV-F and Supplementary Section S7).",
                               "We therefore repeated the computation in two ways, with *q̂* held fixed (Section IV-F and "
                               "Supplementary Section S7).")])
_split_wrap("psi_est_sentence", [("the three versions, which share *q̂* within a replicate, gave the same tipping floor",
                                    "the three versions gave the same tipping floor")])
_split_wrap("psi_est_sentence", [(" They also agreed on whether the lower endpoint was positive at a floor of 0.8.", "")])


# ---- the lesion count and its part of the stratum mean refer to color variegation, the concept of Table 2 (vr55 refit)
def _clip_part():
    uc = _v55()["unclipped"]
    rows = [uc[f][f"color_variegation|{k}"] for f in FAMS for k in EST]
    mx = max(max(z["contribution"]) for z in rows)
    nmax = max(max(z["n_q_ge_floor"]) for z in rows)
    assert nmax == 9 and 0.005 < mx < 0.0055
    return f"{mx:.4f}"


_split_wrap("psi_est_sentence", [], regex=[(r"at most 9 of the ([\d,]+) lower-tertile lesions per fit had",
                                            r"at most 9 of the \1 lower-tertile lesions of color variegation per fit had")])


# ---- scope of the gap-sign count: the two frozen-feature families
_split_wrap("bridge_sentence", [("in 10 of 10 combinations of concept and family.",
                                 "in 10 of 10 combinations of concept and frozen-feature family.")])


# ---- size: the separation labels concern the outer-tertile contrast
_split_wrap("size_defs_sentence", [("The two concepts are robust along different axes. The quantile-separation labels apply to the "
                                    "outer-tertile contrast.",
                                    "The quantile-separation labels apply only to the outer-tertile contrast.")])



# ======================================================================
# Final wording of the result sentences. Image-feature disease bounds come from vr59 (upper bound min{q̂/s, 1}, no σ̂);
# refit centers, effects from the neutral dose, the tag and link steps and the count benchmark come from vr60.
import re as _re60


def _v59():
    d = J("vr59_image_bounds.json")
    assert d["B"] == 1000 and d["bound"] == "min{q/s, 1}"
    return d


def _p59():
    return J("vr59_image_points.json")


def _v60():
    return J("vr60_stored_checks.json")


def _psi_cell(f, c, k):
    """Table 2 and Table S21: tabular rows from vr30 (σ̂ on the tabular input), image rows from vr59 (floor branch only)."""
    if f == "tabular":
        e = dict(_v30()["families"][f]["concepts"][c][k])
        if c == "color_variegation":
            e["delta_q"] = _dq_tab()[k]
        return e
    return _v59()["concepts"][c][k]


def _dq_tab():
    """Δ̂_q of the tabular rows: seed-averaged curve of ψ̂_L at a floor of one in vr30/, checked against the refit of vr38."""
    c = _v30_mean_curves()["tabular"]; d38 = J("vr38_logit_tail.json")["families"]["tabular"]; out = {}
    for k in EST:
        out[k] = float(c[k][-1])
        assert abs(out[k] - d38[k]["contrast_logit"]) < 1e-4
    return out


def _logloss(f, k):
    return (_v30()["families"][f] if f == "tabular" else _v59())["diagnostics"][k]["logloss"]


def _one(pattern, text):
    m = _re60.findall(pattern, text)
    assert len(m) == 1, (pattern, len(m))
    return m[0]


# ---- Section IV-A: gap at the level of the labels; center of the refitted contrasts
def _center_sentence(m=None):
    r = _v60()["refit_center"]; im = r["image"]; n = 0
    for f in FAMS:
        for c in CL:
            g = r[f][c]["gap"]["q_bonf"]; n += int(g[0] > 0 or g[1] < 0)
    assert n == 10
    co, si = im["color_variegation"], im["size"]
    assert co["separated_quantiles"] and si["separated_quantiles"] and co["separated_reflected"] and not si["separated_reflected"]
    assert si["M0"]["reflected"][0] > 0 and si["M2"]["reflected"][0] < 0 < si["M2"]["reflected"][1]
    return (f"The gap Δ_M0 − Δ_M2 was more stable than the two signs: its 0.42 to 99.58 percent interval excluded zero in all 10 "
            f"cells. Refitting also moved the center of the primary M0 contrasts toward zero, for a reason that these resamples do not identify. With image features, the mean over replicates "
            f"was {s(co['M0']['mean'])} for color variegation and {s(si['M0']['mean'])} for size, against point estimates of "
            f"{s(co['M0']['point'])} and {s(si['M0']['point'])}. As a sensitivity check, we reflected each interval about its point "
            f"estimate. The reflected intervals kept the signs of color variegation apart, but for size the M2 interval became "
            f"[{u(si['M2']['reflected'][0])}, {s(si['M2']['reflected'][1])}] (Supplementary Table {_stab('center60')}).")


_split_wrap("jb_sentence", [
    ("The gap Δ_M0 − Δ_M2 was more stable than the full reversal: its 95 percent resampling quantile interval excluded zero in all "
     "10 primary and secondary cells.", "{CENTER}"),
    ("In three other cells, whose labels were also resolved, the 0.42 to 99.58 percent resampling quantile interval of Δ_M0 reached "
     "zero once training variability was included. Lesion-skin contrast had opposite point signs in both families, but its "
     "intervals did not separate them.",
     "In three other cells, size with tabular features and lesion-skin contrast in both families, the interval of Δ_M0 reached zero."),
    ("The remaining cell, color variegation with tabular features, sits on the boundary. Its lower endpoint of Δ_M0 was +0.01, but "
     "this label was reproduced in only 72 percent of Monte Carlo resamples, so we report it as unresolved",
     "Color variegation with tabular features sits on the boundary. Its lower endpoint of Δ_M0 was +0.01, and its label was "
     "reproduced in only 72 percent of Monte Carlo resamples, so we report it as unresolved")])
_jb_60 = NUM["jb_sentence"]
NUM["jb_sentence"] = lambda: _jb_60().replace("{CENTER}", _center_sentence())


def _size_val():
    e = J("vr47_counts_audit.json")["allsplits_mc"]["image"]["size"]
    assert e["label"] == "Bonferroni" and e["reproduced"] > 0.99 and e["d0_bonf"][0] > 0
    return (f"The label of size with image features did not change, with a lower endpoint of Δ_M0 of {s(e['d0_bonf'][0])}, and it was "
            f"resolved.")


_split_wrap("resample_sentence", [
    ("This label is unresolved: it was reproduced in only 57 percent of Monte Carlo resamples.",
     "This label is unresolved: it was reproduced in only 57 percent of Monte Carlo resamples. {SIZEVAL}"),
    (" The quantile-separation labels rest on the bootstrap alone (Supplementary Section S6).", " (Supplementary Section S6)."),
    (" for color variegation and for size.", " for color variegation and for size{END}")])
_rs_60 = NUM["resample_sentence"]
NUM["resample_sentence"] = lambda: _rs_60().replace("{SIZEVAL}", _size_val()).replace("{END} (", " (")


# ---- Section IV-B: source of training negatives, with the tagged arm; dose effects from the neutral rule
def matched_paragraph():
    z = _mt_summary(); m = z["m"]["families"]; VS = ("random", "biopsied")
    assert min(z["n_neg"]) == 20 and max(z["hi"]) < 0 and min(z["sc"]) == max(z["sc"]) == 20
    d = [J("vr56_stored_checks.json")["matched"]["families"][f][c]["difference"] for f in FAMS for c in ("color_variegation", "size")]
    assert min(d) > 0
    tc = [m[f]["color_variegation"][f"tagged|{v}"] for f in FAMS for v in VS]
    bc = [m[f]["color_variegation"][f"biopsied|{v}"]["mean"] for f in FAMS for v in VS]
    ts = [m[f]["size"][f"tagged|{v}"]["n_pos"] for f in FAMS for v in VS]
    assert all(x["n_pos"] == 0 for x in tc)
    return (
        "A size-matched control drew 178 of the 222 recorded-positive training lesions and 320 recorded negatives per replicate, so "
        "every arm had the class composition of M2. In the version fixed by the analysis lock, each arm also drew its own validation "
        "set. With random recorded negatives, the contrasts of color variegation and size were positive in 20 of 20 replicates in "
        "both families; with biopsied ones they were negative in 20 of 20. A post-inspection version shared the recorded-positive "
        "lesions, validation set and seed across arms, so the arms differed only in the source of their training negatives. Replacing "
        "random by biopsied training negatives then changed both contrasts from positive to negative in 20 of 20 replicates, in both "
        "families and with random or biopsied validation negatives. The mean paired effects "
        f"τ̂_pool(*v*) ranged from {u(min(z['mean']))} to {u(max(z['mean']))}. They were {u(min(d))} to {u(max(d))} smaller in "
        "magnitude with biopsied than with random validation negatives. The effect is identified by design within the released "
        "cohort. It is not the M0–M2 comparison, which also changes training size and class balance. The biopsied arms reuse most of "
        "the same 400 lesions, so the replicates describe variability given that pool.\n\n"
        "A third arm drew manually tagged negatives without linked histopathology. Its color contrast was also negative in 20 of 20 "
        f"replicates in each of the four settings, with means of {u(min(x['mean'] for x in tc))} to {u(max(x['mean'] for x in tc))} "
        f"against {u(min(bc))} to {u(max(bc))} for the biopsied arm. Color variegation thus reverses with negatives that were never "
        f"linked to histopathology. This is again an effect of the training rule, not of a clinical decision to tag. Size was less consistent in this arm, with {min(ts)} to {max(ts)} of 20 replicates positive across "
        "the settings. " + _lsc_sentence().replace(", so the control separates size from selection less clearly there", ""))


def _tau_ref(c, f, k):
    return _v60()["dose"][f"{f}|{c}|320"][k]


def _cross_sentence():
    """Slope of the size contrast when the rule selects on color variegation, against selection on size (vr46, training-only dose)."""
    d = J("vr46_dose_fixed_val.json")["families"]
    a = {f: d[f]["color_variegation|320"]["raw"]["spill_obs"]["size"] for f in FAMS}
    b = {f: d[f]["size|320"]["raw"]["spill_obs"]["size"] for f in FAMS}
    assert all(u(a[f]) == u(b[f]) for f in FAMS)
    return (f"A rule also moved concepts it did not select on. Selecting on color variegation changed the size contrast with a slope of "
            f"{u(a['tabular'])} per unit of η with tabular and {u(a['image'])} with image features, equal to two decimals to that of selecting on size. A reversed "
            "contrast therefore does not show that selection acted on its concept.")


def dose_sentence():
    cells = [(c, f) for f in FAMS for c in PRIMARY]
    t = {k: {(c, f): _tau_ref(c, f, k) for c, f in cells} for k in ("tau(0.5,0)", "tau(1,0)", "tau(1,-1)")}
    rng = lambda k, f: f"{u(min(t[k][c, f]['mean'] for c in PRIMARY))} to {u(max(t[k][c, f]['mean'] for c in PRIMARY))}"
    hi = max(x["ci"][1] for x in t["tau(1,0)"].values())
    full = [x for x in t["tau(1,0)"].values() if x["n_pos_at_reference"] == 20]
    part = t["tau(1,0)"]["lesion_skin_contrast", "image"]
    assert len(full) == 5 and all(x["n_pos_to_neg"] == 20 for x in full) and part["n_pos_at_reference"] == part["n_pos_to_neg"] == 16
    half = [x["n_pos_to_neg"] for x in t["tau(0.5,0)"].values()]
    ex = list(t["tau(1,-1)"].values())
    assert all(x["n_pos_to_neg"] == 20 for x in ex) and hi < 0
    old = _dose_35()
    n_dir = _one(r"moved in the predicted direction in (\d+ of the \d+) combinations", old)
    d = J("vr54_scope_checks.json")["dose"]; co, si = d["color_variegation"], d["size"]
    for c in ("color_variegation", "lesion_skin_contrast"):
        assert d[c]["inclusion_ratio"]["0.5"] < d[c]["B_V_train"] < d[c]["inclusion_ratio"]["1.0"]
    assert 1 < si["B_V_train"] < si["inclusion_ratio"]["0.5"] and si["share_capped"]["n_1.0"] == 213
    sm = {f: _v60()["dose"][f"{f}|size|320"]["mean"] for f in FAMS}
    big = _v60()["dose"]["image|color_variegation|3000"]; b46 = J("vr46_dose_fixed_val.json")["families"]["image"]["color_variegation|3000"]["raw"]
    assert big["mean"]["1.0"] > 0 and big["tau(1,-1)"]["n_pos_to_neg"] == b46["n_sign_change"] == 8
    assert abs(big["tau(1,-1)"]["mean"] - b46["tau_hat"]) < 1e-9
    return (
        "The design fixes 320 recorded negatives in expectation; realized counts ranged from 282 to 360 per fit. Intervals are "
        "bootstrap intervals over the 20 paired replicates and do not reflect patient sampling. At the neutral rule η = 0, which "
        f"favors no concept, the mean contrast of every selected concept was positive. Moving to η = 1 had a mean effect τ̂_k(1, 0) of "
        f"{rng('tau(1,0)', 'tabular')} with tabular features and {rng('tau(1,0)', 'image')} with image features, and every upper 95 percent endpoint was at most "
        f"{u(hi)}. In five of the six combinations the contrast went from positive to negative in 20 of 20 replicates. For lesion-skin "
        f"contrast with image features, it did so in all {part['n_pos_to_neg']} replicates that were positive at η = 0. At η = 0.5 "
        f"every mean effect was already negative, but only {min(half)} to {max(half)} of 20 replicates changed sign. Between the two "
        f"extreme doses, τ̂_k(1, −1) ranged from {u(min(x['mean'] for x in ex))} to {u(max(x['mean'] for x in ex))}, and the contrast "
        f"changed sign in 20 of 20 replicates in all six combinations. The contrasts of the five concepts moved in the predicted "
        f"direction in {n_dir} combinations of family, selected concept and responding concept (Supplementary Tables "
        f"{_stab('spill46')} and {_stab('dose60')}). " + _cross_sentence() + "\n\n"
        "The ratio of mean inclusion probability between the upper and lower tertiles sets these doses beside the release-level "
        "verification ratio *B*_V among training recorded negatives. For color variegation, *B*_V was "
        f"{co['B_V_train']:.2f}, between the ratios of {co['inclusion_ratio']['0.5']:.2f} at η = 0.5 and "
        f"{co['inclusion_ratio']['1.0']:.2f} at η = 1, and lesion-skin contrast was similar. For size, *B*_V was "
        f"{si['B_V_train']:.2f}, between no selection and the ratio of {si['inclusion_ratio']['0.5']:.2f} at η = 0.5, where the mean "
        f"contrast was still {s(sm['tabular']['0.5'])} and {s(sm['image']['0.5'])}. It turned negative only at η = 1, where the ratio was "
        f"{si['inclusion_ratio']['1.0']:.0f} and 213 of the 320 expected recorded negatives entered with probability one. These "
        "ratios bracket *B*_V. We did not measure the contrast at a matching dose, and equal ratios need not select the same lesions "
        f"within a tertile (Supplementary Table {_stab('dose54')}). With 3,000 expected recorded negatives, color variegation with "
        f"image features had τ̂(1, −1) = {u(b46['tau_hat'])} {ci(b46['tau_ci95'])}, yet its mean contrast did not "
        "cross zero and changed sign in only 8 of 20 replicates. That configuration also used more validation negatives and larger "
        "batches, so it does not isolate the training size.")


# ---- Section IV-C: predicted gap, count benchmark, tag and link steps
def bridge_sentence():
    t = _v56()["bridge"]["total"]; b = _v60()["sign_benchmark"]
    v22 = J("vr22_pointwise_bridge.json")["families"]; v33 = J("vr33_bridge_alt.json")["families"]
    sl = " and ".join(f"{u(v22[f]['pointwise_slope'])} {ci(v22[f]['pointwise_slope_ci'])} for {f} features" for f in FAMS)
    cal = {k: [v33[f][f"{k}|all"]["concept_calibration"] for f in FAMS] for k in ("mlp", "gbm")}
    assert all(v22[f]["concepts"][c]["sign_agreement_frac"] >= 0.975 for f in FAMS for c in CL)
    assert all(v33[f][f"{k}|all"]["n_concepts_975"] == 5 for f in FAMS for k in ("mlp", "gbm"))
    assert [v33[f][f"{k}|support"]["n_concepts_975"] for f in FAMS for k in ("mlp", "gbm")] == [4, 5, 5, 5]
    nG = [x["sign_G"] for f in FAMS for x in b[f]["concepts"].values()]
    nL = [x["sign_logB"] for f in FAMS for x in b[f]["concepts"].values()]
    assert all(b[f]["B"] == 200 for f in FAMS) and min(nL) >= 199 and min(nG) >= 195 and t["M2_majority"] == t["n"]
    im, tb = b["image"], b["tabular"]
    assert im["n_reps_G_smaller"] >= 190 and tb["n_reps_G_smaller"] < 100 and tb["mae_G"]["mean"] > tb["mae_logB"]["mean"]
    for f in FAMS:                                          # the family mean is the mean of the five concept errors
        for k, kc in (("mae_G", "abs_err_G"), ("mae_logB", "abs_err_logB")):
            assert abs(b[f][k]["mean"] - np.mean([x[kc] for x in b[f]["concepts"].values()])) < 1e-9
    assert t["offset_rule"] == 482 and t["n"] == 500
    return (
        "Proposition 1 is exact only for Bayes-optimal learners, so for trained networks we compare predicted and observed directions. "
        "The gap is computed from Platt-calibrated logits on the full test population. ĝ is a perceptron or gradient-boosting model "
        "of *S* among recorded negatives, clipped to [10⁻⁷, 1 − 10⁻⁷] and Platt-calibrated. The predicted gap Ĝ_k is *G*_k of "
        "Section III-C with ĝ in place of *g*. Because log ĝ is finite even where *g* may be zero, this is a plug-in diagnostic. "
        "With a perceptron for ĝ, the predicted gap had the observed sign in at least 97.5 percent of 200 joint resamples in 10 of 10 "
        "combinations of concept and frozen-feature family. With gradient boosting it did so in 10 of 10 over 100 resamples. On the "
        "test lesions above the 1st percentile of the common σ̂, a different evaluation population, the tabular perceptron agreed for "
        f"4 of 5 concepts and the other three settings for 5 of 5 (Supplementary Table {_stab('bridge33')}). The ten cells share "
        "patients and include correlated concepts, so they are not independent tests. No prediction was locked before the learners "
        "were inspected.\n\n"
        "The sign alone does not need an input-specific propensity. The log ratio of verification shares between the two tertiles, "
        f"counted on the same resampled training lesions, matched the observed sign in at least {min(nL)} of the 200 resamples in "
        "every cell. The two quantities differ in magnitude. With image features, the absolute error on the calibrated scale, averaged "
        f"over the five concepts and the 200 resamples, was {u(im['mae_G']['mean'])} for Ĝ_k and {u(im['mae_logB']['mean'])} for the count "
        f"ratio, and Ĝ_k was closer in {im['n_reps_G_smaller']} resamples. With tabular features the errors were {u(tb['mae_G']['mean'])} "
        f"and {u(tb['mae_logB']['mean'])}, and Ĝ_k was closer in {tb['n_reps_G_smaller']} (Supplementary Table {_stab('sign60')}). In this "
        "cohort the offset thus adds no sign information, and whether it adds accuracy in magnitude depends on the feature family. Its "
        "use is as a Bayes benchmark: it states which quantity on the learner's input equals the gap, and under which conditions.\n\n"
        f"Magnitude also depended on the model for ĝ, with calibration slopes of observed on predicted gap of "
        f"{u(min(cal['mlp']))} to {u(max(cal['mlp']))} for the perceptron and {u(min(cal['gbm']))} to {u(max(cal['gbm']))} for "
        "gradient boosting. Lesion by lesion, "
        f"the calibrated logit gap rose with log ĝ with slope {sl}. Trained learners did not attain slope one even in semi-synthetic "
        "designs where the identity holds exactly (Supplementary Section S2). In the first 50 resamples per family, the calibrated M0 "
        f"contrast minus Ĝ_k had the sign of the fitted M2 contrast in {t['offset_rule']} of {t['n']} replicate-cell pairs. That sign "
        "never varied within a cell, so these replicates cannot test a prediction of a change in it (Supplementary Table "
        f"{_stab('bridge55')}).")


def stage_sentence():
    k = _c61(); bt = k["below"]["by_tertile"]["color_variegation"]; cb, sb = (k["populations"]["at_least_2.5"][x] for x in ("color_variegation", "size"))
    assert k["below"]["untagged"] == 0 and cb["B_V"]["point"] > 4 * 4.9 and sb["B_V"]["point"] > 4 * 3.6
    z = _v60()["stages"]["cohort"]; c, si, l = z["color_variegation"], z["size"], z["lesion_skin_contrast"]
    for e in (c, si, l):
        assert abs(e["ratio_tag"] * e["ratio_link"] - e["B_V"]) < 1e-9
    assert c["ratio_link_ci"][0] > 1 and l["ratio_link_ci"][0] < 1 < l["ratio_link_ci"][1]
    return (
        "Because *S* = 1 implies *F* = 1 in the release, *B*_V is the product of two ratios: the share of recorded negatives that carry "
        "a manual tag, and the share of tagged ones with linked histopathology. For color variegation, upper-tertile recorded negatives were "
        f"tagged {u(c['ratio_tag'])} times as often as lower-tertile ones, and tagged ones were linked {u(c['ratio_link'])} times as "
        f"often. For size the two ratios were {u(si['ratio_tag'])} and {u(si['ratio_link'])}, and for lesion-skin contrast "
        f"{u(l['ratio_tag'])} and {u(l['ratio_link'])} (Supplementary Table {_stab('stage60')}). Much of the dependence on appearance "
        "thus enters with the tag, which fits the reversal of color variegation in the tagged arm of Section IV-B.\n\n"
        f"The ratios also carry the export rule of Section III-F. Of the {bt['0']['malignant_all'] + bt['0']['linked_negative_all']} linked lesions in "
        f"the lower tertile of color variegation, {bt['0']['malignant'] + bt['0']['linked_negative']} are below 2.5 mm, a size at which untagged "
        f"lesions were not released. Among lesions of at least 2.5 mm, *B*_V was {u(cb['B_V']['point'])} {ci(cb['B_V']['ci'])} for color "
        f"variegation and {u(sb['B_V']['point'])} {ci(sb['B_V']['ci'])} for size, against {u(c['B_V'])} and {u(si['B_V'])} in the whole "
        f"cohort (Supplementary Table {_stab('export61')}). The small tagged lesions thus weakened the dependence on appearance. Both steps "
        "reflect recording and release, so neither can be assigned to the decision to biopsy. *A* factors in the same way, but neither factor "
        "is observed among malignant lesions, so the link ratio among recorded negatives is no estimate of *A*.")


def site_sentence():
    old = NUM_site_prev()
    n, pc = _one(r"\((\d+) test patients\)", old), _one(r"because (\d+) percent of white-light images", old)
    w = _one(r"white light \((\d+) patients\)", old); k = _one(r"positive in all (\d+) acquisition sites", old)
    return (f"The adjusted log odds ratio of verification between the outer tertiles of color variegation was positive in all {k} "
            "acquisition sites where it could be estimated, with substantial heterogeneity. Leaving out one site at a time and "
            "retraining kept the signs of both color contrasts in both families. With the learners held fixed, the signs also stayed "
            f"opposite under cross-polarized light ({n} test patients) and under white light ({w}). Lighting and site cannot be "
            f"separated, because {pc} percent of white-light images came from Site 5 (Supplementary Section S6).")


NUM_site_prev = NUM["site_sentence"]


# ---- Section IV-D
def overlap_paragraph():
    old = NUM_overlap_prev()
    keep = _one(r"kept (\d+ to \d+) percent of test lesions", old)
    lo = _one(r"it was between (−0\.\d+ and −0\.\d+) at the 5th and 10th thresholds", old)
    n2 = _one(r"joint intervals below zero in (\d+ of \d+) combinations", old)
    n0 = _one(r"joint interval of M0 reached zero in (\d+ of \d+) combinations", old)
    tb = _one(r"the tabular-feature M0 contrast stayed between (\+[\d.]+ and \+[\d.]+),", old)
    assert "Size with image features kept 95 percent intervals on opposite sides of zero at every threshold under every estimate of σ" in old
    assert n2 == "18 of 18" and n0 == "15 of 18"
    v19 = J("vr19_primary_bootstrap.json")["families"]
    for q in ("0.01", "0.05", "0.1"):
        for f in FAMS:
            x = v19[f]["concepts"]["color_variegation"]["support"][q]["d0_ci95"]
            assert x[0] <= 0 <= x[1]
        x = v19["image"]["concepts"]["size"]["support"][q]
        assert x["d0_ci95"][0] > 0 > x["d2_ci95"][1]
    s37 = J("vr37_overlap_sigma.json"); sg = lambda f, n, q, c: s37["contrasts"][f"{f}|{n}|{q}|{c}"]["robust_95"]
    nsep = {f: sum(sg(f, n, q, "color_variegation") for n in s37["estimators"] for q in ("0.01", "0.05", "0.1")) for f in FAMS}
    assert len(s37["estimators"]) == 3 and all(sg(f, n, "0.01", "color_variegation") for f in FAMS for n in s37["estimators"])
    assert all(sg("image", n, q, "size") for n in s37["estimators"] for q in ("0.01", "0.05", "0.1"))
    w = J("vr9_closing.json")["families"]["head_image"]["concepts"]["size"]["within_slope"]
    p = J("vr40_support_composition.json")["partial_full"]; bal = J("vr54_scope_checks.json")["balance"]["balanced"]["size"]
    assert w["M0"] > 0 and w["M2"] > 0 and p["image|M2|size"]["est"] > 0
    return (
        "M2 learns from verified lesions but is evaluated on the whole test population. We therefore restricted the evaluation to test "
        "lesions whose σ̂ reached the 1st, 5th or 10th percentile among verified training lesions. This changes the evaluation "
        "population. It does not show that both classes are present, because σ = *q* + (1 − *q*)*g* can be large while *g* is small. "
        "σ̂ was fitted either on the tabular features for both families (common σ̂), which admits joint intervals, or on each learner's "
        f"own input (input-matched σ̂), which kept {keep} percent of test lesions.\n\n"
        f"The M2 contrast stayed below zero, with joint intervals below zero in {n2} combinations of primary comparison and threshold. "
        "Size with image features kept 95 percent intervals on opposite sides of zero at every threshold and under every estimate of σ, "
        "with refitted learners under the common σ̂ and with fixed learners otherwise. The M0 contrast of color variegation fell "
        "instead. With refitted learners its joint interval reached zero at every threshold in both families. With the learners held "
        f"fixed, color variegation kept separate intervals at the 1st percentile under all three estimates of σ, and in {nsep['tabular']} of 9 "
        f"settings with tabular and {nsep['image']} of 9 with image features (Supplementary Table {_stab('sigma37')}). With the input-matched σ̂, "
        f"its M0 contrast was between {lo} at the 5th and 10th percentiles, the same sign as M2. With σ̂ fitted on image features, "
        f"the tabular-feature M0 contrast instead stayed between {tb}. Reweighting the restricted lesions toward the full-test "
        "distribution of the five measured concepts did not bring the M0 contrast back, but the weights left some settings far from "
        f"balance (Supplementary Tables {_stab('comp40')} and {_stab('balance54')}).\n\n"
        "The result for size is tied to the marginal tertile contrast. The within-patient slopes of size with image features were both "
        f"positive ({s(w['M0'])} and {s(w['M2'])}). Weighting the tertiles toward the same distribution of the other four concepts also "
        f"gave two positive values ({s(p['image|M0|size']['est'])} and {s(p['image|M2|size']['est'])}), but a standardized difference of "
        f"{bal['max_smd_after']:.2f} remained. These values therefore do not settle whether size reverses with the other concepts held "
        f"fixed (Supplementary Tables {_stab('partial40')} and {_stab('balance54')}).")


NUM_overlap_prev = NUM["overlap_paragraph"]


# ---- Section III-E and IV-F
def nuis_sentence():
    return ("For tabular features, σ̂ is an out-of-fold gradient-boosting estimate on the same input. It is held fixed in every "
            "bootstrap replicate, so the stability threshold defined below is conditional on it. For image features no estimate of σ "
            "enters. There we use the outer bound *p* ≤ min{*q*/*s*_min, 1}, which follows from the floor alone and equals *p̄* "
            "wherever *q*/*s*_min is the active branch.")


def psi_primary_sentence():
    a, b = (_psi_cell(f, "color_variegation", "mlp_platt") for f in FAMS); sa, sb = (_psi_cell(f, "size", "mlp_platt") for f in FAMS)
    sp = lambda e: [e["support"][q]["point"] for q in ("0.01", "0.05", "0.1")]
    A, B_ = sp(a), sp(b)
    assert A[0] == A[0] and all(x != x or x is None for x in A[1:]) and all(x == x for x in B_)
    assert _fl(sa["lcb_floor"]) == "none" and _fl(sb["lcb_floor"]) != "none"
    return (
        "We report the clipped plug-in endpoint ψ̂_L^ε of Section III-E. With the primary plug-in, the Platt-calibrated M0, it became positive for color variegation at a floor of "
        f"{u(a['point'])} for the tabular-input target and {u(b['point'])} for the image-feature target. With training, validation and "
        f"test patients resampled together, the stability threshold was " + (f"{u(a['lcb_floor'])} for both" if u(a['lcb_floor']) == u(b['lcb_floor']) else f"{u(a['lcb_floor'])} and {u(b['lcb_floor'])}") + ", with Monte Carlo "
        f"ranges of {ci(a['lcb_floor_mc_range'])} and {ci(b['lcb_floor_mc_range'])}. It is not a confidence bound for the floor or for ψ_k^ε. "
        f"At a floor of 0.8, ψ̂_L^ε was positive and Δ̂_M2 negative in the same one-seed replicate in {a['joint_counts']['0.8']} and "
        f"{b['joint_counts']['0.8']} of 1,000 replicates. On the restricted test subsets of Section IV-D, the floor rose to "
        f"{u(A[0])} at the 1st percentile with tabular features, and no floor up to one sufficed at the 5th and 10th. With image "
        f"features it rose to {u(B_[0])}, {u(B_[1])} and {u(B_[2])}. Color variegation was chosen as the worked example after "
        f"inspection. For size, the point floor was {u(sa['point'])} with tabular and {u(sb['point'])} with image features. Only the "
        f"image-feature target had a stability threshold, {u(sb['lcb_floor'])} (Supplementary Section S7).")


def _gaps60():
    g = []
    for f in FAMS:
        for k in EST:
            e = _psi_cell(f, "color_variegation", k)
            lo, hi = (e["point"] - np.exp(-(e["delta_q"] + d)) for d in (-5e-5, 5e-5))
            assert f"{lo:.3f}" == f"{hi:.3f}", (f, k, lo, hi)
            g.append(e["point"] - np.exp(-e["delta_q"]))
    assert min(g) > 0 and max(g) < 0.0115
    return g


def _above60():
    """Lower-tertile lesions of color variegation with q̂ ≥ s at the point floor: tabular fits of vr55, image fits of vr59."""
    uc = [_v55()["unclipped"]["tabular"][f"color_variegation|{k}"] for k in EST]
    uc += [_p59()["unclipped"][f"color_variegation|{k}"] for k in EST]
    assert len({z["lower_lesions"] for z in uc}) == 1
    for k in EST:
        assert _fl(_p59()["unclipped"][f"color_variegation|{k}"]["floor"]) == _fl(_psi_cell("image", "color_variegation", k)["point"])
    return max(max(z["n_q_ge_floor"]) for z in uc), uc[0]["lower_lesions"], max(max(z["contribution"]) for z in uc)


def psi_est_sentence():
    e = {(f, k): _psi_cell(f, "color_variegation", k) for f in FAMS for k in EST}
    g = _gaps60(); n, low, part = _above60()
    ll = {k: [_logloss(f, k) for f in FAMS] for k in EST}
    assert all(ll["gbm_platt"][i] > max(ll["mlp_platt"][i], ll["mlp_iso"][i]) for i in (0, 1))
    z = e["image", "gbm_platt"]; th = _fl(z["lcb_floor"]); und = z["lcb_floor_mc_undefined"]
    if th == "none":
        bo = "With gradient boosting on image features, no floor up to one gave a positive lower endpoint in 95 percent of replicates. "
    else:
        assert z["n_pos_at_1"] >= 950 and 0.01 < und < 0.99, (z["n_pos_at_1"], und)
        bo = (f"With gradient boosting on image features, the stability threshold was {th}, at the edge of the criterion: ψ̂_L^ε was positive "
              f"at a floor of one in {z['n_pos_at_1']} of 1,000 replicates, and {round(100 * und)} percent of Monte Carlo resamples gave no threshold. ")
    return (
        "The floor also moved with the estimator of *q* (Table 2). For the tabular-input target it was "
        f"{u(e['tabular', 'mlp_iso']['point'])} with isotonic calibration and {u(e['tabular', 'gbm_platt']['point'])} with gradient "
        f"boosting, against {u(e['tabular', 'mlp_platt']['point'])} with Platt calibration. For the image-feature target it was "
        f"{u(e['image', 'mlp_iso']['point'])} and {u(e['image', 'gbm_platt']['point'])} against {u(e['image', 'mlp_platt']['point'])}. "
        + bo +
        "Gradient boosting had the highest log-loss of the three, but we do not privilege any of them.\n\n"
        "The expansion of Section III-E explains this sensitivity. Where *q̂*/*s* is active and small, ψ̂_L^ε(*s*) ≈ Δ̂_q + log *s* and "
        "ψ̂_U^ε(*s*) ≈ Δ̂_q − log *s*. The floor then lies close to exp(−Δ̂_q), a value set by the estimator of *q*. In Table 2 it lies "
        f"{min(g):.3f} to {max(g):.3f} above that value. The approximation is not exact: at the point floors, up to {n} of the {low:,} lower-tertile lesions "
        f"per fit had *q̂* ≥ *s*. After clipping, they contributed at most {part:.4f} to the lower-stratum mean, so these are floors for "
        f"ψ_k^ε, not for ψ_k (Supplementary Table {_stab('clip59')}).")


def tail_sentence():
    e = _v55()["tail"]["tabular"]["color_variegation"]["mlp_platt|t0"]
    n48 = J("vr48_nuisance_audit.json")["families"]["tabular"]["s_star"]; iso = _v55()["tail"]["tabular"]["iso_at_lower_all_test"]
    assert _fl(n48["iso_1e-6"]) == _fl(_psi_cell("tabular", "color_variegation", "mlp_iso")["point"])
    return (
        "The differences arise where the data hold few events. With Platt calibration and tabular features, "
        f"{round(100 * e['share_below_5e-4'])} percent of lower-tertile lesions had *q̂* < 5 × 10⁻⁴. They held {e['expected_tail']:.1f} of "
        f"the {e['expected']:.1f} expected events, yet contributed {u(e['tail_contribution'])} of the stratum mean logit of "
        f"{u(e['mean_logit'])} (Supplementary Table {_stab('tail55')}). Calibration approximately matches aggregate event risk, a sum of "
        "*q*. It does not fix the mean of logit *q*, which is steep near zero. Isotonic calibration put "
        f"{round(100 * iso)} percent of tabular test lesions at its lower bound of 10⁻⁶. Bounds of 10⁻⁵ or 10⁻⁷ moved the floor from "
        f"{u(n48['iso_1e-6'])} to {u(n48['iso_1e-5'])} or {u(n48['iso_1e-7'])} (Supplementary Section S7). Better calibration alone "
        "therefore cannot settle the sign. This limit is distinct from the width of the oracle set. For a given observed-data law, "
        "evaluation law and floor, that width does not shrink with more data.")


def t2_source():
    return ("In Table 2, the columns of each row come from one run: the original fits with seeds 0 to 2 and 1,000 one-seed bootstrap "
            "replicates that resample all three splits (Supplementary Table " + _stab("repro") + "). Tabular rows use *p̄* with σ̂ on "
            "the tabular input, and image rows use min{*q̂*/*s*, 1}.")


def t_psi_est():
    out = ["| Features | Estimate of *q* | Δ̂_q | exp(−Δ̂_q) | Plug-in point tipping floor | Stability threshold [Monte Carlo range] | "
           "Joint count at 0.8 | Test log-loss |", "| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |"]
    for f in FAMS:
        for k in EST:
            e = _psi_cell(f, "color_variegation", k)
            lab = EST_LAB[k] + (", clipped at 10⁻⁶" if (f, k) == ("tabular", "mlp_iso") else "")
            th = _fl(e["lcb_floor"]); r = e["lcb_floor_mc_range"]
            assert e["lcb_floor_mc_undefined"] == 0 or th == "none" or (f, k) == ("image", "gbm_platt")
            th += "" if th == "none" else f" [{u(r[0])}, " + ("none" if e["lcb_floor_mc_undefined"] > 0.025 else u(r[1])) + "]"
            out.append(f"| {f} | {lab} | {u(e['delta_q'])} | {np.exp(-e['delta_q']):.3f} | {_fl(e['point'])} | {th} | "
                       f"{e['joint_counts']['0.8']} of 1,000 | {_logloss(f, k):.4f} |")
    return "\n".join(out)


def _contain_sentence(m=None):
    z = _v60()["containment"]
    assert all(z[k]["sets"] == 96 for k in ("aligned", "null", "reversed"))
    return (f"At this true floor the plug-in set contained ψ in {z['aligned']['contains']} of 96 sets with the positive target, "
            f"{z['null']['contains']} with the near-zero one and {z['reversed']['contains']} with the negative one. Missing the target "
            "and excluding zero on the wrong side are different failures.")


_split_wrap("psi_sim_sentence", [
    ("we compared 96 point plug-in sets, from 32 settings and three estimates of *q*, with the oracle set at the true floor (Supplementary Section S2).",
     "we compared 96 point plug-in sets for each of three targets, from 32 settings and three estimates of *q*, with the oracle set at the true "
     "floor (Supplementary Section S2). For both feature families these sets use both branches of *p̄* with an estimate of σ. They "
     "therefore do not evaluate the floor-only bound of the image rows in Table 2."),
    ("No plug-in set excluded zero on the side opposite to a target near +0.6 or −0.3.",
     "No plug-in set excluded zero on the side opposite to a target near +0.6 or −0.3. {CONTAIN}")])
_sim_60 = NUM["psi_sim_sentence"]
NUM["psi_sim_sentence"] = lambda: _sim_60().replace("{CONTAIN}", _contain_sentence())


# ---- Section IV-G
_split_wrap("marg_paragraph", [
    ("At the point estimates, RR_D > 1 needs a floor above 1/RR_Y = 0.51.",
     "At the point estimates, a floor above 1/RR_Y = 0.51 guarantees RR_D > 1. Below it RR_D can still exceed one, depending on *A*."),
    ("All 1,728 others met both signs from a floor of 0.77. The criterion counts all 2,000 resamples, so the largest joint "
     "frequency was 86 percent and the 95 percent criterion was not met. Size met it at 0.72 with 1,900 of 2,000, exactly at the "
     "boundary, and only 52 percent of Monte Carlo resamples of the resample indicators met it at all.",
     "The other 1,728 met both signs from a floor of 0.77, at most 86 percent of all resamples, so the 95 percent criterion was not "
     "met. Size met it only at the boundary, with 1,900 of 2,000 resamples at a floor of 0.72."),
    ("The learner-scale floor of Section IV-F", "*Estimand.* The learner-scale floor of Section IV-F"),
    (" For color variegation RR_Y was", "\n\n*Whole cohort.* For color variegation RR_Y was"),
    (" The pooled result depends on how sites are combined.", "\n\n*Sites.* The pooled result depends on how sites are combined."),
    ("On the test population alone, the point floor for color variegation", "{MARG61}On the test population alone, the point floor for color variegation"),
    ("and the benign-ratio benchmark for *A*", "and *B*_V as a benchmark for *A*")])


_marg_61 = NUM["marg_paragraph"]
NUM["marg_paragraph"] = lambda: _marg_61().replace("{MARG61}", _marg_export())


def _marg_export():
    """Marginal analysis without the lesions below the export threshold (vr61/counts.json)."""
    k = _c61(); c, si = (k["populations"]["at_least_2.5"][x] for x in ("color_variegation", "size"))
    b = k["below"]["by_tertile"]["color_variegation"]["0"]
    g = lambda e: {float(a): v for a, v in e["joint"].items()}
    assert c["threshold95"] == 0.2 and g(c)[0.2] >= 1900 > g(c)[0.15] and si["threshold95"] is None and max(g(si).values()) < 1900
    assert c["n_determined"] == si["n_determined"] == 2000 and c["log_or_verified"]["ci"][1] < 0 < si["log_or_verified"]["ci"][1]
    return (f"The floor also depends on the export rule. Of the {b['malignant_all']} recorded positives in the lower tertile of color variegation, "
            f"{b['malignant']} are below 2.5 mm, a size at which no untagged lesion was released. Among lesions of at least 2.5 mm, RR_Y was "
            f"{u(c['RR_Y']['point'])} {ci(c['RR_Y']['ci'])}, so the point floor fell to {u(1 / c['RR_Y']['point'])} and the joint threshold to "
            f"{u(c['threshold95'])}. For size RR_Y rose to {u(si['RR_Y']['point'])}, but the verified-only log odds ratio of "
            f"{u(si['log_or_verified']['point'])} {ci(si['log_or_verified']['ci'])} no longer excluded zero, and no floor met the rule "
            f"(Supplementary Table {_stab('export61')}). ")


# ---- Introduction, Discussion and Conclusion: static text checked against the stored results
def headswap_sentence():
    h = _v60()["headswap"]["color_variegation"]
    runs = [r for r in J("vr13_headswap.json")["runs"] if r["head"] == "M2"]
    assert len(runs) == 10 and all(r["delta"]["color_variegation"] < 0 for r in runs)
    return ("In a head swap on the fine-tuned encoders, heads trained under M2 gave a negative color contrast in all five seeds, but heads retrained "
            f"under M0 gave only {s(h['mean_retrained_M0'])}, against {s(h['mean_finetuned_M0'])} for the fine-tuned networks on the same seeds. The "
            "swap therefore does not locate the reversal within the original networks (Supplementary Section S5).")


# ---- Section IV-A: other summaries of the output
def scale_sentence():
    d = J("vr62_output_scale.json")["families"]; pt = lambda f, c, m, k: d[f][c][m][k]["point"]
    op = lambda k, cs: [pt(f, c, "M0", k) * pt(f, c, "M2", k) < 0 for f in FAMS for c in cs]
    sec = ["asymmetry", "border_irregularity"]
    assert all(op("median_logit", CL)) and all(op("mean_prob", PRIMARY))
    assert all(pt(f, c, m, "mean_prob") > 0 for f in FAMS for c in sec for m in ("M0", "M2"))
    return ("The choice of the mean logit also matters. With the median logit, all ten cells kept opposite point signs. With the mean "
            "predicted probability, the six primary cells did, but asymmetry and border irregularity had positive contrasts under both "
            f"learners (Supplementary Table {_stab('scale62')}). Statements about all five concepts therefore refer to the logit scale.")


# ---- Section III-F, IV-D and IV-G: the 2.5 mm export rule
def _c61():
    return J("vr61/counts.json")


def export_sentence():
    b = _c61()["below"]
    assert b["untagged"] == 0 and b["min_diameter_untagged"] == 2.5 and b["all_linked"] == 1068 and b["all_malignant"] == 393
    return (f"In the release, all {b['lesions']:,} lesions with a measured diameter below 2.5 mm are tagged. They hold {b['linked']} of the "
            f"1,068 linked and {b['malignant']} of the 393 malignant lesions. The release therefore holds no untagged comparison lesion of "
            "that size, and Section IV-D repeats the main comparison without them.")


def _v61():
    """Refits on lesions of at least 2.5 mm; the text is written only for the complete run of 1,000 replicates per family."""
    d = J("vr61_export_rule.json")
    assert os.environ.get("VR61_PARTIAL") or all(d["families"][f]["B"] == 1000 for f in FAMS), "vr61 is incomplete"
    for f in FAMS:
        e = d["families"][f]["concepts"]
        assert all(e[c]["M0"]["point"] * e[c]["M2"]["point"] < 0 for c in CL), "opposite point signs"
    return d


def _labels61():
    """Primary cells with a resolved separation label at the 0.42 and 99.58 percent quantiles, above 2.5 mm and in the full release."""
    d = _v61()["families"]; cell = [(f, c) for f in FAMS for c in PRIMARY]
    new = [x for x in cell if d[x[0]]["concepts"][x[1]]["sep_bonf"] and d[x[0]]["concepts"][x[1]]["mc_reproduce_bonf"] >= 0.95]
    mc = J("vr47_counts_audit.json")["allsplits_mc"]
    old = [x for x in cell if mc[x[0]][x[1]]["label"] == "Bonferroni" and mc[x[0]][x[1]]["reproduced"] >= 0.95]
    return new, old


def _join(x):
    return x[0] if len(x) == 1 else ", ".join(x[:-1]) + " and " + x[-1]


def _image_both61(yes, one, neither):
    """One sentence on color variegation and size with image features, by their resolved labels above 2.5 mm."""
    new, _ = _labels61(); ok = [c for c in ("color_variegation", "size") if ("image", c) in new]
    if len(ok) == 2:
        return yes
    if not ok:
        return neither
    other = "size" if ok[0] == "color_variegation" else "color_variegation"
    return one.format(a=CL[ok[0]].lower(), b=CL[other].lower())


_NUM_WORD = {0: "none", 1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}


def export_paragraph():
    d = _v61(); im, tb = d["families"]["image"], d["families"]["tabular"]; new, old = _labels61(); k = d["counts"]["populations"]["at_least_2.5"]
    v = lambda f, c, m: s(f["concepts"][c][m]["point"]); full = J("vr43_three_seed_primary.json")["families"]
    assert all(abs(d["families"][f]["concepts"][c]["M0"]["point"]) > abs(full[f]["concepts"][c]["d0_orig"]) for f in FAMS for c in PRIMARY)
    assert old == [("image", "size")] and new
    part = []
    for f in ("image", "tabular"):
        x = [CL[c].lower() for g, c in new if g == f]
        part.append(("all three concepts" if len(x) == 3 else _join(x) if x else "none") + f" with {f} features")
    sep = ", and ".join(part)
    return (
        "*Export rule.* Below 2.5 mm the release holds only tagged lesions (Section III-F). We therefore refitted both learners on the "
        f"{k['lesions']:,} lesions of at least 2.5 mm, with cut points, split and settings unchanged. M2 then trained on {im['n_original'][1]} "
        "verified lesions. All five concepts kept opposite point signs in both families, and every primary M0 contrast moved further from zero. "
        f"With image features the contrasts were {v(im, 'color_variegation', 'M0')} and {v(im, 'color_variegation', 'M2')} for color variegation, "
        f"{v(im, 'size', 'M0')} and {v(im, 'size', 'M2')} for size, and {v(im, 'lesion_skin_contrast', 'M0')} and {v(im, 'lesion_skin_contrast', 'M2')} for "
        f"lesion-skin contrast. In 1,000 one-seed resamples of all three splits, {_NUM_WORD[len(new)]} of the six primary cells had a resolved label of separation at the 0.42 "
        f"and 99.58 percent quantiles: {sep}. In the full release, only size with image features had one under "
        f"this resampling (Supplementary Tables {_stab('full30')}, {_stab('mc47')} and {_stab('refit61')}). The small tagged lesions of the release "
        "therefore do not produce the reversal. This restriction was added after inspection, changes the population and conditions on a "
        "measure of size. The choice of capture still uses the tag.")


def psi_export():
    d = _v61()["families"]; e = {f: d[f]["concepts"]["color_variegation"]["psi"] for f in FAMS}
    assert all(e[f]["point_floor"] < _psi_cell(f, "color_variegation", "mlp_platt")["point"] for f in FAMS)
    assert all(e[f]["stability"] < _psi_cell(f, "color_variegation", "mlp_platt")["lcb_floor"] for f in FAMS)
    return ("The floor depends on the population as well. Among lesions of at least 2.5 mm, with the floor-only bound for both families, it was "
            f"{u(e['tabular']['point_floor'])} for the tabular-input and {u(e['image']['point_floor'])} for the image-feature target, with stability "
            f"thresholds of {u(e['tabular']['stability'])} and {u(e['image']['stability'])} (Supplementary Table {_stab('refit61')}). The tagged lesions "
            "below that size thus raise the floor that the full release needs.")


def abs_export():
    new, _ = _labels61()
    return (f"Without lesions below the 2.5 mm export threshold, {_NUM_WORD[len(new)]} of six comparisons kept separated signs with all splits resampled. ")


def intro_export():
    new, _ = _labels61()
    return ("The release exported untagged lesions only above 2.5 mm. Without smaller lesions the contrasts of M0 were larger, and "
            f"{_NUM_WORD[len(new)]} of six primary comparisons were sign-separated with all splits resampled (Section IV-D).")


def disc_export():
    a = "Without the tagged lesions below the export threshold, "
    return a + _image_both61("both concepts were sign-separated even with all splits resampled.",
                             "{a} was sign-separated even with all splits resampled, and {b} was not resolved as separated.",
                             "neither concept was resolved as separated with all splits resampled.")


def concl_export():
    tail = " with all splits resampled once lesions below the export threshold of the release were left out. "
    return _image_both61("Both contrasts were separated" + tail, "Only {a} was separated" + tail, "Neither contrast was separated" + tail)


def pad_learner():
    p = J("vr12_claim_validation.json")["pad_learner"]; c, im = p["families"]["clinical"], p["families"]["image"]; l = im["contrast"]
    assert len(c) == 6 and all(0 < x["M2"] < x["M0"] for x in c.values()) and l["M0_ci"][0] < 0 < l["M0_ci"][1] and l["M2_ci"][0] < 0 < l["M2_ci"][1]
    assert p["n_train_biopsied"] == 814
    v = im["color_var"]
    return ("The learner analysis covers ten of these features, all but age, with patients split 60/20/20. M2, trained on the 814 biopsied "
            "training images, had a smaller point contrast than M0 for all six symptoms and for image color variegation, where it fell from "
            f"{s(v['M0'])} {ci(v['M0_ci'])} to {s(v['M2'])} {ci(v['M2_ci'])}. For image lesion-skin contrast both intervals contained zero, so it "
            f"is unresolved (Supplementary Table {_stab('pad')}).")


NUM.update({"matched_paragraph": matched_paragraph, "dose_sentence": dose_sentence, "bridge_sentence": bridge_sentence,
            "stage_sentence": stage_sentence, "site_sentence": site_sentence, "overlap_paragraph": overlap_paragraph,
            "nuis_sentence": nuis_sentence, "psi_primary_sentence": psi_primary_sentence, "psi_est_sentence": psi_est_sentence,
            "tail_sentence": tail_sentence, "t2_source": t2_source, "headswap_sentence": headswap_sentence,
            "scale_sentence": scale_sentence, "export_paragraph": export_paragraph, "abs_export": abs_export, "intro_export": intro_export,
            "disc_export": disc_export, "psi_export": psi_export, "concl_export": concl_export, "export_sentence": export_sentence, "pad_learner": pad_learner})
TABLE.update({"psi_est": t_psi_est})
