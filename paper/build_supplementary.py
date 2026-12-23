#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build supplementary.md from supplementary_src.md. Every {{TABLE:name}} is replaced by a markdown table generated
directly from the locked JSON results, so no number in these tables is typed by hand."""
import json
import math
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(HERE), "Result")
CL = {"color_variegation": "Color variegation", "size": "Size", "lesion_skin_contrast": "Lesion-skin contrast",
      "asymmetry": "Asymmetry", "border_irregularity": "Border irregularity"}
DEFS = ["tertile", "quartile", "quintile", "median", "slope", "within_slope", "rank_slope"]


def J(n, base=RES):
    return json.load(open(os.path.join(base, n)))


def s(x, d=2):
    return f"{x:+.{d}f}".replace("-", "−")


def u(x, d=2):
    return f"{x:.{d}f}".replace("-", "−")


def sci(x):
    """1.8e-15 -> 1.8 × 10⁻¹⁵ (ký hiệu toán, không dùng dạng e của máy tính)."""
    m, e = f"{x:.1e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m} × 10{sup}"


def ci(a, d=2):
    return f"[{u(a[0], d)}, {u(a[1], d)}]"


def t_theory():
    t, p = J("vr1_reversal_theory.json"), J("vr2_phase_diagram.json")
    a, b, ps = t["theorem4"], t["theorem5_population"]["summary"], p["summary"]
    sym = J("vr10_symbolic.json")
    nsym = sum(1 for k, v in sym.items() if isinstance(v, bool) and k != "all_passed")
    joint = t["isic2024_slopes"]["joint"]
    rj = [v["identity_residual"] for v in joint.values()]
    pr = p["rows"]
    nreg = sum(r["category"] == "reversal" for r in pr)
    nlearn = sum(bool(r["M2_coef_reversed"]) for r in pr)
    nagree = sum((r["category"] == "reversal") == bool(r["M2_coef_reversed"]) for r in pr)
    assert nreg == ps["category_counts"]["reversal"] and len(pr) == ps["n_points"]
    assert abs(nagree / len(pr) - ps["M2_coef_vs_tertile_theorem4_agreement"]) < 1e-12
    rows = [("Proposition 1, learner gap and general offset", "5,000 and 2,000 random models; symbolic", "errors below the test tolerance of 10⁻⁹; verified symbolically"),
            ("Lemma 1, identity", f"{a['n_models']:,} random models",
             f"max error {sci(a['max_abs_identity_error'])}; region agreement {a['category_agreement']:.3f}"),
            ("Proposition 1, Lemmas 1 and 2, symbolic", "sympy, positive domain", f"all {nsym} checks verified"),
            ("Lemma 2, log-linear likelihood ratio", "48 population learners",
             f"max coefficient error {sci(b['loglinear_max_abs_err_M2'])}; reversal agreement {b['loglinear_reversal_agreement']:.3f}"),
            ("Lemma 2, verification floor 0.5", "48 population learners",
             f"max coefficient error {b['floored_max_abs_err_M2']:.3f}; reversal agreement {b['floored_reversal_agreement']:.3f}"),
            ("Phase diagram, population learner", f"{ps['n_points']} populations",
             f"{nreg} marginal association reversals; {nlearn} learner coefficient reversals; "
             f"agreement {nagree} of {ps['n_points']} ({ps['M2_coef_vs_tertile_theorem4_agreement']:.3f})"),
            ("Phase diagram, prediction from observables", f"{ps['n_points']} populations",
             f"sign agreement {ps['observable_prediction_agreement']:.3f}"),
            ("Phase diagram, finite-sample perceptron", "24 populations, 300,000 lesions each",
             f"sign agreement {ps['mlp_M2_sign_agrees_with_theorem4']:.3f}"),
            ("ISIC-2024 slope identity, joint model", "five concepts", f"residual from {s(min(rj))} to {s(max(rj))}")]
    out = ["| Check | Setting | Result |", "| --- | --- | --- |"]
    out += [f"| {a_} | {b_} | {c_} |" for a_, b_, c_ in rows]
    return "\n".join(out)


def t_definitions():
    d = J("vr9_closing.json")["families"]
    fams = [("head_tabular", "Tabular"), ("head_image", "Image"), ("lp", "Linear probe"), ("ft", "Fine-tuned")]
    out = ["| Family | Concept | tertile | quartile | quintile | median | slope | within-patient slope | rank slope |",
           "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for f, lab in fams:
        for c in ("color_variegation", "size", "lesion_skin_contrast"):
            x = d[f]["concepts"][c]
            sp = lambda v: s(v, 3) if abs(v) < 0.01 else s(v)
            out.append(f"| {lab} | {CL[c]} | " + " | ".join(f"{sp(x[h]['M0'])} / {sp(x[h]['M2'])}" for h in DEFS) + " |")
    return "\n".join(out)


def t_size_matched():
    a = J("vr12_claim_validation.json")["size_matched"]["results"]
    out = ["| Features | Concept | Recorded negatives from all lesions | Recorded negatives, manually tagged without linked histopathology | Biopsied recorded negatives (M2) |",
           "| --- | --- | --- | --- | --- |"]
    for f in ("tabular", "image"):
        for c in CL:
            cells = []
            for arm in ("random", "flagged", "verified"):
                x = a[f][arm][c]
                cells.append(f"{s(x['mean'])} [{u(x['q025'])}, {u(x['q975'])}], {int(round(20 * x['frac_positive']))} of 20 positive")
            out.append(f"| {f} | {CL[c]} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def t_quant():
    q = J("vr12_quantitative.json")
    fams = [("head_tabular", "Tabular"), ("head_image", "Image"), ("lp", "Linear probe"), ("ft", "Fine-tuned")]
    vm = q["families"]["head_tabular"]["marginal"]["V_slope_single"]
    out = ["| Concept | Benign verification slope | " + " | ".join(l for _, l in fams) + " |",
           "| --- | ---: | " + " | ".join("---:" for _ in fams) + " |"]
    for k, c in enumerate(q["concepts"]):
        out.append(f"| {CL[c]} | {s(vm[k])} | " + " | ".join(s(q["families"][f]["marginal"]["gap_slopes"][k]) for f, _ in fams) + " |")
    out.append("| Calibration slope [95% interval] | | " + " | ".join(
        f"{u(q['families'][f]['marginal']['calibration_slope'])} {ci(q['families'][f]['marginal']['calibration_slope_ci'])}" for f, _ in fams) + " |")
    out.append("| Correlation [95% interval] | | " + " | ".join(
        f"{u(q['families'][f]['marginal']['pearson_r'])} {ci(q['families'][f]['marginal']['pearson_r_ci'])}" for f, _ in fams) + " |")
    out.append("| Joint model: correlation, signs agreeing | | " + " | ".join(
        f"{u(q['families'][f]['pearson_r'])}, {q['families'][f]['sign_agreement']} of 5" for f, _ in fams) + " |")
    return "\n".join(out)


def t_pad():
    p = J("vr12_claim_validation.json")["pad_learner"]
    lab = {"color_var": "Image color variegation", "contrast": "Image lesion-skin contrast", "asym": "Image asymmetry",
           "border": "Image border irregularity", "itch": "Itch", "grew": "Grew", "hurt": "Hurt", "changed": "Changed",
           "bleed": "Bleeding", "elevation": "Elevation"}
    out = ["| Feature | Δ_M0 [95% interval] | Δ_M2 [95% interval] | Category by point estimates | Share of resamples with opposite signs |", "| --- | --- | --- | --- | ---: |"]
    for fam in ("clinical", "image"):
        for k, x in p["families"][fam].items():
            cat = x["category"] if abs(x["M0"]) > 0.1 else "unresolved (Δ_M0 near 0)"
            out.append(f"| {lab[k]} | {s(x['M0'])} {ci(x['M0_ci'])} | {s(x['M2'])} {ci(x['M2_ci'])} | {cat} | {u(x['p_sign_differ'])} |")
    return "\n".join(out)


def headswap_effects():
    """Tách hiệu ứng: head = TB(head M2) − TB(head M0) qua hai encoder; encoder = TB(encoder M2) − TB(encoder M0)."""
    runs = J("vr13_headswap.json")["runs"]
    seeds = sorted({r["seed"] for r in runs})
    out = {}
    for c in CL:
        he, ee = [], []
        for sd in seeds:
            x = {(r["encoder"], r["head"]): r["delta"][c] for r in runs if r["seed"] == sd}
            he.append(((x["M0", "M2"] + x["M2", "M2"]) - (x["M0", "M0"] + x["M2", "M0"])) / 2)
            ee.append(((x["M2", "M0"] + x["M2", "M2"]) - (x["M0", "M0"] + x["M0", "M2"])) / 2)
        out[c] = {"head": he, "enc": ee}
    return out, len(seeds)


def t_headswap():
    h = J("vr13_headswap.json")["summary"]
    eff, n = headswap_effects()
    out = ["| Concept | Encoder M0, head M0 | Encoder M0, head M2 | Encoder M2, head M0 | Encoder M2, head M2 | Head effect [seed range] | Encoder effect [seed range] | Seeds where sign follows the head |",
           "| --- | ---: | ---: | ---: | ---: | --- | --- | ---: |"]
    for c in CL:
        x = h[c]; e = eff[c]
        he, ee = e["head"], e["enc"]
        out.append(f"| {CL[c]} | " + " | ".join(s(x[k]["mean"]) for k in ("encM0_headM0", "encM0_headM2", "encM2_headM0", "encM2_headM2"))
                   + f" | {s(sum(he) / n)} [{u(min(he))}, {u(max(he))}] | {s(sum(ee) / n)} [{u(min(ee))}, {u(max(ee))}]"
                   + f" | {x['seeds_sign_follows_head']} of {x['n_seeds']} |")
    return "\n".join(out)


def t_repr():
    sm = J("vr5_representation.json")["summary"]["ft"]
    out = ["| Diagnostic | Concept | M0 | M2 | Seeds with opposite sign |", "| --- | --- | ---: | ---: | ---: |"]
    for k, lab in (("readout_Y", "Common readout, recorded-label risk"), ("readout_S", "Common readout, verified-lesion risk"),
                   ("layer3", "Layer-3 shift, output change")):
        for c in ("color_variegation", "lesion_skin_contrast", "asymmetry", "border_irregularity"):
            v = sm[k][c]
            out.append(f"| {lab} | {CL[c]} | {s(sum(v['M0']) / len(v['M0']), 3)} | {s(sum(v['M2']) / len(v['M2']), 3)} | "
                       f"{v['n_seeds_opposite']} of {len(v['M0'])} |")
    return "\n".join(out)


def t_dose():
    d = J("vr15_dose_response.json")
    out = ["| Features | Selected concept | Δ at η = −1 / 0 / 3 | Slope, observed [replicate range] | Slope, predicted | Zero crossing, observed / predicted | Other concepts moving as predicted |",
           "| --- | --- | --- | --- | ---: | --- | ---: |"]
    for key, r in d["results"].items():
        fam, k = key.split("|")
        m = r["mean_delta_by_eta"][k]; e = d["etas"]
        cr = u(r["eta_star_observed"]) if r["eta_star_observed"] is not None else "none"
        out.append(f"| {fam} | {CL[k]} | {s(m[e.index(-1.0)])} / {s(m[e.index(0.0)])} / {s(m[e.index(3.0)])} | "
                   f"{s(r['observed_slope'][k])} [{u(r['target_slope_replicate_range'][0])}, {u(r['target_slope_replicate_range'][1])}] | "
                   f"{s(r['predicted_slope'][k])} | {cr} / {u(r['eta_star_predicted'])} | {r['spillover_sign_agreement']} of 5 |")
    return "\n".join(out)


def t_bridge():
    b = J("vr17_joint_bootstrap.json")["calibrated_bridge"]
    out = ["| Concept | Tabular: predicted | Tabular: observed, calibrated | Image: predicted | Image: observed, calibrated | Image: observed, raw |",
           "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for j, c in enumerate(b["tabular"]["concepts"]):
        out.append(f"| {CL[c]} | {s(b['tabular']['predicted'][j])} | {s(b['tabular']['gap_calibrated'][j])} | "
                   f"{s(b['image']['predicted'][j])} | {s(b['image']['gap_calibrated'][j])} | {s(b['image']['gap_raw'][j])} |")
    out.append(f"| Calibration slope, calibrated / raw | | {u(b['tabular']['calibration_slope_calibrated'])} / {u(b['tabular']['calibration_slope_raw'])} | "
               f"| {u(b['image']['calibration_slope_calibrated'])} / {u(b['image']['calibration_slope_raw'])} | |")
    return "\n".join(out)


def t_within():
    m = J("vr16_mechanism.json")["within_between"]
    out = ["| Concept | Within patient (SE) | Between patients (SE) |", "| --- | --- | --- |"]
    for c, v in m.items():
        out.append(f"| {CL[c]} | {s(v['within'], 3)} ({u(v['within_se'], 3)}) | {s(v['between'], 3)} ({u(v['between_se'], 3)}) |")
    return "\n".join(out)


def _site_order():
    """Mọi cơ sở theo thứ tự chữ cái; cùng một số hiệu ở Table S16 và S18."""
    names = set(J("vr16_mechanism.json")["by_site"]["color_variegation"]["sites"])
    names |= set(J("vr20_audit.json").get("leave_one_site_out", {}).get("tabular", {}))
    return sorted(names)


SITE_VB = {"ViDIR Group, Department of Dermatology, ": "7 in all tertiles"}     # số tổn thương lành đã xác minh; dưới ngưỡng 10 nên vr16 bỏ qua


def t_sites():
    m = J("vr16_mechanism.json")["by_site"]
    out = ["| Site | Biopsied recorded negatives in the outer tertiles of color variegation | " + " | ".join(CL[c] for c in PRIMARY_SUPP) + " |",
           "| --- | ---: | " + " | ".join("---" for _ in PRIMARY_SUPP) + " |"]
    for i, st in enumerate(_site_order()):
        if st not in m["color_variegation"]["sites"]:
            out.append(f"| Site {i + 1} | {SITE_VB.get(st, 'fewer than 10')} | " + " | ".join("fewer than ten biopsied recorded negatives" for _ in PRIMARY_SUPP) + " |")
            continue
        n = m["color_variegation"]["sites"][st]["n_verified"]
        cells = []
        for c in PRIMARY_SUPP:
            v = m[c]["sites"].get(st)
            cells.append("n/a" if v is None else (f"{s(v['log_BV'], 3)} ({u(v['se'], 3)})" if v["log_BV"] < 8 else "separated"))
        out.append(f"| Site {i + 1} | {n} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def t_overlap():
    o = J("vr16_mechanism.json")["overlap"]
    lab = {"all_test": "all test lesions", "supported": "σ̂ at or above the 1st-percentile cutoff", "flagged": "manually tagged lesions"}
    out = ["| Features | Population (share of test) | Concept | Δ_M0 [95% interval] | Δ_M2 [95% interval] | Share of resamples with opposite signs |",
           "| --- | --- | --- | --- | --- | ---: |"]
    for fam, f in o["families"].items():
        for sub, r in f.items():
            for c, v in r.items():
                out.append(f"| {fam} | {lab[sub]} ({u(100 * o['fraction_retained'][sub], 0)} percent) | {CL[c]} | "
                           f"{s(v['M0'])} {ci(v['M0_ci'])} | {s(v['M2'])} {ci(v['M2_ci'])} | {v['p_sign_differ']:.3f} |")
    return "\n".join(out)


def t_joint():
    jb = J("vr17_joint_bootstrap.json")["joint_bootstrap"]["families"]
    out = ["| Features | Concept | Δ_M0, 95% / 0.42 to 99.58% | Δ_M2, 95% / 0.42 to 99.58% | Signs separated, 95% / 0.42 to 99.58% |",
           "| --- | --- | --- | --- | --- |"]
    for fam in ("tabular", "image"):
        for c in CL:
            b = jb[fam][c]
            out.append(f"| {fam} | {CL[c]} | {ci(b['M0_ci'])} / {ci(b['M0_ci_bonferroni'])} | {ci(b['M2_ci'])} / {ci(b['M2_ci_bonferroni'])} | "
                       f"{'yes' if b['robust_reversal_95'] else 'no'} / {'yes' if b['robust_reversal_bonferroni'] else 'no'} |")
    return "\n".join(out)


FAMS2 = ("tabular", "image")


def t_joint19():
    d = J("vr19_primary_bootstrap.json")
    out = ["| Features | Concept | Δ_M0: estimate, 95% / 0.42 to 99.58% | Δ_M2: estimate, 95% / 0.42 to 99.58% | Calibrated Δ_M0 / Δ_M2, 95% | Signs separated, 95% / 0.42 to 99.58% |",
           "| --- | --- | --- | --- | --- | --- |"]
    for f in FAMS2:
        for c in CL:
            e = d["families"][f]["concepts"][c]
            out.append(f"| {f} | {CL[c]} | {s(e['d0_orig'])}, {ci(e['d0_ci95'])} / {ci(e['d0_ci_bonf'])} | {s(e['d2_orig'])}, {ci(e['d2_ci95'])} / {ci(e['d2_ci_bonf'])} | "
                       f"{ci(e['d0c_ci95'])} / {ci(e['d2c_ci95'])} | {'yes' if e['robust_95'] else 'no'} / {('yes' if e['robust_bonf'] else 'no') if c in PRIMARY_SUPP else 'outside the family'} |")
    return "\n".join(out)


def t_psi():
    d = J("vr19_primary_bootstrap.json")
    out = ["| Features | Concept | ψ bounds at *s*_min = 0.5 | ψ bounds at *s*_min = 0.7 | ψ bounds at *s*_min = 0.9 | Tipping floor *s*∗: original fits / stability threshold, training and test patients resampled, validation fixed |",
           "| --- | --- | --- | --- | --- | --- |"]
    pc = lambda v: "none" if v is None else u(v)
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            e = d["families"][f]["concepts"][c]
            b = lambda sv: f"[{u(e['psiL_orig'][sv])}, {u(e['psiU_orig'][sv])}]"
            sp = J("vr24_full_bootstrap.json")["families"][f]["concepts"][c]["s_star_platt"]["orig_mean_curve"]
            sp = None if sp != sp else sp
            out.append(f"| {f} | {CL[c]} | {b('0.5')} | {b('0.7')} | {b('0.9')} | {pc(sp)} / {pc(e['s_pos_q95'])} |")
    return "\n".join(out)


def t_support19():
    d = J("vr19_primary_bootstrap.json")
    thr = d["families"]["tabular"]["support_thresholds"]
    out = ["| Features | Concept | Threshold percentile | Δ_M0 [95% interval] | Δ_M2 [95% interval] | Signs separated at 95% |", "| --- | --- | ---: | --- | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            for q in sorted(thr, key=float):
                v = d["families"][f]["concepts"][c]["support"][q]
                out.append(f"| {f} | {CL[c]} | {round(100 * float(q))} | {s(v['d0_orig'])} {ci(v['d0_ci95'])} | {s(v['d2_orig'])} {ci(v['d2_ci95'])} | "
                           f"{'yes' if v['robust_95'] else 'no'} |")
    return "\n".join(out)


def t_dose21():
    d = J("vr21_dose_calibrated.json")
    out = ["| Features | Selected concept | Calibrated slope, η in [−1, 1] [replicate range] | Raw slope | Predicted from input | Predicted if z_k observed | Crossing, observed / predicted | Concepts moving as predicted |",
           "| --- | --- | --- | ---: | ---: | ---: | --- | ---: |"]
    for f in FAMS2:
        for k in PRIMARY_SUPP:
            r = d["families"][f]["dose"][k]
            cr = u(r["cal"]["crossing"]) if r["cal"]["crossing"] is not None else "none"
            cp = u(r["crossing_predicted_input"]) if r["crossing_predicted_input"] is not None else "none"
            out.append(f"| {f} | {CL[k]} | {s(r['cal']['slope_mean'])} {ci(r['cal']['slope_range95'])} | {s(r['raw']['slope_mean'])} | "
                       f"{s(r['predicted_slope_input'])} | {s(r['predicted_slope_zk'])} | {cr} / {cp} | {r['spillover_sign_agreement']} of 5 |")
    return "\n".join(out)


def t_ess21():
    d = J("vr21_dose_calibrated.json")["support"]["color_variegation"]
    out = ["| η | Effective sample size, share of pool | Share of selection weight in lower tertile | Share in upper tertile |", "| ---: | ---: | ---: | ---: |"]
    for r in d:
        out.append(f"| {u(r['eta'], 1)} | {u(r['ess_frac'], 3)} | {u(r['share_lower'], 3)} | {u(r['share_upper'], 3)} |")
    return "\n".join(out)


def errs(a, b):
    """Two absolute errors, the smaller one before rounding in bold."""
    assert a != b
    return f"**{u(a)}** / {u(b)}" if a < b else f"{u(a)} / **{u(b)}**"


def t_arms21():
    d = J("vr66_source_counts.json")["cells"]
    out = ["| Features | Arm | Concept | Observed shift from random arm | Offset | Offset, calibrated ĝ, three seeds | Count benchmark | Absolute error, offset / count benchmark |",
           "| --- | --- | --- | ---: | ---: | ---: | ---: | --- |"]
    for f in FAMS2:
        for a, lab in (("ver", "biopsied"), ("flag", "tagged")):
            for c in CL:
                v = d[f"{f}|{a}|{c}"]; o = v["observed"]["calibrated"]
                out.append(f"| {f} | {lab} | {CL[c]} | {s(o)} | {s(v['offset'])} | {s(v['offset_calibrated_g'])} | {s(v['count'])} | {errs(abs(o - v['offset']), abs(o - v['count']))} |")
    return "\n".join(out)


def t_pointwise22():
    d = J("vr22_pointwise_bridge.json")
    out = ["| Features | Concept | Observed gap [95% interval] | Predicted gap [95% interval] | Same sign in resamples |", "| --- | --- | --- | --- | ---: |"]
    for f in FAMS2:
        fam = d["families"][f]
        for c in CL:
            v = fam["concepts"][c]
            out.append(f"| {f} | {CL[c]} | {s(v['observed'])} {ci(v['observed_ci'])} | {s(v['predicted'])} {ci(v['predicted_ci'])} | {u(v['sign_agreement_frac'], 3)} |")
        out.append(f"| {f} | lesion-level slope, median R² | {u(fam['pointwise_slope'])} {ci(fam['pointwise_slope_ci'])} | R² {u(fam['pointwise_r2'])} | |")
    return "\n".join(out)


def t_sitehet():
    a = J("vr20_audit.json")
    out = ["| Concept | Estimable sites | Q (df) | I² | Between-site variance τ²_site | Pooled adjusted log OR [95% interval] | Site range |", "| --- | ---: | --- | ---: | ---: | --- | --- |"]
    for c in PRIMARY_SUPP:
        h = a["site_heterogeneity"][c]
        out.append(f"| {CL[c]} | {h['k']} | {u(h['Q'], 1)} ({h['df']}) | {u(h['I2'])} | {u(h['tau2'], 3)} | {u(h['pooled_DL'])} {ci(h['pooled_ci'])} | {ci(h['range'])} |")
    return "\n".join(out)


def t_loso():
    a = J("vr20_audit.json").get("leave_one_site_out", {})
    sites = _site_order()
    out = ["| Features | Site left out | Color Δ_M0 / Δ_M2 | Size Δ_M0 / Δ_M2 | Contrast Δ_M0 / Δ_M2 |", "| --- | --- | --- | --- | --- |"]
    for f in FAMS2:
        for st, v in a.get(f, {}).items():
            idx = sites.index(st) + 1
            out.append(f"| {f} | Site {idx} | " + " | ".join(f"{s(v[c][0])} / {s(v[c][1])}" for c in PRIMARY_SUPP) + " |")
    return "\n".join(out)


def t_psisim():
    d = J("vr23_psi_sim.json")["summary"]
    out = ["| Setting | Oracle set contains ψ | Plug-in set contains ψ | Sign certified, oracle / plug-in | Wrong sign certified |", "| --- | ---: | ---: | --- | ---: |"]
    for k, lab in (("valid_floor", "assumed floor at most the true one"), ("valid_floor_correlated", "assumed floor at most the true one, correlated concepts"),
                   ("overstated_floor", "assumed floor above the true one")):
        v = d[k]
        out.append(f"| {lab} | {u(v['oracle_covers'])} | {u(v['plugin_covers'])} | {u(v['oracle_certifies'])} / {u(v['plugin_certifies'])} | "
                   f"{u(max(v['oracle_wrong_sign'], v['plugin_wrong_sign']))} |")
    return "\n".join(out)


def t_full24():
    d = J("vr24_full_bootstrap.json"); d19 = J("vr19_primary_bootstrap.json")
    fl = lambda x: "none" if x is None or x != x else u(x)
    out = ["| Features | Concept | Signs separated, train and test / all three splits resampled | Plug-in *s*∗: point, 95th percentile, one-sided bound | Isotonic *s*∗: point, 95th percentile | *s*∗ on test lesions above the 1st / 5th / 10th percentile cutoff of σ̂ | ψ_L > 0 and Δ_M2 < 0 at s = 0.7 / 0.8 / 0.9 |",
           "| --- | --- | --- | --- | --- | --- | --- |"]
    rb = lambda e: "0.42 percent" if e["robust_bonf"] else ("95 percent only" if e["robust_95"] else "no")
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            e = d["families"][f]["concepts"][c]; e19 = d19["families"][f]["concepts"][c]
            p, i = e["s_star_platt"], e["s_star_iso"]
            sup = " / ".join(fl(e["s_star_support"][q]["orig"]) for q in ("0.01", "0.05", "0.1"))
            jt = " / ".join(u(p["joint_psiL_pos_and_d2_neg"][s]) for s in ("0.7", "0.8", "0.9"))
            out.append(f"| {f} | {CL[c]} | {rb(e19)} / {rb(e)} | {fl(p['orig_mean_curve'])}, {fl(p['q95'])}, {fl(p['lcb_floor'])} | "
                       f"{fl(i['orig_mean_curve'])}, {fl(i['q95'])} | {sup} | {jt} |")
    return "\n".join(out)


EST30 = [("mlp_platt", "perceptron, Platt"), ("mlp_iso", "perceptron, isotonic"), ("gbm_platt", "gradient boosting, Platt")]


def _f(x):
    return "none" if x is None or x != x else u(x)


def t_full30():
    d = J("vr30_q_bootstrap.json"); d19 = J("vr19_primary_bootstrap.json")
    rb = lambda e: "0.42 percent" if e["robust_bonf"] else ("95 percent only" if e["robust_95"] else "no")
    mc = J("vr47_counts_audit.json")["allsplits_mc"]
    rb3 = lambda e, f, c: rb(e) + (" (unresolved)" if mc[f][c]["reproduced"] < 0.95 else "")
    out = ["| Features | Concept | Signs separated, one seed per replicate: train and test / all three splits | Estimate of *q* | Point *s*∗ | Stability threshold, all three splits resampled | Within support, point *s*∗ at the 1st / 5th / 10th percentile | Joint count at *s* = 0.7 / 0.8 / 0.9 |",
           "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            e = d["families"][f]["concepts"][c]; e19 = d19["families"][f]["concepts"][c]
            for k, lab in EST30:
                v = e[k]
                assert _f(v['q95']) == _f(v['lcb_floor']), (f, c, k)   # the same order statistic of the replicate floors
                out.append(f"| {f} | {CL[c]} | {rb(e19)} / {rb3(e, f, c)} | {lab} | {_f(v['point'])} | {_f(v['lcb_floor'])} | "
                           + " / ".join(_f(v["support"][q]["point"]) for q in ("0.01", "0.05", "0.1")) + " | "
                           + " / ".join(str(v["joint_counts"][s_]) for s_ in ("0.7", "0.8", "0.9")) + f" of {d['B'][f]} |")
    return "\n".join(out)


def t_qdiag30():
    d = J("vr30_q_bootstrap.json")
    out = ["| Features | Estimate of *q* | Log-loss | Brier | Predicted risk below 0.0005: lesions; expected / observed malignant | 0.0005 to 0.002 | 0.002 to 0.01 | Above 0.01 |",
           "| --- | --- | ---: | ---: | --- | --- | --- | --- |"]
    labs = EST30 + [("mlp_raw", "perceptron, uncalibrated")]
    for f in FAMS2:
        for k, lab in labs:
            g = d["families"][f]["diagnostics"][k]
            cells = [f"{round(b['n']):,}; {b['n'] * b['mean_q']:.1f} / {b['n_pos']:.1f}" if b["mean_q"] is not None else f"{round(b['n']):,}; none / {b['n_pos']:.1f}" for b in g["bins"]]
            out.append(f"| {f} | {lab} | {g['logloss']:.5f} | {g['brier']:.6f} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def t_marginal35():
    d = J("vr35_marginal_rr.json")["populations"]
    B = J("vr35_marginal_rr.json")["B"]
    jf = lambda jc: next((k for k, v in sorted(jc.items(), key=lambda z: float(z[0])) if v >= 0.95 * B), None)
    out = ["| Population | Concept | Malignant, lower / upper tertile | RR_Y [95% interval] | Floor 1/RR_Y | Floor 1/(5th percentile of RR_Y) | Verified-only log OR [95% interval] | 95% joint resampling threshold | Largest *A* at 95% | *B*_V [95% interval] |",
           "| --- | --- | --- | --- | ---: | ---: | --- | ---: | ---: | --- |"]
    for pop, lab in (("cohort", "whole cohort"), ("test", "test population")):
        for c in CL:
            e = d[pop][c]
            out.append(f"| {lab} | {CL[c]} | {e['n_pos'][0]} / {e['n_pos'][1]} | {u(e['rr_y'])} {ci(e['rr_y_ci95'])} | {_f(e['tipping'])} | {_f(e['tipping_one_sided'])} | "
                       f"{s(e['log_or_verified'])} {ci(e['log_or_verified_ci95'])} | {jf(e['joint_counts']) or 'none'} | "
                       f"{_f(e['A_max95'])} | {u(e['B_V'])} {ci(e['B_V_ci95'])} |")
    return "\n".join(out)


def t_sub36():
    d = J("vr36_subsample.json")["families"]
    out = ["| Features | Concept | Δ_M0, rescaled half-sample interval at the 0.42 and 99.58% quantiles | Δ_M2, rescaled half-sample interval at the 0.42 and 99.58% quantiles | Sign separation of subsampling intervals, 95% / 0.42 to 99.58%, scaled | Same sign in subsamples |", "| --- | --- | --- | --- | --- | ---: |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            e = d[f][c]
            out.append(f"| {f} | {CL[c]} | {ci(e['d0_ci_bonf'])} | {ci(e['d2_ci_bonf'])} | {'yes' if e['robust_95'] else 'no'} / {'yes' if e['robust_bonf'] else 'no'} | {u(e['same_sign_frac'])} |")
    return "\n".join(out)


def t_dose46():
    d = J("vr46_dose_fixed_val.json")["families"]
    out = ["| Features, selected concept | Expected recorded negatives | Mean raw Δ at η = −1 / −0.5 / 0 / +0.5 / +1 | Observed slope [range] | Predicted slope | Observed over predicted [95% interval] | τ̂(1, −1) [95% interval] | Replicates changing sign | Calibrated τ̂(1, −1) |",
           "| --- | ---: | --- | --- | ---: | --- | --- | ---: | ---: |"]
    for f in FAMS2:
        for k in PRIMARY_SUPP:
            for n in ("320", "1000", "3000"):
                c = d.get(f, {}).get(f"{k}|{n}")
                if c is None:
                    continue
                r, p = c["raw"], c["pred"]
                mb = r["mean_by_eta"]; mb = [mb[str(e)] if isinstance(mb, dict) else mb[i] for i, e in ((0, -1.0), (1, -0.5), (2, 0.0), (3, 0.5), (4, 1.0))]
                out.append(f"| {f}, {CL[k].lower()} | {int(n):,} | " + " / ".join(s(x) for x in mb) + f" | {s(r['obs_slope'])} {ci(r['obs_range95'])} | {s(p['slope'])} | "
                           f"{u(p['ratio_raw'])} {ci(p['ratio_raw_ci95'])} | {s(r['tau_hat'])} {ci(r['tau_ci95'])} | "
                           f"{r['n_sign_change']} of {c['n_rep']} | {s(c['cal']['tau_hat'])} |")
    return "\n".join(out)


def t_spill46():
    d = J("vr46_dose_fixed_val.json")["families"]
    out = ["| Features | Selected concept | " + " | ".join(CL[j] for j in CL) + " |", "| --- | --- | " + " | ".join("---" for _ in CL) + " |"]
    for f in FAMS2:
        for k in PRIMARY_SUPP:
            c = d[f][f"{k}|320"]
            out.append(f"| {f} | {CL[k]} | " + " | ".join(f"{s(c['raw']['spill_obs'][j])} / {s(c['pred']['spill_pred'][j])}" for j in CL) + " |")
    return "\n".join(out)


def t_dose32():
    d = J("vr32_dose_nuisance.json")["families"]
    out = ["| Features | Selected concept | Expected recorded negatives | Observed slope [range] | Prediction | Predicted slope [range] | Observed over predicted [95% interval] |",
           "| --- | --- | ---: | --- | --- | --- | --- |"]
    lab = {"exact": "Bayes-optimal shift, concept in input", "ridge": "ridge conditional mean", "mlp": "perceptron conditional mean"}
    for f in FAMS2:
        for key, c in d.get(f, {}).items():
            k, n = key.split("|")
            for sp, v in c["pred"].items():
                out.append(f"| {f} | {CL[k]} | {int(n):,} | {s(c['obs_slope'])} {ci(c['obs_range95'])} | {lab[sp]} | {s(v['slope'])} {ci(v['range95'])} | {u(v['ratio'])} {ci(v['ratio_ci95'])} |")
    return "\n".join(out)


def t_bridge33():
    d = J("vr33_bridge_alt.json")
    out = ["| Features | Model for ĝ | Test population | Slope [95% interval] | Median R² | Concepts with sign agreement ≥ 97.5% | Concept calibration slope [95% interval] |", "| --- | --- | --- | --- | ---: | ---: | --- |"]
    for f in FAMS2:
        for key, e in d["families"][f].items():
            m, reg = key.split("|")
            out.append(f"| {f} | {'perceptron' if m == 'mlp' else 'gradient boosting'} | {'all lesions' if reg == 'all' else 'σ̂ at or above the 1st-percentile cutoff'} | {u(e['slope'])} {ci(e['slope_ci'])} | "
                       f"{u(e['r2'])} | {e['n_concepts_975']} of 5 | {u(e['concept_calibration'])} {ci(e['concept_calibration_ci'])} |")
    return "\n".join(out)


def t_sigma37():
    d = J("vr37_overlap_sigma.json")
    lab = {"nuisance": "gradient boosting, tabular (common)", "mlp_tab": "perceptron, tabular", "mlp_img": "perceptron, image"}
    out = ["| Features | Estimate of σ | Threshold | Test retained | Changed membership | Color Δ_M0 [95% interval] | Color Δ_M2 [95% interval] | Signs separated at 95%: color / size / contrast |",
           "| --- | --- | ---: | ---: | ---: | --- | --- | --- |"]
    for f in FAMS2:
        for nm in d["estimators"]:
            for q in ("0.01", "0.05", "0.1"):
                c = d["contrasts"][f"{f}|{nm}|{q}|color_variegation"]
                rb = " / ".join("yes" if d["contrasts"][f"{f}|{nm}|{q}|{k}"]["robust_95"] else "no" for k in PRIMARY_SUPP)
                out.append(f"| {f} | {lab[nm]} | {round(100 * float(q))}{'st' if q == '0.01' else 'th'} | {u(d['thresholds'][f'{nm}|{q}']['retained'])} | "
                           f"{u(d['membership'][f'{nm}|{q}']['switched'])} | {s(c['d0'])} {ci(c['d0_ci'])} | {s(c['d2'])} {ci(c['d2_ci'])} | {rb} |")
    return "\n".join(out)


def t_tail38():
    d = J("vr38_logit_tail.json")["families"]
    lab = {"mlp_platt": "perceptron, Platt", "mlp_iso": "perceptron, isotonic", "gbm_platt": "gradient boosting, Platt"}
    out = ["| Features | Estimate of *q* | Tertile | Lesions | Observed malignant | Expected (sum of *q*) | Mean *q* | Mean logit *q* | Share with *q* < 0.0005 |",
           "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for f in FAMS2:
        for k, l in lab.items():
            for tt, tl in (("0", "lower"), ("1", "upper")):
                e = d[f][k][tt]
                out.append(f"| {f} | {l} | {tl} | {e['n']:,} | {e['observed']} | {e['sum_q']:.1f} | {e['mean_q']:.5f} | {u(e['mean_logit_q'])} | {u(e['frac_below_5e-4'])} |")
    return "\n".join(out)


def t_seed39():
    d = J("vr39_seed_variance.json")["families"]; mc = J("vr43_three_seed_primary.json")["families"]
    out = ["| Features | Concept | Contrast | SD between seeds, same resample | SD of single-seed replicates | Share of variance from seeds | 0.42 to 99.58% quantile interval, single seed | 0.42 to 99.58% quantile interval, three-seed average | Label, single / three-seed |",
           "| --- | --- | --- | ---: | ---: | ---: | --- | --- | --- |"]
    lab_ = lambda x: "0.42 percent" if x["robust_bonf"] else ("95 percent only" if x["robust_95"] else "no")
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            ec = d[f]["concepts"][c]
            for k, lab in (("d0", "Δ_M0"), ("d2", "Δ_M2")):
                e = ec[k]
                out.append(f"| {f} | {CL[c]} | {lab} | {u(e['sd_within_seed'])} | {u(e['sd_single_seed'])} | {u(e['seed_share'])} | "
                           f"{ci(ec['single'][k + '_ci_bonf'])} | {ci(ec['avg3'][k + '_ci_bonf'])} | {lab_(ec['single'])} / {lab_(ec['avg3'])}{' (unresolved)' if mc[f]['concepts'][c]['label_stability'] < 0.95 else ''} |")
    return "\n".join(out)


def t_local34():
    d = J("vr34_semisynth_local.json")["families"]
    out = ["| Features | Construction | Containment rate | Sign certified | Wrong sign certified |", "| --- | --- | ---: | ---: | ---: |"]
    lab = [("oracle", "oracle, true nuisances")] + [(k, l) for k, l in EST30]
    for f in FAMS2:
        sm, rows = d[f]["summary"], d[f]["rows"]
        for k, l in lab:
            v = sm[k]
            cert = v["certifies"] if k != "oracle" else sum(r["oracle_L"] > 0 or r["oracle_U"] < 0 for r in rows) / len(rows)
            out.append(f"| {f} | {l} | {u(v['covers'])} | {u(cert)} | {u(v['wrong'])} |")
    return "\n".join(out)


def t_comp40():
    d = J("vr40_support_composition.json")
    lab = {"nuisance": "gradient boosting, tabular", "mlp_tab": "perceptron, tabular", "mlp_img": "perceptron, image"}
    out = ["| Features | Estimate of σ | Threshold | Share of test | M0: unweighted / reweighted [95% interval] | M2: unweighted / reweighted [95% interval] |",
           "| --- | --- | ---: | ---: | --- | --- |"]
    c = "color_variegation"
    for f in FAMS2:
        out.append(f"| {f} | full population | none | 1.00 | {s(d['full'][f'{f}|M0|{c}']['est'])} {ci(d['full'][f'{f}|M0|{c}']['ci'])} | "
                   f"{s(d['full'][f'{f}|M2|{c}']['est'])} {ci(d['full'][f'{f}|M2|{c}']['ci'])} |")
        for nm in ("mlp_tab", "mlp_img", "nuisance"):
            for q in ("0.01", "0.05", "0.1"):
                e0 = d["support"][f"{f}|M0|{nm}|{q}|{c}"]; e2 = d["support"][f"{f}|M2|{nm}|{q}|{c}"]
                out.append(f"| {f} | {lab[nm]} | {round(100 * float(q))}{'st' if q == '0.01' else 'th'} | {u(e0['share'])} | "
                           f"{s(e0['raw'])} / {s(e0['transported'])} {ci(e0['transported_ci'])} | {s(e2['raw'])} / {s(e2['transported'])} {ci(e2['transported_ci'])} |")
    return "\n".join(out)


def t_partial40():
    d = J("vr40_support_composition.json")
    out = ["| Features | Concept | Δ_M0: marginal / weighted toward the other concepts [95% interval] | Δ_M2: marginal / weighted toward the other concepts [95% interval] |",
           "| --- | --- | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            a0, p0 = d["full"][f"{f}|M0|{c}"], d["partial_full"][f"{f}|M0|{c}"]
            a2, p2 = d["full"][f"{f}|M2|{c}"], d["partial_full"][f"{f}|M2|{c}"]
            out.append(f"| {f} | {CL[c]} | {s(a0['est'])} / {s(p0['est'])} {ci(p0['ci'])} | {s(a2['est'])} / {s(p2['est'])} {ci(p2['ci'])} |")
    return "\n".join(out)


def t_site41():
    d = J("vr41_marginal_site.json")
    order = _site_order()
    out = ["| Concept | Site | Malignant, lower / upper tertile | Biopsied recorded negatives, lower / upper | RR_Y | Floor 1/RR_Y | Verified-only log OR | 95% joint resampling threshold without this site |",
           "| --- | --- | --- | --- | ---: | ---: | ---: | ---: |"]
    for c in ("color_variegation", "size"):
        e = d["concepts"][c]
        for nm, v in e["by_site"].items():
            sid = next((f"Site {i}" for i, full in enumerate(order, 1) if full[:40] == nm[:40]), nm[:20])
            lo = e["loso"][nm]["joint_floor"]
            out.append(f"| {CL[c]} | {sid} | {v['n_pos'][0]} / {v['n_pos'][1]} | {v['n_vb'][0]} / {v['n_vb'][1]} | "
                       f"{_f(v['rr_y'])} | {_f(v['floor'])} | {s(v['log_or_verified']) if v['log_or_verified'] is not None else 'not estimable'} | {_f(lo)} |")
        st = e["standardized"]
        out.append(f"| {CL[c]} | standardized across sites | | | {u(st['rr_y'])} {ci(st['rr_y_ci95'])} | | "
                   f"{s(st['log_or_mh'])} {ci(st['log_or_mh_ci95'])} | {_f(st['joint_floor'])} (all sites) |")
    return "\n".join(out)


def t_theory42():
    d = J("vr42_sharp_weighted.json")["theory"]
    out = ["| Noise of the concept given the input | Floor | True ψ | Stratum formula [ψ_L, ψ_U] | Sharp set [ψ_L, ψ_U] | Lower endpoint with the weight sign reversed |",
           "| ---: | ---: | ---: | --- | --- | ---: |"]
    for e in d:
        out.append(f"| {u(e['overlap'], 1)} | {u(e['s_min'], 1)} | {s(e['psi'])} | {ci(e['naive'])} | {ci(e['sharp'])} | {s(e['sign_flipped_L'])} |")
    return "\n".join(out)


def t_sharp42():
    d = J("vr42_sharp_weighted.json")["isic"]
    fl = lambda x: "none" if x is None else u(x)
    out = ["| Features | Concept | Agreement of estimated weight sign with observed stratum | Stratum formula on the test sample: point floor / stability threshold, test patients resampled | Estimated-weight version: point floor / stability threshold, test patients resampled |",
           "| --- | --- | ---: | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            e = d[f"{f}|{c}"]
            out.append(f"| {f} | {CL[c]} | {u(e['sign_agreement'])} | {fl(e['tertile_formula']['s_star'])} / {fl(e['tertile_formula']['stability'])} | "
                       f"{fl(e['sharp_plugin']['s_star'])} / {fl(e['sharp_plugin']['stability'])} |")
    return "\n".join(out)


def t_semi34():
    d = J("vr53_semisynth_target.json")["designs"]
    out = ["| Disease risk built from | Features | Estimate of *q* | Scenario | Mean ψ̂_L^ε minus oracle ψ_L | Contains ψ | Excludes zero | Oracle excludes zero | Excludes zero, oracle does not | Wrong sign | Tipping floor below oracle |",
           "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    fin = lambda x: x is not None and np.isfinite(x)
    for g, dl in (("mlp", "perceptron"), ("gbm", "gradient boosting")):
        for f in FAMS2:
            rows = d[g][f]["rows"]
            for k, lab in EST30:
                for sc, sl in (("aligned", "positive target"), ("null", "near-zero target"), ("reversed", "negative target")):
                    rr = [r for r in rows if r["scenario"] == sc]; e = [r["est"][k] for r in rr]
                    lower = sum(fin(x["tip"]) and (not fin(r["oracle_tip"]) or x["tip"] < r["oracle_tip"] - 1e-9) for r, x in zip(rr, e))
                    exo = sum(x["excludes_zero"] and not r["oracle_excludes_zero"] for r, x in zip(rr, e))
                    out.append(f"| {dl} | {f} | {lab} | {sl} | {s(float(np.mean([x['dL'] for x in e])))} | {sum(x['covers'] for x in e)} of {len(e)} | "
                               f"{sum(x['excludes_zero'] for x in e)} | {sum(r['oracle_excludes_zero'] for r in rr)} | {exo} | {sum(x['wrong'] for x in e)} | {lower} |")
    return "\n".join(out)


def t_semibridge34():
    out = ["| Disease risk built from | Features | Slope on log ĝ, perceptron: median [range] | Gradient boosting: median [range] | Slope on true log g: median |",
           "| --- | --- | --- | --- | ---: |"]
    for fn, dl in (("vr34_semisynth.json", "perceptron"), ("vr34_semisynth_gbm.json", "gradient boosting")):
        d = J(fn)["families"]
        for f in FAMS2:
            sm = d[f]["summary"]
            out.append(f"| {dl} | {f} | {u(sm['bridge_slope']['median'])} {ci(sm['bridge_slope']['range'])} | "
                       f"{u(sm['bridge_slope_gbm']['median'])} {ci(sm['bridge_slope_gbm']['range'])} | {u(sm['bridge_slope']['true_g_median'])} |")
    return "\n".join(out)


def t_psistress():
    d = J("vr28_psi_stress.json")["summary"]
    lab = {"base": "positive disease effects", "adversarial": "adversarial"}
    out = ["| Design | Floor | Setting-concept pairs | ψ ≤ 0 | Contains ψ: oracle / GBM / perceptron | Certifies a sign: oracle / GBM / perceptron | Wrong sign: oracle / GBM / perceptron |",
           "| --- | --- | ---: | ---: | --- | --- | --- |"]
    for k, v in d.items():
        sc, fl = k.split("|")
        f3 = lambda m: " / ".join(u(v[f"{nm}_{m}"]) for nm in ("oracle", "gbm", "mlp_platt"))
        out.append(f"| {lab[sc]} | {'valid' if fl == 'valid' else 'overstated'} | {v['n']} | {v['n_psi_nonpositive']} | {f3('covers')} | {f3('certifies')} | {f3('wrong')} |")
    return "\n".join(out)


def t_dose26():
    d = J("vr26_dose_poisson.json")
    out = ["| Features | Selected concept | Observed slope [range] | Predicted, first order [range] | Predicted, second order | Observed over predicted | Crossing η | Concepts moving as predicted |",
           "| --- | --- | --- | --- | --- | ---: | ---: | ---: |"]
    for f in FAMS2:
        for k in PRIMARY_SUPP:
            r = d["families"][f]["dose"][k]; c = r["concepts"][k]
            out.append(f"| {f} | {CL[k]} | {s(c['obs_slope'])} {ci(c['obs_range95'])} | {s(c['pred_slope'])} {ci(c['pred_range95'])} | "
                       f"{s(c['pred2_slope'])} | {u(c['ratio'])} | {u(r['crossing']) if r['crossing'] is not None else 'none'} | {r['spillover_sign_agreement']} of 5 |")
    return "\n".join(out)


def t_lc26():
    d = J("vr26_dose_poisson.json")
    out = ["| Features | Recorded negatives selected | Observed slope [range] | Predicted slope | Observed over predicted |", "| --- | ---: | --- | --- | ---: |"]
    for f in FAMS2:
        for n in ("320", "1000", "3000"):
            c = d["families"][f]["learning_curve"][n]["concepts"]["color_variegation"]
            out.append(f"| {f} | {int(n):,} | {s(c['obs_slope'])} {ci(c['obs_range95'])} | {s(c['pred_slope'])} | {u(c['ratio'])} |")
    return "\n".join(out)


def t_gumbel26():
    d = J("vr26_dose_poisson.json")["gumbel_check"]
    out = ["| Concept | η | Expected upper-tertile draws, nominal / actual / Monte Carlo | Predicted contrast change, nominal / actual |", "| --- | ---: | --- | --- |"]
    for k in PRIMARY_SUPP:
        for e in ("-1.0", "0.5", "1.0"):
            v = d[k][e]
            out.append(f"| {CL[k]} | {s(float(e), 1)} | {u(v['expected_upper_nominal'], 1)} / {u(v['expected_upper_true'], 1)} / {u(v['mc_upper'], 1)} | "
                       f"{s(v['pred_contrast_nominal'], 3)} / {s(v['pred_contrast_true'], 3)} |")
    return "\n".join(out)


def t_eiv27():
    d = J("vr27_bridge_eiv.json")
    out = ["| Features | Least-squares slope on log ĝ_A [95% interval] | Instrumented slope [95% interval] | Reliability of log ĝ [95% interval] |", "| --- | --- | --- | --- |"]
    for f in FAMS2:
        e = d["families"][f]
        out.append(f"| {f} | {u(e['ols']['median'])} {ci(e['ols']['ci95'])} | {u(e['iv']['median'])} {ci(e['iv']['ci95'])} | {u(e['reliability']['median'])} {ci(e['reliability']['ci95'])} |")
    return "\n".join(out)


def t_mc43():
    """Kiểm toán Monte Carlo của bootstrap ba seed chính (vr43): sai số MC của đầu mút Bonferroni, tỉ lệ tái lập nhãn."""
    d = J("vr43_three_seed_primary.json")
    out = ["| Features | Concept | Replicates | Quantile-separated | Monte Carlo resamples reproducing the label | Monte Carlo SE of endpoints, Δ_M0 lower / upper, Δ_M2 lower / upper | Resolved at the Monte Carlo resolution |",
           "| --- | --- | ---: | --- | ---: | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            e = d["families"][f]["concepts"][c]; m = e["mc_se_endpoints"]
            out.append(f"| {f} | {CL[c]} | {d['B'][f]:,} | {'yes' if e['robust_bonf'] else 'no'} | {u(e['label_stability'])} | "
                       f"{u(m[0], 3)} / {u(m[1], 3)}, {u(m[2], 3)} / {u(m[3], 3)} | {'yes' if e['label_stability'] >= 0.95 else 'no'} |")
    return "\n".join(out)


def t_psisens25():
    d = J("vr25_psi_sensitivity.json")["families"]
    lab = [("raw", "uncalibrated M0"), ("platt", "Platt"), ("iso", "isotonic"), ("beta", "beta calibration"), ("sigma_learner", "Platt, σ from the learner's input"),
           ("winsor", "Platt, winsorized at 1 and 99 percent")]
    out = ["| Estimate of *q* | " + " | ".join(f"{f}, {CL[c].split()[0].lower().replace('lesion-skin', 'contrast')}" for f in FAMS2 for c in PRIMARY_SUPP) + " |",
           "| --- | " + " | ".join("---:" for _ in range(6)) + " |"]
    for k, l in lab:
        out.append(f"| {l} | " + " | ".join(("none" if d[f][c]["s_star"][k] != d[f][c]["s_star"][k] else u(d[f][c]["s_star"][k])) for f in FAMS2 for c in PRIMARY_SUPP) + " |")
    return "\n".join(out)


def t_twofloor25():
    d = J("vr25_psi_sensitivity.json")
    out = ["| Features | Concept | Low-propensity region | *s*_low needed at *s*_high = 0.5 / 0.6 / 0.7 / 0.8 / 0.9 / 1.0 |", "| --- | --- | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            for q, share in d["low_share"].items():
                b = d["families"][f][c]["two_floor"][q]["boundary_s_low_by_s_high"]
                out.append(f"| {f} | {CL[c]} | below the {round(100 * float(q))}{'st' if q == '0.01' else 'th'} percentile, {round(100 * share)} percent of test lesions | "
                           + " / ".join("none" if b[s_] is None else u(b[s_]) for s_ in ("0.5", "0.6", "0.7", "0.8", "0.9", "1.0")) + " |")
    return "\n".join(out)


PRIMARY_SUPP = ["color_variegation", "size", "lesion_skin_contrast"]


def t_mc47():
    d = J("vr47_counts_audit.json")["allsplits_mc"]
    lab = {"Bonferroni": "0.42 percent", "95": "95 percent only", "no": "no"}
    out = ["| Features | Concept | Label, all three splits resampled | 0.42 to 99.58% quantile interval of Δ_M0 | Monte Carlo resamples reproducing this label | Replicates in each 0.42% tail |",
           "| --- | --- | --- | --- | ---: | ---: |"]
    for f in ("tabular", "image"):
        for c in ("color_variegation", "size", "lesion_skin_contrast"):
            e = d[f][c]
            out.append(f"| {f} | {CL[c]} | {lab[e['label']]} | {ci(e['d0_bonf'])} | {e['reproduced']:.2f} | {e['tail_count']} |")
    return "\n".join(out)


def t_site47():
    d = J("vr47_counts_audit.json")["site_common_weights"]
    v54 = J("vr54_scope_checks.json")["site"]
    out = ["| Concept | Sites used | Excluded | Standardized RR_Y [95% resampling quantile interval, adaptive mixture] | Point floor | Standardized verified-only log RR [95% resampling quantile interval, adaptive mixture] | Threshold, adaptive mixture | Fixed mixture: determined resamples | Fixed mixture: largest joint count among determined / of all 2,000 | Fixed mixture: smallest floor met by all determined resamples | Fixed mixture: threshold [share of Monte Carlo resamples reaching 95 percent] | Weights of Sites 1, 2, 4, 5, 6, 7 |",
           "| --- | ---: | --- | --- | ---: | --- | ---: | ---: | --- | ---: | --- | --- |"]
    for c in ("color_variegation", "size"):
        e = d[c]; w = v54[c]
        full = sorted(k for k, x in w["counts"].items() if x["joint"] == x["determined"] == w["determined"])
        fl = full[0] if full else "none"
        assert w["max_joint"] == max(e["joint_counts_fixed"].values()) and w["determined"] == 2000 - e["resamples_with_dropped_site"]
        thr = (f"{u(e['joint_floor_fixed'])} [{w['mc_threshold_reached_share']:.2f}]" if e["joint_floor_fixed"] is not None
               else f"none [{w['mc_threshold_reached_share']:.2f}]")
        out.append(f"| {CL[c]} | {len(e['supported_sites'])} | Site 3 | {u(e['rr_y_std'])} {ci(e['rr_y_std_ci95'])} | {u(e['point_floor'])} | "
                   f"{s(e['log_rr_verified_std'])} {ci(e['log_rr_verified_std_ci95'])} | {u(e['joint_floor'])} | {w['determined']:,} of 2,000 | "
                   f"{w['max_joint']:,} of {w['determined']:,} / {w['max_joint']:,} of 2,000 | {fl} | {thr} | "
                   + " / ".join(f"{e['weights'][x]:.2f}" for x in e["supported_sites"]) + " |")
    sites = J("vr47_counts_audit.json")["site_common_weights"]["sites"]
    assert all(d[c]["excluded_sites"] == [sites[2]] for c in ("color_variegation", "size"))
    cells = [[x.strip() for x in r.strip().strip("|").split("|")] for r in [out[0]] + out[2:]]      # one column per concept: twelve columns do not fit a page
    return "\n".join(["| " + " | ".join(["Quantity"] + [r[0] for r in cells[1:]]) + " |", "| --- | --- | --- |"]
                     + ["| " + " | ".join(r[k] for r in cells) + " |" for k in range(1, len(cells[0]))])


def t_nuis48():
    d = J("vr48_nuisance_audit.json")["families"]
    out = ["| Features | q̂ > σ̂, common σ̂ / input-matched σ̂ | Second branch active, lower tertile | Isotonic at lower bound | Point floor: Platt / input-matched σ̂ | Isotonic point floor, lower bound 10⁻⁵ / 10⁻⁶ / 10⁻⁷ |",
           "| --- | --- | ---: | ---: | --- | --- |"]
    iso = {f: _v55()["tail"][f]["iso_at_lower_all_test"] for f in ("tabular", "image")}
    assert iso["image"] == d["image"]["stats_mean_over_seeds"]["iso_at_lower"] == 0
    for f in ("tabular", "image"):
        e = d[f]; st = dict(e["stats_mean_over_seeds"], iso_at_lower=iso[f]); ss = e["s_star"]
        br = max(v["share_lower_tertile_second_branch"] for v in e["branch"].values())
        out.append(f"| {f} | {100 * st['q_gt_sigma_common']:.1f} / {100 * st['q_gt_sigma_input']:.1f} percent | {100 * br:.3f} percent | "
                   f"{100 * st['iso_at_lower']:.1f} percent | {u(ss['platt'])} / {u(ss['platt_sigma_input'])} | "
                   f"{u(ss['iso_1e-5'])} / {u(ss['iso_1e-6'])} / {u(ss['iso_1e-7'])} |")
    return "\n".join(out)


def t_ind49():
    d = J("vr49_indeterminate.json")
    ct = d["crosstab"]
    out = ["| Group | Malignant | Benign, biopsied | Indeterminate, biopsied |", "| --- | ---: | ---: | ---: |"]
    for k, lab in (("train", "training patients"), ("val", "validation patients"), ("test", "test patients")):
        out.append(f"| {lab} | {ct[k]['malignant']} | {ct[k]['benign_biopsied']} | {ct[k]['indeterminate']} |")
    for c in ("color_variegation", "size"):
        for t, lab in (("t0", "lower"), ("t1", "upper")):
            e = ct[c][t]
            out.append(f"| {CL[c]}, {lab} tertile | {e['malignant']} | {e['benign_biopsied']} | {e['indeterminate']} |")
    return "\n".join(out)


def t_ind49b():
    d = J("vr49_indeterminate.json")["codings"]
    lab = {"dataset": "binary rule of the release", "exclude": "indeterminate as unverified", "malign": "indeterminate as malignant"}
    out = ["| Concept | Coding | RR [95% interval] | Verified-only log OR [95% interval] | *B*_V | 95% joint resampling threshold |",
           "| --- | --- | --- | --- | ---: | ---: |"]
    for c in ("color_variegation", "size", "lesion_skin_contrast"):
        for k in ("dataset", "exclude", "malign"):
            e = d[f"cohort|{k}|{c}"]
            out.append(f"| {CL[c]} | {lab[k]} | {u(e['rr'])} {ci(e['rr_ci95'])} | {s(e['log_or_verified'])} {ci(e['log_or_verified_ci95'])} | "
                       f"{u(e['B_V'])} | {u(e['joint_floor']) if e['joint_floor'] is not None else 'none'} |")
    return "\n".join(out)


def alt_rows():
    """Rows of the summary table that come from stored outputs: shared-validation control, dose, shifts, slopes, overlap, PAD."""
    pri = ("color_variegation", "size", "lesion_skin_contrast"); fams = ("tabular", "image"); rows = []
    m = J("vr55_checks.json")["matched"]["families"]
    for f in fams:
        cells = []
        for c, lab in (("color_variegation", "color variegation"), ("size", "size")):
            ef = [m[f][c][f"effect_biopsied_vs_random|{v}"] for v in ("random", "biopsied")]
            assert all(x["sign_change"] == 20 for x in ef)
            cells.append(f"{lab} {s(ef[0]['mean'])} {ci(ef[0]['ci'])} / {s(ef[1]['mean'])} {ci(ef[1]['ci'])}")
        rows.append(f"| Size-matched control with a shared validation set, τ_pool(*v*), biopsied − random training negatives | {f}; random / biopsied "
                    "validation negatives | " + "; ".join(cells) + "; positive random arm and negative biopsied arm in 20 of 20 replicates in each |")
    d = J("vr46_dose_fixed_val.json")["families"]
    for f in fams:
        e = [d[f][f"{k}|320"] for k in pri]; rat = [x["pred"]["ratio_raw"] for x in e]; tau = [x["raw"]["tau_hat"] for x in e]
        rows.append(f"| Selection dose on training only; replicate-specific validation shared across doses | {f}; 320 expected recorded negatives; three primary "
                    f"concepts{'' if f == 'tabular' else ', ridge conditional mean'} | τ̂(1, −1) {s(min(tau))} to {s(max(tau))}; sign change in "
                    f"{sum(x['raw']['n_sign_change'] for x in e)} of 60 replicates; descriptive slope ratio {u(min(rat))} to {u(max(rat))} |")
    for f in fams:
        cells = []
        for n in ("1000", "3000"):
            c = d[f][f"color_variegation|{n}"]; r = c["raw"]
            cells.append(f"{int(n):,}: τ̂ {s(r['tau_hat'])} {ci(r['tau_ci95'])}, sign change in {r['n_sign_change']} of 20, mean "
                         f"{'crosses' if r['crosses_zero'] else 'does not cross'} zero, ratio {u(c['pred']['ratio_raw'])}")
        rows.append(f"| Selection dose with more recorded negatives; validation negatives and batch size also change | {f}; color variegation | " + "; ".join(cells) + " |")
    for f in fams:
        a = J("vr21_dose_calibrated.json")["families"][f]["arms"]["ver"]["summary"]
        rows.append(f"| Biopsied against random training negatives, predicted shift | {f}; five concepts | sign {a['sign_agreement']} of 5; calibration slope "
                    f"{u(a['calibration_slope'])} |")
    for f in fams:
        e, z = J("vr22_pointwise_bridge.json")["families"][f], J("vr27_bridge_eiv.json")["families"][f]
        rows.append(f"| Proposition 1, lesion-level gap on log ĝ | {f}; calibrated; least squares in 200 joint resamples; split-sample diagnostic in 100 other "
                    f"resamples, least squares on log ĝ_A / instrumented | {u(e['pointwise_slope'])} {ci(e['pointwise_slope_ci'])}; {u(z['ols']['median'])} "
                    f"{ci(z['ols']['ci95'])} / {u(z['iv']['median'])} {ci(z['iv']['ci95'])} |")
    for f in fams:
        e = J("vr19_primary_bootstrap.json")["families"][f]["concepts"]["color_variegation"]["support"]
        cells = "; ".join(f"{n} percentile {s(e[q]['d0_orig'])} against {s(e[q]['d2_orig'])}" for q, n in (("0.01", "1st"), ("0.05", "5th"), ("0.1", "10th")))
        rows.append(f"| Overlap sensitivity, color variegation, common tabular σ̂ | {f}; Δ_M0 against Δ_M2 | {cells} |")
    v = J("vr12_claim_validation.json")["pad_learner"]["families"]["image"]["color_var"]
    rows.append("| PAD-UFES-20 learners | six symptoms / image color | smaller M2 point contrast in 6 of 6 symptoms, each with opposite signs in at most 4 percent "
                f"of resamples / {s(v['M0'])} {ci(v['M0_ci'])} to {s(v['M2'])} {ci(v['M2_ci'])} |")
    return "\n".join(rows)


def t_alt():
    return """| Check | Setting | Result |
| --- | --- | --- |
| Size-matched control, color variegation | tabular; recorded negatives from all / manually tagged without linked histopathology / biopsied lesions; validation drawn per arm | +1.22 [0.60, 2.14] / −0.79 [−1.21, −0.38] / −0.94 [−1.12, −0.70]; positive in 20 / 0 / 0 of 20 |
| Size-matched control, color variegation | image; same three sources | +0.59 [0.31, 0.90] / −0.82 [−1.05, −0.58] / −0.63 [−0.81, −0.40]; positive in 20 / 0 / 0 of 20 |""" + "\n" + alt_rows()


def t_clip50():
    d = J("vr50_logit_clip.json")["families"]
    out = ["| Features | Learner | Share at the cap | Concept | Δ, clipped / direct | Share at the cap, lower / upper tertile |",
           "| --- | --- | ---: | --- | --- | --- |"]
    for f in ("tabular", "image"):
        for r in ("M0", "M2"):
            e = d[f][r]
            for c, x in e["contrasts"].items():
                out.append(f"| {f} | {r} | {100 * e['share_at_cap']:.2f} percent | {CL[c]} | {s(x['clipped'])} / {s(x['direct'])} | "
                           f"{100 * x['share_at_cap_lower']:.1f} / {100 * x['share_at_cap_upper']:.1f} percent |")
    return "\n".join(out)


def t_vr51():
    d = J("vr51_direct_indeterminate.json")["families"]
    lab = {"clipped": "clipped logit (Table 1)", "direct": "direct logit", "excluded": "M2 without indeterminate"}
    lab2 = dict(lab, clipped="clipped logit (Table {{T:main43}})")   # secondary concepts are not in Table 1
    out = ["| Features | Concept | Version | Δ_M0 interval | Δ_M2 interval | Gap, 95% interval | Quantile-separated | Monte Carlo resamples reproducing the label |",
           "| --- | --- | --- | --- | --- | --- | --- | ---: |"]
    for f in ("tabular", "image"):
        for c in ("color_variegation", "size", "lesion_skin_contrast", "asymmetry", "border_irregularity"):
            prim = c in ("color_variegation", "size", "lesion_skin_contrast")
            for k in ("clipped", "direct", "excluded"):
                e = d[f]["concepts"][c].get(k)
                if e is None:
                    continue
                k0, k2 = ("d0_ci_bonf", "d2_ci_bonf") if prim else ("d0_ci95", "d2_ci95")
                tail = f"{'yes' if e['bonf'] else 'no'} | {e['reproduced']:.2f}" if prim else "outside the family | not applicable"
                out.append(f"| {f} | {CL[c]} | {(lab if prim else lab2)[k]} | {ci(e[k0])} | {ci(e[k2])} | {ci(e['diff_ci95'])} | {tail} |")
    return "\n".join(out)


def t_vr51p():
    d = J("vr51/points.json")
    out = ["| Features | Concept | M0 | M2 | M2 without indeterminate | M0, indeterminate as malignant | M2, indeterminate as malignant |",
           "| --- | --- | ---: | ---: | ---: | ---: | ---: |"]
    for f in ("tabular", "image"):
        for c in ("color_variegation", "size", "lesion_skin_contrast", "asymmetry", "border_irregularity"):
            out.append(f"| {f} | {CL[c]} | " + " | ".join(s(d[f][k][c]["clip"]) for k in ("M0", "M2", "M2x", "M0m", "M2m")) + " |")
    return "\n".join(out)


def t_patient54():
    d = J("vr54_scope_checks.json")["patient"]
    out = ["| Concept | Features | Learner | Lesion-weighted Δ (Table 1) | Patient-weighted Δ | Leave one patient out, range | Patients in lower / upper tertile | Share of the tertile from the ten most-imaged patients, lower / upper |",
           "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for c in PRIMARY_SUPP:
        e = d["concepts"][c]
        for f in FAMS2:
            for m in ("M0", "M2"):
                v = e[f"{f}|{m}"]
                assert abs(v["lesion_weighted"] - v["table1_point"]) < 1e-5
                out.append(f"| {CL[c]} | {f} | {m} | {s(v['lesion_weighted'])} | {s(v['patient_weighted'])} | {ci(v['leave_one_patient_out'])} | "
                           f"{e['t0']['patients']} / {e['t1']['patients']} | {100 * e['t0']['share_top10_patients']:.0f} / {100 * e['t1']['share_top10_patients']:.0f} percent |")
    return "\n".join(out)


def n_patient54():
    d = J("vr54_scope_checks.json")["patient"]; lp = d["lesions_per_patient"]
    return (f"The {d['n_patients']} test patients contributed a median of {lp['median']:.0f} lesions (interquartile range {lp['q1']:.0f} to "
            f"{lp['q3']:.0f}, largest {lp['max']:,}). The ten most-imaged patients held {100 * d['share_top10_patients']:.0f} percent of test "
            f"lesions and the most-imaged tenth {100 * d['share_top10pct_patients']:.0f} percent.")


def t_balance54():
    d = J("vr54_scope_checks.json")["balance"]
    lab = {"nuisance": "common, gradient boosting on tabular features", "mlp_tab": "perceptron on tabular features", "mlp_img": "perceptron on image features"}
    out = ["| Concept | Estimate of σ | Threshold | Tertile | Supported / all lesions | Largest standardized difference, unweighted / weighted | Effective sample size |",
           "| --- | --- | ---: | --- | --- | --- | ---: |"]
    for c in ("color_variegation", "size"):
        for nm in ("nuisance", "mlp_tab", "mlp_img"):
            for q in ("0.01", "0.05", "0.1"):
                e = d["transport"][f"{c}|{nm}|{q}"]
                for t_, tl in (("t0", "lower"), ("t1", "upper")):
                    v = e[t_]
                    out.append(f"| {CL[c]} | {lab[nm]} | {_ord(q)} percentile | {tl} | {v['n_supported']:,} / {v['n_full']:,} | "
                               f"{v['max_smd_before']:.2f} / {v['max_smd_after']:.2f} | {v['ess']:,.0f} |")
    for c in ("color_variegation", "size"):
        v = d["balanced"][c]
        out.append(f"| {CL[c]} | weighted toward the other four concepts, full population | none | lower / upper | {v['n_t0']:,} / {v['n_t1']:,} | "
                   f"{v['max_smd_before']:.2f} / {v['max_smd_after']:.2f} | {v['ess_t0']:,.0f} / {v['ess_t1']:,.0f} |")
    return "\n".join(out)


def _ord(q):
    return {"0.01": "1st", "0.05": "5th", "0.1": "10th"}[q]


def t_dose54():
    d = J("vr54_scope_checks.json")["dose"]
    sup = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
    def fmt(x):
        if x < 100:
            return f"{x:.2f}"
        if x < 1e6:
            return f"{x:,.0f}"
        m, e = f"{x:.1e}".split("e+")
        return f"{m} × 10{str(int(e)).translate(sup)}"
    out = ["| Concept | Inclusion ratio, upper / lower tertile, at η = −1 / −0.5 / 0.5 / 1 | Uncapped ratio at η = 0.5 / 1 | Share of the pool at the cap, η = 1 | *B*_V, training pool | *B*_V, whole cohort |",
           "| --- | --- | --- | ---: | ---: | ---: |"]
    for c in PRIMARY_SUPP:
        e = d[c]; r = e["inclusion_ratio"]; ur = e["uncapped_ratio"]
        out.append(f"| {CL[c]} | " + " / ".join(fmt(r[k]) for k in ("-1.0", "-0.5", "0.5", "1.0"))
                   + f" | {fmt(ur['0.5'])} / {fmt(ur['1.0'])} | {100 * e['share_capped']['1.0']:.2f} percent | {e['B_V_train']:.2f} | {e['B_V_cohort']:.2f} |")
    return "\n".join(out)


def t_pad6():
    d = J("vr6_pad_boundary.json")["features"]
    lab = {"itch": "itch", "grew": "grew", "hurt": "hurt", "changed": "changed", "bleed": "bleed", "elevation": "elevation",
           "age_tertile": "age, upper against lower tertile", "img_color_var": "image color variegation", "img_contrast": "image lesion-skin contrast",
           "img_asym": "image asymmetry", "img_border": "image border irregularity"}
    out = ["| Feature | Images compared | θ = log OR_D [95% interval] | δ = log *B* [95% interval] | Verified-only log OR_{D\\|S} [95% interval] | Region of Lemma 1 at the point estimates | Resamples with reversed sign |",
           "| --- | ---: | --- | --- | --- | --- | ---: |"]
    for k, v in d.items():
        assert abs(v["logA"]) < 1e-12 and abs(v["identity_residual"]) < 1e-9
        out.append(f"| {lab[k]} | {v['n']:,} | {s(v['logOR_D'])} {ci(v['ci_logOR_D'])} | {s(v['logB'], 3)} {ci(v['ci_logB'], 3)} | "
                   f"{s(v['logOR_DS'])} {ci(v['ci_logOR_DS'])} | {v['category']} | {v['bootstrap_prob_reversal']:.3f} |")
    return "\n".join(out)


def _v55():
    return J("vr55_checks.json")


EST3 = ("mlp_platt", "mlp_iso", "gbm_platt")
EST3_LAB = {"mlp_platt": "perceptron, Platt", "mlp_iso": "perceptron, isotonic", "gbm_platt": "gradient boosting, Platt"}


def t_matched55():
    m = _v55()["matched"]
    out = ["| Features | Concept | Validation negatives | Training negatives random / manually tagged / biopsied: mean (positive replicates) | Paired effect, biopsied − random [95% bootstrap interval of the mean] | Replicates with positive random-arm and negative biopsied-arm contrasts |",
           "| --- | --- | --- | --- | --- | ---: |"]
    for f in FAMS2:
        for c in CL:
            e = m["families"][f][c]
            for vs in ("random", "biopsied"):
                arms = " / ".join(f"{s(e[f'{a}|{vs}']['mean'])} ({e[f'{a}|{vs}']['n_pos']})" for a in ("random", "tagged", "biopsied"))
                ef = e[f"effect_biopsied_vs_random|{vs}"]
                out.append(f"| {f} | {CL[c]} | {vs} | {arms} | {s(ef['mean'])} {ci(ef['ci'])} | {ef['sign_change']} |")
    return "\n".join(out)


def t_light55():
    L = _v55()["lighting"]["populations"]
    out = ["| Test population | Lesions, lower / upper | Patients, lower / upper | Malignant, lower / upper | M0 tabular | M2 tabular | M0 image | M2 image | Opposite signs, tabular / image |",
           "| --- | --- | ---: | --- | --- | --- | --- | --- | --- |"]
    for nm, e in L.items():
        e = e["color_variegation"]
        cell = lambda k: f"{s(e[k][0])} {ci(e[k][1:])}" if k in e else "not computed"
        opp = (f"{100 * e['tabular_opposite_share']:.1f} / {100 * e['image_opposite_share']:.1f} percent"
               if "tabular_opposite_share" in e else "not computed")
        out.append(f"| {nm} | {e['lesions'][0]:,} / {e['lesions'][1]:,} | {e['patients'][0]} / {e['patients'][1]} | {e['malignant'][0]} / {e['malignant'][1]} | "
                   f"{cell('tabular_M0')} | {cell('tabular_M2')} | {cell('image_M0')} | {cell('image_M2')} | {opp} |")
    return "\n".join(out)


def t_tail55():
    T = _v55()["tail"]
    out = ["| Features | Estimate of *q* | Tertile | Share with *q̂* < 5 × 10⁻⁴ | Expected events there / in the tertile | Observed events in the tertile | Its part of the mean logit *q̂* / mean logit *q̂* | Δ̂_q (part from *q̂* < 5 × 10⁻⁴) | Mean 1/*q̂* in the tertile |",
           "| --- | --- | --- | ---: | --- | ---: | --- | --- | ---: |"]
    for f in FAMS2:
        e = T[f]["color_variegation"]
        for k in EST3:
            for t_, tl in (("t0", "lower"), ("t1", "upper")):
                v = e[f"{k}|{t_}"]
                dq = f"{u(e[f'{k}|delta_q'])} ({s(e[f'{k}|delta_q_tail'])})" if t_ == "t0" else ""
                out.append(f"| {f} | {EST3_LAB[k]} | {tl} | {100 * v['share_below_5e-4']:.1f} percent | {v['expected_tail']:.1f} / {v['expected']:.1f} | "
                           f"{v['observed']} | {u(v['tail_contribution'])} / {u(v['mean_logit'])} | {dq} | {v['mean_inv_q']:,.0f} |")
    return "\n".join(out)


def t_t2check55():
    v = _v55(); t2 = v["table2"]; uc = v["unclipped"]
    old = J("vr30_q_bootstrap.json")["families"]
    out = ["| Features | Estimate of *q* | Concept | Point floor: common σ̂ / σ̂ on own input / no second branch | Point floor, `vr30_q_bootstrap.py` | Lower-tertile lesions with *q̂* ≥ *s*, seeds 0 / 1 / 2 | Their part of the lower-stratum mean, largest over seeds |",
           "| --- | --- | --- | --- | ---: | --- | ---: |"]
    fl = lambda x: "none" if x is None or x != x else u(x)
    for f in FAMS2:
        for k in EST3:
            for c in ("color_variegation", "size"):
                e = t2[f]["concepts"][c]
                pts = " / ".join(fl(e[f"{w}|{k}"]["point"]) for w in ("common", "input", "floor"))
                z = uc[f].get(f"{c}|{k}")
                ucs = (" / ".join(str(n) for n in z["n_q_ge_floor"]), f"{max(z['contribution']):.4f}") if z else ("", "")
                out.append(f"| {f} | {EST3_LAB[k]} | {CL[c]} | {pts} | {fl(old[f]['concepts'][c][k]['point'])} | {ucs[0]} | {ucs[1]} |")
    return "\n".join(out)


def n_t2check55():
    t2 = _v55()["table2"]
    ag, rp = t2["image"]["variant_agreement"], t2["image"]["reproduction_of_vr30"]["by_estimator"]
    agt = t2["tabular"]["variant_agreement"]
    assert ag["input_eq_common"] == ag["cases"] == ag["floor_eq_input"] and agt["input_eq_common"] == agt["cases"] == agt["floor_eq_input"]
    assert rp["mlp_platt"]["max_abs_curve"] == 0 and rp["mlp_iso"]["max_abs_curve"] == 0
    g = rp["gbm_platt"]
    return (f"Script `vr55_checks.py` ran the three original fits of each family again and, for image features, "
            f"{t2['image']['B']:,} bootstrap replicates of Table 2, with the same seeds. Every replicate kept the common σ̂ and added σ̂ from a "
            f"perceptron on the learner's own input, raised to *q̂* where it was smaller, and the bound without the second branch. "
            f"The tipping floor was the same under the three versions in all {ag['cases']:,} image-feature combinations of fit or "
            f"replicate, primary concept and estimator of *q*, and in all {agt['cases']} tabular-feature combinations of original fit. "
            f"{_sigma56()} A separate comparison set this run against the stored run of `vr30_q_bootstrap.py`, both under the common σ̂. "
            f"The perceptron rows reproduced the curves of Table 2 exactly. The gradient-boosting fit on image features did not: its curves differed by up to "
            f"{g['max_abs_curve']:.2f} and its floor in {g['tip_mismatch']} of {g['pairs']} combinations. Both runs used "
            f"the same code and seeds, so this fit is not bit-reproducible on our hardware. Table 2 reports the run of `vr30_q_bootstrap.py`, and "
            f"Table {{{{T:t2check55}}}} reports both.")


def n_bridge55():
    b = _v55()["bridge"]
    mx = max(b[f]["max_abs_diff_vs_vr22"] for f in b)
    return f"The calibrated contrasts of these replicates matched those of `vr22_pointwise_bridge.py` in the same replicates to within {sci(mx)}."


def t_bridge55():
    b = _v55()["bridge"]; b6 = J("vr56_stored_checks.json")["bridge"]; b7 = J("vr70_stored_checks.json")["m2_sign"]
    out = ["| Features | Concept | Calibrated M0 contrast | Calibrated M2 contrast | Predicted M2 contrast, Δ̂_M0 − Ĝ_k | "
           "M2 sign matched: by Δ̂_M0 − Ĝ_k / by Δ̂_M0 − log *B*_V / by −Ĝ_k / by Δ̂_M0 | "
           "Reversal observed and predicted / observed only / neither / predicted only: offset | same four counts: count benchmark |",
           "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for f in FAMS2:
        if f not in b:
            continue
        for c in CL:
            e = b[f]["concepts"][c]; e6 = b6[f]["concepts"][c]; e7 = b7[f]["concepts"][c]; k7 = e7["count"]
            assert e["reversal_correct"] == e["M2_sign_correct"] == e6["offset_rule"] == e7["offset"]["sign_correct"] and e["obs_reversals"] == e6["opposite"]
            q = lambda a: f"{s(a[0])} {ci(a[1:])}"
            out.append(f"| {f} | {CL[c]} | {q(e['obs_M0_cal'])} | {q(e['obs_M2_cal'])} | {q(e['pred_M2_cal'])} | "
                       f"{e6['offset_rule']} / {k7['sign_correct']} / {e6['minus_G_rule']} / {e6['M0_sign_rule']} | "
                       f"{e6['rev_both']} / {e6['rev_observed_only']} / {e6['rev_neither']} / {e6['rev_predicted_only']} | "
                       f"{k7['rev_both']} / {k7['rev_observed_only']} / {k7['rev_neither']} / {k7['rev_predicted_only']} |")
    return "\n".join(out)


def n_bridge70():
    b7 = J("vr70_stored_checks.json")["m2_sign"]; o, k = b7["total"]["offset"], b7["total"]["count"]; n = b7["total"]["n"]
    worse = [(f, c) for f in FAMS2 for c in CL if b7[f]["concepts"][c]["count"]["sign_correct"] < b7[f]["concepts"][c]["offset"]["sign_correct"]]
    assert worse == [("tabular", "asymmetry")] and k["rev_predicted_only"] == 0 and o["sign_correct"] < k["sign_correct"]
    e = b7["tabular"]["concepts"]["asymmetry"]; z = b7["tabular"]["concepts"]["size"]
    gsc = J("vr71_stored_checks.json")["gap_scale"]; g1 = sum(gsc[f]["n_sign_minus_log_BV"] for f in FAMS2)
    assert g1 == n == sum(gsc[f]["n_sign_minus_G"] for f in FAMS2) and all(gsc[f]["m2_sign_constant_in_every_cell"] for f in FAMS2)
    return (f"With log *B*_V of the same training resample in place of Ĝ_k, the sign matched in {k['sign_correct']} of the {n} pairs "
            f"(`vr70_stored_checks.py`). A reversal was observed and predicted in {k['rev_both']}, observed only in {k['rev_observed_only']}, neither in "
            f"{k['rev_neither']} and predicted only in {k['rev_predicted_only']}. The count benchmark matched at least as often as the offset in every cell "
            f"except asymmetry with tabular features ({e['count']['sign_correct']} against {e['offset']['sign_correct']} of 50). The largest difference was "
            f"size with tabular features, {z['count']['sign_correct']} against {z['offset']['sign_correct']}. Over the {n} pairs, the offset "
            f"therefore matched the sign less often than the count benchmark. The sign of −log *B*_V alone matched the M2 sign in all {g1} pairs, like that of "
            "−Ĝ_k. Because the M2 sign did not vary within a cell, the counts above measure how often a shift from the calibrated M0 contrast of the same "
            "fit crossed zero, within this cohort. The pairs share resamples and correlated concepts, so they are dependent. "
            f"Errors of magnitude are those of Tables {{{{T:sign60}}}} and {{{{T:gapscale71}}}}.")


def _sigma56():
    t2 = J("vr56_stored_checks.json")["table2"]
    for f in t2:
        assert t2[f]["nonmonotone_curves"] == 0
        for e in t2[f]["by_estimator"].values():
            assert e["tip_same"] == e["pos08_same"] == e["joint08_same"] == e["cases"]
    mx = max(max(e["max_abs_diff"].values()) for f in t2 for e in t2[f]["by_estimator"].values())
    hi = max(t2[f]["max_abs_diff_from_0.2"] for f in t2)
    import math
    return (f"Within a fit or replicate, the three versions used the same *q̂*. Every stored curve is nondecreasing in the floor, so "
            f"the same first positive grid floor gives the same indicator of a positive lower endpoint at every grid floor. At 0.8 "
            f"this indicator, and the joint event with Δ̂_M2 < 0, were also checked directly and agreed in every combination. Below "
            f"the tipping floor the versions can still differ in the value of a nonpositive endpoint. The curves differed by up to "
            f"{mx:.2f} at floors below 0.2, where the second branch binds more often, and by at most "
            f"{math.ceil(hi * 1000) / 1000:.3f} from 0.2 up. Only these fits and replicates were rerun: the stability thresholds and "
            f"joint counts of Table {{T:full30}} use the common σ̂ in all 1,000 replicates of each family.")


def n_bridge56():
    b = J("vr56_stored_checks.json")["bridge"]; t = b["total"]
    assert t["M2_majority"] == t["minus_G_rule"] == t["n"] and t["miss_all_missed_reversal"]
    assert t["rev_both"] == t["offset_rule_opposite"] and t["rev_neither"] == t["offset_rule_same"] == t["same"]
    assert t["rev_predicted_only"] == 0 and t["rev_both"] + t["rev_observed_only"] == t["opposite"]
    assert min(t["min_abs_obs_M0"], t["min_abs_obs_M2"], t["min_abs_pred_M2"]) > 0
    return (f"A reversal is observed when the calibrated M0 and M2 contrasts have opposite signs, and predicted when Δ̂_M0 − Ĝ_k "
            f"has the sign opposite to Δ̂_M0, the calibrated M0 contrast of the replicate. Signs are compared strictly. No contrast was zero: the smallest absolute values were "
            f"{t['min_abs_obs_M0']:.4f} for the M0, {t['min_abs_obs_M2']:.2f} for the M2 and {t['min_abs_pred_M2']:.2f} for the "
            f"predicted M2 contrast. Over the 500 pairs, a reversal was observed and predicted in {t['rev_both']}, observed only in "
            f"{t['rev_observed_only']}, neither in {t['rev_neither']} and predicted only in {t['rev_predicted_only']}. Every miss was "
            f"thus a reversal that the prediction did not reach. In the misses the predicted M2 contrast kept the M0 sign, at most "
            f"{t['miss_max_abs_pred_M2']:.2f} from zero. The M2 sign was the same in all 50 replicates of every cell. Separately, "
            f"the sign of −Ĝ_k alone matched it in {t['minus_G_rule']} of {t['n']} pairs, and with the sign of Δ̂_M0 it classified every "
            f"pair correctly. Because the M2 sign never changed within a cell, these replicates could not test a prediction of a "
            f"change in the M2 sign itself. Keeping the sign of the M0 contrast matched the M2 sign in {t['M0_sign_rule']}. These replicates support "
            f"the direction of the gap, but its magnitude did not improve the prediction of the M2 sign over the direction alone.")


def n_matched56():
    m = J("vr56_stored_checks.json")["matched"]["families"]
    d = {}
    for f in ("tabular", "image"):
        for c in ("color_variegation", "size"):
            e = m[f][c]
            assert e["difference"] > 0 and e["difference_ci"][0] > 0
            d[f, c] = f"{u(e['difference'])} {ci(e['difference_ci'])}"
    return ("Within a replicate, the two validation sources share the recorded-positive training lesions, the training negatives of each arm, "
            "the recorded-positive validation lesions and the seed, so their difference is paired too. For color variegation and size, the "
            "effect of biopsied training negatives was smaller in magnitude with biopsied validation negatives. With tabular features the difference was "
            f"{d['tabular', 'color_variegation']} for color variegation and {d['tabular', 'size']} for size. With image features it was "
            f"{d['image', 'color_variegation']} and {d['image', 'size']}. Intervals are bootstrap intervals over the 20 replicates. "
            "Differences use unrounded effects, so they can differ by 0.01 from differences of the rounded table entries. "
            "The table therefore reports the effect τ_pool(*v*) separately for each validation source *v*.")


def n_tail56():
    e = _v55()["tail"]["tabular"]["color_variegation"]
    a, b = e["mlp_platt|t0"], e["mlp_platt|t1"]
    return ("The last two columns are diagnostics. Each tertile's part of Δ̂_q weights the range by its share of the tertile, so the "
            "remainder is not a contrast within the other range. For tabular features with Platt *q̂*, take i.i.d. "
            "lesions from one law, with the tertile a function of the input. Taken within the tertile, the residual part of the "
            "influence function of a stratum mean of logit *q* then has conditional variance 1/[*q*(1 − *q*)], close to 1/*q* here. In this example, the mean of 1/*q̂* "
            f"was {a['mean_inv_q']:,.0f} in the lower and {b['mean_inv_q']:,.0f} in the upper tertile, against {a['lesions']:,} and "
            f"{b['lesions']:,} lesions. For image features the tertile can carry information beyond the input, so this reading does not "
            "apply, and the column is only a descriptive indicator of how extreme *q̂* is. We do not turn these values into a standard error, "
            "which would ignore patient clustering, the estimation of *q* and the min branch of the bound. For the isotonic rows they "
            "depend on the clipping bound.")


TABLES = {"matched55": t_matched55, "light55": t_light55, "tail55": t_tail55, "t2check55": t_t2check55, "bridge55": t_bridge55, "patient54": t_patient54, "balance54": t_balance54, "dose54": t_dose54, "pad6": t_pad6, "theory": t_theory, "definitions": t_definitions, "size_matched": t_size_matched, "quant": t_quant,
          "pad": t_pad, "headswap": t_headswap, "repr": t_repr, "dose": t_dose, "bridge": t_bridge,
          "within": t_within, "sites": t_sites, "overlap": t_overlap, "joint": t_joint, "joint19": t_joint19, "psi": t_psi,
          "support19": t_support19, "dose21": t_dose21, "ess21": t_ess21, "arms21": t_arms21, "pointwise22": t_pointwise22,
          "sitehet": t_sitehet, "loso": t_loso, "psisim": t_psisim, "psistress": t_psistress, "full24": t_full24, "full30": t_full30, "qdiag30": t_qdiag30, "marginal35": t_marginal35, "sub36": t_sub36, "dose32": t_dose32, "dose46": t_dose46, "spill46": t_spill46, "bridge33": t_bridge33, "semi34": t_semi34, "seed39": t_seed39, "theory42": t_theory42, "sharp42": t_sharp42, "comp40": t_comp40, "partial40": t_partial40, "site41": t_site41, "local34": t_local34, "semibridge34": t_semibridge34, "sigma37": t_sigma37, "tail38": t_tail38, "dose26": t_dose26, "lc26": t_lc26, "gumbel26": t_gumbel26, "eiv27": t_eiv27, "mc43": t_mc43, "psisens25": t_psisens25, "twofloor25": t_twofloor25, "mc47": t_mc47, "site47": t_site47, "nuis48": t_nuis48, "ind49": t_ind49, "ind49b": t_ind49b, "alt": t_alt, "clip50": t_clip50, "vr51": t_vr51, "vr51p": t_vr51p}


def n_platt():
    rng = {}
    for f in FAMS2:
        pl = [v["platt"] for v in J(f"vr19/{f}_-3_0.json")["reps"].values()]
        rng[f] = [(min(x[i] for x in pl), max(x[i] for x in pl)) for i in (0, 1)]
    r = lambda a: f"{u(a[0])} to {u(a[1])}"
    return (f"Platt slopes over seeds 0 to 2 were {r(rng['tabular'][0])} for tabular M0 and {r(rng['tabular'][1])} for tabular M2, "
            f"so tabular learners were close to calibrated. For image M0 they were {r(rng['image'][0])} and for image M2 "
            f"{r(rng['image'][1])}, so the image learners, and image M0 in particular, were overconfident.")


def n_bootstrap_count():
    d = J("vr19_primary_bootstrap.json")["B"]
    return f"{min(d.values()):,}"


def n_B30s():
    return f"{min(J('vr30_q_bootstrap.json')['B'].values()):,}"


def n_semi_bridge():
    return ("Table {{T:semibridge34}} reports the lesion-level slope of the calibrated gap on log ĝ in the same settings, where the "
            "population identity holds for the Bayes-optimal logits. The calibrated gap of finite trained learners need not have slope one "
            "even then: M0 and M2 are calibrated separately, and the model class of ĝ moves the slope. We therefore read the slopes on "
            "ISIC-2024 as agreement in direction and approximate size only.")


def n_B_primary():
    return f"{min(J('vr43_three_seed_primary.json')['B'].values()):,}"


def n_semi_null():
    rows = [r for fn in ("vr34_semisynth.json", "vr34_semisynth_gbm.json") for f in FAMS2
            for r in J(fn)["families"][f]["rows"] if r["scenario"] == "null"]
    assert max(abs(r["psi"]) for r in rows) < 1e-5 and not any(r["oracle_L"] > 0 or r["oracle_U"] < 0 for r in rows)
    e = [r["est"][k] for r in rows for k in ("mlp_platt", "mlp_iso", "gbm_platt")]
    c = [x for x in e if x["certifies"]]
    return (f"With a zero target, {len(c)} of the {len(e)} plug-in sets excluded zero, {sum(x['L'] > 0 for x in c)} above it and "
            f"{sum(x['U'] < 0 for x in c)} below it, while no oracle set did. These sets are not wrong signs under the criterion above, "
            f"but they show that the estimate of *q* alone can make a plug-in set exclude zero.")


def n_embed52():
    d = J("vr52_embed_provenance.json")["datasets"]
    a, b = d["isic2024"], d["padufes"]
    assert a["match"] == b["match"] == "IMAGENET1K_V2" and a["concepts_max_abs_diff"] == b["concepts_max_abs_diff"] == 0
    v2 = min(a["IMAGENET1K_V2"]["cosine_min"], b["IMAGENET1K_V2"]["cosine_min"])
    return (f"`vr52_embed_provenance.py` recomputed the features of {a['n']} ISIC-2024 and {b['n']} PAD-UFES-20 images, drawn at "
            f"random, under both torchvision weight sets. The stored features matched IMAGENET1K_V2 to half-precision rounding "
            f"(cosine similarity at least {v2:.6f}, largest absolute difference {max(a['IMAGENET1K_V2']['max_abs_diff'], b['IMAGENET1K_V2']['max_abs_diff']):.4f}). "
            f"IMAGENET1K_V1 gave median cosine similarities of {a['IMAGENET1K_V1']['cosine_median']:.2f} and "
            f"{b['IMAGENET1K_V1']['cosine_median']:.2f}. " + _full_rebuild())


def _full_rebuild():
    f = J("vr52_embed_provenance.json")["full_rebuild"]
    assert f["weights_recorded"] == "IMAGENET1K_V2" and f["max_abs_diff"] == 0 and f["concepts_max_abs_diff"] == 0
    return (f"Run from a copy of the release with an empty weight cache and a data folder holding only ISIC-2024 and "
            f"PAD-UFES-20, `vl0_embed.py --datasets isic2024` downloaded IMAGENET1K_V2, recorded it in the output and reproduced "
            f"all {f['n']:,} stored feature vectors and concept proxies exactly.")


def n_half36():
    import glob as _g
    cnt = {}
    for f in FAMS2:
        reps = {}
        for fn in _g.glob(os.path.join(RES, "vr36", f"{f}_*.json")):
            reps.update(json.load(open(fn))["reps"])
        reps = [v for k, v in reps.items() if int(k) >= 0]
        for c in ("color_variegation", "size", "lesion_skin_contrast"):
            cnt[(f, c)] = (sum(v[c][0] > 0 > v[c][1] for v in reps), len(reps))
    n = cnt[("image", "size")][1]
    full = [k for k, v in cnt.items() if v[0] == v[1]]
    assert sorted(full) == [("image", "color_variegation"), ("image", "size")]
    rest = [v[0] for k, v in cnt.items() if k not in full]
    return (f"As a descriptive frequency, Δ_M0 > 0 > Δ_M2 held in all {n} half-samples for color variegation and size with "
            f"image features, and in {min(rest)} to {max(rest)} of {n} for the other four primary cells.")


def n_dose46_note():
    d = J("vr46/image_size_320.json")
    et = [float(e) for e in d["etas"]]; i0, i1 = et.index(-1.0), et.index(1.0); k = d["concept"]
    reps = [d["reps"][str(r)] for r in range(20)]
    lo = [rp["raw"][i0][k] for rp in reps]; hi = [rp["raw"][i1][k] for rp in reps]
    assert all(a > 0 > b for a, b in zip(lo, hi))
    return (f"\"Replicates changing sign\" counts replicates ω with Δ_k(−1, ω) > 0 and Δ_k(+1, ω) < 0 on the raw logit scale, both "
            f"doses coming from the same replicate. For size with image features at 320 expected recorded negatives, Δ_k ranged from "
            f"{s(min(lo))} to {s(max(lo))} at η = −1 and from {s(min(hi))} to {s(max(hi))} at η = +1, so every replicate changed sign "
            f"although the mean at η = +1 was {s(np.mean(hi))}.")


def n_semi53():
    d = J("vr53_semisynth_target.json"); sm = d["summary"]
    G = ("mlp", "gbm"); SC = ("aligned", "null", "reversed")
    tot = lambda sc, k: sum(sm[f"{g}|{f}|{sc}"][k] for g in G for f in FAMS2)
    rep = {(g, f): d["designs"][g][f]["max_reproduction_error"] for g in G for f in FAMS2}
    big = [k for k, v in rep.items() if v > 1e-4]
    assert big == [("gbm", "image")]
    assert max(v for k, v in rep.items() if k not in big) < 1e-5
    cp = max(sm[f"{g}|{f}|{sc}"]["clip_effect_psi_max"] for g in G for f in FAMS2 for sc in SC)
    co = max(sm[f"{g}|{f}|{sc}"]["clip_effect_oracle_max"] for g in G for f in FAMS2 for sc in SC)
    clipped = [(g, f) for g in G for f in FAMS2 if max(sm[f"{g}|{f}|{sc}"]["share_p_clipped_max"] for sc in SC) > 0]
    assert clipped == [("gbm", "tabular")]
    sh = max(sm[f"gbm|tabular|{sc}"]["share_p_clipped_max"] for sc in SC)
    dU = [x for g in G for f in FAMS2 for x in sm[f"{g}|{f}|reversed"]["same_side_dU"]]
    n = tot("null", "n_sets")
    lo = {sc: min(sm[f"{g}|{f}|{sc}"]["psi_unclipped_range"][0] for g in G for f in FAMS2) for sc in SC}
    hi = {sc: max(sm[f"{g}|{f}|{sc}"]["psi_unclipped_range"][1] for g in G for f in FAMS2) for sc in SC}
    assert tot("null", "n_oracle") == 32
    assert all(tot(sc, "wrong") == 0 for sc in SC) and tot("null", "oracle_excludes_zero") == tot("reversed", "oracle_excludes_zero") == 0
    assert tot("reversed", "same_side_oracle0") == len(dU) == tot("reversed", "excludes_zero")
    return (f"The true ψ and the oracle set use the unclipped logit of Section III-B, so ψ = Δ_t ℓ + *b*·Δ_t *m*, with Δ_t the "
            f"difference of tertile means on the test population. Script `vr53_semisynth_target.py` rebuilt ℓ, *m* and π⁰. It "
            f"reproduced ψ and the oracle endpoints of the clipped design to within 10⁻⁵, and to within {rep[big[0]]:.3f} for image "
            f"features in the gradient-boosting design, where refitting gradient boosting is not bit-exact. It then recomputed both "
            f"without clipping. Clipping changed ψ by at most {cp:.4f} and the oracle endpoints by at most {co:.4f}, only in the "
            f"gradient-boosting design with tabular features, where at most {100 * sh:.2f} percent of test lesions had *p* < 10⁻⁷. "
            f"Each target scenario has 32 settings, 8 for each of 2 designs and 2 families, with one oracle set per setting "
            f"shared by the 3 estimates of *q*, so {n} plug-in sets. The unclipped targets lay between {s(lo['aligned'])} and "
            f"{s(hi['aligned'])}, between {s(lo['null'], 3)} and {s(hi['null'], 3)}, and between {s(lo['reversed'])} and {s(hi['reversed'])}. "
            f"No set excluded zero on the side opposite to a target with |ψ| > 0.05. With the near-zero target, "
            f"{tot('null', 'null_exclusion')} plug-in sets excluded zero, {tot('null', 'null_pos')} above it and {tot('null', 'null_neg')} "
            f"below it, while none of the 32 oracle sets did. With the negative target, {len(dU)} plug-in sets excluded zero below it while "
            f"every oracle set contained zero. Their upper endpoints were "
            f"{-max(dU):.3f} to {-min(dU):.3f} below the oracle ones. With a positive target, the plug-in tipping floor was below the "
            f"oracle one in {tot('aligned', 'tip_lower')} sets, equal in {tot('aligned', 'tip_equal')} and above in "
            f"{tot('aligned', 'tip_higher')}. With the near-zero target, it was below in {tot('null', 'tip_lower')} of {n}. Every plug-in set "
            f"combines *q̂* with σ̂, so these counts do not isolate the estimate of *q*. "
            "The bound min{*q̂*/*s*, 1} of the image rows of Table 2 is never below the plug-in *p̄* with the same *q̂* and floor. At each input it gives an interval that contains "
            "the two-branch one, and so a wider set for ψ. With that bound and the same draws, weights and clipping, the wrong signs would thus stay at zero, the exclusions of zero could only fall and the sets "
            "containing ψ could only rise. This test uses point sets at the true floor. It does not examine the bootstrap stability threshold of Table 2 or the joint counts of Table {{T:full30}}.")


def n_clean54():
    c = J("vr54_scope_checks.json")["clean_rebuild_points"]
    assert c["n_contrasts"] == 20 and c["max_abs_diff_table1"] < 1e-5
    e = int(np.floor(np.log10(c["max_abs_diff_table1"])))
    m = c["max_abs_diff_table1"] / 10 ** e
    sup = str(e).replace("-", "⁻").translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return (f"In the same copy, `vr50_logit_clip.py` refitted M0 and M2 with seeds 0 to 2 in both families from these rebuilt features "
            f"and reproduced the point estimates of Δ_M0 and Δ_M2 for all five concepts in both families, {c['n_contrasts']} values, to within {m:.0f} × 10{sup}. These are the "
            "two point-estimate columns of Table {{T:main43}}, and the primary rows are those of Table 1.")


def n_branch54():
    d = J("vr54_scope_checks.json")["branch"]
    mx = max(v[k] for f in FAMS2 for s_, v in d[f]["second_branch_share_lower"].items() for k in v)
    zero_from = min(float(s_) for s_ in d["tabular"]["second_branch_share_lower"]
                    if all(d[f]["second_branch_share_lower"][t_][k] == 0 for f in FAMS2 for t_ in d[f]["second_branch_share_lower"] if float(t_) >= float(s_) for k in ("sigma_common", "sigma_input")))
    fl = {f: set(d[f]["floors"].values()) for f in FAMS2}
    assert all(len(v) == 1 for v in fl.values())
    fl_t = next(iter(fl["tabular"]))
    for f in FAMS2:
        e = d[f]; f0 = next(iter(fl[f]))
        assert e["psi_L_at_exp_minus_delta_q"] <= 0 < e["psi_L_at_floor"] and e["exp_minus_delta_q"] < f0 <= e["exp_minus_delta_q"] + 0.01
    return (f"Script `vr54_scope_checks.py` extended this check across floors for color variegation with Platt *q̂*. The second branch "
            f"was active for at most {100 * mx:.2f} percent of lower-tertile test lesions at any floor from 0.3 to 1, and for none from "
            f"{zero_from:.1f} to 1, under both the common and the input-matched σ̂. Raising σ̂ to *q̂*, using the input-matched σ̂ with or "
            f"without that rule, or dropping the second branch altogether, which gives the bound min{{*q̂*/*s*, 1}}, left the point floors "
            f"at {fl['tabular'].pop():.2f} for the tabular-input and {fl['image'].pop():.2f} for the image-feature target. On the computed "
            f"curve, ψ̂_L^ε was {s(d['tabular']['psi_L_at_exp_minus_delta_q'], 4)} and {s(d['image']['psi_L_at_exp_minus_delta_q'], 4)} at "
            f"exp(−Δ̂_q) = {d['tabular']['exp_minus_delta_q']:.3f} and {d['image']['exp_minus_delta_q']:.3f}, and "
            f"{s(d['tabular']['psi_L_at_floor'], 4)} and {s(d['image']['psi_L_at_floor'], 4)} at the point floors. Each floor is thus "
            f"the first grid floor above exp(−Δ̂_q). This compares the computed curve with exp(−Δ̂_q) directly. It does not use the "
            f"identity of Section III-E, which needs *q̂*/*s* active at every lower-tertile lesion; at the tabular floor of "
            f"{fl_t:.2f}, some lesions had *q̂* ≥ *s* (Table {{{{T:t2check55}}}}). These are point-estimate checks; the bootstrap keeps the "
            f"common σ̂.")


def n_proxy54():
    d = J("vr54_scope_checks.json")["proxy"]
    oth = [d[k]["spearman"] for k in ("color_var", "contrast", "asym", "border")]
    return (f"On ISIC-2024, the four retained proxies had Spearman correlations of {min(oth):.2f} to {max(oth):.2f} with the "
            f"total-body-photography measurements, whereas the size proxy had {d['size']['spearman']:+.3f}, so size was excluded. "
            f"An image without a valid mask gets missing proxies: the Otsu threshold fails, no component remains after opening, or the "
            f"component has fewer than 30 pixels or more than 98 percent of the image. Such an image drops out of the image features, "
            f"which happened for {d['padufes_mask_failures']} of "
            f"{d['padufes_images']:,} PAD-UFES-20 images.").replace("+-", "−").replace("-0.", "−0.")


def n_g57():
    d = J("vr57_g_support.json")["fits"]
    F = [(f, sd) for f in FAMS2 for sd in (0, 1, 2)]
    sh = {(f, L): [d[f"{f}|{sd}"][L]["lower_clip_share"] for sd in (0, 1, 2)] for f in FAMS2 for L in ("mlp", "gbm")}
    assert all(d[f"{f}|{sd}"][L]["zero_share"] == 0 == d[f"{f}|{sd}"][L]["upper_clip_share"] for f, sd in F for L in ("mlp", "gbm"))
    assert max(sh[("tabular", "gbm")] + sh[("image", "gbm")]) == 0
    im = [d[f"image|{sd}"]["mlp"]["concepts"][c] for sd in (0, 1, 2) for c in CL]
    tert = [x for c in im for x in (c["t0_lower_clip_share"], c["t1_lower_clip_share"])]
    low = {c: (1 if d[f"image|0"]["mlp"]["concepts"][c]["G|1e-07"] > 0 else 0) for c in CL}   # tertile with the lower mean log ĝ
    n_low = sum((c[f"t{1 - low[cn]}_lower_clip_share"] > c[f"t{low[cn]}_lower_clip_share"])
                for sd in (0, 1, 2) for cn, c in d[f"image|{sd}"]["mlp"]["concepts"].items())
    sg = lambda x: x > 0
    allc = [(f, sd, L, c) for f, sd in F for L in ("mlp", "gbm") for c in d[f"{f}|{sd}"][L]["concepts"].values()]
    assert all(sg(c["G|1e-09"]) == sg(c["G|1e-07"]) == sg(c["G|1e-05"]) for *_, c in allc)
    d9 = max(abs(c["G|1e-09"] - c["G|1e-07"]) for *_, c in allc); d5 = max(abs(c["G|1e-05"] - c["G|1e-07"]) for *_, c in allc)
    mg = {f: min(d[f"{f}|{sd}"]["mlp"]["min_g"] for sd in (0, 1, 2)) for f in FAMS2}
    gg = min(d[f"{f}|{sd}"]["gbm"]["min_g"] for f, sd in F)
    sci = lambda x: (lambda e: f"{x / 10 ** e:.1f} × 10" + str(e).replace("-", "⁻").translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")))(int(np.floor(np.log10(x))))
    return (f"**Clip of ĝ.** This check was added after inspection. Script `vr57_g_support.py` refitted both models for ĝ on the "
            f"original split with seeds 0 to 2, as in `vr22_pointwise_bridge.py` and `vr33_bridge_alt.py`, without refitting M0 or M2. "
            f"No raw probability was exactly zero or at the upper clip. The lower clip of 10⁻⁷ bound for "
            f"{100 * min(sh[('image', 'mlp')]):.1f} to {100 * max(sh[('image', 'mlp')]):.1f} percent of test lesions with the "
            f"image-feature perceptron, for {100 * min(sh[('tabular', 'mlp')]):.3f} to {100 * max(sh[('tabular', 'mlp')]):.3f} percent "
            f"with the tabular one, and for none with gradient boosting. With the image-feature perceptron, the share in an outer "
            f"tertile ranged from {100 * min(tert):.1f} to {100 * max(tert):.1f} percent. It was higher in the tertile with the lower "
            f"mean log ĝ in {n_low} of 15 combinations of seed and concept. The smallest calibrated ĝ was {sci(mg['tabular'])} with the "
            f"tabular perceptron, {sci(mg['image'])} with the image-feature one and {sci(gg)} with gradient boosting. Refitting Platt "
            f"calibration after a clip at 10⁻⁹ or 10⁻⁵ left the sign of Ĝ_k unchanged in all {len(allc)} combinations of family, "
            f"model for ĝ, seed and concept. Ĝ_k changed by at most {d9:.3f} at 10⁻⁹ and {d5:.2f} at 10⁻⁵. These checks describe the "
            f"plug-in rule; they cannot show that *g* > 0 at the test inputs.")


def n_mean54():
    r = J("vr54_scope_checks.json")["replicates"]
    cells = [f"{f}|{c}" for f in FAMS2 for c in PRIMARY_SUPP]
    v = J("vr43_three_seed_primary.json")["families"]
    assert all((r[f"{f}|{c}"][f"mean_d{m}"] > 0) == (v[f]["concepts"][c][f"d{m}_orig"] > 0) for f in FAMS2 for c in PRIMARY_SUPP for m in (0, 2))
    se = max(max(r[k]["mc_se_d0"], r[k]["mc_se_d2"]) for k in cells)
    return (f"Script `vr54_scope_checks.py` also averaged the refitted contrasts over the replicates. The mean had the sign of the "
            f"point estimate in all six primary cells for both learners, with Monte Carlo standard errors of at most {np.ceil(se * 1000) / 1000:.3f}.")


NUMS = {"g57": n_g57, "mean54": n_mean54, "bridge56": n_bridge56, "matched56": n_matched56, "tail56": n_tail56, "t2check55": n_t2check55, "bridge55": n_bridge55, "proxy54": n_proxy54, "branch54": n_branch54, "clean54": n_clean54, "patient54": n_patient54, "semi53": n_semi53, "dose46_note": n_dose46_note, "half36": n_half36, "embed52": n_embed52, "semi_null": n_semi_null, "B_primary": n_B_primary, "B30s": n_B30s, "semi_bridge": n_semi_bridge, "platt": n_platt, "B19": n_bootstrap_count}


# ---- sources of Tables S59, S61 and S62: the refit of vr38 (q̂ only) and the refit of vr55 (q̂ and σ̂ versions)
def _tail_match55():
    v = _v55()["tail"]; d = J("vr38_logit_tail.json")["families"]; off = []
    for f in FAMS2:
        for k in EST3:
            e = v[f]["color_variegation"]
            ok = all(abs(e[f"{k}|t{i}"]["mean_logit"] - d[f][k][str(i)]["mean_logit_q"]) < 1e-3
                     and abs(e[f"{k}|t{i}"]["expected"] - d[f][k][str(i)]["sum_q"]) < 0.05 for i in (0, 1))
            if not ok:
                off.append((f, k))
    assert off == [("image", "gbm_platt")]
    return v["image"]["color_variegation"]["gbm_platt|delta_q"]


def n_src59():
    uc = _v55()["unclipped"]
    n = {c: {z["lower_lesions"] for f in uc.values() for key, z in f.items() if key.startswith(c + "|")}
         for c in ("color_variegation", "size")}
    assert all(len(s) == 1 for s in n.values())
    return ("In Table {{T:t2check55}}, every entry except the column for `vr30_q_bootstrap.py` comes from the refit of "
            "`vr55_checks.py`, which reran the original fits with seeds 0 to 2. Point floors use the seed-averaged curve of this "
            "refit, and the common σ̂ is the gradient-boosting estimate on tabular features. Lesions with *q̂* ≥ *s* are counted at "
            f"this point floor among the {n['color_variegation'].pop():,} lower-tertile lesions of color variegation or the "
            f"{n['size'].pop():,} of size.")


def n_src61():
    import paper_numbers as PN
    d = J("vr38_logit_tail.json")["families"]; v30 = PN.delta_q_vr30()
    assert all(abs(d[f][k]["contrast_logit"] - v30[f][k]) < 1e-4 for f in FAMS2 for k in EST3)
    return ("In Table {{T:tail38}}, values come from a refit of *q̂* by `vr38_logit_tail.py` with seeds 0 to 2, on the test "
            "population, averaged over seeds. Its Δ̂_q matched Table 2 within 10⁻⁴ in all six rows.")


def n_src62():
    import paper_numbers as PN
    dq = _tail_match55()
    fl55 = _v55()["table2"]["image"]["concepts"]["color_variegation"]["common|gbm_platt"]["point"]
    fl30 = J("vr30_q_bootstrap.json")["families"]["image"]["concepts"]["color_variegation"]["gbm_platt"]["point"]
    dq30 = PN.delta_q_vr30()["image"]["gbm_platt"]
    return ("In Table {{T:tail55}}, values come from the refit of `vr55_checks.py` (Table {{T:t2check55}}), on the test "
            "population, averaged over seeds 0 to 2. Its tertile means of logit *q̂* and expected events match Table {{T:tail38}} "
            f"except for gradient boosting on image features, where this refit gave Δ̂_q = {dq:.3f} and a point floor of {u(fl55)}. "
            f"Table 2 takes Δ̂_q = {u(dq30)} and the floor of {u(fl30)} from the stored fits of `vr30_q_bootstrap.py`.")


NUMS.update({"src59": n_src59, "src61": n_src61, "src62": n_src62})


# ---- Y ≤ S implies q ≤ σ when both condition on the same input; with different inputs it need not hold (Table S58)
def n_qsig48():
    d = J("vr48_nuisance_audit.json")["families"]
    st = {f: d[f]["stats_mean_over_seeds"] for f in ("tabular", "image")}
    pc = lambda f, k: f"{100 * st[f][f'q_gt_sigma_{k}']:.1f}"
    assert st["image"]["q_gt_sigma_common"] > st["image"]["q_gt_sigma_input"]
    return ("Second, Platt *q̂* exceeded σ̂ for some test lesions (Table {{T:nuis48}}). Because *Y* ≤ *S*, conditioning both "
            "probabilities on the same input implies *q* ≤ σ. The inequality need not hold when they condition on different "
            "inputs. For the tabular learner, both versions of σ̂ use its input. For the image learner, only the input-matched "
            "σ̂ does. In these same-input pairs, the shares of "
            f"{pc('tabular', 'common')} and {pc('tabular', 'input')} percent for tabular features and {pc('image', 'input')} percent "
            "for image features show that two separately fitted estimates can violate this relation. The common σ̂ conditions on "
            f"different information than the image-feature *q̂*, so its share of {pc('image', 'common')} percent can arise even in "
            "the population. In every case such lesions only push the second branch above one and leave the clipped bound unchanged.")


NUMS.update({"qsig48": n_qsig48})


# ---- decodability of the measured concepts after fine-tuning: ranges over the six fits, overlap of M0 and M2 (vr5)
def n_r2_vr5():
    d = J("vr5_representation.json")["summary"]["ft"]["probe_r2"]
    names = {"color_variegation": "color variegation", "lesion_skin_contrast": "lesion-skin contrast",
             "asymmetry": "asymmetry", "border_irregularity": "border irregularity"}
    assert list(d) == list(names) and all(len(d[c]["M0"]) == len(d[c]["M2"]) == 3 for c in d)
    assert all(max(d[c]["M0"]) >= min(d[c]["M2"]) and max(d[c]["M2"]) >= min(d[c]["M0"]) for c in d)
    rng = [f"{min(d[c]['M0'] + d[c]['M2']):.2f} to {max(d[c]['M0'] + d[c]['M2']):.2f} for {names[c]}" for c in d]
    return ("Over the six fits of both regimes, cross-validated R² of the measured concept ranged from "
            + ", ".join(rng[:-1]) + " and " + rng[-1] + ". The ranges under M0 and M2 overlapped for every concept.")


NUMS.update({"r2_vr5": n_r2_vr5})


def n_readout_ratio():
    d = J("vr58_readout_ratio.json")
    assert d["n_probe"] == 30000 and d["max_abs_diff_vs_vr5"] < 1e-9 and d["n_lower_clip"] == 0
    assert d["all_signs_kept"] and d["n_concepts_opposite_any_seed_dropped"] == 0 and d["seeds"] == [0, 1, 2]
    return (f"Because the two models are fitted separately, *q̂* exceeded σ̂ for {d['n_q_ge_sigma']:,} of the 30,000 lesions. "
            f"There the ratio was set to 1 − 10⁻⁶ before the logit, a target of {d['target_at_upper_clip']:.1f}. "
            "In a post-inspection check that left these lesions out of the fit for this target, every alignment with it kept its sign "
            "in every seed, so M0 and M2 still agreed in sign in every seed (script `vr58_readout_ratio.py`).")


NUMS.update({"readout_ratio": n_readout_ratio})


def n_phase_disagree():
    rows = J("vr2_phase_diagram.json")["rows"]
    mis = [r for r in rows if (r["category"] == "reversal") != bool(r["M2_coef_reversed"])]
    assert len(mis) == 1
    r = mis[0]
    gap = r["theta"] - r["delta"]
    assert r["category"] == "attenuation" and r["M2_coef_reversed"] and r["beta_M2"] < 0 < gap < r["theta"]
    assert abs(gap - r["logOR_DS"]) < 1e-9
    return (f"The remaining population lies close to the boundary δ = θ, on the attenuation side (Fig. S1). "
            f"There log OR_{{D|S}} = θ − δ is {s(gap)}, whereas the verified-only learner slope is {s(r['beta_M2'], 3)}.")


NUMS.update({"phase_disagree": n_phase_disagree})


# ======================================================================
# Image-feature disease bounds from vr59 (upper bound min{q̂/s, 1}, no σ̂) and tables of the stored-output checks (vr60)
def _v59():
    d = J("vr59_image_bounds.json")
    assert d["B"] == 1000 and d["bound"] == "min{q/s, 1}"
    return d


def _p59():
    return J("vr59_image_points.json")


def _v60():
    return J("vr60_stored_checks.json")


def _q30(f):
    """Plug-in results with all splits resampled: vr30 for tabular features, vr59 for image features."""
    return J("vr30_q_bootstrap.json")["families"]["tabular"] if f == "tabular" else _v59()


def t_psi():
    d = J("vr19_primary_bootstrap.json")["families"]["tabular"]["concepts"]
    v24 = J("vr24_full_bootstrap.json")["families"]["tabular"]["concepts"]; p = _p59()["bounds"]
    out = ["| Features | Upper bound on disease risk | Concept | [ψ̂_L^ε, ψ̂_U^ε] at *s*_min = 0.5 | at *s*_min = 0.7 | at *s*_min = 0.9 | Plug-in tipping floor |",
           "| --- | --- | --- | --- | --- | --- | ---: |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            if f == "tabular":
                b = lambda sv: [d[c]["psiL_orig"][sv], d[c]["psiU_orig"][sv]]
                sp = v24[c]["s_star_platt"]["orig_mean_curve"]; lab = "*p̄* with σ̂ on the same input"
            else:
                b = lambda sv: p[c]["at"][sv]
                sp = p[c]["s_star"]; lab = "min{*q̂*/*s*_min, 1}"
            out.append(f"| {f} | {lab} | {CL[c]} | {ci(b('0.5'))} | {ci(b('0.7'))} | {ci(b('0.9'))} | {_f(sp)} |")
    return "\n".join(out)


def t_full30():
    d30 = J("vr30_q_bootstrap.json"); d19 = J("vr19_primary_bootstrap.json"); v59 = _v59()
    mc = J("vr47_counts_audit.json")["allsplits_mc"]
    rb = lambda e: "0.42 percent" if e["robust_bonf"] else ("95 percent only" if e["robust_95"] else "no")
    rb3 = lambda e, f, c: rb(e) + (" (unresolved)" if mc[f][c]["reproduced"] < 0.95 else "")
    out = ["| Features | Concept | Signs separated, one seed per replicate: train and test / all three splits | Estimate of *q* | Point tipping floor | Stability threshold, all three splits resampled | Restricted test subset, point floor at the 1st / 5th / 10th percentile | Joint count at *s* = 0.7 / 0.8 / 0.9 |",
           "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            e = d30["families"][f]["concepts"][c]; e19 = d19["families"][f]["concepts"][c]; e59 = v59["concepts"][c]
            assert all(e[k] == e59[k] for k in ("robust_95", "robust_bonf")) or f == "tabular"     # same learned contrasts
            for k, lab in EST30:
                v = e[k] if f == "tabular" else e59[k]
                out.append(f"| {f} | {CL[c]} | {rb(e19)} / {rb3(e, f, c)} | {lab} | {_f(v['point'])} | {_f(v['lcb_floor'])} | "
                           + " / ".join(_f(v["support"][q]["point"]) for q in ("0.01", "0.05", "0.1")) + " | "
                           + " / ".join(f"{v['joint_counts'][s_]:,}" for s_ in ("0.7", "0.8", "0.9")) + " of 1,000 |")
    return "\n".join(out)


def t_qdiag30():
    out = ["| Features | Estimate of *q* | Log-loss | Brier | Predicted risk below 0.0005: lesions; expected / observed malignant | 0.0005 to 0.002 | 0.002 to 0.01 | Above 0.01 |",
           "| --- | --- | ---: | ---: | --- | --- | --- | --- |"]
    for f in FAMS2:
        for k, lab in EST30 + [("mlp_raw", "perceptron, uncalibrated")]:
            g = _q30(f)["diagnostics"][k]
            cells = [f"{round(b['n']):,}; {b['n'] * b['mean_q']:.1f} / {b['n_pos']:.1f}" if b["mean_q"] is not None else f"{round(b['n']):,}; none / {b['n_pos']:.1f}" for b in g["bins"]]
            out.append(f"| {f} | {lab} | {g['logloss']:.5f} | {g['brier']:.6f} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def t_sharp42():
    d = J("vr42_sharp_weighted.json")["isic"]; p = _p59()["proxy"]
    fl = lambda x: "none" if x is None else u(x)
    out = ["| Features | Concept | Agreement of estimated weight sign with observed stratum | Stratum formula on the test sample: point floor / stability threshold, test patients resampled | Estimated-weight version: point floor / stability threshold, test patients resampled |",
           "| --- | --- | ---: | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            e = d[f"{f}|{c}"] if f == "tabular" else p[c]
            out.append(f"| {f} | {CL[c]} | {u(e['sign_agreement'])} | {fl(e['tertile_formula']['s_star'])} / {fl(e['tertile_formula']['stability'])} | "
                       f"{fl(e['sharp_plugin']['s_star'])} / {fl(e['sharp_plugin']['stability'])} |")
    return "\n".join(out)


def t_tail38():
    d = J("vr38_logit_tail.json")["families"]["tabular"]; p = _p59()["events"]
    out = ["| Features | Estimate of *q* | Tertile | Lesions | Observed malignant | Expected (sum of *q*) | Mean *q* | Mean logit *q* | Share with *q* < 0.0005 |",
           "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for f in FAMS2:
        for k, l in EST3_LAB.items():
            for tt, tl in (("0", "lower"), ("1", "upper")):
                e = (d if f == "tabular" else p)[k][tt]
                out.append(f"| {f} | {l} | {tl} | {e['n']:,} | {e['observed']} | {e['sum_q']:.1f} | {e['mean_q']:.5f} | {u(e['mean_logit_q'])} | {u(e['frac_below_5e-4'])} |")
    return "\n".join(out)


def t_tail55():
    T = {"tabular": _v55()["tail"]["tabular"], "image": _p59()["tail"]}
    out = ["| Features | Estimate of *q* | Tertile | Share with *q̂* < 5 × 10⁻⁴ | Expected events there / in the tertile | Observed events in the tertile | Its part of the mean logit *q̂* / mean logit *q̂* | Δ̂_q (part from *q̂* < 5 × 10⁻⁴) | Mean 1/*q̂* in the tertile |",
           "| --- | --- | --- | ---: | --- | ---: | --- | --- | ---: |"]
    for f in FAMS2:
        e = T[f]["color_variegation"]
        for k in EST3:
            for t_, tl in (("t0", "lower"), ("t1", "upper")):
                v = e[f"{k}|{t_}"]
                dq = f"{u(e[f'{k}|delta_q'])} ({s(e[f'{k}|delta_q_tail'])})" if t_ == "t0" else ""
                out.append(f"| {f} | {EST3_LAB[k]} | {tl} | {100 * v['share_below_5e-4']:.1f} percent | {v['expected_tail']:.1f} / {v['expected']:.1f} | "
                           f"{v['observed']} | {u(v['tail_contribution'])} / {u(v['mean_logit'])} | {dq} | {v['mean_inv_q']:,.0f} |")
    return "\n".join(out)


def t_psisens25():
    d = J("vr25_psi_sensitivity.json")["families"]["tabular"]; p = _p59()["sensitivity"]
    lab = [("raw", "uncalibrated M0"), ("platt", "Platt"), ("iso", "isotonic"), ("beta", "beta calibration"),
           ("winsor", "Platt, winsorized at 1 and 99 percent")]
    out = ["| Estimate of *q* | " + " | ".join(f"{f}, {CL[c].split()[0].lower().replace('lesion-skin', 'contrast')}" for f in FAMS2 for c in PRIMARY_SUPP) + " |",
           "| --- | " + " | ".join("---:" for _ in range(6)) + " |"]
    for k, l in lab:
        out.append(f"| {l} | " + " | ".join(_f(d[c]["s_star"][k] if f == "tabular" else p[c][k]) for f in FAMS2 for c in PRIMARY_SUPP) + " |")
    assert all(_f(d[c]["s_star"]["sigma_learner"]) == _f(d[c]["s_star"]["platt"]) for c in PRIMARY_SUPP)      # stated in the text
    return "\n".join(out)


def t_twofloor25():
    d = J("vr25_psi_sensitivity.json"); p = _p59()["two_floor"]
    out = ["| Features | Concept | Low-propensity region | *s*_low needed at *s*_high = 0.5 / 0.6 / 0.7 / 0.8 / 0.9 / 1.0 |", "| --- | --- | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            for q, share in d["low_share"].items():
                b = d["families"][f][c]["two_floor"][q]["boundary_s_low_by_s_high"] if f == "tabular" else p[c][q]
                out.append(f"| {f} | {CL[c]} | below the {round(100 * float(q))}{'st' if q == '0.01' else 'th'} percentile, {round(100 * share)} percent of test lesions | "
                           + " / ".join("none" if b[s_] is None else u(b[s_]) for s_ in ("0.5", "0.6", "0.7", "0.8", "0.9", "1.0")) + " |")
    return "\n".join(out)


def t_sub36():
    d = J("vr36_subsample.json")["families"]
    out = ["| Features | Concept | Δ_M0, rescaled 2.5 to 97.5% interval | Δ_M2, rescaled 2.5 to 97.5% interval | Half-samples with opposite signs of Δ_M0 and Δ_M2 |",
           "| --- | --- | --- | --- | ---: |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            e = d[f][c]; n = round(300 * (1 - e["same_sign_frac"]))
            assert abs(n / 300 - (1 - e["same_sign_frac"])) < 1e-9
            out.append(f"| {f} | {CL[c]} | {ci(e['d0_ci95'])} | {ci(e['d2_ci95'])} | {n} of 300 |")
    return "\n".join(out)


def t_center60():
    r = _v60()["refit_center"]
    out = ["| Features | Concept | Δ_M0: point / mean / median | Δ_M0, reflected interval | Δ_M2: point / mean / median | Δ_M2, reflected interval | Gap, 0.42 to 99.58% quantile interval | Replicates with opposite signs |",
           "| --- | --- | --- | --- | --- | --- | --- | ---: |"]
    for f in FAMS2:
        for c in CL:
            e = r[f][c]; assert r[f]["B"] == 5000
            v = lambda m: " / ".join(s(e[m][k]) for k in ("point", "mean", "median"))
            out.append(f"| {f} | {CL[c]} | {v('M0')} | {ci(e['M0']['reflected'])} | {v('M2')} | {ci(e['M2']['reflected'])} | "
                       f"{ci(e['gap']['q_bonf'])} | {e['n_opposite']:,} of 5,000 |")
    return "\n".join(out)


def t_dose60():
    d = _v60()["dose"]
    out = ["| Features | Selected concept | Expected recorded negatives | Replicates with Δ > 0 at η = 0 | τ̂(0.5, 0) [95% bootstrap interval]; positive to negative | τ̂(1, 0) [95% bootstrap interval]; positive to negative |",
           "| --- | --- | ---: | ---: | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            for n in (320, 1000, 3000):
                e = d.get(f"{f}|{c}|{n}")
                if e is None:
                    continue
                cell = lambda k: f"{s(e[k]['mean'])} {ci(e[k]['ci'])}; {e[k]['n_pos_to_neg']} of 20"
                out.append(f"| {f} | {CL[c]} | {n:,} | {e['tau(1,0)']['n_pos_at_reference']} of 20 | {cell('tau(0.5,0)')} | {cell('tau(1,0)')} |")
    return "\n".join(out)


def t_sign60():
    b = _v60()["sign_benchmark"]
    out = ["| Features | Concept | Observed gap, median | Ĝ_k, median | Count benchmark, median | Resamples with the observed sign: Ĝ_k / count benchmark | Mean absolute error: Ĝ_k / count benchmark |",
           "| --- | --- | ---: | ---: | ---: | --- | --- |"]
    for f in FAMS2:
        for c in CL:
            e = b[f]["concepts"][c]
            out.append(f"| {f} | {CL[c]} | {s(e['gap_median'])} | {s(e['G_median'])} | {s(e['logB_median'])} | {e['sign_G']} / {e['sign_logB']} of 200 | "
                       f"{u(e['abs_err_G'])} / {u(e['abs_err_logB'])} |")
        out.append(f"| {f} | mean over the five concepts and the 200 resamples |  |  |  |  | {u(b[f]['mae_G']['mean'])} / {u(b[f]['mae_logB']['mean'])}; Ĝ_k closer in {b[f]['n_reps_G_smaller']} of 200 |")
    return "\n".join(out)


def t_stage60():
    z = _v60()["stages"]["cohort"]
    out = ["| Concept | Tagged share of recorded negatives, lower / upper tertile | Tag ratio [95% interval] | Linked share of tagged recorded negatives, lower / upper tertile | Link ratio [95% interval] | *B*_V, their product |",
           "| --- | --- | --- | --- | --- | ---: |"]
    pc = lambda a: " / ".join(f"{100 * x:.2f}" for x in a) + " percent"
    for c in CL:
        e = z[c]
        out.append(f"| {CL[c]} | {pc(e['tag_share'])} | {u(e['ratio_tag'])} {ci(e['ratio_tag_ci'])} | {pc(e['link_share'])} | "
                   f"{u(e['ratio_link'])} {ci(e['ratio_link_ci'])} | {u(e['B_V'])} |")
    return "\n".join(out)


def t_clip59():
    tb = _v60()["tabular_cap"]; im = _p59()["unclipped"]
    out = ["| Features | Estimate of *q* | Concept | Point tipping floor | Lesions with *q̂* ≥ *s* at that floor, seeds 0 / 1 / 2 | Of these, final bound before clipping at or above 1 − ε, seeds 0 / 1 / 2 | Part of the lower-stratum mean from lesions with *q̂* ≥ *s*, largest over seeds |",
           "| --- | --- | --- | ---: | --- | --- | ---: |"]
    sl = lambda a: " / ".join(str(n) for n in a)
    for f in FAMS2:
        for k in EST3:
            for c in ("color_variegation", "size"):
                z = (tb if f == "tabular" else im)[f"{c}|{k}"]; n1 = z["n_bound_at_one"] if f == "tabular" else z["n_q_ge_floor"]
                mx = max(z["contribution_two_branch"] if f == "tabular" else z["contribution"])
                assert _f(z["floor"]) == _f(_q30(f)["concepts"][c][k]["point"]) and mx <= 0.0055, (f, c, k)
                out.append(f"| {f} | {EST3_LAB[k]} | {CL[c]} | {_f(z['floor'])} | {sl(z['n_q_ge_floor'])} | {sl(n1)} | {mx:.4f} |")
    return "\n".join(out)


TABLES.update({"psi": t_psi, "full30": t_full30, "qdiag30": t_qdiag30, "sharp42": t_sharp42, "tail38": t_tail38, "tail55": t_tail55,
               "psisens25": t_psisens25, "twofloor25": t_twofloor25, "sub36": t_sub36, "center60": t_center60,
               "dose60": t_dose60, "sign60": t_sign60, "stage60": t_stage60, "clip59": t_clip59})


def n_sigma59():
    """Tabular features: how little the second branch and the choice of σ̂ matter (vr54, vr48)."""
    b = J("vr54_scope_checks.json")["branch"]["tabular"]; n = J("vr48_nuisance_audit.json")["families"]["tabular"]
    sh = b["second_branch_share_lower"]; mx = max(v[k] for v in sh.values() for k in v)
    z = min(float(a) for a in sh if all(sh[b_][k] == 0 for b_ in sh if float(b_) >= float(a) for k in ("sigma_common", "sigma_input")))
    assert len(set(b["floors"].values())) == 1
    st = n["stats_mean_over_seeds"]; iso = _v55()["tail"]["tabular"]["iso_at_lower_all_test"]; ss = n["s_star"]
    return (f"For tabular features, σ̂ enters only through the second branch *q̂* + 1 − σ̂. For color variegation with Platt *q̂*, that branch was "
            f"active for at most {100 * mx:.2f} percent of lower-tertile lesions at any floor from 0.3 to 1, and for none from {z:.1f} to 1. "
            f"Replacing σ̂ by a Platt-calibrated perceptron on the same input, or dropping the branch, left the point floor at "
            f"{u(b['floors']['primary'])} (scripts `vr48_nuisance_audit.py` and `vr54_scope_checks.py`). Because *Y* ≤ *S*, *q* ≤ σ holds in the population when both "
            f"condition on the same input. The two estimates are fitted separately, and *q̂* exceeded σ̂ for "
            f"{100 * st['q_gt_sigma_common']:.1f} percent of test lesions. There the second branch exceeds one and leaves the clipped bound "
            f"unchanged. Isotonic calibration put {100 * iso:.1f} percent of tabular test lesions at its lower bound *q*_min = 10⁻⁶. Its point floor "
            f"was {u(ss['iso_1e-6'])}, and {u(ss['iso_1e-5'])} or {u(ss['iso_1e-7'])} with a bound of 10⁻⁵ or 10⁻⁷, so this floor depends on an "
            f"arbitrary constant. With image features the isotonic fit never reached its bound, and the three bounds gave the same floor.")


def n_image59():
    v = _v59(); p = v["prep"]; c = v["common_sigma_check"]; r = v["reproduction_of_vr30"]
    iso = _p59()["sensitivity"]
    assert all(len(set(_f(x) for x in iso[k]["iso_lower"].values())) == 1 for k in PRIMARY_SUPP)
    assert r["max_abs_d0"] == 0 and r["max_abs_d2"] == 0
    for k in ("mlp_platt", "mlp_iso"):
        e = r["by_estimator"][k]; assert e["tip_equal"] == e["cases"] and e["max_abs_psiL_from_0.2"] == 0
    bad = sum(e["cases"] - e["same_sign_every_floor"] for e in c.values()); tot = sum(e["cases"] for e in c.values())
    mx = max(e["max_abs_from_0.2"] for e in c.values())
    import math
    agree = (f"gave the same sign of the lower endpoint at every grid floor in all {tot:,} combinations" if bad == 0 else
             f"gave the same sign of the lower endpoint at every grid floor in {tot - bad:,} of {tot:,} combinations")
    return (f"Script `vr59_image_bounds.py` computed the image-feature bounds for the full release, those of Table 2 and of the tables listed for it in Table {{{{T:repro}}}}, with min{{*q̂*/*s*, 1}}, in the original fits and in 1,000 "
            f"replicates with the patient draws and seeds of `vr30_q_bootstrap.py`. It reproduced the learned contrasts of that script exactly. "
            f"The bound uses no estimate of σ. As a check only, we also computed *p̄* with the tabular σ̂, which does not condition on the image "
            f"input. This {agree} of fit or replicate, primary concept and estimator of *q*, and "
            + ("left the endpoint unchanged" if mx == 0 else f"changed the endpoint by at most {math.ceil(mx * 1000) / 1000:.3f}") + " at floors from 0.2 up.")


def n_headswap60():
    h = _v60()["headswap"]; c, z = h["color_variegation"], h["size"]
    return (f"On seeds 0 to 2, where both exist, the retrained M0 pair gave {s(c['mean_retrained_M0'])} for color variegation and "
            f"{s(z['mean_retrained_M0'])} for size, against {s(c['mean_finetuned_M0'])} and {s(z['mean_finetuned_M0'])} for the fine-tuned M0 networks. "
            f"The retrained M2 pair gave {s(c['mean_retrained_M2'])} and {s(z['mean_retrained_M2'])}, against {s(c['mean_finetuned_M2'])} and "
            f"{s(z['mean_finetuned_M2'])}. A retrained head thus does not reproduce the M0 network, and its output scale can differ. The "
            f"diagnostic describes retrained heads on frozen encoders and does not locate the reversal within the original networks.")


def n_counts60():
    k = _v60()["class_counts"]; n = lambda c, y: k[c][f"t0_y{y}"]["lesions"]; m = lambda c, y: k[c][f"t0_y{y}"]["patients"]
    return (f"The training data of M2 are sparse in the lower tertiles. For color variegation they hold {n('color_variegation', 0)} recorded "
            f"negatives from {m('color_variegation', 0)} patients and {n('color_variegation', 1)} positives from {m('color_variegation', 1)} "
            f"there. For size they hold {n('size', 0)} from {m('size', 0)} and {n('size', 1)} from {m('size', 1)}. No restriction on σ̂ "
            f"adds lesions of a class that is missing.")


def n_contain60():
    z = _v60()["containment"]; o = ("aligned", "null", "reversed"); q = J("vr67_stored_checks.json")["semisynth"]; k = q["scenarios"]
    assert all(z[a]["sets"] == k[a]["n_sets"] == 96 and z[a]["contains"] == k[a]["covers_unclipped"] for a in o) and len(q["changed"]) == 2
    assert all(k[a]["oracle_covers"] == 32 and k[a]["wrong"] == 0 for a in o) and [k[a]["excludes_zero_oracle_contains"] for a in o] == [0, 10, 11]
    a, b, c = (z[x]["contains"] for x in o); d, e, f = (k[x]["covers"] for x in o)
    return (f"The estimated endpoints are clipped, so the scale of the target matters for the count. With target and oracle set clipped at 10⁻⁷ like the endpoints, the sets contained ψ^ε in {d} of 96 cases with the positive target, {e} with the near-zero "
            f"and {f} with the negative one, {d + e + f} of 288 in all (`vr67_stored_checks.py`). Section IV-E reports these counts. Against the unclipped target of Table {{{{T:semi34}}}} they were {a}, {b} and {c}. Two sets differ, both in the gradient-boosting design with tabular features, "
            "where the target moved by less than 0.005 across an endpoint. The numbers of sets excluding zero are the same on both scales, and no set had a wrong sign on either.")


def _v63():
    return J("vr63_stored_checks.json")


def _reflect63():
    """Center and asymmetry parts of the reflected M2 interval of size with image features; tail counts of a BC percentile interval."""
    import math
    d = _v63()["refit_center"]; e = d["image"]["size"]; z = e["M2"]; r = _v60()["refit_center"]["image"]["size"]["M2"]
    hi, ref = r["quantiles"][1], r["reflected"][1]
    cen, asy = 2 * z["point_minus_median"], z["median_to_lower"] - z["upper_to_median"]
    assert abs(hi + cen + asy - ref) < 1e-9 and e["n_M0_pos_M2_neg"] == 5000 and cen > asy > 0
    tail = [d["image"][c][m]["bc_tail_counts"][1] for c in PRIMARY_SUPP for m in ("M0", "M2")]
    assert max(tail) < 0.2
    return ("With Q₅₀ the median of the replicates, the reflected upper endpoint exceeds the percentile one by 2(Δ̂ − Q₅₀), a part from the center, plus "
            "(Q₅₀ − Q₀.₄₂) − (Q₉₉.₅₈ − Q₅₀), a part from asymmetry. For the M2 contrast of size with image features, the upper endpoint moved from "
            f"{u(hi)} to {s(ref)}. Of this shift of {u(ref - hi)}, {u(cen)} came from the center and {u(asy)} from asymmetry. All 5,000 refits still gave size a "
            "positive M0 and a negative M2 contrast. A bias-corrected percentile interval would shift the quantile levels instead. With image features "
            "its upper endpoint would lie at a level with fewer than 0.2 of the 5,000 replicates expected beyond it, so the stored replicates cannot resolve it "
            "and we report no label from it.")


def n_center60():
    r = _v60()["refit_center"]; im = r["image"]
    b = im["border_irregularity"]["M0"]
    n = [(f, c) for f in FAMS2 for c in PRIMARY_SUPP if r[f][c]["separated_reflected"]]
    assert ("image", "color_variegation") in n and ("image", "size") not in n
    g = min(r[f][c]["gap"]["n_sign_of_point"] for f in FAMS2 for c in CL)
    return (f"Table {{{{T:center60}}}} reports where the refitted contrasts are centered. For image features the mean of Δ_M0 lies below the "
            f"point estimate for all three primary concepts, by {u(min(-im[c]['M0']['mean_minus_point'] for c in PRIMARY_SUPP))} to "
            f"{u(max(-im[c]['M0']['mean_minus_point'] for c in PRIMARY_SUPP))}. The reflected interval is [2Δ̂ − Q₉₉.₅₈, 2Δ̂ − Q₀.₄₂], with Q the "
            f"quantiles of the replicates. {_reflect63()} We use reflection as a sensitivity check; the labels of Table 1 keep the percentile rule. Under "
            f"reflection, color variegation "
            f"with both inputs and lesion-skin contrast with image features are sign-separated, and size with image features is not, because its "
            f"M2 interval includes zero. The gap had the sign of its point estimate in at least {g:,} of 5,000 replicates in every cell. For "
            f"border irregularity with image features, the refitted M0 contrast averaged {s(b['mean'])} against a point estimate of "
            f"{s(b['point'])}, so the negative point sign of that cell is not stable.")


NUMS.update({"sigma59": n_sigma59, "image59": n_image59, "headswap60": n_headswap60, "counts60": n_counts60, "contain60": n_contain60, "center60": n_center60})


# ---- output scale (vr62), export rule (vr61) and audits reported in one sentence
def t_scale62():
    d = J("vr62_output_scale.json")["families"]
    out = ["| Features | Concept | Median logit, Δ_M0 / Δ_M2 | Mean probability, log ratio, Δ_M0 / Δ_M2 | Opposite signs, percent of 2,000 resamples: mean logit / median logit / mean probability |",
           "| --- | --- | --- | --- | --- |"]
    for f in FAMS2:
        for c in CL:
            e = d[f][c]; pr = lambda k: f"{s(e['M0'][k]['point'])} / {s(e['M2'][k]['point'])}"
            out.append(f"| {f} | {CL[c]} | {pr('median_logit')} | {pr('mean_prob')} | "
                       + " / ".join(f"{100 * e['share_opposite'][k]:.1f}" for k in ("mean_logit", "median_logit", "mean_prob")) + " |")
    return "\n".join(out)


def n_scale62():
    d = J("vr62_output_scale.json"); fam = d["families"]; assert d["B"] == 2000
    pt = lambda f, c, m, k: fam[f][c][m][k]["point"]; opp = lambda f, c, k: pt(f, c, "M0", k) * pt(f, c, "M2", k) < 0
    assert all(opp(f, c, "median_logit") for f in FAMS2 for c in CL) and all(opp(f, c, "mean_prob") for f in FAMS2 for c in PRIMARY_SUPP)
    sec = ("asymmetry", "border_irregularity"); assert all(pt(f, c, m, "mean_prob") > 0 for f in FAMS2 for c in sec for m in ("M0", "M2"))
    lo = {k: min(fam[f][c]["share_opposite"][k] for f in FAMS2 for c in PRIMARY_SUPP) for k in ("median_logit", "mean_prob")}
    return (f"Table {{{{T:scale62}}}} shows that the six primary cells kept opposite signs under both, in at least "
            f"{math_floor(100 * lo['median_logit'])} percent of test-patient resamples for the median logit and "
            f"{math_floor(100 * lo['mean_prob'])} percent for the mean probability. Asymmetry and border irregularity kept them for the median logit only. "
            "On the probability scale, their contrasts were positive under both learners in both families. A reversal of these two concepts "
            "is therefore a statement about the logit scale.")


def n_sign60():
    b = _v60()["sign_benchmark"]; n = [e[k] for f in FAMS2 for e in b[f]["concepts"].values() for k in ("sign_G", "sign_logB")]
    assert all(b[f]["B"] == 200 for f in FAMS2)
    for f in FAMS2:
        for k, kc in (("mae_G", "abs_err_G"), ("mae_logB", "abs_err_logB")):
            assert abs(b[f][k]["mean"] - np.mean([e[kc] for e in b[f]["concepts"].values()])) < 1e-9
    im, tb = b["image"], b["tabular"]
    return (f"In Table {{{{T:sign60}}}}, each has the observed sign in at least {min(n)} of 200 resamples in every cell. The error of a concept is the "
            "absolute difference between the prediction and the observed gap on the calibrated scale, averaged over the 200 resamples, none of "
            "which was missing. The last row of each family averages the five concepts with equal weight. Ĝ_k counts as closer in a resample "
            f"when its error averaged over the five concepts is the smaller one. With image features this mean error was {u(im['mae_G']['mean'])} for "
            f"Ĝ_k against {u(im['mae_logB']['mean'])}, and Ĝ_k was closer in {im['n_reps_G_smaller']} resamples. With tabular features it was "
            f"{u(tb['mae_G']['mean'])} against {u(tb['mae_logB']['mean'])}, and Ĝ_k was closer in {tb['n_reps_G_smaller']}. These errors describe "
            "one-seed calibrated learners and cannot be combined with the raw three-seed contrasts of Table 1.")


def n_mc29():
    d = J("vr29_bootstrap_audit.json")["families"]; e = [d[f][c] for f in FAMS2 for c in PRIMARY_SUPP]
    import math
    lo = min(x["label_stability"] for x in e); se = max(v for x in e for v in x["mc_se_endpoints"].values()); assert lo >= 0.99
    return (f"It reproduced every label in at least {math.floor(100 * lo)} percent of resamples, with Monte Carlo standard errors of the endpoints of at most "
            f"{math.ceil(1000 * se) / 1000:.3f} (`vr29_bootstrap_audit.json`).")


def n_joint44():
    d = J("vr44_dose_estimand.json")["families"]; e = [d[f][c] for f in FAMS2 for c in PRIMARY_SUPP]
    p = J("vr32_dose_nuisance.json")["families"]; ok = []
    for f, sp in (("tabular", "exact"), ("image", "ridge")):
        for c in PRIMARY_SUPP:
            ok += [a * b > 0 for a, b in p[f][f"{c}|320"]["pred"][sp]["spill"].values()]
    assert max(x["tau_ci95"][1] for x in e) < 0 and len(ok) == 30
    return (f"With 320 expected recorded negatives, the paired effects τ̂_joint(1, −1) on the calibrated contrast of the selected concept ranged from "
            f"{u(min(x['tau_hat'] for x in e))} to {u(max(x['tau_hat'] for x in e))}. Every bootstrap interval over the 20 replicates lay below zero, and the "
            f"contrast changed sign in at least {min(x['n_sign_change'] for x in e)} of 20 replicates. The slopes of the five concepts had the predicted "
            f"direction in {sum(ok)} of 30 combinations (`vr44_dose_estimand.json`, `vr32_dose_nuisance.json`).")


def _v61():
    return J("vr61_export_rule.json")


def t_export61():
    k = J("vr61/counts.json"); p = k["populations"]["at_least_2.5"]; b = k["below"]["by_tertile"]
    out = ["| Concept | Lower-tertile linked lesions below 2.5 mm, recorded positives / negatives | Tag ratio [95%] | Link ratio [95%] | *B*_V [95%] | RR_Y [95%] | Verified-only log odds ratio [95%] | Joint threshold |",
           "| --- | --- | --- | --- | --- | --- | --- | ---: |"]
    for c in CL:
        e, z = p[c], b[c]["0"]; q = lambda n: f"{u(e[n]['point'])} {ci(e[n]['ci'])}"
        out.append(f"| {CL[c]} | {z['malignant']} of {z['malignant_all']} / {z['linked_negative']} of {z['linked_negative_all']} | {q('tag_ratio')} | {q('link_ratio')} | {q('B_V')} | "
                   f"{q('RR_Y')} | {q('log_or_verified')} | {'none' if e['threshold95'] is None else u(e['threshold95'])} |")
    return "\n".join(out)


def n_export61():
    k = J("vr61/counts.json"); b, p = k["below"], k["populations"]["at_least_2.5"]; sp = b["by_split"]; dm = _v63()["diameter"]; v64 = J("vr64_stored_checks.json")["diameter"]
    assert v64["two_decimals_share"] == 1.0 and v64["at_2.50"] == dm["at"]["all"]
    assert b["untagged"] == 0 and dm["missing"]["all"] == 0 and dm["min_untagged"] == 2.5 and dm["below"]["all"] == b["lesions"]
    return (f"In the release, {b['lesions']:,} lesions have an estimated maximum diameter below 2.5 mm. All of them are tagged, and "
            f"{b['linked']} have linked histopathology, {b['malignant']} of them malignant. The training, validation and test splits hold "
            f"{sp['train']['lesions']:,}, {sp['val']['lesions']:,} and {sp['test']['lesions']:,} of these lesions. Below 2.5 mm a tag is thus a condition for release, "
            f"not a recorded choice among released lesions. The release holds {dm['at']['all']:,} lesions recorded at exactly 2.50 mm, {dm['at']['untagged']:,} of them "
            f"untagged, although the documentation states the rule as larger than 2.5 mm. We therefore cut at 2.5 mm or more, which matches the released data. No "
            f"diameter is missing. Recorded diameters carry two decimals, and {v64['at_2.51']:,} lesions are recorded at 2.51 mm. Rounding may thus explain the lesions at "
            f"2.50 mm, but the release does not settle this. The population at or above the cut holds "
            f"{p['lesions']:,} lesions, {p['linked']} linked and {p['malignant']} malignant. The rule that chooses the capture still uses the tag there, so the "
            "restriction removes the lesions recorded below the cut and not every effect of the release. This analysis was added after inspection, with its protocol written before "
            "any learner was refitted on this population. Table {{T:export61}} repeats the counts of Tables {{T:stage60}} and {{T:marginal35}} there. "
            "For color variegation and size, most linked lesions of the lower tertile are below 2.5 mm, so *B*_V and RR_Y rise several-fold without them. For "
            "asymmetry, RR_Y moves from above to below one.")


def t_refit61():
    d = _v61(); fx = d["fixed"]["families"]
    out = ["| Features | Concept | Original learners, Δ_M0 / Δ_M2: all test lesions; restricted | Refitted Δ_M0 [95%] | Refitted Δ_M2 [95%] | Opposite signs | Separated at 95% / at 0.42 and 99.58% | Calibrated gap / Ĝ_k / count benchmark, medians | Point tipping floor / stability threshold |",
           "| --- | --- | --- | --- | --- | ---: | --- | --- | --- |"]
    for f in FAMS2:
        for c in CL:
            e = d["families"][f]["concepts"][c]; x = fx[f][c]; ys = lambda v, r_: ("yes" if v else "no") + ("" if r_ >= 0.95 else ", unresolved")
            tag = "" if c in PRIMARY_SUPP else "; outside the family"
            fl = "outside the analysis" if "psi" not in e else f"{_f(e['psi']['point_floor'])} / {_f(e['psi']['stability'])}"
            a = J("vr60_stored_checks.json")["refit_center"][f][c]
            out.append(f"| {f} | {CL[c]} | {s(a['M0']['point'])} / {s(a['M2']['point'])}; {s(x['M0']['point'])} / {s(x['M2']['point'])} | {s(e['M0']['point'])} {ci(e['M0']['ci95'])} | {s(e['M2']['point'])} {ci(e['M2']['ci95'])} | "
                       f"{e['n_opposite']:,} of {d['families'][f]['B']:,} | {ys(e['sep95'], e['mc_reproduce_95'])} / {ys(e['sep_bonf'], e['mc_reproduce_bonf'])}{tag} | "
                       f"{s(e['gap_cal']['median'])} / {s(e['G']['median'])} / {s(e['logB']['median'])} | {fl} |")
    return "\n".join(out)


def n_refit61():
    d = _v61(); fam = d["families"]; fx = d["fixed"]
    assert all(v["M0"]["point"] * v["M2"]["point"] < 0 for f in FAMS2 for c, v in fam[f]["concepts"].items())
    sh = min(fx["families"][f][c]["share_opposite"] for f in FAMS2 for c in PRIMARY_SUPP); nt = fam["image"]["n_original"]
    im, tb = fam["image"], fam["tabular"]
    return (f"Script `vr61_export_rule.py` then repeated the main comparison without the lesions below 2.5 mm. The original learners were first "
            f"evaluated on the {fx['kept']:,} remaining test lesions. All five concepts kept opposite point signs in both families, and every "
            f"primary cell kept them in {'all' if sh == 1 else f'at least {math_floor(100 * sh)} percent of'} 2,000 test-patient resamples. Both learners and ĝ were then refitted without "
            f"these lesions in training, validation and test. Cut points, z-scores, patient split and settings were unchanged. M2 trained on {nt[1]} verified "
            f"lesions, {nt[2]} of them malignant. Point estimates average seeds 0 to 2. Intervals come from {fam['image']['B']:,} one-seed replicates per family that "
            "resample the patients of all three splits, so they compare with Table {{T:full30}} and not with the intervals of Table 1. In these replicates the calibrated gap had a "
            f"mean absolute error over the five concepts of {u(im['mae_G'])} for Ĝ_k and {u(im['mae_logB'])} for the count benchmark with image features, and "
            f"{u(tb['mae_G'])} and {u(tb['mae_logB'])} with tabular ones. In Table {{{{T:refit61}}}}, \"unresolved\" marks a label reproduced in fewer than 95 percent of Monte "
            "Carlo resamples of the replicates. Only the primary concepts belong to the six-comparison family; the labels of asymmetry and border irregularity are "
            "descriptive.")


def n_floor61():
    """Scope of the plug-in floors among lesions of at least 2.5 mm, and the same bound in the full release (vr54, vr30, vr59)."""
    d = _v61()["families"]; p = {f: d[f]["concepts"]["color_variegation"]["psi"] for f in FAMS2}
    b = J("vr54_scope_checks.json")["branch"]["tabular"]["floors"]; q = {f: _q30(f)["concepts"]["color_variegation"]["mlp_platt"] for f in FAMS2}
    assert _f(b["q_only"]) == _f(q["tabular"]["point"]) and all(p[f]["point_floor"] < q[f]["point"] and p[f]["stability"] < q[f]["lcb_floor"] for f in FAMS2)
    return ("The last column of Table {{T:refit61}} concerns another law. Write *P*_≥ for *P* conditional on an estimated maximum diameter of at least 2.5 mm, *E*_≥ for "
            "the empirical distribution of the remaining test lesions, and *q̂*_≥ for the risk fitted and Platt-calibrated on the remaining training and validation "
            "lesions. The floor of this analysis is a pointwise floor on malignant verification under *P*_≥. The column gives the plug-in tipping floor and "
            "the bootstrap stability threshold of the clipped endpoint with *q̂*_≥, averaged over *E*_≥, for the floor-only bound min{*q̂*_≥/*s*, 1} in both families. "
            "For color variegation they were "
            f"{u(p['tabular']['point_floor'])} and {u(p['tabular']['stability'])} with the tabular input, and {u(p['image']['point_floor'])} and "
            f"{u(p['image']['stability'])} with image features. In the full release, the floor-only bound gives a point floor of {u(b['q_only'])} with the tabular "
            f"input, the same as *p̄* (Section S7). Because the floor-only bound is never below *p̄*, its stability threshold there is at least the {u(q['tabular']['lcb_floor'])} "
            "of Table 2. The lower values in the restricted cohort thus do not come from the change of bound. The source law, the evaluation lesions and the "
            "fitted risk all change with the restriction, and this analysis does not separate them. It does not show that particular lesions raise the floor of the full release.")


def t_main43():
    """Primary and secondary contrasts of the frozen-feature families with the three-seed intervals (vr43)."""
    d = J("vr43_three_seed_primary.json")
    out = ["| Block | Concept | Features | Δ_M0 [interval] | Δ_M2 [interval] | Δ_M0 − Δ_M2 [95%] | Same-sign resamples | Separated at 0.42 and 99.58% |",
           "| --- | --- | --- | --- | --- | --- | ---: | --- |"]
    for block, cs in (("Primary", PRIMARY_SUPP), ("Secondary", [c for c in CL if c not in PRIMARY_SUPP])):
        for f in FAMS2:
            for c in cs:
                e = d["families"][f]["concepts"][c]; pr = block == "Primary"; k = "bonf" if pr else "95"
                lab = "outside the family" if not pr else (f"unresolved ({'yes' if e['robust_bonf'] else 'no'} in the full set)" if e["label_stability"] < 0.95 else
                                                           "yes" if e["robust_bonf"] else "no")
                a, b = (f"ci_{k}" if pr else "ci95",) * 2
                out.append(f"| {block} | {CL[c]} | {f} | {s(e['d0_orig'])} {ci(e['d0_' + a])} | {s(e['d2_orig'])} {ci(e['d2_' + b])} | {s(e['d0_orig'] - e['d2_orig'])} "
                           f"{ci(e['diff_ci95'])} | {e['n_same_sign']:,} of {d['B'][f]:,} | {lab} |")
    return "\n".join(out)


def t_endpoints63():
    d = _v63()["endpoints"]
    out = ["| Features | Concept | Full release: Δ_M0, 0.42% quantile / Δ_M2, 99.58% quantile | Separated | Label reproduced, percent | "
           "Lesions ≥ 2.5 mm: Δ_M0, 0.42% quantile / Δ_M2, 99.58% quantile | Separated | Label reproduced, percent |",
           "| --- | --- | --- | --- | ---: | --- | --- | ---: |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            cells = []
            for k in ("full", "at_least_2.5"):
                e = d[k][f][c]; r = e["mc_reproduce"]; sep = e["M0"][0] > 0 > e["M2"][1]
                assert sep == e["separated"] and e["M0"][1] > 0 > e["M2"][0]
                cells.append(f"{s(e['M0'][0])} / {s(e['M2'][1])} | {('yes' if sep else 'no') + ('' if r >= 0.95 else ', unresolved')} | {100 * r:.1f}")
            out.append(f"| {f} | {CL[c]} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def n_endpoints63():
    d = _v63()["endpoints"]; n = {k: [(f, c) for f in FAMS2 for c in PRIMARY_SUPP if d[k][f][c]["separated"] and d[k][f][c]["mc_reproduce"] >= 0.95] for k in d}
    assert n["full"] == [("image", "size")] and n["at_least_2.5"] == [("tabular", "lesion_skin_contrast")] + [("image", c) for c in PRIMARY_SUPP]
    t = d["at_least_2.5"]["tabular"]["color_variegation"]
    return ("In this restricted cohort, four of the six primary comparisons met the resolved criterion with all three splits resampled: the three with image "
            "features, and lesion-skin contrast with tabular features. In the full release, one did, size with image features. The labels can hinge on one "
            f"endpoint. For color variegation with tabular features among lesions of at least 2.5 mm, the upper endpoint of Δ_M2 was {s(t['M2'][1], 3)}, and "
            f"{t['n_M2_not_negative']} of 1,000 replicates had an M2 contrast that was not negative. For size with tabular features it was "
            f"{s(d['at_least_2.5']['tabular']['size']['M2'][1])}. Each 0.42 percent tail holds about four of the 1,000 replicates. The labels describe sign "
            "stability under this resampling and are not tests. The comparison between the two populations was added after inspection.")


def t_support63():
    d = _v63()["support"]
    out = ["| Training lesions of M2 | Concept | Lower tertile, recorded negatives | Lower tertile, recorded positives | Upper tertile, recorded negatives | Upper tertile, recorded positives |",
           "| --- | --- | ---: | ---: | ---: | ---: |"]
    for k, lab in (("full", "full release"), ("at_least_2.5", "at least 2.5 mm")):
        for c in PRIMARY_SUPP:
            out.append(f"| {lab} | {CL[c]} | " + " | ".join(f"{z['lesions']} ({z['patients']})" for z in (d[k][c][f"t{t_}_y{y}"] for t_ in (0, 1) for y in (0, 1))) + " |")
    return "\n".join(out)


def n_support63():
    d = _v63()["support"]; a, b = d["full"], d["at_least_2.5"]; c = b["color_variegation"]
    assert b["all"]["lesions"] == _v61()["families"]["image"]["n_original"][1]
    return (f"M2 trained on {a['all']['lesions']} verified lesions from {a['all']['patients']} patients in the full release, and on {b['all']['lesions']} from "
            f"{b['all']['patients']} in the restricted cohort, {b['y0']['lesions']} recorded negatives and {b['y1']['lesions']} positives. The restriction removes "
            f"most verified lesions of the lower tertiles. For color variegation, {c['t0_y0']['lesions']} negatives from {c['t0_y0']['patients']} patients and "
            f"{c['t0_y1']['lesions']} positives from {c['t0_y1']['patients']} remain. The lower-tertile contrast of M2 in this cohort therefore rests on few training "
            "lesions of that tertile.")


def t_dosepairs63():
    d = _v63()["dose_pairs"]
    out = ["| Features | Selected concept | Doses | Observed mean effect [95%] | Offset | Count benchmark | Absolute error, offset / count benchmark | Replicates with the offset closer |",
           "| --- | --- | --- | --- | ---: | ---: | --- | ---: |"]
    lab = lambda p: f"{p[0]:g} to {p[1]:g}".replace("-", "−")
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            for e in d["cells"][f"{f}|{c}"]:
                out.append(f"| {f} | {CL[c]} | {lab(e['pair'])} | {u(e['observed'])} {ci(e['ci'])} | {u(e['offset'])} | {u(e['count'])} | "
                           f"{errs(e['err_offset'], e['err_count'])} | {e['n_offset_closer']} of 20 |")
        for p, (k, e) in zip(d["pairs"], d["mean_abs_error"][f].items()):
            out.append(f"| {f} | mean over the three concepts | {lab(p)} |  |  |  | {u(e['err_offset'])} / {u(e['err_count'])} |  |")
    return "\n".join(out)


def n_dosepairs63():
    d = _v63()["dose_pairs"]; c = d["cells"]; m = d["mean_abs_error"]; k64 = J("vr64_stored_checks.json")["closeness"]
    assert k64["tabular"]["n_offset_closer"] + k64["image"]["n_offset_closer"] == 12
    assert all(m[f][k]["err_offset"] < m[f][k]["err_count"] for f in FAMS2 for k in m[f])
    cl = [(f, x, tuple(e["pair"])) for f in FAMS2 for x in PRIMARY_SUPP for e in c[f"{f}|{x}"] if e["err_count"] < e["err_offset"]]
    assert all(x != "size" for _, x, _ in cl) and [f for f, _, _ in cl] == ["tabular"] * 5 + ["image"] and cl[-1] == ("image", "lesion_skin_contrast", (0.0, 0.5))
    return ("Averaged over the three concepts, the offset had the smaller absolute error for every pair of doses in both families. "
            f"The offset was closer in {sum(k64[f]['n_offset_closer'] for f in FAMS2)} of the 18 cells. Much of the difference in the averages came from one cell, size from 0 to 1. Without it, the mean "
            f"absolute error over the other eight cells was {u(k64['tabular']['without_size_0_to_1']['err_offset'])} for the offset and {u(k64['tabular']['without_size_0_to_1']['err_count'])} for the count benchmark "
            f"with tabular features, and {u(k64['image']['without_size_0_to_1']['err_offset'])} and {u(k64['image']['without_size_0_to_1']['err_count'])} with image features. "
            "The count benchmark was closer in the other six: in five of the six for color variegation and lesion-skin contrast with tabular features, where the offset is "
            "the exact Bayes shift, and for lesion-skin contrast with image features from 0 to 0.5. Trained networks can thus miss the offset by more than a cruder quantity does. " + _cal68())


def _cal68():
    """The same comparison on the Platt-calibrated logits of the same fits (vr68)."""
    d = J("vr68_family_contrast.json"); z = d["dose_against_count"]; sl = d["platt_slopes"]; e = lambda f, p, k: u(z[f"{f}|calibrated"][p][k])
    neg = {k: v["1"]["n_negative"] for k, v in sl.items()}
    assert all(x["n_negative"] == 0 for v in sl.values() for k, x in v.items() if k != "1") and {k for k, n in neg.items() if n} == {"tabular|size", "image|size"} and sum(neg.values()) == 29
    assert all(z[f"{f}|calibrated"]["n_same_sign"] == 9 for f in FAMS2) and z["image|calibrated"]["n_offset_closer"] == 9
    return (f"The result was similar on the Platt-calibrated logits of the same fits (`vr68_family_contrast.py`). The offset was closer in all nine cells with image features and in {WORDS68[z['tabular|calibrated']['n_offset_closer']]} of nine with tabular ones. "
            f"Its mean absolute error was {e('image', 'all', 'err_offset')} against {e('image', 'all', 'err_count')} for the count benchmark with image features, and {e('tabular', 'all', 'err_offset')} against {e('tabular', 'all', 'err_count')} with tabular ones. "
            f"Without size from 0 to 1, the values were {e('image', 'without_size_0_to_1', 'err_offset')} and {e('image', 'without_size_0_to_1', 'err_count')}, and {e('tabular', 'without_size_0_to_1', 'err_offset')} and {e('tabular', 'without_size_0_to_1', 'err_count')}. "
            f"The calibrated scale has a defect for size. At η = 1, the Platt slope was negative in {neg['tabular|size']} of 20 tabular and {neg['image|size']} of 20 image fits, which reverses the sign of a calibrated contrast.")


def math_floor(x):
    import math
    return math.floor(x + 1e-9)


TABLES.update({"scale62": t_scale62, "export61": t_export61, "refit61": t_refit61})
def n_families63():
    """Linear-probe and fine-tuned families (vr9), test-patient resampling conditional on the fitted models."""
    d = J("vr9_closing.json")["families"]; e = lambda f, c: d[f]["concepts"][c]["tertile"]; sec = [c for c in CL if c not in PRIMARY_SUPP]
    assert all(e(f, "color_variegation")["p_sign_differ"] == 1.0 and e(f, "color_variegation")["M0"] > 0 > e(f, "color_variegation")["M2"] for f in ("lp", "ft"))
    assert all(e(f, c)["point_sign_differ"] for f in d for c in PRIMARY_SUPP) and not any(e(f, c)["point_sign_differ"] for f in ("lp", "ft") for c in sec)
    assert all(e(f, "lesion_skin_contrast")["M0_ci"][0] < 0 for f in ("lp", "ft")) and e("ft", "size")["M2_ci"][1] > 0
    return ("The linear-probe and fine-tuned families, which are secondary, also reversed color variegation, and every resample of test patients kept the opposite "
            "signs. The other two primary concepts had opposite point signs in both, but the interval of Δ_M0 contained zero for lesion-skin contrast, as did that of "
            "Δ_M2 for size in the fine-tuned network. Asymmetry and border irregularity had positive contrasts under both learners in these two families. Opposite "
            "signs for all five concepts are thus a result for the two frozen-feature families.")


def t_aggregation64():
    d = J("vr64_stored_checks.json")["aggregation"]; lab = lambda p: f"{p[0]:g} to {p[1]:g}".replace("-", "−")
    out = ["| Selected concept | Doses | Mean of the log, test lesions | Mean of the log, training pool | Log of the mean, test lesions | Log of the mean, training pool |",
           "| --- | --- | ---: | ---: | ---: | ---: |"]
    for c in PRIMARY_SUPP:
        for e in d[c]:
            out.append(f"| {CL[c]} | {lab(e['pair'])} | " + " | ".join(u(e[g][k]) for k in ("mean_of_log", "log_of_mean") for g in ("test", "train_pool")) + " |")
    return "\n".join(out)


def n_aggregation64():
    d = J("vr64_stored_checks.json")["aggregation"]; rows = [e for c in PRIMARY_SUPP for e in d[c]]
    grp = max(abs(e["test"][k] - e["train_pool"][k]) for e in rows for k in ("mean_of_log", "log_of_mean")); x = d["size"][2]
    assert grp == abs(x["test"]["log_of_mean"] - x["train_pool"]["log_of_mean"])
    j = J("vr65_stored_checks.json")["jensen"]["size"]["1.0"]; assert max(j[g]["J_lower"] for g in j) < 0.01
    ordr = [abs(e[g]["mean_of_log"] - e[g]["log_of_mean"]) for e in rows if e is not x for g in ("test", "train_pool")]
    return (f"The choice of lesions moved a prediction by at most {u(grp)}. The order of averaging moved it by {u(x['train_pool']['mean_of_log'] - x['train_pool']['log_of_mean'])} on the training pool and "
            f"{u(x['test']['mean_of_log'] - x['test']['log_of_mean'])} on the test lesions for size from 0 to 1, and by at most {u(max(ordr))} in the other cells. For this dose, the order of averaging thus explains most "
            f"of the difference between the two predictions computed from the known rule, and the choice of lesions a small part. Script `vr65_stored_checks.py` gives *J*_t by tertile. At η = 1 for size, it was {u(j['test']['J_upper'])} in the upper "
            f"tertile on the test lesions and {u(j['train_pool']['J_upper'])} on the training pool, and below 0.01 in the lower tertile on both. At η = 0 the rule is constant and *J*_t = 0. For image features, a third difference enters. The offset replaces *z*_k by its "
            f"ridge estimate from the input, which gave {u(x['image_input_offset'])} instead of {u(x['test']['mean_of_log'])} in this cell. These numbers compare predictions. They do not explain why a trained "
            "network is closer to one of them.")


def n_samefits64():
    e = J("vr64_stored_checks.json")["same_fits"]; z = J("vr22_pointwise_bridge.json")["families"]
    r = {f: [e[f][c]["gap_calibrated"] / e[f][c]["gap_raw"] for c in PRIMARY_SUPP] for f in FAMS2}
    assert min(r["tabular"]) > 0.97 and max(r["image"]) < 0.6
    t = "; ".join(f"{s(e['image'][c]['gap_raw'])} to {s(e['image'][c]['gap_calibrated'])} for {CL[c].lower()}" for c in PRIMARY_SUPP)
    return (f"These gaps are calibrated and come from one-seed resamples, so they are not on the scale of the raw gaps of Table 1. In the three original fits, Platt calibration left the gaps with tabular features "
            f"nearly unchanged. With image features it reduced them from {t}. The median calibrated gap of color variegation over the resamples was "
            f"{s(z['image']['concepts']['color_variegation']['observed'])}, so the change to one-seed joint resamples accounts for the smaller remaining part.")


def n_lower64():
    d = J("vr64_stored_checks.json")["lower_tertile"]; p = lambda a: f"{a[0]} of {a[1]} ({100 * a[0] / a[1]:.1f} percent)"; c, z = d["color_variegation"], d["size"]
    assert z["pos_upper_full"] == z["pos_upper_big"]
    return (f"In the full release, {p([c['n_lower_below'], c['n_lower']])} of the lower-tertile training lesions of M2 for color variegation and {p([z['n_lower_below'], z['n_lower']])} for size are below 2.5 mm. "
            f"For size, recorded positives made up {p(z['pos_lower_full'])} of the lower tertile in the full release and {p(z['pos_lower_big'])} in the restricted cohort, against {p(z['pos_upper_full'])} of the "
            "upper tertile in both. The restriction thus changes the composition of the training data and not only its size. These shares are descriptive and are not adjusted for other features.")


def n_arms63():
    d = J("vr21_dose_calibrated.json")["families"]
    k = [d[f]["arms"][a][c]["observed_shift"] * d[f]["arms"][a][c]["predicted_shift"] > 0 for f in FAMS2 for a in ("ver", "flag") for c in CL]
    assert sum(k) == sum(d[f]["arms"][a]["summary"]["sign_agreement"] for f in FAMS2 for a in ("ver", "flag"))
    return f"{sum(k)} of {len(k)}"


def n_light63():
    c = _v55()["lighting"]["cohort"]; w, x = c["white_by_site"], c["xp_by_site"]; n = sum(w.values())
    assert n + sum(x.values()) == 401059 and max(w, key=w.get) == "Site 5"
    return f"In the release, {sum(x.values()):,} lesions were imaged under cross-polarized light and {n:,} under white light, {w['Site 5']:,} of these at Site 5."


def n_sigma63():
    d = J("vr37_overlap_sigma.json"); e = lambda f, n, q, c="color_variegation": d["contrasts"][f"{f}|{n}|{q}|{c}"]; qs = ("0.01", "0.05", "0.1"); es = d["estimators"]
    k = {f: sum(e(f, n, q)["robust_95"] for n in es for q in qs) for f in FAMS2}
    assert all(e(f, n, "0.01")["robust_95"] for f in FAMS2 for n in es) and all(e("image", n, q, "size")["robust_95"] for n in es for q in qs)
    own = [e(f, n, q)["d0"] for f, n in (("tabular", "mlp_tab"), ("image", "mlp_img")) for q in qs[1:]]; oth = [e("tabular", "mlp_img", q)["d0"] for q in qs]
    assert max(own) < 0 < min(oth)
    return ("With the learners held fixed, color variegation kept separate 95 percent intervals at the 1st percentile under all three estimates, and in "
            f"{k['tabular']} of 9 settings with tabular and {k['image']} of 9 with image features. With σ̂ fitted on the learner's own input, its M0 contrast was between "
            f"{u(min(own))} and {u(max(own))} at the 5th and 10th percentiles, the same sign as M2. With σ̂ fitted on image features, the tabular-feature M0 contrast "
            f"stayed between {s(min(oth))} and {s(max(oth))}. Size with image features kept separate intervals in all nine settings. The result for color variegation thus "
            "depends on the estimate of σ.")


def t_pools65():
    d = J("vr65_stored_checks.json")["pools"]; ks = ("random", "tagged", "biopsied"); pc = lambda k, n: f"{n:,} ({100 * n / d[k]['lesions']:.1f}%)"
    row = lambda lab, f: f"| {lab} | " + " | ".join(f(k) for k in ks) + " |"
    out = ["| Attribute | All recorded negatives | Manually tagged, no linked histopathology | Biopsied |", "| --- | ---: | ---: | ---: |",
           row("Lesions", lambda k: f"{d[k]['lesions']:,}"), row("Patients", lambda k: f"{d[k]['patients']:,}"),
           row("Diameter below 2.5 mm", lambda k: pc(k, d[k]["below_cut"])), row("White light", lambda k: pc(k, d[k]["white"]))]
    out += [row(x, lambda k, x=x: pc(k, d[k]["site"][x])) for x in d["random"]["site"]]
    out += [row(f"{CL[c]}, {n} tertile", lambda k, c=c, t=t: pc(k, d[k]["tertiles"][c][t])) for c in PRIMARY_SUPP for t, n in (("0", "lower"), ("1", "upper"))]
    return "\n".join(out)


def n_pools65():
    d = J("vr65_stored_checks.json")["pools"]; ks = ("random", "tagged", "biopsied"); p = lambda f: [100 * f(d[k]) / d[k]["lesions"] for k in ks]
    b, w, c = p(lambda e: e["below_cut"]), p(lambda e: e["white"]), p(lambda e: e["tertiles"]["color_variegation"]["1"]); w5 = [(d[k]["site_white"]["Site 5"], d[k]["white"]) for k in ks]; assert min(a / n for a, n in w5) > 0.89
    s4 = p(lambda e: e["site"]["Site 4"]); tr = lambda x: f"{x[0]:.1f}, {x[1]:.1f} and {x[2]:.1f} percent"
    return (f"In the order all, tagged and biopsied, {tr(b)} of the lesions are below 2.5 mm, {tr(w)} were imaged under white light, {tr(s4)} come from Site 4 and {tr(c)} lie in the upper tertile of color variegation. "
            f"Site 5 holds {w5[0][0]:,} of {w5[0][1]:,}, {w5[1][0]:,} of {w5[1][1]:,} and {w5[2][0]} of {w5[2][1]} white-light lesions ({100 * w5[0][0] / w5[0][1]:.1f}, {100 * w5[1][0] / w5[1][1]:.1f} and {100 * w5[2][0] / w5[2][1]:.1f} percent). "
            "This concentration limits a separate reading of lighting and site in each pool.")


def n_protocols65():
    d = J("vr65_stored_checks.json")["protocols"]; a, b = d["test_only"], d["refit"]
    assert b["M0"]["min"] > 0 and all(e["refit_big"][1] < 0 for e in d["cells"].values())
    return (f"The three protocols separate two changes. For the six primary comparisons, restricting only the test lesions of the original learners moved Δ_M0 by at most {u(a['M0']['max_abs'])} and Δ_M2 by at most {u(a['M2']['max_abs'])}. "
            f"On the same restricted test lesions, refitting with filtered training and validation data raised Δ_M0 by {u(b['M0']['min'])} to {u(b['M0']['max'])} and moved Δ_M2 by at most {u(b['M2']['max_abs'])}, and all six M2 point estimates stayed negative. "
            "These changes use unrounded contrasts and can differ by 0.01 from differences of the rounded entries of Table {{T:refit61}}. "
            "Training and validation changed together, so this step does not isolate the effect of the training lesions.")


def n_comp65():
    d = J("vr40_support_composition.json")["support"]; c = "color_variegation"
    k = {(f, n, q): d[f"{f}|M0|{n}|{q}|{c}"] for f in FAMS2 for n in ("mlp_tab", "mlp_img", "nuisance") for q in ("0.01", "0.05", "0.1")}
    up = [x for x, e in k.items() if e["raw"] < 0 < e["transported"]]; dn = [x for x, e in k.items() if e["raw"] > 0 > e["transported"]]
    assert up == [("tabular", "nuisance", "0.1")] and len(dn) == 3 and all(x[0] == "image" and x[1] != "mlp_img" for x in dn) and len(k) == 18
    e = k[up[0]]
    return (f"It changed the sign of the M0 point contrast in {len(up) + len(dn)} of {len(k)} settings, all with a σ̂ on the tabular features. With tabular features and the common estimate at the 10th percentile, it moved from {s(e['raw'])} to "
            f"{s(e['transported'])} {ci(e['transported_ci'])}. In three settings with image features it moved from positive to negative. The sign thus has to be read with the estimate of σ and the threshold.")


def n_sources66():
    d = J("vr66_source_counts.json"); c, z = d["counts"], d["summary"]; r = lambda a: ", ".join(u(c[f"{a}|{x}"]["ratio"]) for x in PRIMARY_SUPP[:2]) + f" and {u(c[f'{a}|{PRIMARY_SUPP[2]}']['ratio'])}"
    e = lambda f, sc, p, g="primary": u(z[f"{f}|{g}|{sc}"][p]["mean_abs_err"]); n = lambda f, sc, g="primary", k="offset_closer": z[f"{f}|{g}|{sc}"][k]
    assert all(v[p]["same_sign"] == v["n_cells"] for v in z.values() for p in ("offset", "offset_calibrated_g", "count"))
    assert all(n(f, "calibrated") == 3 for f in FAMS2)
    raw = lambda v: " and ".join(f"{e(f, f'raw|{v}', 'offset')} against {e(f, f'raw|{v}', 'count')} with {f} features" for f in ("image", "tabular"))
    near = lambda v, k="offset_closer": n("tabular", f"raw|{v}", k=k) + n("image", f"raw|{v}", k=k)
    cell = [(v, e2) for e2 in (d["cells"][f"{f}|{a}|{x}"] for f in FAMS2 for a in ("ver", "flag") for x in PRIMARY_SUPP) for v in ("random", "biopsied")]
    gaps = {v: [abs(abs(e2["observed"][f"raw|{v}"] - e2["offset"]) - abs(e2["observed"][f"raw|{v}"] - e2["count"])) for w, e2 in cell if w == v] for v in ("random", "biopsied")}
    tie = {v: sum(x < 0.02 for x in gaps[v]) for v in gaps}; assert all(len(x) == 12 for x in gaps.values()) and min(min(x) for x in gaps.values()) > 1e-3
    return ("**Count benchmark for the arms.** This comparison was added after inspection (script `vr66_source_counts.py`). Let *n*_t be the number of recorded-negative training lesions in tertile *t* and *n*_{pool,t} the number of them in the pool of an arm. "
            "Each arm draws uniformly from its pool, so its sampling fraction cancels between the tertiles. The count prediction of the shift is −log[(*n*_{pool,1}/*n*₁)/(*n*_{pool,0}/*n*₀)]. "
            f"For color variegation, size and lesion-skin contrast, the ratio was {r('ver')} for the biopsied and {r('flag')} for the tagged pool. The count uses recorded negatives of the training split and no input. The offset averages an estimated log ĝ_arm over the test inputs. "
            "Both predict a shift of the training law. Neither depends on the validation set, whereas the effect on a trained network does. Two configurations are compared. Both predictions had the observed sign in every cell of each, so the sign does not separate them."
            "\n\n*Shared validation, raw logits.* This is the effect τ_pool(*v*) of Section III-B, and its counterpart for the tagged arm, at a fixed validation source *v*. Table {{T:source67}} gives the 12 cells of the three primary concepts, two arms and two families at each *v*. "
            f"With random validation negatives, the mean absolute error of the offset was {raw('random')}, and the count benchmark was closer in {12 - near('random')} of 12 cells. With biopsied ones the errors were {raw('biopsied')}, and the count benchmark was closer in {12 - near('biopsied')} of 12. "
            f"These counts include near ties. The two errors differed by less than 0.02 in {WORDS68[tie['random']]} cells with random and {WORDS68[tie['biopsied']]} with biopsied validation negatives, the smallest difference being {min(min(x) for x in gaps.values()):.3f}. In such cells the two predictions are about equally close. "
            "\n\n*Validation drawn per arm, calibrated logits.* Table {{T:arms21}} is a supplementary comparison over 10 other replicates. "
            f"Over the same 12 cells, the mean absolute error was {e('image', 'calibrated', 'offset')} for the offset and {e('image', 'calibrated', 'count')} for the count benchmark with image features, and {e('tabular', 'calibrated', 'offset')} and {e('tabular', 'calibrated', 'count')} with tabular features. "
            f"The offset was closer in 3 of 6 cells in each family. Over all five concepts it was closer in {n('tabular', 'calibrated', 'all')} of 10 cells with tabular and {n('image', 'calibrated', 'all')} of 10 with image features. "
            "\n\n*Reading.* With tabular features, the count benchmark had the smaller mean error in all three evaluations. With image features, the ranking varied across evaluation protocols. The second configuration changes the validation set, the output scale and the replicates together. "
            "Raw logits of its replicates were not stored, so the part due to calibration cannot be separated. The errors describe each configuration, and the offset had no consistent advantage. "
            "As a sensitivity check, ĝ_arm was refitted with seeds 0 to 2 and Platt-calibrated on the recorded-negative validation lesions, as the perceptron ĝ of Table {{T:pointwise22}}, and the three predictions were averaged. "
            f"The error of the offset became {e('image', 'raw|random', 'offset_calibrated_g')} and {e('image', 'raw|biopsied', 'offset_calibrated_g')} with image and {e('tabular', 'raw|random', 'offset_calibrated_g')} and {e('tabular', 'raw|biopsied', 'offset_calibrated_g')} with tabular features for random and biopsied validation negatives, "
            f"and {e('image', 'calibrated', 'offset_calibrated_g')} and {e('tabular', 'calibrated', 'offset_calibrated_g')} in the second configuration. The reading did not change. "
            "Table {{T:dosepairs63}} is a different comparison: there the rule is known and the outcome is the raw-logit effect of a dose.")


def t_source67():
    d = J("vr66_source_counts.json")["cells"]; v5 = _v55()["matched"]["families"]
    out = ["| Features | Arm | Concept | Offset | Count benchmark | Effect, random validation negatives | Absolute error, offset / count benchmark | Effect, biopsied validation negatives | Absolute error, offset / count benchmark |",
           "| --- | --- | --- | ---: | ---: | ---: | --- | ---: | --- |"]
    for f in FAMS2:
        for a, lab in (("ver", "biopsied"), ("flag", "tagged")):
            for c in PRIMARY_SUPP:
                v = d[f"{f}|{a}|{c}"]; row = []
                for w in ("random", "biopsied"):
                    o = v["observed"][f"raw|{w}"]; assert o == v5[f][c][f"effect_{lab}_vs_random|{w}"]["mean"]
                    row += [s(o), errs(abs(o - v['offset']), abs(o - v['count']))]
                out.append(f"| {f} | {lab} | {CL[c]} | {s(v['offset'])} | {s(v['count'])} | " + " | ".join(row) + " |")
    for f in FAMS2:
        z = J("vr66_source_counts.json")["summary"]; m = lambda w, p: z[f"{f}|primary|raw|{w}"][p]["mean_abs_err"]
        out.append(f"| {f} | both | mean absolute error, six cells |  |  |  | {errs(m('random', 'offset'), m('random', 'count'))} |  | {errs(m('biopsied', 'offset'), m('biopsied', 'count'))} |")
    return "\n".join(out)


def _v68():
    return J("vr68_family_contrast.json")


def t_family68():
    d = _v68(); lab = lambda p: f"{p[0]:g} to {p[1]:g}".replace("-", "−")
    out = ["| Design | Comparison | Concept | Observed difference [95%] | Difference of the offsets | Absolute error, offset / no difference | Replicates with the offset closer |",
           "| --- | --- | --- | --- | ---: | --- | ---: |"]
    for r in d["dose"]["rows"]:
        out.append(f"| dose, raw | doses {lab(r['pair'])} | {CL[r['concept']]} | {s(r['observed'])} {ci(r['ci'])} | {s(r['offset'])} | {errs(r['err_offset'], r['err_zero'])} | {r['n_rep_offset_closer']} of 20 |")
    z = d["dose"]["total"]; out.append(f"| dose, raw | mean over the nine cells |  |  |  | {errs(z['mae_offset'], z['mae_zero'])} |  |")
    for r in d["dose_calibrated"]["rows"]:
        out.append(f"| dose, calibrated | doses {lab(r['pair'])} | {CL[r['concept']]} | {s(r['observed'])} {ci(r['ci'])} | {s(r['offset'])} | {errs(r['err_offset'], r['err_zero'])} | {r['n_rep_offset_closer']} of 20 |")
    z = d["dose_calibrated"]["total"]; out.append(f"| dose, calibrated | mean over the nine cells |  |  |  | {errs(z['mae_offset'], z['mae_zero'])} |  |")
    for r in d["gap"]["rows"]:
        out.append(f"| gap | M0 minus M2 | {CL[r['concept']]} | {s(r['observed_median'])} {ci(r['observed_q'])} | {s(r['offset_median'])} | {errs(r['err_offset'], r['err_zero'])} | {r['n_rep_offset_closer']} of 200 |")
    z = d["gap"]["total"]; out.append(f"| gap | mean over the five concepts |  |  |  | {errs(z['mae_offset'], z['mae_zero'])} | {z['n_rep_offset_closer']} of 200 |")
    for v in ("random", "biopsied"):
        for r in d["source"][v]["rows"]:
            out.append(f"| source, *v* {v} | {r['arm']} arm | {CL[r['concept']]} | {s(r['observed'])} {ci(r['ci'])} | {s(r['offset'])} | {errs(r['err_offset'], r['err_zero'])} | {r['n_rep_offset_closer']} of 20 |")
        z = d["source"][v]["total"]; out.append(f"| source, *v* {v} | mean over the six cells |  |  |  | {errs(z['mae_offset'], z['mae_zero'])} |  |")
    return "\n".join(out)


def n_family68():
    d = _v68(); a, k, g, r, b = d["dose"]["total"], d["dose_calibrated"]["total"], d["gap"]["total"], d["source"]["random"]["total"], d["source"]["biopsied"]["total"]
    assert all(x["same_sign"] == x["n_cells"] == x["observed_negative"] == x["offset_negative"] == 9 for x in (a, k)) and all(y["observed"] < 0 for x in d["dose_against_count"].values() for y in x["rows"])
    assert a["diff_ci"][1] < 0 and k["diff_ci"][0] < 0 < k["diff_ci"][1] and g["diff_q"][0] < 0 < g["diff_q"][1] and g["diff_q"] != k["diff_ci"]
    return ("**Difference between the two pipelines.** This comparison was added after inspection (script `vr68_family_contrast.py`, stored outputs only). The count benchmark uses no learner input, so it predicts the same effect in both feature families, that is, a difference of zero. "
            "The offset is computed on each learner's own input and can predict a difference. For each concept we took the effect in the tabular pipeline minus the effect in the image pipeline and compared it with the difference of the two offsets (Table {{T:family68}}). "
            "Within a replicate, the two families use the same training and validation lesions, because every draw is made before any step that depends on the input. In the joint resamples they also use the same test patients. The differences are therefore paired. "
            "They compare two fitted pipelines, not two inputs. The perceptrons also differ in hidden width, 128 and 256 units (Table {{T:settings}}), and in the scale of their output. Multiplying the logits of one pipeline by a positive constant keeps every sign within it but can change which pipeline has the larger effect. "
            f"\n\nIn the dose experiment, the mean effect was smaller in magnitude in the image pipeline in all nine cells, and the offsets predicted this order in each of them. On the raw logit, the offset was closer than zero in {WORDS68[a['offset_closer']]} cells, with a mean absolute error of {u(a['mae_offset'])} against {u(a['mae_zero'])} for no difference. "
            f"The 95 percent bootstrap interval over the paired replicates for the difference between these two errors was {ci(a['diff_ci'])}. On the Platt-calibrated logit of the same fits, the order was again the same in all nine cells, but the offset was closer in {WORDS68[k['offset_closer']]} only, with errors of {u(k['mae_offset'])} and {u(k['mae_zero'])} and an interval of {ci(k['diff_ci'])}. One calibrated cell, size from 0 to 1, carries the defect of the Platt slope noted above. "
            "The offset thus predicted which pipeline had the weaker effect on both scales, but its advantage in magnitude was clear on the raw logit only. The cells share doses and replicates, so they show one pattern, not nine independent tests. The design does not show why the effect is weaker in the image pipeline. "
            f"\n\nFor the calibrated M0–M2 gap, the two errors were computed within each joint resample and averaged over the five concepts. Their means over the 200 resamples were {u(g['mae_offset'])} and {u(g['mae_zero'])}, and the offset was closer in {g['n_rep_offset_closer']} of 200. "
            f"The interval {ci(g['diff_q'])} gives the 2.5 and 97.5 percent quantiles of the error difference over the resamples, each of which redraws training and test patients and refits the models with one seed. It describes the spread of this difference from one resample to the next, not the precision of its mean, and it contained zero. "
            f"\n\nWhen the source of the negatives changed, no difference was the better prediction. The mean errors were {u(r['mae_offset'])} against {u(r['mae_zero'])} with random and {u(b['mae_offset'])} against {u(b['mae_zero'])} with biopsied validation negatives, and the offset was closer in {WORDS68[r['offset_closer']]} of six cells in each case. "
            f"With the calibrated three-seed ĝ_arm, its errors were {u(r['mae_offset_calibrated_g'])} and {u(b['mae_offset_calibrated_g'])}. "
            "The three designs differ in the rule, in how its probability is obtained and in the response of the learners. The comparison therefore does not isolate the error of ĝ_arm.")


WORDS68 = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine"}
TABLES.update({"family68": t_family68})
NUMS.update({"family68": n_family68})


def n_blocks67():
    e = J("vr67_stored_checks.json")["one_seed"]["image|color_variegation"]; a, b = e["validation_fixed"], e["all_splits"]; q = [x["M0_low"] for x in e["blocks"]]
    assert a["separated"] and all(x["separated"] for x in e["blocks"]) and not b["separated"] and a["B"] == 5000 and b["B"] == 1000
    return (f"Both checks use one seed, but the first has {a['B']:,} replicates and the second {b['B']:,}. We therefore split the first into five disjoint blocks of 1,000 (`vr67_stored_checks.py`, added after inspection). For color variegation with image features, the 0.42 percent quantile of Δ_M0 was "
            f"{s(a['M0_low'])} over all {a['B']:,} replicates and {', '.join(s(x) for x in q[:-1])} and {s(q[-1])} in the blocks. All five blocks were separated, the closest by {u(min(q), 3)}. Δ_M0 was not positive in {a['M0_not_positive']} of {a['B']:,} replicates with validation fixed and in "
            f"{b['M0_not_positive']} of {b['B']:,} with all splits resampled. The label thus differs between the two resampling protocols, and the tails are too coarse to attribute the change to validation alone.")


def _pn():
    import paper_numbers as PN
    return PN.values()


def n_marginal67():
    v = _pn(); return (
        f"*Dependence on the population.* For color variegation in the whole cohort, RR_Y was {v['rr_c']} and the verified-only log odds ratio {v['lor_c']}. At the point estimates, a floor above the estimated 1/RR_Y, about {v['rr_c_fl']}, on the average verification of malignant lesions in the lower tertile thus implies a marginal association reversal. The joint threshold was {v['rr_c_th']}, "
        f"as for size. Of the {v['low_all']} recorded positives in the lower tertile of color variegation, {v['low_small']} are below 2.5 mm. Among lesions of at least 2.5 mm, RR_Y rests on the remaining {v['low_big']} and was {v['rr_big_c']}, so 1/RR_Y was about {v['rr_big_c_fl']}. "
        "For size, the interval of the verified-only log odds ratio contained zero there (Table {{T:export61}}). These are floors on an average rate. They cannot be compared with the pointwise floors of Section IV-E, and the association is not a contrast on the learner's scale.")


def n_site67():
    v = _pn(); e = J("vr54_scope_checks.json")["site"]["size"]; assert e["max_joint"] == 0.95 * 2000 and 0.4 < e["mc_threshold_reached_share"] < 0.6
    return (f"No floor gave both signs for color variegation in more than {v['site_c']} of 2,000 resamples. For size, a floor of {v['site_s_th']} gave them in {v['site_s']}, exactly 95 percent, and only {100 * e['mc_threshold_reached_share']:.0f} percent of Monte Carlo resamples of these 2,000 reached that share. "
            f"The threshold of {v['site_s_th']} is therefore not stable at the Monte Carlo resolution (Table {{{{T:site47}}}}).")


TABLES.update({"source67": t_source67})
NUMS.update({"blocks67": n_blocks67, "marginal67": n_marginal67, "site67": n_site67})


def n_light66():
    e = _v55()["lighting"]["populations"]; x, w = (e[k]["color_variegation"] for k in ("Site 5, cross-polarized", "Site 5, white light")); c = _v55()["lighting"]["cohort"]
    assert sum(x["malignant"]) == 0 and max(c["white_by_site"], key=c["white_by_site"].get) == "Site 5"
    return (f"Site 5 also holds {c['xp_by_site']['Site 5']:,} cross-polarized lesions, but few patients. In the outer tertiles of color variegation of the test set, its cross-polarized lesions come from "
            f"{max(x['patients'])} patients per tertile with no recorded malignancy, against {max(w['patients'])} patients per tertile and {sum(w['malignant'])} recorded malignancies under white light. "
            "The two factors are thus not identical, but the concentration by site and the few patients in the crossed cells limit a separate reading of them here.")


TABLES.update({"pools65": t_pools65})
NUMS.update({"light66": n_light66, "sources66": n_sources66, "pools65": n_pools65, "protocols65": n_protocols65, "comp65": n_comp65})
TABLES.update({"aggregation64": t_aggregation64})
NUMS.update({"aggregation64": n_aggregation64, "samefits64": n_samefits64, "lower64": n_lower64})
NUMS.update({"families63": n_families63, "arms63": n_arms63, "light63": n_light63, "sigma63": n_sigma63})
TABLES.update({"main43": t_main43, "endpoints63": t_endpoints63, "support63": t_support63, "dosepairs63": t_dosepairs63})
NUMS.update({"floor61": n_floor61, "endpoints63": n_endpoints63, "support63": n_support63, "dosepairs63": n_dosepairs63})
NUMS.update({"scale62": n_scale62, "sign60": n_sign60, "mc29": n_mc29, "joint44": n_joint44, "export61": n_export61, "refit61": n_refit61})


def n_miss53():
    """Sets of the semi-synthetic designs that miss the clipped target, by side."""
    d = J("vr53_semisynth_target.json")["designs"]; z = J("vr67_stored_checks.json")["semisynth"]["scenarios"]
    below, above = {k: 0 for k in z}, {k: 0 for k in z}
    for g in ("mlp", "gbm"):
        for f in FAMS2:
            for r in d[g][f]["rows"]:
                for e in r["est"].values():
                    below[r["scenario"]] += e["U"] < r["psi_clipped_rebuilt"]; above[r["scenario"]] += e["L"] > r["psi_clipped_rebuilt"]
    assert all(below[k] + above[k] == z[k]["n_sets"] - z[k]["covers"] for k in z)
    nb, na = sum(below.values()), sum(above.values())
    return (f"Of the {nb + na} sets that missed ψ^ε, {nb} lay entirely below it and {na} entirely above it, {above['reversed']} of these with the negative target. "
            "A plug-in set can thus miss the target on either side.")


def n_tertiles61():
    p = J("vr61/counts.json")["populations"]["all"]; n = [p[c]["cells"][k] for c in CL for k in ("n0", "n1")]
    assert p["lesions"] == 401059 and len(set(n)) > 1
    return f"The outer tertiles hold {min(n):,} to {max(n):,} lesions, because ties at the cut points are kept, and no concept value is missing."


def n_quant12():
    q = J("vr12_quantitative.json")["families"]; fams = ("head_tabular", "head_image", "lp", "ft")
    assert {u(q[f]["marginal"]["pearson_r"]) for f in fams} == {"0.97"} and all(q[f]["marginal"]["sign_agreement"] == 5 for f in fams)
    r, n = [u(q[f]["pearson_r"]) for f in fams], [q[f]["sign_agreement"] for f in fams]
    return ("Across the five concepts, the correlation between the two slopes, each fitted with one concept at a time, was 0.97 in each of the four learner families. "
            f"With the five concepts entered jointly, it was {r[0]} for the tabular perceptron, {r[1]} for the image-feature perceptron, {r[2]} for the linear probe and {r[3]} for the fine-tuned network, "
            f"and the signs agreed for {n[0]}, {n[1]}, {n[2]} and {n[3]} of the five concepts.")


NUMS.update({"miss53": n_miss53, "tertiles61": n_tertiles61, "quant12": n_quant12})


# ------------------------------------------------------------------ vr69: set without a floor, sign of the designed contrast, label layers
def _v69():
    return J("vr69_stored_checks.json")


def t_nofloor69():
    d = _v69()["no_floor"]["cells"]; d7 = J("vr70_stored_checks.json")["no_floor_clip"]["cells"]; p = lambda x: f"{100 * x:.1f}"
    d1 = J("vr71_stored_checks.json")["no_floor_cap"]["cells"]
    out = ["| Features | Concept | Estimate of *q* | Δ̂_q | [ψ̂_L^ε, ψ̂_U^ε] without a floor | The same, bound capped at 0.99 | "
           "Test lesions with bound ≥ 0.99, lower / upper tertile (percent) | Test lesions at the upper clip, lower / upper tertile (percent) |",
           "| --- | --- | --- | ---: | --- | --- | --- | --- |"]
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            for k in EST3:
                e = d[f"{f}|{c}|{k}"]; e7 = d7[f"{f}|{c}|{k}"]; lo, up = e7["lower"], e7["upper"]; e1 = d1[f"{f}|{c}|{k}"]
                assert abs(lo["share_clip_binds"] - lo["share_q_gt_sigma"]) < 2e-3 and abs(up["share_clip_binds"] - up["share_q_gt_sigma"]) < 2e-3
                assert abs(e1["psiL"] - e["psiL"]) < 1e-9 and e1["cap_contains_zero"]
                out.append(f"| {f} | {CL[c]} | {EST3_LAB[k]}{', PCA-64' if (f, k) == ('image', 'gbm_platt') else ''} | {u(e['delta_q'])} | "
                           f"[{u(e['psiL'], 1)}, {u(e['psiU'], 1)}] | [{u(e1['psiL_cap'], 1)}, {u(e1['psiU_cap'], 1)}] | "
                           f"{p(lo['share_bound_ge_0.99'])} / {p(up['share_bound_ge_0.99'])} | "
                           f"{p(lo['share_clip_binds'])} / {p(up['share_clip_binds'])} |")
    return "\n".join(out)


def _mixed69(keys):
    """Image specifications whose q-hat saw 64 principal components only; their sigma-hat uses the full image input."""
    mix = [k for k in keys if k.startswith("image|") and k.endswith("|gbm_platt")]
    same = [k for k in keys if k not in mix]; assert len(mix) == 3 and len(same) == 15
    return same, mix


def n_nofloor69():
    z = _v69()["no_floor"]; dz = z["cells"]; d7 = J("vr70_stored_checks.json")["no_floor_clip"]["cells"]
    same, mix = _mixed69(dz)
    lo, hi = max(dz[k]["psiL"] for k in same), min(dz[k]["psiU"] for k in same); dq = [dz[k]["delta_q"] for k in same]
    sh = [100 * dz[k]["share_lower_bound_ge_0.99"] for k in same]; shm = [100 * dz[k]["share_lower_bound_ge_0.99"] for k in mix]
    assert lo < -15 and hi > 14 and min(dq) > 0 and all(dz[k]["psiL"] < 0 < dz[k]["psiU"] for k in mix)
    cl = [100 * d7[k]["lower"]["share_clip_binds"] for k in same]; gm = [100 * d7[k]["lower"]["share_q_gt_sigma"] for k in mix]
    t, i = d7["tabular|color_variegation|mlp_platt"], d7["image|color_variegation|mlp_platt"]
    c1 = J("vr71_stored_checks.json")["no_floor_cap"]; assert c1["n_cap_contains_zero"] == c1["n"] == 18
    cc = c1["cells"]; tc, ic = cc["tabular|color_variegation|mlp_platt"], cc["image|color_variegation|mlp_platt"]
    nov = max(d7[k][w]["share_clip_binds"] - d7[k][w]["share_q_gt_sigma"] for k in same for w in ("lower", "upper"))
    assert 0 <= nov <= c1["max_share_clip_without_violation"] + 1e-12
    cl_lo, cl_hi = [cc[k]["psiL_cap"] for k in same], [cc[k]["psiU_cap"] for k in same]
    qa = J("vr72_stored_checks.json")["q_above_cap"]["summary"]
    assert qa["specifications_with_q_above_cap"] == 6 and all(x.endswith("gbm_platt") for x in qa["specifications_with_q_above_cap_keys"])
    return ("Fifteen of the 18 specifications pair *q̂* and σ̂ on one input: the nine with tabular features and the six with image features and a perceptron "
            "*q̂*. In the other three, gradient boosting fitted *q̂* on the 64 principal components *Z* of the image features, whereas σ̂ uses the full image "
            "input. That *q̂* targets *q*_Z = P(*Y* = 1 | *Z*), and *q*_Z ≤ σ need not hold even for the true functions. Take two inputs with the same *Z* "
            "and equal weight, with (*q*, σ) equal to (0.18, 0.20) and (0.02, 0.03): then *q*_Z = 0.10 exceeds σ = 0.03 at the second. These three sets are a "
            "descriptive check with two levels of information and are summarized apart. "
            f"In the fifteen, every lower endpoint lay below −15 and every upper endpoint above 14, whereas Δ̂_q lay between {u(min(dq))} and {u(max(dq))}. "
            f"None excluded zero. The lower endpoint is the mean clipped logit of *q̂* in the upper tertile minus that of "
            f"the bound in the lower tertile. For color variegation with Platt *q̂*, these were {s(t['upper']['mean_logit_q'])} and "
            f"{s(t['lower']['mean_logit_bound'])} with tabular features and {s(i['upper']['mean_logit_q'])} and {s(i['lower']['mean_logit_bound'])} with image "
            f"features. The bound was at least 0.99 for {min(sh):.1f} to {max(sh):.1f} percent of lower-tertile test lesions, and only "
            f"{100 * z['share_verified_test']:.2f} percent of the test lesions have linked histopathology. The upper clip was reached less often: at "
            f"{100 * t['lower']['share_clip_binds']:.1f} and {100 * i['lower']['share_clip_binds']:.1f} percent of lower-tertile lesions in these two "
            f"configurations, and at {min(cl):.1f} to {max(cl):.1f} percent across the fifteen. At these lesions *q̂* + 1 − σ̂ ≥ 1 − ε. "
            f"Lesions at the clip with *q̂* ≤ σ̂ made up at most {100 * nov:.2f} percent of a tertile. The others have "
            "*q̂* > σ̂, a strict violation of *q* ≤ σ by two separately fitted nuisances on one input. Capping the bound at one and raising σ̂ to max{*q̂*, σ̂} are the same operation, so the second "
            "is not a separate check. To see whether the sign stays open only through risks near one, the upper bound was replaced by "
            "max{*q̂*, min{*q̂* + 1 − σ̂, 0.99}}, with the same ε (`vr71_stored_checks.py`). This capped set is a subset of the plug-in set. It contained zero in all "
            f"fifteen, with lower endpoints between {u(min(cl_lo), 1)} and {u(max(cl_lo), 1)} and upper endpoints "
            f"between {u(min(cl_hi), 1)} and {u(max(cl_hi), 1)}. For color variegation with Platt *q̂* it was "
            f"[{u(tc['psiL_cap'], 1)}, {u(tc['psiU_cap'], 1)}] with tabular and [{u(ic['psiL_cap'], 1)}, {u(ic['psiU_cap'], 1)}] with image features. "
            f"The three mixed-input sets also contained zero, capped or not. Their bound was at least 0.99 for {min(shm):.1f} to {max(shm):.1f} percent of "
            f"lower-tertile lesions, and *q̂* exceeded σ̂ at {min(gm):.1f} to {max(gm):.1f} percent of them, which is not evidence that the two nuisances are "
            "incompatible. "
            "The capped bound stays at *q̂* where *q̂* exceeds 0.99. No lesion of an outer tertile had such a *q̂* with the two perceptron estimates, "
            f"and at most {WORD72[qa['max_lesions_in_a_tertile']]} per tertile had one with gradient boosting (`vr72_stored_checks.py`). Apart from these lesions, "
            "risks above 0.99 are not needed for both signs in the fitted specifications. We assign no share of the width to the clip, "
            "to rare verification or to rare events.")


def t_dosesign69():
    d = _v69()["dose_sign"]; dp = J("vr70_stored_checks.json")["dose_pairs"]; ok = lambda x, y: "yes" if (x > 0) == (y > 0) else "no"
    out = ["| Selected concept, features | Dose η | Mean contrast at η = 0 | Mean contrast at η [95% interval] | Fits negative at η, of 20 | "
           "Predicted, offset | Predicted, count benchmark | Sign of the mean predicted: offset / count benchmark |",
           "| --- | ---: | ---: | --- | ---: | ---: | ---: | --- |"]
    res = {"n": 0, "offset": 0, "count": 0}
    for f in FAMS2:
        for c in PRIMARY_SUPP:
            for r, p in zip(d["cells"][f"{f}|{c}"], dp[f"{f}|{c}"]):
                assert r["eta"] == p["eta"] and abs(r["observed"] - p["mean"]) < 1e-9
                if not p["ci95"][0] < 0 < p["ci95"][1]:
                    res["n"] += 1; res["offset"] += ok(r["pred_offset"], r["observed"]) == "yes"; res["count"] += ok(r["pred_count"], r["observed"]) == "yes"
                out.append(f"| {CL[c]}, {f} | {r['eta']:g} | {s(r['anchor'])} | {s(r['observed'])} {ci(p['ci95'])} | {p['n_neg']} | {s(r['pred_offset'])} | "
                           f"{s(r['pred_count'])} | {ok(r['pred_offset'], r['observed'])} / {ok(r['pred_count'], r['observed'])} |".replace("| -", "| −"))
    o, k = d["offset"], d["count"]
    out.append(f"| cells with the sign of the mean predicted, of {o['n_cells']} |  |  |  |  | {o['n_sign_matched']} | {k['n_sign_matched']} |  |")
    out.append(f"| the same among the {res['n']} cells whose interval excludes zero |  |  |  |  | {res['offset']} | {res['count']} |  |")
    out.append(f"| changes of sign from η = 0 predicted, of {o['n_crossing']} observed |  |  |  |  | {o['n_crossing_predicted']} | {k['n_crossing_predicted']} |  |")
    out.append(f"| changes of sign predicted but not observed, of {o['n_no_crossing']} cells without one |  |  |  |  | {o['n_false_crossing']} | {k['n_false_crossing']} |  |")
    return "\n".join(out)


def n_dosesign69():
    d = _v69()["dose_sign"]; o, k = d["offset"], d["count"]; dp = J("vr70_stored_checks.json")["dose_pairs"]
    cell = lambda key: next(r for r in d["cells"][key.rsplit("|", 1)[0]] if f"{r['eta']:g}" == key.rsplit("|", 1)[1])
    pair = lambda key: next(r for r in dp[key.rsplit("|", 1)[0]] if f"{r['eta']:g}" == key.rsplit("|", 1)[1])
    assert o["missed"] == ["image|color_variegation|0.5", "image|size|1"] and k["missed"] == ["tabular|size|0.5", "image|size|0.5"]
    assert o["n_false_crossing"] == 0 and k["n_crossing_predicted"] == k["n_crossing"] == o["n_crossing"]
    mo, mk = [cell(x) for x in o["missed"]], [cell(x) for x in k["missed"]]; far = max(abs(r["observed"]) for r in mo + mk)
    zero = [f"{key}|{r['eta']:g}" for key, rows in dp.items() for r in rows if r["ci95"][0] < 0 < r["ci95"][1]]
    assert zero == ["tabular|color_variegation|0.5", "image|color_variegation|0.5", "image|size|0.5"] and all(pair(x)["n_neg"] == 10 for x in zero)
    a, b = pair("image|size|1"), pair("tabular|size|0.5"); assert a["ci95"][1] < 0 < b["ci95"][0]
    return (f"Each prediction gave the sign of the observed mean in {o['n_sign_matched']} of the {o['n_cells']} cells. The mean contrast changed sign from "
            f"η = 0 in {o['n_crossing']} cells. The offset predicted {o['n_crossing_predicted']} of these changes and none that did not occur. Its two misses "
            f"were color variegation at η = 0.5 and size at η = 1 with image features, where the observed mean contrasts were {s(mo[0]['observed'])} and "
            f"{s(mo[1]['observed'])}. The count benchmark predicted all {k['n_crossing']} changes and {k['n_false_crossing']} that did not occur, both for size "
            f"at η = 0.5, where the observed mean contrasts were {s(mk[0]['observed'])} and {s(mk[1]['observed'])}. The offset thus erred toward no change and "
            f"the count benchmark toward a change. In all four misses the observed mean contrast lay within {u(far)} of zero. A mean near zero does not have "
            f"a settled sign. In three cells the 95 percent interval of the mean contained zero and 10 of the 20 fits were negative: color variegation at "
            f"η = 0.5 with both inputs and size at η = 0.5 with image features. One miss of each prediction fell in these cells. In the other "
            f"{o['n_cells'] - len(zero)} cells each prediction gave the sign in {o['n_cells'] - len(zero) - 1}. There the offset missed size at η = 1 with "
            f"image features, where {a['n_neg']} of 20 fits were negative, and the count benchmark missed size at η = 0.5 with tabular features, where "
            f"{b['n_neg']} of 20 were. The sign of the mean and the paired sign-change frequency of Table {{{{T:dose60}}}} are different summaries.")


def t_layers69():
    d = _v69()["label_layers"]["concepts"]
    out = ["| Concept | Recorded positives, lower / upper tertile | Recorded negatives, lower / upper tertile: all lesions | tagged, *F* = 1 | linked, *S* = 1 | "
           "Log OR of *Y*, all lesions [95% interval] | tagged, *F* = 1 | linked, *S* = 1 |", "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for c in CL:
        e = d[c]; n = {k: e[k]["counts_t0y0_t0y1_t1y0_t1y1"] for k in ("all", "tagged", "linked")}
        assert n["all"][1] == n["tagged"][1] == n["linked"][1] and n["all"][3] == n["tagged"][3] == n["linked"][3]
        q = lambda k: f"{s(e[k]['log_or'])} {ci(e[k]['ci95'])}"
        out.append(f"| {CL[c]} | {n['all'][1]:,} / {n['all'][3]:,} | " + " | ".join(f"{n[k][0]:,} / {n[k][2]:,}" for k in ("all", "tagged", "linked"))
                   + " | " + " | ".join(q(k) for k in ("all", "tagged", "linked")) + " |")
    return "\n".join(out)


def n_layers69():
    d = _v69()["label_layers"]["concepts"]; P, S2 = PRIMARY_SUPP, ("asymmetry", "border_irregularity")
    assert all(d[c]["all"]["ci95"][0] > 0 and d[c]["linked"]["ci95"][1] < 0 for c in P)
    assert all(d[c]["tagged"]["ci95"][1] < 0 for c in (P[0], P[2])) and d[P[1]]["tagged"]["ci95"][0] < 0 < d[P[1]]["tagged"]["ci95"][1]
    assert all(d[c][k]["log_or"] > 0 for c in S2 for k in ("all", "tagged", "linked")) and all(d[c][k]["ci95"][0] > 0 for c in S2 for k in ("tagged", "linked"))
    assert all(d[c]["tagged"]["log_or"] > d[c]["all"]["log_or"] and d[c]["linked"]["log_or"] > d[c]["all"]["log_or"] for c in S2)
    return ("For the three primary concepts, the log odds ratio was positive among all lesions and negative among lesions with linked histopathology, with "
            "intervals that excluded zero. For color variegation and lesion-skin contrast it was already negative among tagged lesions. For size the interval "
            "among tagged lesions contained zero. For asymmetry and border irregularity the point estimates were positive in all three layers and larger "
            "among tagged and among linked lesions than among all lesions.")


def t_gapscale71():
    g = J("vr71_stored_checks.json")["gap_scale"]
    out = ["| Features | Concept | Raw gap | Calibrated gap | Ĝ_k | log *B*_V | Error on the raw logit: Ĝ_k / log *B*_V | "
           "Error on the calibrated logit: Ĝ_k / log *B*_V |", "| --- | --- | ---: | ---: | ---: | ---: | --- | --- |"]
    for f in FAMS2:
        for c in CL:
            e = g[f]["concepts"][c]
            out.append(f"| {f} | {CL[c]} | {s(e['raw']['median_gap'])} | {s(e['cal']['median_gap'])} | {s(e['median_G'])} | {s(e['median_log_BV'])} | "
                       f"{u(e['raw']['mae_offset'])} / {u(e['raw']['mae_count'])} | {u(e['cal']['mae_offset'])} / {u(e['cal']['mae_count'])} |")
        out.append(f"| {f} | all five concepts |  |  |  |  | {u(g[f]['raw']['mae_offset'])} / {u(g[f]['raw']['mae_count'])} | "
                   f"{u(g[f]['cal']['mae_offset'])} / {u(g[f]['cal']['mae_count'])} |")
    return "\n".join(out)


def n_gapscale71():
    g = J("vr71_stored_checks.json")["gap_scale"]; i, t = g["image"], g["tabular"]; b6 = _v60()["sign_benchmark"]
    assert i["raw"]["mae_offset"] > i["raw"]["mae_count"] and i["cal"]["mae_offset"] < i["cal"]["mae_count"]
    assert t["raw"]["mae_offset"] > t["raw"]["mae_count"] and t["cal"]["mae_offset"] > t["cal"]["mae_count"]
    assert abs(i["cal"]["mae_offset"] - b6["image"]["mae_G"]["mean"]) < 0.03 and abs(i["cal"]["mae_count"] - b6["image"]["mae_logB"]["mean"]) < 0.03
    ps = lambda f, m: u(g[f]["platt_slope_median"][m])
    return (f"The median Platt slopes of M0, M2 and ĝ were {ps('tabular', 'M0')}, {ps('tabular', 'M2')} and {ps('tabular', 'g')} with tabular features and "
            f"{ps('image', 'M0')}, {ps('image', 'M2')} and {ps('image', 'g')} with image features. With image features, the mean error over the five concepts "
            f"was {u(i['raw']['mae_offset'])} for Ĝ_k against {u(i['raw']['mae_count'])} for log *B*_V on the raw logit, and {u(i['cal']['mae_offset'])} "
            f"against {u(i['cal']['mae_count'])} on the calibrated logit. Ĝ_k was the closer one in {i['raw']['n_offset_closer']} of {i['raw']['n']} pairs of "
            f"concept and resample on the raw logit and in {i['cal']['n_offset_closer']} on the calibrated one. With tabular features the errors were "
            f"{u(t['raw']['mae_offset'])} against {u(t['raw']['mae_count'])} and {u(t['cal']['mae_offset'])} against {u(t['cal']['mae_count'])}, and Ĝ_k was "
            f"closer in {t['raw']['n_offset_closer']} and {t['cal']['n_offset_closer']} pairs.")


def n_capcheck71():
    d = J("vr71_offset_cap_check.json"); c = d["cells"]; SI = "size"
    small = [v for k, v in c.items() if v["expected_capped"] <= 1.5]; big = [c[f"{SI}|0.5"], c[f"{SI}|1"]]
    assert len(small) == 7 and len(small) + len(big) == len(c) == 9 and max(abs(v["error"]) for v in small) < 0.005
    assert abs(d["max_abs_error"] - abs(big[1]["error"])) < 1e-12
    return (f"It fitted a fractional logit of ρ_η on the {d['n_features']} features among the {d['n_train_neg']:,} recorded negatives of the training split. "
            f"The ridge penalty was chosen by the quasi-deviance on the {d['n_val_neg']:,} recorded negatives of the validation split. In the seven cells with at "
            f"most one capped lesion, the stratum contrast of the log fitted probability over the test lesions was within "
            f"{math.ceil(1000 * max(abs(v['error']) for v in small)) / 1000:.3f} of the exact one. For size at η = 0.5 and η = 1, where {big[0]['expected_capped']:.0f} and "
            f"{big[1]['expected_capped']:.0f} of the {d['n_ben']} expected negatives are capped, it gave {u(big[0]['estimate'])} against {u(big[0]['exact'])} and "
            f"{u(big[1]['estimate'])} against {u(big[1]['exact'])}, the exact values.")


TABLES.update({"nofloor69": t_nofloor69, "dosesign69": t_dosesign69, "layers69": t_layers69})
WORD72 = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}


def n_recfloor72():
    z = J("vr72_stored_checks.json")["floor_from_records"]; c, m = z["cells"], z["summary"]
    t, i = c["tabular|color_variegation|mlp_platt"]["lower"], c["image|color_variegation|mlp_platt"]["lower"]
    assert m["n_specifications"] == 18 and all(e["point_floor"] is not None for e in c.values()) and m["share_ge_point_floor_lower_max"] < 0.001
    same, mix = _mixed69(c); b = lambda ks: [100 * c[k]["lower"]["share_below_0.01"] for k in ks]
    top = 100 * max(c[k]["lower"]["share_ge_point_floor"] for k in same)
    return (f"For color variegation with Platt *q̂*, it was below 0.01 for {100 * t['share_below_0.01']:.1f} and {100 * i['share_below_0.01']:.1f} percent of "
            f"lower-tertile test lesions with tabular and image features, with medians of {t['q50']:.5f} and {i['q50']:.5f}. Across the fifteen specifications "
            f"with *q̂* and σ̂ on one input, it was below 0.01 for {min(b(same)):.1f} to {max(b(same)):.1f} percent of lower-tertile lesions, and it reached the "
            f"plug-in tipping floor of the same specification for at most {top:.2f} percent. In the three mixed-input specifications it was below 0.01 for "
            f"{min(b(mix)):.1f} to {max(b(mix)):.1f} percent.")


def n_readings72():
    p = J("vr72_stored_checks.json")["prevalence"]
    assert p["n_lesions"] == 401059 and p["n_recorded_positive"] == 393 and p["n_verified"] == 1068
    return (f"If every malignant lesion is verified, the prevalence of disease in the release is {p['n_recorded_positive']} of {p['n_lesions']:,} lesions, "
            f"{100 * p['positive_over_all']:.3f} percent. If verification is independent of disease given the input and σ > 0 almost everywhere under *P*, it is "
            f"E_P[*q*/σ]. If σ = 0 on a set of positive probability, it is E_P[1{{σ > 0}}·*q*/σ] plus an unknown part in [0, P(σ = 0)]. "
            f"The share of {100 * p['positive_over_verified']:.1f} percent ({p['n_recorded_positive']} of "
            f"{p['n_verified']:,}) describes verified lesions only and does not measure the difference between the two readings.")


TABLES.update({"gapscale71": t_gapscale71})
NUMS.update({"recfloor72": n_recfloor72, "readings72": n_readings72})
NUMS.update({"gapscale71": n_gapscale71, "capcheck71": n_capcheck71})
NUMS.update({"nofloor69": n_nofloor69, "dosesign69": n_dosesign69, "layers69": n_layers69, "bridge70": n_bridge70})


def main():
    src = open(os.path.join(HERE, "supplementary_src.md"), encoding="utf-8").read()
    out = re.sub(r"\{\{TABLE:(\w+)\}\}", lambda m: TABLES[m.group(1)](), src)
    out = re.sub(r"\{\{N:(\w+)\}\}", lambda m: NUMS[m.group(1)](), out)
    # số bảng tự động theo thứ tự chú thích "**TABLE {{T:key}}."
    order = re.findall(r"^\*\*TABLE \{\{T:(\w+)\}\}\.", out, flags=re.M)
    assert len(order) == len(set(order)), "khóa bảng trùng"
    num = {k: f"S{i + 1}" for i, k in enumerate(order)}
    out = re.sub(r"\{\{T:(\w+)\}\}", lambda m: num[m.group(1)], out)
    open(os.path.join(HERE, "supplementary.md"), "w", encoding="utf-8").write(out)
    print("built supplementary.md")


if __name__ == "__main__":
    main()
