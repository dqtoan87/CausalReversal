#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR58 — Post-inspection check of the verified-lesion target of the common readout (Supplementary Section S5, Table S13).

vr5_representation.py fits, on the penultimate features of each fine-tuned encoder (seeds 0 to 2, uniform probe sample
of 30,000 test lesions), a ridge readout to target_S = logit(clip(q̂/σ̂, 1e-6, 1 − 1e-6)). Here q̂ and σ̂ are the
two tabular gradient-boosting nuisances of vl1_identification.py (Result/vl_nuisance.npz), fitted SEPARATELY, so
q̂/σ̂ can exceed one although q ≤ σ holds for the true functions on one input. Where it does, the clip sets the target
to logit(1 − 1e-6) ≈ 13.8.

This script
  1. counts the probe lesions with q̂ ≥ σ̂ (and those at the lower clip);
  2. recomputes the readout_S alignments of vr5 with the same target and checks that they equal the stored values;
  3. refits the readout with those lesions left out of the target (concept directions unchanged) and reports, per
     concept and seed, the alignment under M0 and M2 and whether each sign is kept.
No model is refitted. CPU only.

  python3 vr58_readout_ratio.py      -> Result/vr58_readout_ratio.json
"""
from __future__ import annotations

import json
import os

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

import vr_common as R
from vr5_representation import FT, SEEDS, cos, ridge_dir

CLIP = 1e-6


def main():
    df, fold = R.load_isic()
    nz = np.load(os.path.join(R.MISS_RES, "vl_nuisance.npz"))
    q, sig = nz["q"], nz["sigma"]
    t_s = R.logit(np.clip(q / sig, CLIP, 1 - CLIP))
    t_drop = t_s.copy()
    t_drop[q >= sig] = np.nan                      # ridge_dir fits on finite targets only
    stored = json.load(open(os.path.join(R.RES, "vr5_representation.json")))["summary"]["ft"]["readout_S"]

    out = {"clip": CLIP, "target_at_upper_clip": float(R.logit(np.array([1 - CLIP]))[0]), "seeds": list(SEEDS),
           "alignment": {"original": {}, "dropped": {}}}
    probe0 = None
    max_diff = 0.0
    for reg in ("M0", "M2"):
        for s in SEEDS:
            z = np.load(os.path.join(FT, f"ft_{reg}_s{s}.npz"))
            probe, uni = z["probe"], z["is_uniform"]
            if probe0 is None:
                probe0, uni0 = probe, uni
            assert np.array_equal(probe, probe0) and np.array_equal(uni, uni0), "probe sample differs between runs"
            Hu = z["h"].astype(np.float32)[uni]
            d_orig = ridge_dir(Hu, t_s[probe][uni])
            d_drop = ridge_dir(Hu, t_drop[probe][uni])
            for c in R.IMAGE_CONCEPTS:
                wc = ridge_dir(Hu, df[R.CONCEPTS[c]].to_numpy(float)[probe][uni])
                a_o, a_d = cos(d_orig, wc), cos(d_drop, wc)
                out["alignment"]["original"].setdefault(c, {}).setdefault(reg, []).append(a_o)
                out["alignment"]["dropped"].setdefault(c, {}).setdefault(reg, []).append(a_d)
                max_diff = max(max_diff, abs(a_o - stored[c][reg][SEEDS.index(s)]))
            R.log(f"{reg} seed {s} done")

    idx = probe0[uni0]
    assert np.all(fold[idx] == "test")
    above = q[idx] >= sig[idx]
    out["n_probe"] = int(len(idx))
    out["n_q_ge_sigma"] = int(above.sum())
    out["n_lower_clip"] = int((q[idx] / sig[idx] <= CLIP).sum())
    out["n_target_dropped_fit"] = int(len(idx) - above.sum())
    out["max_abs_diff_vs_vr5"] = float(max_diff)

    summ = {}
    for c in R.IMAGE_CONCEPTS:
        o, d = out["alignment"]["original"][c], out["alignment"]["dropped"][c]
        summ[c] = {
            "mean_original": {r: float(np.mean(o[r])) for r in ("M0", "M2")},
            "mean_dropped": {r: float(np.mean(d[r])) for r in ("M0", "M2")},
            "n_seeds_opposite_dropped": int(sum(np.sign(a) != np.sign(b) for a, b in zip(d["M0"], d["M2"]))),
            "sign_kept_all": bool(all(np.sign(a) == np.sign(b) for r in ("M0", "M2") for a, b in zip(o[r], d[r]))),
        }
    out["summary"] = summ
    out["all_signs_kept"] = bool(all(v["sign_kept_all"] for v in summ.values()))
    out["n_concepts_opposite_any_seed_dropped"] = int(sum(v["n_seeds_opposite_dropped"] > 0 for v in summ.values()))
    R.log(f"q̂ ≥ σ̂ for {out['n_q_ge_sigma']} of {out['n_probe']}; max diff vs vr5 {max_diff:.2e}; "
          f"all signs kept {out['all_signs_kept']}")
    R.save_json(out, "vr58_readout_ratio.json")


if __name__ == "__main__":
    main()
