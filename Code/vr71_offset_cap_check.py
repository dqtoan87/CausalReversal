#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VR71 — Can the offset of the dose rule be estimated with its cap by a direct regression? A method check on the tabular input,
where the answer is known (post-inspection; no learner is fitted).

The offset of the dose rule of vr46 is log r0(x) with r0(x) = E[rho_eta(z_k) | x, Y = 0] and rho_eta(z) = min{1, kappa_eta *
exp(eta * z)}. With tabular features z_k is part of the input, so r0 = rho_eta(z_k) exactly. With image features vr46 used a
first-order prediction without the cap. A direct estimate of r0 would include the cap. Before using one for image features,
this script checks the estimator where the truth is known.

  target     rho_eta(z_k) of every recorded negative of the training split, with kappa_eta from that pool and 320 expected
             negatives, exactly as in vr46 (function poisson_probs of vr26).
  estimator  fractional logit (quasi-binomial likelihood with the known probability as response), linear in the 47
             standardized tabular features, ridge penalty alpha on the slopes, fitted on all recorded negatives of the
             training split.
  alpha      {0.01, 0.1, 1, 10, 100, 1000}; selected by the mean quasi-deviance on the recorded negatives of the validation
             split (other patients), with rho_eta from the same rule.
  check      stratum contrast of the log fitted probability over the test lesions, against the exact contrast of
             log rho_eta(z_k) on the same lesions, for the three primary concepts and eta in {-1, 0.5, 1}.

Result of the check: the contrast is a difference of mean logs, and it depends on the small probabilities of the lower
tertile, which the fit criterion hardly constrains. Where the cap is strong the selected fit misses the exact contrast, and
penalties with almost equal held-out deviance give different contrasts. No estimate with the cap is therefore reported for
image features.

Run from Code/ on CPU:  CUDA_VISIBLE_DEVICES= NUMPY_MADVISE_HUGEPAGE=0 python3 vr71_offset_cap_check.py
Out -> Result/vr71_offset_cap_check.json
"""
from __future__ import annotations

import numpy as np

import vr_common as R
from vr60_stored_checks import PRIMARY

ETAS = (-1.0, 0.5, 1.0)
ALPHAS = (0.01, 0.1, 1.0, 10.0, 100.0, 1000.0)
N_BEN = 320


def fit(torch, X, rho, alpha, w0=None, b0=None):
    """Fractional logit with a ridge penalty: minimise sum softplus(z) - rho * z + alpha / 2 * |w|^2, z = X w + b."""
    w = (torch.zeros(X.shape[1], dtype=X.dtype) if w0 is None else w0.clone()).requires_grad_(True)
    m = float(rho.mean())
    b = (torch.tensor(np.log(m / (1 - m)), dtype=X.dtype) if b0 is None else b0.clone()).requires_grad_(True)
    opt = torch.optim.LBFGS([w, b], lr=1.0, max_iter=400, tolerance_grad=1e-8, tolerance_change=1e-12, history_size=30, line_search_fn="strong_wolfe")

    def closure():
        opt.zero_grad()
        z = X @ w + b
        loss = (torch.nn.functional.softplus(z) - rho * z).sum() + 0.5 * alpha * (w @ w)
        loss.backward()
        return loss

    for _ in range(3):                                      # restarts of the line search
        opt.step(closure)
    return w.detach(), b.detach()


def main():
    import torch
    from vr21_dose_calibrated import features
    from vr26_dose_poisson import poisson_probs
    torch.set_num_threads(32)
    df, fold = R.load_isic(); fold = np.asarray(fold); Y = df.Y.to_numpy()
    Zs = {c: ((df[R.CONCEPTS[c]] - df[R.CONCEPTS[c]].mean()) / df[R.CONCEPTS[c]].std()).fillna(0.0).to_numpy() for c in PRIMARY}
    te = np.flatnonzero(fold == "test"); neg = np.flatnonzero((fold == "train") & (Y == 0)); vneg = np.flatnonzero((fold == "val") & (Y == 0))
    Tf = {c: R.SV.tertile(df, R.CONCEPTS[c]).fillna(-1).to_numpy() for c in PRIMARY}
    X, _ = features(df, "tabular")
    Xn, Xv, Xt = (torch.from_numpy(np.ascontiguousarray(X[i]).astype(np.float64)) for i in (neg, vneg, te))
    out = {"n_ben": N_BEN, "etas": list(ETAS), "alphas": list(ALPHAS), "n_train_neg": int(len(neg)), "n_val_neg": int(len(vneg)), "n_test": int(len(te)),
           "n_features": int(X.shape[1]), "cells": {}}
    for k in PRIMARY:
        T = Tf[k][te]; D = lambda v: float(v[T == 1].mean() - v[T == 0].mean())
        for eta in ETAS:
            ptr, kap = poisson_probs(np.exp(eta * Zs[k][neg]), N_BEN)
            rho = lambda idx: np.minimum(1.0, kap * np.exp(eta * Zs[k][idx]))
            assert np.allclose(rho(neg), ptr) and abs(ptr.sum() - N_BEN) < 1e-6
            rn, rv = torch.from_numpy(rho(neg)), torch.from_numpy(rho(vneg)); w = b = None; fits = {}
            for a in sorted(ALPHAS, reverse=True):          # warm start from the stronger penalty
                w, b = fit(torch, Xn, rn, a, w, b)
                with torch.no_grad():
                    zv = Xv @ w + b
                    dev = float((torch.nn.functional.softplus(zv) - rv * zv).mean())
                    logm = -np.logaddexp(0.0, -(Xt @ w + b).numpy())
                fits[a] = {"val_deviance": dev, "contrast": D(logm)}
            best = min(ALPHAS, key=lambda a: fits[a]["val_deviance"]); exact = D(np.log(rho(te)))
            near = [a for a in ALPHAS if fits[a]["val_deviance"] <= 1.02 * fits[best]["val_deviance"]]     # within two percent of the best
            cell = {"kappa": float(kap), "expected_capped": float(np.sum(ptr[ptr >= 1.0])), "exact": exact, "alpha": best,
                    "estimate": fits[best]["contrast"], "error": fits[best]["contrast"] - exact,
                    "near_best_alphas": near, "near_best_range": [min(fits[a]["contrast"] for a in near), max(fits[a]["contrast"] for a in near)],
                    "fits": {str(a): fits[a] for a in ALPHAS}}
            out["cells"][f"{k}|{eta:g}"] = cell
            R.log(f"vr71 cap check {k:22s} eta {eta:+g}: exact {exact:+.3f} estimate {cell['estimate']:+.3f} (alpha {best:g}); within 2% of the best deviance: "
                  f"[{cell['near_best_range'][0]:+.3f}, {cell['near_best_range'][1]:+.3f}]; capped {cell['expected_capped']:.0f} of {N_BEN}")
    e = [abs(v["error"]) for v in out["cells"].values()]
    out["max_abs_error"] = float(max(e)); out["mean_abs_error"] = float(np.mean(e))
    out["max_abs_relative_error"] = float(max(abs(v["error"] / v["exact"]) for v in out["cells"].values()))
    R.log(f"vr71 cap check: largest absolute error {out['max_abs_error']:.3f}, mean {out['mean_abs_error']:.3f}")
    R.save_json(out, "vr71_offset_cap_check.json")


if __name__ == "__main__":
    main()
