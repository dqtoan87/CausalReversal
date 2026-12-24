# Supplementary Material

**Causal Analysis of Learning Reversal under Selective Verification in Skin Cancer Classification**

## S1. Notation and proofs

Table S1 fixes the notation. The code uses the same names, so each symbol can be traced to its implementation.

**TABLE S1. Notation used in the paper and in the code.**

| Symbol | Meaning | Name in code |
| --- | --- | --- |
| *D* | latent reference class under the binary rule of the release, in which Indeterminate histopathology is not malignant; a linked report is assumed to record it; observed only where *S* = 1. Reading *D* as malignancy at the imaging visit further assumes that a report linked within the three-month window describes the lesion at that visit. Latent disease always means *D* | `D` |
| *X*, *X̃* | lesion appearance, not recorded; learner input computed from the one capture the release kept per lesion, chosen with the manual tag and the pathology link | `x` |
| *C* | concept read from the released capture by the total-body photography system | concept columns |
| *D*_rec | recorded diagnosis of PAD-UFES-20: histopathology when biopsied, clinical diagnosis otherwise; it stands in for *D* in that analysis only | `D` |
| *K* | inclusion of an image in the released cohort; every probability conditions on *K* = 1 | not modeled; the data are the release |
| *U*, *G*_site, *W* | patient-level risk, acquisition site, clinical information outside the image | not modeled directly |
| *F* | manual tag recorded in the release: `lesion_id` non-missing; 22,058 lesions | `F` |
| *S* | linked histopathology recorded in the release: `iddx_2` non-missing, Malignant, Benign or Indeterminate, from a biopsy within three months of imaging; 1,068 lesions, all with *F* = 1 | `S` |
| *Y* = *D*·*S* | recorded malignant label, the binary `target` of the release | `Y` |
| *t* | lower (0) or upper (1) cohort tertile of a concept | `tertile` |
| π¹(*x*), π⁰(*x*) | P(*S* = 1 \| *D* = 1, *x*) and P(*S* = 1 \| *D* = 0, *x*) | `pi1`, `pi0` |
| *p*(*x̃*), *p*ₜ | P(*D* = 1 \| *x̃*) and P(*D* = 1 \| *t*), the latent disease risk given the input and in tertile *t* | not estimated |
| πₜ¹, πₜ⁰ | P(*S* = 1 \| *D* = 1, *t*) and P(*S* = 1 \| *D* = 0, *t*), the verification probabilities in tertile *t* | enter through *A* and *B* |
| *N* | *S*(1 − *Y*), indicator of a biopsied recorded negative | `V` |
| *g*(*x̃*) | P(*S* = 1 \| *x̃*, *Y* = 0), verification propensity among recorded negatives, observable | `g` |
| *G*_k | stratum contrast of log *g* on the evaluation distribution, the Bayes-optimal gap of Proposition 1 | `G` |
| *R*, *r*_y(*x̃*) | filter applied to lesions of a stated base law, and P(*R* = 1 \| *Y* = *y*, *x̃*) under that law; the base law is *P* unless stated | `erm_y`, `erm_verified`, dose rules |
| *a*_k(*x̃*) | P_E(*t* = 1 \| *x̃*)/P_E(*t* = 1) − P_E(*t* = 0 \| *x̃*)/P_E(*t* = 0), weight of Proposition 2, always taken under the evaluation law *E* | `vr42_sharp_weighted` |
| *A*, *B* | π₁¹/π₀¹ and π₁⁰/π₀⁰, not observable | `logA`, `logB` |
| *g*_t, *B*_V | P(*S* = 1 \| *Y* = 0, *t*), the share of biopsied lesions among recorded negatives of tertile *t*; *B*_V = *g*₁/*g*₀ | `g_t`, `B_V` |
| θ_k, δ | disease log odds ratio between the strata, log OR_D, and log *B* − log *A* | `theta`, `delta` |
| *q*(*x̃*), σ(*x̃*) | P(*Y* = 1 \| *x̃*) and P(*S* = 1 \| *x̃*), the overall verification propensity | `q`, `sigma` |
| *P*, *E* | source law of the released cohort, which defines *p*, *q*, σ, *g* and *s*; evaluation law over which stratum means and *a*_k are taken, the empirical test distribution in the paper | not modeled directly |
| *s*(*x̃*), *s*_min | P(*S* = 1 \| *D* = 1, *x̃*) = π¹(*x̃*), the product of the probabilities of a tag and of a link given a tag, and its assumed pointwise floor; *s* without an argument is a value of that floor, as in ψ_L(*s*) | `s`, `s_min` |
| ψ_k, ψ_L, ψ_U | contrast of mean logit *p* between the outer tertiles, the disease target, and the endpoints of Proposition 2, all without clipping | `psi` |
| clip_ε(*u*), ψ_k^ε | min{1 − ε, max{ε, *u*}} with ε = 10⁻⁷; the disease target with clip_ε(*p*) in place of *p* | `np.clip` |
| *q*_min | lower bound of the isotonic estimate of *q*, 10⁻⁶ unless stated; part of that estimator and separate from ε | `np.clip` |
| ψ_L^ε, ψ̂_L^ε | lower endpoint for ψ_k^ε with the true *q* and σ; its plug-in estimate, used in every ISIC-2024 analysis. With image features the plug-in uses min{*q*/*s*_min, 1} and estimates the lower end of a wider outer interval | `psiL` |
| *s*∗, *s*_T | oracle tipping floor inf{*s*_min : ψ_L > 0}, from the true *q* and σ; floor on the average malignant verification of the lower tertile in the marginal analysis | `s_star`, `tipping` |
| *ŝ*∗, *ŝ*₉₅ | plug-in tipping floor, the smallest floor on a grid of step 0.01 with ψ̂_L^ε > 0; bootstrap stability threshold, the smallest floor at which this holds in 95 percent of refits | `s_star`, `stability` |
| *g*_tag, *g*_link | P(*F* = 1 \| *x̃*, *Y* = 0) and P(*S* = 1 \| *x̃*, *Y* = 0, *F* = 1); *g* = *g*_tag·*g*_link | not estimated |
| Λ_k | stratum contrast of log(π¹/π⁰), with π^d(*x̃*) = P(*S* = 1 \| *D* = *d*, *x̃*), so that π¹ is the *s* of Section III-E; Δ^Bayes_{M2,k} = ψ_k + Λ_k | not identified |
| Δ^Bayes_{m,k}, Δ_q | contrast of the unclipped Bayes-optimal logit under the training law of learner *m*; difference in mean logit *q* between the outer tertiles | not computed; `delta_q` |
| ζ₀(*s*), ζ₁(*s*) | remainders of the expansion of the stratum-formula endpoints in log *s* | not computed |
| *H*_tr | 1 for patients of the training split | `fold` |
| *p̄*(*x̃*) | upper bound min{*q*/*s*_min, *q* + 1 − σ} on disease risk in Proposition 2; the image-feature computations use the outer bound min{*q*/*s*_min, 1} | `U` |
| M0, M2 | learner on all lesions with *Y*; learner on verified lesions only | `erm_y`, `erm_verified` |
| Γ_{E,k}(*f*) | mean logit of a fitted model *f* in the upper minus the lower stratum of concept *k*, over evaluation distribution *E* | local helper `D(·)` inside the learner scripts, distinct from the disease column `D` |
| Δ_{m,k}, *T*^⋆_{m,k} | learned contrast of learner *m* on the realized split, averaged over seeds; the seed-averaged contrast refitted after one joint resample of patients, with the validation set fixed | `vr9_closing`, `vr43_three_seed_primary` |
| *J*_t | log E[ρ \| *t*] − E[log ρ \| *t*] ≥ 0 for an inclusion probability ρ in tertile *t*; *J*₁ − *J*₀ is the log ratio of means minus the contrast of mean logs | `vr65_stored_checks` |
| η, ρ_η, *u*_i | selection dose, inclusion probability of a recorded-negative training lesion, and the uniform variable that decides inclusion of lesion *i* | `vr26_dose_poisson`, `vr21_dose_calibrated` |
| ξ | optimizer seed of one fit; Δ_{m,k} averages over it | `seed` |
| ω | exogenous random numbers of the dose design: inclusion uniforms, recorded-positive training draw, validation-set draw and ξ | `vr46_dose_fixed_val` |
| τ_j(η₁, η₀), τ_pool(*v*) | training-selection effect, E_ω[Δ_j(η₁, ω) − Δ_j(η₀, ω)]; the same effect for biopsied against random training negatives at validation source *v* | `vr46_dose_fixed_val`, `vr55_checks` |

**Release stage.** Fig. 1(a) shows the assumed verification pathways and omits the selection into the release. That step is documented by the data descriptor but not recorded for every candidate lesion (Kurtansky et al., 2024). The photography software detects lesions and estimates their size, and a clinician can tag any lesion. Crops were exported for automatically detected lesions larger than 2.5 mm and for tagged lesions regardless of size. A pathology report enters as a link when the biopsy took place within three months of imaging. Lesions with reports outside this window, and lesions marked as biopsied without a report, were excluded. Patients with a prior biopsy or skin cancer were prioritized. The release then kept one capture per lesion: one drawn at random among the qualifying captures of a lesion with a linked report, and otherwise the patient's most recent capture with manual tags, or the most recent one if there were none. Let *K* = 1 mark inclusion and *d*_max the estimated maximum diameter (`clin_size_long_diam_mm`). Both the tag and the diameter cause *K*, so *F* → *K* ← *d*_max is a collider, and every analysis conditions on it. Among released lesions with *d*_max < 2.5 mm, *F* = 1 holds by rule. Conditioning on *K* = 1 can therefore associate size with the tag, and through *F* → *S* with verification, even if size played no part in the clinical decision. Concepts correlated with size share this association. We therefore read *B*_V, *G*_k and *A* as properties of the release. Keeping only lesions with a recorded *d*_max ≥ 2.5 mm removes the lesions below the cut, all of them tagged, and keeps those recorded at exactly 2.50 mm. It also conditions on a measure of size. It leaves in place how size was recorded, the exclusions and the choice of capture (Section S6, export rule).

**Positivity and integrability.** Each statement has its own conditions. Proposition 1 holds at every *x̃* with 0 < P(*Y* = 1 | *x̃*) < 1 and *r*₀(*x̃*), *r*₁(*x̃*) > 0. Its stratum contrast needs logit *q* and log *g* to be integrable within each stratum. Lemma 1 needs 0 < *p*_t < 1 and positive cell probabilities π_t^d of the outer-tertile table. A verification probability of zero at some *x̃* does not matter if the pooled cell is positive. Proposition 2 needs *s*_min ∈ (0, 1], *q* and *p̄* in (0, 1), and logit *q* and logit *p̄* integrable within each outer tertile. Risk functions such as *p*, *q*, σ and *g* are conditional probabilities on the released cohort. Contrasts average them over an evaluation distribution, the empirical test distribution in the paper. In the code, probabilities are clipped to [10⁻⁷, 1 − 10⁻⁷] before a logit. If a pooled cell of Lemma 1 has probability zero, the verified-only odds ratio is undefined, and a unit test checks that the code does not return a finite value in that case.

**Proof of Proposition 1.** Fix an input value *x̃* and write *r*_y(*x̃*) = P(*R* = 1 | *Y* = *y*, *x̃*). By Bayes' rule, P(*Y* = 1, *R* = 1 | *x̃*) = P(*Y* = 1 | *x̃*)·*r*₁(*x̃*) and P(*Y* = 0, *R* = 1 | *x̃*) = P(*Y* = 0 | *x̃*)·*r*₀(*x̃*). Their ratio is the odds of *Y* = 1 given *x̃* and *R* = 1, and taking logarithms gives the statement. No disease label, and no assumption on how *D* enters *Y*, is used.

*Base law and patient split.* The identity holds under any law from which lesions are drawn before the filter *R* is applied, with *q* and *r*_y taken under that law. Proposition 1 uses the cohort law *P*. The fitted models see only patients of the training split, *H*_tr = 1. The split shuffles patients within the strata with and without a malignant label and takes 60 percent of each. Given the stratum, *H*_tr is therefore independent of every other patient variable, and its probability is the same in both strata up to rounding of their sizes. Averaged over the random split, P(*S* = 1 | *x̃*, *Y* = 0, *H*_tr = 1) = *g*(*x̃*) and P(*Y* = 1 | *x̃*, *H*_tr = 1) = *q*(*x̃*) up to that rounding. In the realized split they differ by sampling. The estimates *q̂* and *ĝ* use the training split, and the contrasts average them over the test lesions. The diagnostics of Section IV-C are thus plug-in comparisons, not applications of the identity to a finite split.

*Selection that depends on appearance.* Suppose *R* is independent of *X̃* given *X* and *Y*, and write *r*_y(*x*) = P(*R* = 1 | *Y* = *y*, *x*). Then *r*_y(*x̃*) = E[*r*_y(*X*) | *x̃*, *Y* = *y*]. Without this condition, for example if clinicians used age or site beyond what the image shows, the statement still holds with *r*_y defined on the input. The averaging step, however, does not.

*Training on verified lesions.* With *R* = *S*, a lesion with *Y* = 1 has *S* = 1, so *r*₁(*x̃*) = 1. On the input itself, *r*₀(*x̃*) = P(*S* = 1 | *x̃*, *Y* = 0) = *g*(*x̃*). The Bayes-optimal M0 predicts *f*₀ = P(*Y* = 1 | *x̃*). The Bayes-optimal M2 predicts *f*₂ = P(*Y* = 1 | *x̃*, *S* = 1), which equals P(*D* = 1 | *x̃*, *S* = 1). Hence logit *f*₀ − logit *f*₂ = log *g*(*x̃*), and the offset of verified-only selection is logit *f*₂ − logit *f*₀ = −log *g* ≥ 0. Write *G*_k for the stratum contrast of log *g*. Taking the mean of these unclipped logits over each stratum of the evaluation population and subtracting gives Δ^Bayes_{M2,k} = Δ^Bayes_{M0,k} − *G*_k, so the two Bayes-optimal contrasts have opposite signs exactly when Δ^Bayes_{M0,k}(Δ^Bayes_{M0,k} − *G*_k) < 0. If a logit is shifted by a constant, for example because positives were resampled, the shift is the same in both strata and cancels in the contrast. These statements concern unclipped logits. The learned contrasts clip the predicted probability before the logit, which can change a difference of stratum means, so they are compared with Δ^Bayes only as a diagnostic.

*Two stages.* Every recorded positive is tagged and linked, and *S* = 1 implies *F* = 1. Let *g*_tag(*x̃*) = P(*F* = 1 | *x̃*, *Y* = 0) and *g*_link(*x̃*) = P(*S* = 1 | *x̃*, *Y* = 0, *F* = 1). Then *g* = *g*_tag·*g*_link wherever *g*_tag > 0. Consider the Bayes-optimal learner of the law restricted to tagged lesions, *R* = *F*. Proposition 1 with *r*₁ = 1 and *r*₀ = *g*_tag gives its logit as that of M0 minus log *g*_tag. Applied again within the tagged lesions, with *r*₀ = *g*_link, it gives the logit of M2 as that of the tagged-only learner minus log *g*_link. On the common support, with the same evaluation law and tertiles, the Bayes contrast of M0 minus that of the tagged-only learner is the stratum contrast of log *g*_tag. That of the tagged-only learner minus that of M2 is the stratum contrast of log *g*_link. Their sum is *G*_k. The factors of Table S54 are the count versions of the two terms: log *B*_V is the log tag ratio plus the log link ratio. No learner was trained on all tagged lesions, so the decomposition is a statement about Bayes-optimal learners. Three results of the paper concern other objects. The tagged arm of Section IV-B draws a fixed number of tagged recorded negatives without linked histopathology. Table S64 changes the evaluation lesions with the learners held fixed. Table S55 describes the recorded label.

*Controlled selection dose.* Recorded-positive training lesions are drawn uniformly, so *r*₁ is constant. Each recorded-negative training lesion enters independently with probability ρ_η(*z*_k) = min{1, κ_η exp(η*z*_k)}. Here *z*_k is the standardized concept read from the lesion's released capture, and κ_η is chosen so that the expected number equals the target. The rule gives P(*R* = 1 | *z*_k, *x̃*, *Y* = 0) = ρ_η(*z*_k), so *r*₀(*x̃*) = E[ρ_η(*z*_k) | *X̃* = *x̃*, *Y* = 0] with no condition on *X*. If *z*_k is a function of *x̃*, then *r*₀(*x̃*) = ρ_η(*z*_k(*x̃*)) exactly, and the predicted change of Δ^Bayes_j is minus the stratum contrast of log ρ_η(*z*_k) on the evaluation population. Exactness refers to the Bayes shift when this rule, with κ_η fixed on the recorded negatives of the training pool, is applied to a source law with common class support. It does not refer to the empirical law of the pool, in which every lesion has its own input and *q* is zero or one. The effects of Section IV-B come from finite training draws and use the shift as a benchmark. Without the cap this is −η·μ_{kj}, with μ_{kj} = E[*z*_k | *t*_j = 1] − E[*z*_k | *t*_j = 0]. If the input determines *z*_k only partly, this average must be estimated. Ignoring the cap and treating *z*_k given *x̃* and *Y* = 0 as normal with mean *m*_k(*x̃*) and variance Var_k(*x̃*), log *r*₀(*x̃*) = log κ_η + η*m*_k(*x̃*) + η²Var_k(*x̃*)/2. The first-order prediction uses *m*_k only, which is exact when Var_k does not depend on *x̃*. The second-order prediction adds the stratum contrast of Var_k. Both are approximations. We estimate *m*_k by ridge regression of *z*_k on the input among recorded-negative training lesions, and Var_k by ridge regression of the squared residual on a held-out half.

*Sampling without replacement.* A second design drew exactly *n* recorded negatives by the Gumbel top-*k* construction (Kool et al., 2019) with weights *w* = exp(η*z*). Its inclusion probabilities are not proportional to *w*. They are well approximated by 1 − exp(−λ_G*w*), with λ_G fixed by the expected count, which is proportional to *w* only while λ_G*w* is small. Section S6 reports the size of the deviation.

**Proof of Lemma 1.** Among verified lesions in stratum *t*, P(*D* = 1, *S* = 1 | *t*) = *p*ₜπₜ¹ and P(*D* = 0, *S* = 1 | *t*) = (1 − *p*ₜ)πₜ⁰. The odds of disease among verified lesions are therefore odds(*p*ₜ)·πₜ¹/πₜ⁰. Taking the ratio across strata gives OR_{D|S} = OR_D·*A*/*B*, the classical multiplicative selection bias factor with the four selection probabilities grouped into a malignant and a benign ratio. Logarithms give log OR_{D|S} = θ − δ. For θ > 0, the association keeps its sign exactly when δ < θ. It is weaker when 0 < δ < θ and stronger when δ < 0. It reverses when δ > θ, which is equivalent to *B*/*A* > OR_D. For θ < 0 the same argument gives reversal for δ < θ, attenuation for θ < δ < 0 and amplification for δ > 0. If *A* = *B*, then OR_{D|S} = OR_D. If θ = 0, then log OR_{D|S} = −δ.

**Relation between *g*_t and *g*(*x̃*).** By iterated expectations, *g*_t = E[P(*S* = 1 | *X̃*, *Y* = 0, *t*) | *Y* = 0, *t*]. This equals E[*g*(*X̃*) | *Y* = 0, *t*] when *t* is a function of *x̃*, as for the tabular input, or when *S* is independent of *t* given *X̃* and *Y* = 0. Otherwise the two can differ. For example, if *X̃* carries no information, the three tertiles hold equally many recorded negatives and their verification rates are 0.10, 0.20 and 0.30, then *g*(*X̃*) = 0.20 in every tertile while *B*_V = 3. *B*_V is also a ratio of means, whereas *G*_k of Proposition 1 contrasts means of log *g* over the evaluation population. Only *G*_k equals the Bayes-optimal gap. We use *B*_V for Lemma 1, for the marginal analysis and to describe the strength of the designed dose. Its logarithm also serves as a count benchmark for the learner gap, without a theoretical claim (Table S47). The count benchmark of a designed dose replaces *g* by ρ_η in the same way. Two steps separate the two benchmarks. The first is the order of averaging. For one inclusion probability ρ and one distribution of lesions, let *J*_t = log E[ρ | *t*] − E[log ρ | *t*]. By Jensen's inequality *J*_t ≥ 0, with equality only if ρ is almost surely constant within the tertile. The log ratio of means minus the contrast of mean logs is *J*₁ − *J*₀, which can have either sign. It is large when a few lesions of one tertile carry most of its inclusion probability (Table S43). The second is the choice of probability and lesions. The count uses inclusion given the tertile, among recorded negatives of the training pool. The offset uses inclusion given the input, on test lesions. In the example above, *g*(*X̃*) is constant, so both *J*_t are zero and the contrast of mean log *g* is zero, while log *B*_V = log 3. Little variation of *g* within a tertile therefore does not make the two benchmarks agree. Table S44 separates the two differences for the designed doses.

**Relation between *B* and *B*_V.** *g*ₜ = P(*S* = 1 | *Y* = 0, *t*) = (1 − *p*ₜ)πₜ⁰ / (1 − *p*ₜπₜ¹). Hence *B*_V = *B*·[(1 − *p*₁)(1 − *p*₀π₀¹)] / [(1 − *p*₀)(1 − *p*₁π₁¹)]. When disease is rare, each factor is close to one. Without the rare-disease approximation, *B* is partially identified. Write *N* = *S*(1 − *Y*), the indicator of a biopsied recorded negative, and νₜ = P(*N* = 1 | *t*) = (1 − *p*ₜ)πₜ⁰. Then *B* = [ν₁/(1 − *p*₁)] / [ν₀/(1 − *p*₀)], which is decreasing in *p*₀ and increasing in *p*₁. With each *p*ₜ in a known interval, the extremes of *B* are attained at the corners.

**Marginal risk ratio.** Because *Y* = *D*·*S*, P(*Y* = 1 | *t*) = *p*ₜπₜ¹, and hence RR_Y = RR_D·*A* exactly. The disease risk ratio exceeds one exactly when *A* < RR_Y, which is the most direct sensitivity parameter. A floor is one way to bound *A*. Because π₁¹ ≤ 1, the one-sided condition π₀¹ ≥ *s*_T on the lower stratum alone gives *A* ≤ 1/*s*_T. RR_D > 1 is then identified when RR_Y·*s*_T > 1. Here *s*_T is a floor on the stratum average π₀¹, not the pointwise floor *s*_min of Proposition 2. If the floor holds in both strata, the observed law bounds each disease risk by *p*_t ∈ [*q*_t, *p̄*_t], with *q*_t = P(*Y* = 1 | *t*), σ_t = P(*S* = 1 | *t*) and *p̄*_t = min{*q*_t/*s*_T, *q*_t + 1 − σ_t}. The second term holds because unverified malignant lesions cannot outnumber unverified lesions. For *q*₀, *q*₁ > 0 the sharp interval is RR_D ∈ [*q*₁/*p̄*₀, *p̄*₁/*q*₀]. When the floor branch *q*_t/*s*_T is active in both strata, it equals [*s*_T·RR_Y, RR_Y/*s*_T], that is *A* ∈ [*s*_T, 1/*s*_T]. Otherwise [*s*_T·RR_Y, RR_Y/*s*_T] is only an outer interval. For example, with *q*_t = 0.10 and σ_t = 0.95 in both strata and *s*_T = 0.5, the sharp interval is [2/3, 1.5], against [0.5, 2]. On ISIC-2024 the floor branch was active in both outer tertiles of every primary concept at every floor above 0.002 (script `vr47_counts_audit.py`), so the two intervals coincide there. RR_D > 1 needs only *q*₁ > *p̄*₀, which holds when RR_Y·*s*_T > 1 and uses only the lower-stratum floor. For two strata, log RR_D and θ = log OR_D have the same sign, because both are positive exactly when *p*₁ > *p*₀. The condition concerns the average malignant verification within a stratum. When the concept is a function of the learner's input, the pointwise floor *s*(*x̃*) ≥ *s*_min of Proposition 2 implies π_t¹ ≥ *s*_min, but not conversely, so the marginal result rests on a weaker assumption. With covariate-adjusted in place of crude risk ratios, the same argument holds within each covariate cell, so we report the adjusted version only as a sensitivity analysis.

**Lemma 2 (logistic learners).** Let *x* be a generic input. If logit *p*(*x*) = α + βᵀ*x* and π¹(*x*)/π⁰(*x*) = exp(ℓ₀ + λᵀ*x*) for a coefficient vector λ, then logit P(*D* = 1 | *x*, *S* = 1) = α + ℓ₀ + (β + λ)ᵀ*x*. A correctly specified logistic model fitted by maximum likelihood on verified lesions therefore has population optimum (α + ℓ₀, β + λ), unique when the verified design has full rank, and its estimator converges to it under the usual conditions. If the design has full rank on the support of *x*, λ = 0 exactly when π¹/π⁰ is constant in *x*; otherwise a constant ratio only means that λᵀ*x* is constant on that support. Verification that depends on the outcome only is one such case, not the only one.

**Proof of Lemma 2.** By Bayes' rule, odds(*D* = 1 | *x*, *S* = 1) = odds(*D* = 1 | *x*)·π¹(*x*)/π⁰(*x*). Under the log-linear likelihood ratio, logit P(*D* = 1 | *x*, *S* = 1) = α + ℓ₀ + (β + λ)ᵀ*x*. A logistic learner fitted on the verified population is then correctly specified, so its population optimum is β + λ. When λ = 0, the ratio π¹/π⁰ is constant and the slope is unchanged. Outcome-only verification is one such case, the setting of Prentice and Pyke (1979) for case-control sampling. A constant ratio does not imply outcome-only verification. For example, π⁰(*x*) = 0.1 + 0.1*x* and π¹ = 2π⁰ on *x* ∈ {0, 1} give λ = 0, although both depend on *x*. The odds identity at the start of this proof needs only Bayes' rule and positive verification probabilities. The additive shift of the coefficients by λ also needs the log-linear ratio and is not guaranteed without it.

**Proof of Proposition 2.** Because *Y* = *D*·*S*, *q*(*x̃*) = *p*(*x̃*)·*s*(*x̃*), so *p* = *q*/*s*. With *s* ∈ [*s*_min, 1], *p* ∈ [*q*, *q*/*s*_min]. In addition, P(*D* = 1, *S* = 0 | *x̃*) ≤ P(*S* = 0 | *x̃*), so *p* ≤ *q* + 1 − σ. Hence *p*(*x̃*) ∈ [*q*(*x̃*), *p̄*(*x̃*)]. The upper limit *q* + 1 − σ holds without any floor; the floor tightens it to *q*/*s*_min. The set without a floor is stated separately below. Setting *s* = 1 attains the lower endpoint. This choice, in which every malignant lesion is verified and *p* = *q*, satisfies every floor. Hence Δ_q, the contrast of logit *q* under *E*, lies in the set for every *s*_min, and ψ_L ≤ Δ_q ≤ ψ_U. With Δ_q > 0, no common floor can identify a negative sign of ψ_k, and with Δ_q < 0 none can identify a positive one. With Δ_q = 0, zero lies in the set at every floor. The same holds on the clipped scale. Setting *s* = *s*_min attains the upper endpoint when *q*/*s*_min binds, and assigning every unverified lesion with input *x̃* to disease attains it otherwise. Both choices are compatible with the observed distribution of (*X̃*, *t*, *S*, *Y*). The choice can differ across values of *x̃*, but not across lesions that share *x̃*, because *p* is a function of *x̃*. The risk functions *q*, σ and *p* belong to the source law *P*, and the target averages over the evaluation law *E*. Both the tertile probabilities and the expectation must come from *E*: by iterated expectations, E_E[*f*(*X̃*) | *t* = *j*] = E_E[*f*(*X̃*)·P_E(*t* = *j* | *X̃*)]/P_E(*t* = *j*), so ψ_k(*E*) = E_E[*a*_k(*X̃*) logit *p*(*X̃*)], with *a*_k computed under *E*. Weights taken from another law can change the sign of the functional even when the marginal law of *X̃* is the same. This functional is increasing in logit *p*(*x̃*) where *a*_k(*x̃*) > 0 and decreasing where *a*_k(*x̃*) < 0. Its smallest value, ψ_L, takes the lower endpoint where *a*_k > 0 and the upper endpoint where *a*_k < 0. Its largest value does the reverse. Where *a*_k(*x̃*) = 0 the endpoint chosen does not affect ψ_k. Every value between the two extremes is attained. *L* and *H* are already on the logit scale. For φ ∈ [0, 1], set *p*_φ = expit((1 − φ)*L* + φ*H*) pointwise. Then *p*_φ ∈ [*q*, *p̄*] at every input, so *s* = *q*/*p*_φ lies in [*s*_min, 1] and *p*_φ ≤ *q* + 1 − σ. Where *p*_φ > *q*, the excess risk *p*_φ − *q* is assigned to unverified lesions with that input, which is possible because *p*_φ − *q* ≤ 1 − σ. The target is linear in logit *p*, so it equals (1 − φ)ψ_L + φψ_U and takes every value in between. The interval is thus sharp relative to the nonparametric model of the observed data that satisfies *Y* = *D*·*S* and the pointwise floor. Sharpness relative to the observed law needs that law to fix *q* and σ on the inputs that *E* weights. This holds *E*-almost everywhere when the input law of *E* is absolutely continuous with respect to that of *P*. A fixed test sample can have probability zero under *P*, for example when the input distribution is continuous. There the interval is sharp given oracle values of *q* and σ at the test inputs, not identified from the observed law. Any further restriction on *s*(*x̃*), such as smoothness, monotonicity or links across inputs, can only narrow the interval. If *t* is a function of *x̃* under *E*, then *a*_k > 0 exactly on the upper stratum and *a*_k < 0 exactly on the lower one, which gives the stratum formulas. In general, the stratum formula for the lower endpoint equals E[*a*_k⁺ logit *q* − *a*_k⁻ logit *p̄*] minus a nonnegative term, with *a*_k⁺ and *a*_k⁻ the positive and negative parts of *a*_k. It assigns logit *p̄* ≥ logit *q* with weight P(*t* = 0 | *x̃*)/P(*t* = 0) also where *a*_k > 0, and logit *q* with weight P(*t* = 1 | *x̃*)/P(*t* = 1) also where *a*_k < 0. It is therefore a valid lower bound, and the same argument covers the upper endpoint. Its validity needs *p* ≤ *p̄*, and thus the floor, at every input with P(*t* = 0 | *x̃*) > 0. The sharp endpoint needs it only where *a*_k(*x̃*) < 0. A floor on the average verification rate of malignant lesions in the lower tertile, as in Section S7, would not suffice for either. Where *q*/*s*_min binds, logit *p̄* = logit *q* − log *s*_min + log[(1 − *q*)/(1 − *q*/*s*_min)], and the last term is nonnegative. The next statements concern the endpoints of the stratum formula. They are the sharp endpoints ψ_L and ψ_U when *t* is a function of *x̃* under *E*. If *q*/*s* binds throughout the lower stratum at floor *s*, the lower endpoint of the stratum formula is Δ_q + log *s* − ζ₀(*s*), with ζ₀(*s*) = E[log{(1 − *q*)/(1 − *q*/*s*)} | *t* = 0] ≥ 0. If it binds throughout the upper stratum, the same step gives the upper endpoint Δ_q − log *s* + ζ₁(*s*), with ζ₁ the same mean over *t* = 1. When *q*/*s* is small in both strata, this interval is close to Δ_q ± |log *s*|. Suppose Δ_q > 0 and *q*/*s* binds throughout the lower stratum at *s*₀ = exp(−Δ_q). Then the lower endpoint of the stratum formula at *s*₀ is −ζ₀(*s*₀) ≤ 0. It increases with *s*, so the tipping floor of the stratum formula is at least *s*₀, with near equality when *q* is small in the lower stratum. When *t* is a function of *x̃* under *E*, this floor is *s*∗. Otherwise the stratum formula is an outer bound and its tipping floor can exceed *s*∗. A valid floor strictly above it is then sufficient for ψ_k > 0. At that tipping floor itself the lower endpoint can equal zero. Take two inputs with *q* = 0.001 and 0.002 and σ = 0.20 at both, where the second input carries 75 percent of the upper tertile and 25 percent of the lower. On the unclipped logit, the sharp lower endpoint is half of logit 0.002 − logit(0.001/*s*), which is positive exactly above *s*∗ = 0.50. The lower endpoint of the stratum formula is zero at 0.7071, its tipping floor, and positive only above it. That floor is close to exp(−Δ_q) = 0.7068. The branch matters as well. In the next two examples risk is constant within each tertile, so the stratum formula is sharp. If the branch *q* + 1 − σ binds, ψ_L can be positive at every floor. For example, *q*₀ = 0.10, σ₀ = 0.99 and *q*₁ = 0.20, with constant risk within each tertile, give *p̄*₀ ≤ 0.11 and ψ_L ≥ logit 0.20 − logit 0.11 > 0 for every *s*, so *s*∗ = 0 although exp(−Δ_q) = 4/9. Where the floor branch binds, *s*∗ can still exceed exp(−Δ_q). With *q*₀ = 0.01, *q*₁ = 0.02, σ = 0.1 and *s*_min = 0.497, the floor exp(−Δ_q) = 0.495 is exceeded, yet ψ_L = logit 0.02 − logit 0.02012 < 0; the exact floor is *q*₀/*q*₁ = 0.5. *Bound without σ.* Dropping the second branch gives *p* ≤ min{*q*/*s*_min, 1}. This bound needs only the floor and *q* on the learner's input. It is never below *p̄* and equals it wherever *q*/*s*_min ≤ *q* + 1 − σ, so the resulting set is an outer set. Replacing σ(*x̃*) by a probability that conditions on another input, such as the tabular features for an image learner, is not valid in general. For example, take *q* = 0.20 and σ = 0.25 at an image input and *s*_min = 0.20. The bound is *p̄* = 0.95. A lesion with that image but a tabular verification probability of 0.90 would be given the bound 0.30, below risks that the data allow. Where min{*q*/*s*_min, 1} reaches one on inputs of positive mass with *a*_k < 0, the unclipped lower endpoint is −∞. Floors for tabular features use the two-branch bound and floors for image features the bound without σ, both clipped as in Section S7. The proposition assumes that *q* and *p̄* lie in (0, 1) and that logit *q* and logit *p̄* are integrable within each outer tertile, so that ψ_k, ψ_L and ψ_U are finite. The oracle tipping floor is *s*∗ = inf{*s* : ψ_L(*s*) > 0}, with *s*∗ undefined when no floor up to one gives ψ_L > 0. It is a property of the true *q* and σ. It is zero when the set without a floor already lies above zero, as in the first example above. Because ψ_L increases in *s*, a positive sign is identified for every floor strictly above *s*∗; at *s*∗ itself ψ_L can equal zero, as in the example. On ISIC-2024 we report the plug-in tipping floor *ŝ*∗, the smallest point of a grid of step 0.01 with ψ̂_L^ε > 0, which lies within 0.01 above the crossing of the clipped plug-in curve. Neither *ŝ*∗ nor the stability threshold *ŝ*₉₅ bounds *s*∗. For image features under a population law, the tipping floor of the outer set can exceed that of the sharp set, and a valid floor strictly above it is sufficient. The lower endpoint uses *p̄* only where *a*_k < 0, or, for the stratum formula, only on inputs in the lower stratum. Without a floor elsewhere, the smallest value of logit *p* there is still logit *q*, attained at *s* = 1. Identifying a positive sign thus needs the floor only on that part of the input space. The same holds for ψ_U with the roles reversed.

**Set without a floor.** Write *p*(*x̃*) = *q*(*x̃*) + *u*(*x̃*), where *u*(*x̃*) = P(*D* = 1, *S* = 0 | *x̃*) is the disease mass among unverified lesions. The observed law fixes *q* and σ. It leaves *u* free in [0, 1 − σ(*x̃*)], because any share of the unverified lesions with input *x̃* can be malignant. From *Y* = *D*·*S* alone, the pointwise set is therefore *p* ∈ [*q*, *q* + 1 − σ], endpoints included. This also holds where *q* = 0 and where *q* + 1 − σ = 1. A floor adds the constraint *q* ≥ *s*_min·*p*. Where *p* > 0 this is *s* ≥ *s*_min. Where *p* = 0 no lesion with that input is malignant and the constraint holds trivially. The two constraints together give [*q*, *p̄*]. Where *q* > 0, the set without a floor is the limit of [*q*, *p̄*] as *s*_min tends to zero. Where *q* = 0 it is not. With *q* = 0 and σ = 0.2, for example, every positive floor gives *p* = 0, whereas the set without a floor is [0, 0.8]. If *q* and *q* + 1 − σ lie in (0, 1) with integrable logits, the proof above applies with *q* + 1 − σ in place of *p̄* and gives a sharp interval for ψ_k. At the boundaries a logit is infinite, and the statement is made for the clipped target below.

**What a floor gives.** A floor does not by itself sign the target. The sign is identified as positive when ψ_L > 0 at that floor and as negative when ψ_U < 0, on the same scale, input and evaluation law. If *q* is constant on the support of *E*, for example, the floor *s*_min = 1 gives *p* = *q* and ψ_k = 0. Nor is a floor necessary. Where verification is frequent, the set without a floor can exclude zero, as in the example with *s*∗ = 0 above. A floor is a strong statement where verification is rare. On the support 0 < *q* < σ, π¹/π⁰ = (*s* − *q*)/(σ − *q*), with π^d(*x̃*) = P(*S* = 1 | *D* = *d*, *x̃*). This ratio is at least *s*_min/σ(*x̃*) when *s*_min ≥ σ(*x̃*). The floor then asserts that malignant lesions with input *x̃* are verified at least *s*_min/σ(*x̃*) times as often as non-malignant ones. The marginal verification rate of the release does not give σ at an input, so we attach no number to this ratio. The observed law itself gives *s* ≥ *q*/(*q* + 1 − σ) where *q* > 0, because *p* ≤ *q* + 1 − σ. Section S7 reports the fitted value of this bound.

**Proof of the corollary (two compatible readings).** On the common class support of Proposition 1, 0 < *q* < σ, so *q*/σ lies in (0, 1). Both *p* = *q* and *p* = *q*/σ lie in [*q*, *q* + 1 − σ], because *q* + 1 − σ − *q*/σ = (1 − σ)(1 − *q*/σ) ≥ 0. By the mass allocation above, each is compatible with the observed law. Under *p* = *q*, *s* = 1 and every malignant lesion is verified. Under *p* = *q*/σ, P(*D* = 1 | *x̃*) = P(*D* = 1 | *x̃*, *S* = 1), so *D* and *S* are independent given *x̃*. The Bayes-optimal M0 predicts *q*, and the Bayes-optimal M2 predicts P(*Y* = 1 | *x̃*, *S* = 1) = *q*/σ. With finite and integrable logits, ψ_k therefore equals Δ^Bayes_{M0,k} under the first reading and Δ^Bayes_{M2,k} under the second, for the same input, evaluation law and tertiles. If these two contrasts have strictly opposite signs, the set without a floor contains values of both signs. So does every set with a floor that does not exceed σ on the support, because *q*/σ ≤ *q*/*s*_min there. With clip_ε applied to *q* and to *q*/σ before the logit, the same holds for ψ_k^ε and the clipped Bayes contrasts. In general, the odds of disease among verified lesions are odds(*p*)·π¹/π⁰, as in the proof of Lemma 2. Hence Δ^Bayes_{M2,k} is ψ_k plus the stratum contrast of log(π¹/π⁰), and Δ^Bayes_{M0,k} = Δ^Bayes_{M2,k} + *G*_k. The first correction involves the unobserved verification of malignant and benign lesions. The corollary concerns Bayes-optimal learners. The contrasts of Table 1 come from finite networks with clipping, early stopping and their own validation sets, and do not establish its premise.

**Width of the set without a floor.** Both readings lie in the identified set of ψ_k without a floor. Its diameter is therefore at least |Δ^Bayes_{M0,k} − Δ^Bayes_{M2,k}| = |*G*_k|. The conditions are those of the corollary: common class support, finite and integrable logits, and the same input, evaluation law and tertiles. On a fixed test sample the statement concerns the oracle set at the test inputs. It holds whatever the signs of the two contrasts. A reversal of the Bayes-optimal learners is the case in which the two values have strictly opposite signs, and only then does the argument give both signs of ψ_k. If one contrast is zero, the set contains zero and need not contain values of both signs. Let the tertile be a function of the input, with *q* = 0.10 in both tertiles, σ = 1 in the lower and σ = 0.20 in the upper. Then Δ^Bayes_{M0,k} = 0 and Δ^Bayes_{M2,k} = logit 0.50 − logit 0.10 > 0. Without a floor, *p* = 0.10 in the lower tertile and *p* ∈ [0.10, 0.90] in the upper, so the set is [0, logit 0.90 − logit 0.10] and holds no negative value. On the clipped scale the same argument gives the absolute difference of the two Bayes contrasts after the common clip_ε, which need not equal |*G*_k|. The gap between two trained networks and the estimate Ĝ_k are empirical quantities. They give no guaranteed lower bound on the width of the oracle set.

**Scale of the two readings.** The two readings can imply different amounts of disease. If every malignant lesion is verified, the prevalence of disease in the release is 393 of 401,059 lesions, 0.098 percent. If verification is independent of disease given the input and σ > 0 almost everywhere under *P*, it is E_P[*q*/σ]. If σ = 0 on a set of positive probability, it is E_P[1{σ > 0}·*q*/σ] plus an unknown part in [0, P(σ = 0)]. The share of 36.8 percent (393 of 1,068) describes verified lesions only and does not measure the difference between the two readings. Where σ > 0, *q*/σ = P(*Y* = 1 | *x̃*, *S* = 1), the Bayes target of M2, so the second value needs no ratio of two fitted nuisances. It is the mean of that probability over the chosen law, given enough support and a model that estimates the conditional probability. We report no such value. Calibration among verified lesions does not show accuracy at inputs that are rarely verified. A mean over the test lesions would also be a model-based estimate for the test law, not for the release.

**Disease-relative reversal of each learner.** Let Λ_k be the stratum contrast of log(π¹/π⁰). On the unclipped Bayes scale, Δ^Bayes_{M2,k} = ψ_k + Λ_k and Δ^Bayes_{M0,k} = ψ_k + Λ_k + *G*_k. M2 is reversed relative to disease when ψ_k(ψ_k + Λ_k) < 0, and M0 when ψ_k(ψ_k + Λ_k + *G*_k) < 0. For an evaluation law that is absolutely continuous with respect to *P*, *G*_k is identified from the records. Λ_k is not in general, because it separates the verification of malignant and of benign lesions. Where every lesion is verified, both are zero. For a fitted learner *m* the definition is Δ_{m,k}·ψ_k^ε < 0 on the clipped logit. Two statements about the direction must be kept apart. At the oracle level, *p* = *q* satisfies every floor, so if Δ_q > 0 no floor identifies a negative ψ_k. The same holds for ψ_k^ε with the clipped logit of *q*. At the plug-in level, every Δ̂_q of Table 2 is positive, so with those fits the estimated set can exclude zero only on the positive side, whatever the floor. That is a property of the procedure. An estimated endpoint above zero does not establish the sign of ψ_k^ε. In the semi-synthetic designs of Section S2, plug-in sets excluded zero while every oracle set contained it. Table 2 therefore does not show which learner agrees with disease.

**Clipped target.** The data analysis passes every probability through clip_ε(*u*) = min{1 − ε, max{ε, *u*}} with ε = 10⁻⁷ before the logit, as for the learned contrasts. Its target is ψ_k^ε = E[logit clip_ε(*p*(*X̃*)) | *t* = 1] − E[logit clip_ε(*p*(*X̃*)) | *t* = 0]. Because clip_ε is nondecreasing, *q* ≤ *p* ≤ *p̄* gives clip_ε(*q*) ≤ clip_ε(*p*) ≤ clip_ε(*p̄*). The proof above then applies with the clipped endpoints, which are attained by the same choices of *s*, and clip_ε is continuous, so every value in between is attained. Integrability holds for any *q*, because the clipped logit is bounded by 16.12. The same argument covers the set without a floor, with clip_ε(*q* + 1 − σ) as the upper endpoint, also where *q* = 0 or *q* + 1 − σ = 1. In the example with *q* = 0 and σ = 0.2, the clipped risk ranges over [ε, 0.8] without a floor and equals ε under every positive floor. The two targets can have opposite signs, even for known risks. Take two equally likely inputs with risks 10⁻¹² and 10⁻³ in the upper tertile and one input with risk 10⁻⁶ in the lower. Then ψ_k = −3.45, while ψ_k^ε = +2.30, because the first risk is raised to 10⁻⁷. A statement about the sign of ψ̂_L^ε thus concerns ψ_k^ε, and carries over to ψ_k only if risks outside [ε, 1 − ε] contribute little. Isotonic estimates of *q* are also bounded below at *q*_min = 10⁻⁶ before any other step (Section S7). That bound belongs to the estimator. ε, and with it the target, is the same for every estimator. On the clipped scale, a learner-scale disease-relative reversal of learner *m* is Δ_{m,k}·ψ_k^ε < 0, and the plug-in statements of Sections IV-E and S7 use this version. The oracle statements of Proposition 2 concern ψ_k. One could instead assume *p* ∈ [ε, 1 − ε], but that assumption has to agree with the observed law and the floor. With *q*(*x̃*) = 10⁻⁹ and *s*_min = 0.5, for example, *p*(*x̃*) ≤ 2 × 10⁻⁹ < ε.

**Estimated endpoints.** Proposition 2 guarantees ψ_L ≤ ψ_k, and ψ_L^ε ≤ ψ_k^ε on the clipped scale, for endpoints computed from the true *q* and σ when the stated assumptions hold. It gives no such guarantee for an estimated endpoint. At *s*_min = 1, for example, *p* = *q* and the target and the oracle endpoint coincide. An estimate of *q* whose tertile contrast is larger than the true one then puts ψ̂_L^ε above the target. A positive ψ̂_L^ε, and the share of refits in which it is positive, are therefore properties of the plug-in procedure.

**Estimated weights.** The sharp set needs the sign of *a*_k, which for image features is a further nuisance. A plug-in with an estimate â_k whose sign is wrong on part of the input space is no longer guaranteed to be a lower bound for ψ_k, because it can assign logit *q* where the true weight is negative. We have not established the finite-sample validity of such a plug-in. Sharpness is a property of the population set with the true *a*_k. The stratum formula needs no such estimate. Under a population evaluation law in which images determine the tertile only partly, it is a valid outer bound. Under the empirical test distribution, every image has its own input and one tertile, so *t* is a function of *x̃* there and the stratum formula is the sharp set for the test-sample target, given oracle values of *q* and σ at the test inputs. The estimated-weight approximation keeps the stratum averages and gives each lesion the endpoint selected by the sign of a proxy weight, estimated by cross-fitting on the test patients. It remains exploratory. Script `vr42_sharp_weighted.py` checks both statements on a known population and compares the two on ISIC-2024 (Section S7). Table S2 uses a one-dimensional input on a grid and a concept equal to the input plus Gaussian noise of the stated scale. Disease and malignant verification are known functions of the input. With no noise the two sets coincide. With noise the stratum formula is wider, both sets contain the true ψ, and the sharp set is attained. Reversing the sign of the weight moves the lower endpoint above the true ψ. Each floor is paired with one disease slope, 0.3, 0 and −0.2 for floors of 0.5, 0.7 and 0.9, so the true ψ changes with the floor.

**TABLE S2. Stratum formula and sharp set on a known population.**

| Noise of the concept given the input | Floor | True ψ | Stratum formula [ψ_L, ψ_U] | Sharp set [ψ_L, ψ_U] | Lower endpoint with the weight sign reversed |
| ---: | ---: | ---: | --- | --- | ---: |
| 0.0 | 0.5 | +0.65 | [0.22, 1.63] | [0.22, 1.63] | +1.63 |
| 0.0 | 0.7 | +0.00 | [−0.22, 0.51] | [−0.22, 0.51] | +0.51 |
| 0.0 | 0.9 | −0.43 | [−0.50, −0.28] | [−0.50, −0.28] | −0.28 |
| 0.5 | 0.5 | +0.58 | [0.11, 1.53] | [0.19, 1.46] | +1.46 |
| 0.5 | 0.7 | −0.00 | [−0.24, 0.49] | [−0.20, 0.45] | +0.45 |
| 0.5 | 0.9 | −0.39 | [−0.46, −0.24] | [−0.45, −0.25] | −0.25 |
| 1.0 | 0.5 | +0.46 | [−0.06, 1.35] | [0.17, 1.12] | +1.12 |
| 1.0 | 0.7 | +0.00 | [−0.27, 0.46] | [−0.14, 0.34] | +0.34 |
| 1.0 | 0.9 | −0.30 | [−0.38, −0.17] | [−0.35, −0.20] | −0.20 |
| 2.0 | 0.5 | +0.29 | [−0.30, 1.11] | [0.12, 0.69] | +0.69 |
| 2.0 | 0.7 | +0.00 | [−0.30, 0.42] | [−0.08, 0.21] | +0.21 |
| 2.0 | 0.9 | −0.19 | [−0.28, −0.07] | [−0.22, −0.13] | −0.13 |

## S2. Validation of the theory

Table S3 summarizes the checks. Identity errors are maximum absolute errors on the log odds scale. Agreement is the fraction of cases in which the observed region or reversal matches the statement. The Lemma 2 rows use 48 designs each, with a concept and a covariate whose correlation is 0 or 0.5 (script `vr1_reversal_theory.py`). In the log-linear rows, π¹ and π⁰ are exponential in the concept. In the floor rows, π¹ is a logistic function of the concept with a floor of 0.5, which is not log-linear in general. There λ is replaced by the mean derivative of log(π¹/π⁰) in the concept among malignant lesions, so the coefficient error measures this approximation. The row "prediction from observables" compares the sign of the population logistic slope of M2 with the prediction β_M0 − β_N, where β_N is the slope of a logistic model for *N* = *S*(1 − *Y*) on the same input (script `vr2_phase_diagram.py`). The row "ISIC-2024 slope identity" fits logistic models on the five standardized concepts and the covariates for *Y* on all lesions, *Y* on verified lesions and *N* on all lesions, and reports β_M0 − β_M2 − β_N (script `vr1_reversal_theory.py`). Proposition 1 makes this difference zero only for the Bayes-optimal logits and with log *g* in place of logit P(*N* = 1 | *x̃*), so the residual measures these approximations, not an error of the identity.

**TABLE S3. Validation of the identities.**

| Check | Setting | Result |
| --- | --- | --- |
| Proposition 1, learner gap and general offset | 5,000 and 2,000 random models; symbolic | errors below the test tolerance of 10⁻⁹; verified symbolically |
| Lemma 1, identity | 20,000 random models | max error 1.8 × 10⁻¹⁵; region agreement 1.000 |
| Proposition 1, Lemmas 1 and 2, symbolic | sympy, positive domain | all 20 checks verified |
| Lemma 2, log-linear likelihood ratio | 48 population learners | max coefficient error 1.1 × 10⁻¹⁶; reversal agreement 1.000 |
| Lemma 2, verification floor 0.5 | 48 population learners | max coefficient error 0.022; reversal agreement 1.000 |
| Phase diagram, population learner | 648 populations | 469 marginal association reversals; 470 learner coefficient reversals; agreement 647 of 648 (0.998) |
| Phase diagram, prediction from observables | 648 populations | sign agreement 0.995 |
| Phase diagram, finite-sample perceptron | 24 populations, 300,000 lesions each | sign agreement 1.000 |
| ISIC-2024 slope identity, joint model | five concepts | residual from −0.15 to +0.13 |

Script `vr10_symbolic.py` checks each statement with sympy (Meurer et al., 2017) on a declared positive domain. Table S4 lists the statements. All were verified. Checks L1.12, L2.3 and L2.4 are auxiliary: the marginal identity of Section S1 and two elementary relations between the logit and the log of a probability. For the attenuation sets, sympy does not reduce the intersection when θ is symbolic, so they were confirmed at |θ| ∈ {0.1, 1, 7/3, 50}.

**TABLE S4. Symbolic checks.**

| Check | Statement | Result |
| --- | --- | --- |
| P1.1 | logit *f*₀ − logit *f*₂ = log *g* | verified |
| P1.2 | a constant added to both strata cancels in Δ^Bayes | verified |
| P1.3 | *r*₀ ∝ exp(η*z*) shifts the logit of the selected learner by −η*z* plus a constant | verified |
| P1.4 | with *X* only partly observed through *x̃*, odds(*Y* \| *x̃*, *R* = 1) = odds(*Y* \| *x̃*)·*r*₁ / E[*r*₀(*X*) \| *x̃*, *Y* = 0], if *R* is independent of *X̃* given *X* and *Y* | verified |
| L1.1 | OR_{D\|S} = OR_D·*A*/*B* | verified |
| L1.2 | log form of L1.1 | verified |
| L1.3 | θ > 0: reversal set is δ ∈ (θ, ∞) | verified |
| L1.4 | θ > 0: attenuation set is δ ∈ (0, θ) | verified at four values of θ |
| L1.5 | θ > 0: amplification set is δ ∈ (−∞, 0) | verified |
| L1.6 | δ > θ if and only if *B*/*A* > OR_D | verified |
| L1.7 | θ < 0: reversal set is δ ∈ (−∞, θ) | verified |
| L1.8 | θ < 0: attenuation set is δ ∈ (θ, 0) | verified at four values of θ |
| L1.9 | θ < 0: amplification set is δ ∈ (0, ∞) | verified |
| L1.10 | *A* = *B* gives no distortion | verified |
| L1.11 | θ = 0 gives OR_{D\|S} = *A*/*B* | verified |
| L1.12 | RR_Y = RR_D·*A* | verified |
| L2.1 | odds(*D* \| *x*, *S* = 1) = odds(*D* \| *x*)·π¹/π⁰ | verified |
| L2.2 | verified-only slope equals β + λ under the log-linear ratio | verified |
| L2.3 | logit *u* − log *u* = −log(1 − *u*) for a probability *u* | verified |
| L2.4 | −log(1 − *u*) ≤ *u*/(1 − *u*) | verified |

Thirty unit tests in `test_reversal_theory.py` pass. They cover Proposition 1 on 5,000 random models, its general form with appearance only partly observed on 2,000 random models, its stratum form, and the selection-dose shift. They cover every region and boundary of Lemma 1 for both signs of θ, and the identity on 5,000 random models. They also cover the cases *A* = *B*, θ = 0 and *A* = 1. They confirm that a zero verification probability is not reported silently. They check Lemma 2 at four settings, the interval for *B* and the bootstrap statistics. They also confirm that the identified set of Proposition 2 contains ψ and that its lower endpoint is attained.

**Simulation of Proposition 2.** Script `vr23_psi_sim.py` draws populations of 300,000 lesions with prevalence 0.5 percent, five concepts and three noise features. Malignant verification is π¹(*x*) = *s*_true + (1 − *s*_true)·expit(*w*₁ᵀ*c*), where *c* is the vector of the five concepts and *w*₁ a fixed vector of weights, with true floors 0.5, 0.7 and 0.9. Benign lesions are tagged and verified with probabilities that depend on appearance, with a mean verification rate of 0.3 percent. Concepts are independent or have pairwise correlation 0.5. Nuisance models are fitted on 200,000 lesions and the sets are evaluated on the other 100,000, at assumed floors 0.3, 0.5, 0.7 and 0.9. The oracle set uses the true *q* and σ, and the plug-in set uses gradient-boosting estimates of both. Table S5 reports how often each set contained the true ψ and how often it certified a sign. A set certifies a sign when it excludes zero; the term describes the set, not a statistical guarantee. No false-sign certification occurred in this design. Containment fell when the assumed floor exceeded the true one, as the proposition allows.

In Table S5, entries are fractions over settings and concepts. The second row is the part of the first with correlated concepts.

**TABLE S5. Proposition 2 in simulation.**

| Setting | Oracle set contains ψ | Plug-in set contains ψ | Sign certified, oracle / plug-in | Wrong sign certified |
| --- | ---: | ---: | --- | ---: |
| assumed floor at most the true one | 1.00 | 0.93 | 0.86 / 0.74 | 0.00 |
| assumed floor at most the true one, correlated concepts | 1.00 | 0.96 | 1.00 / 1.00 | 0.00 |
| assumed floor above the true one | 0.57 | 0.63 | 1.00 / 1.00 | 0.00 |

**Stress test of Proposition 2.** Script `vr28_psi_stress.py` searches for the failure that matters most, a certified sign opposite to the true one. It uses true floors of 0.1, 0.3, 0.5 and 0.9 and assumed floors from 0.1 to 0.9, so that many settings overstate the floor. Besides the design above, an adversarial design sets the disease effects of four concepts to 0, −0.3, 0.05 and −0.2. Malignant verification rises steeply with these concepts, so the recorded label has a positive contrast while ψ is zero or negative. Three constructions are compared: the oracle set, a gradient-boosting plug-in, and a two-layer perceptron trained for 30 epochs and Platt-calibrated on a held-out validation split, which mirrors the analysis of ISIC-2024. Table S6 reports the results. With a valid floor, no construction certified the wrong sign in either design. With an overstated floor in the adversarial design, all three did in some settings, mostly when the true floor was 0.1 and the assumed one was 0.5 or more. Several of these settings have ψ close to zero, and the others have ψ of −0.44 and −0.65. A conclusion that rests on the floor branch therefore needs the floor assumption. An overstated floor can lose containment, and the simulation offers no protection against it.

In Table S6, entries are fractions over settings and concepts, and ψ ≤ 0 counts pairs of a setting and a concept whose true target is not positive.

**TABLE S6. Stress test of Proposition 2.**

| Design | Floor | Setting-concept pairs | ψ ≤ 0 | Contains ψ: oracle / GBM / perceptron | Certifies a sign: oracle / GBM / perceptron | Wrong sign: oracle / GBM / perceptron |
| --- | --- | ---: | ---: | --- | --- | --- |
| positive disease effects | valid | 70 | 0 | 1.00 / 0.96 / 0.97 | 0.31 / 0.23 / 0.31 | 0.00 / 0.00 / 0.00 |
| positive disease effects | overstated | 50 | 0 | 0.52 / 0.72 / 0.58 | 0.80 / 0.70 / 0.84 | 0.00 / 0.00 / 0.00 |
| adversarial | valid | 70 | 42 | 1.00 / 0.96 / 0.99 | 0.14 / 0.10 / 0.11 | 0.00 / 0.00 / 0.00 |
| adversarial | overstated | 50 | 30 | 0.44 / 0.56 / 0.50 | 0.54 / 0.46 / 0.48 | 0.20 / 0.14 / 0.14 |

**Semi-synthetic test on the ISIC-2024 inputs.** The simulations above use eight synthetic features and do not reproduce the rare-event and support structure of ISIC-2024. Script `vr34_semisynth.py` keeps the real learner inputs and the real patient split. It also keeps three functions of the input, estimated once from the real data: a calibrated risk logit, a ridge prediction of color variegation, and the verification propensity among recorded negatives. The risk logit comes from the perceptron M0 in one design and from gradient boosting in a second, so that neither estimator of *q* is favored by the data-generating process. Disease is drawn with logit *p*(*x̃*) = α + ℓ(*x̃*) + *b*·*m*(*x̃*). Here ℓ is the standardized risk logit and *m* the standardized color prediction. The intercept α sets the prevalence to 0.2 or 0.5 percent, and *b* sets the true ψ for color variegation to about 0.6, 0 or −0.3. Malignant verification is *s*(*x̃*) = *s*_true + (1 − *s*_true)·expit(−1 + 1.5*m*(*x̃*)), with *s*_true of 0.5 or 0.8, so it rises with the concept, and benign verification is the real propensity. Recorded labels follow *Y* = *D*·*S*. For each of 24 settings per family and design, the same three estimates of *q* as in Section S6 were fitted to the simulated labels. As in the analysis of ISIC-2024, the plug-in endpoints are clipped: Platt and gradient-boosting estimates are clipped at 10⁻⁷ before the logit, and isotonic estimates are bounded at 10⁻⁶ before the floor is applied. σ̂ is a perceptron trained on the simulated *S* and Platt-calibrated on the validation set. It is raised to *q̂* where it falls below it, which keeps the second branch at most one. The three estimates of *q* share each simulated draw and σ̂. The plug-in set was evaluated at the true floor. For both inputs it uses the two branches of *p̄*. The image rows of Table 2 drop the second branch, which can only widen the set for the same *q̂* and clipping, so the rates below are not those of that procedure. The set uses the stratum formula, which is sharp for the tabular input and, on the test sample, for image features. The true ψ and the oracle set use the unclipped logit of Section III-B, so ψ = Δ_t ℓ + *b*·Δ_t *m*, with Δ_t the difference of tertile means on the test population. Script `vr53_semisynth_target.py` rebuilt ℓ, *m* and π⁰. It reproduced ψ and the oracle endpoints of the clipped design to within 10⁻⁵, and to within 0.008 for image features in the gradient-boosting design, where refitting gradient boosting is not bit-exact. It then recomputed both without clipping. Clipping changed ψ by at most 0.0044 and the oracle endpoints by at most 0.0089, only in the gradient-boosting design with tabular features, where at most 0.04 percent of test lesions had *p* < 10⁻⁷. Each target scenario has 32 settings, 8 for each of 2 designs and 2 families, with one oracle set per setting shared by the 3 estimates of *q*, so 96 plug-in sets. The unclipped targets lay between +0.59 and +0.60, between −0.007 and +0.003, and between −0.31 and −0.30. No set excluded zero on the side opposite to a target with |ψ| > 0.05. With the near-zero target, 10 plug-in sets excluded zero, 7 above it and 3 below it, while none of the 32 oracle sets did. With the negative target, 11 plug-in sets excluded zero below it while every oracle set contained zero. Their upper endpoints were 0.024 to 0.441 below the oracle ones. With a positive target, the plug-in tipping floor was below the oracle one in 9 sets, equal in 1 and above in 86. With the near-zero target, it was below in 32 of 96. Every plug-in set combines *q̂* with σ̂, so these counts do not isolate the estimate of *q*. The bound min{*q̂*/*s*, 1} of the image rows of Table 2 is never below the plug-in *p̄* with the same *q̂* and floor. At each input it gives an interval that contains the two-branch one, and so a wider set for ψ. With that bound and the same draws, weights and clipping, the wrong signs would thus stay at zero, the exclusions of zero could only fall and the sets containing ψ could only rise. This test uses point sets at the true floor. It does not examine the bootstrap stability threshold of Table 2 or the joint counts of Table S23. The containment rate is the share of simulated settings in which the plug-in set contained the true target. The estimated endpoints are clipped, so the scale of the target matters for the count. With target and oracle set clipped at 10⁻⁷ like the endpoints, the sets contained ψ^ε in 82 of 96 cases with the positive target, 86 with the near-zero and 71 with the negative one, 239 of 288 in all (`vr67_stored_checks.py`). Section IV-E reports these counts. Against the unclipped target of Table S7 they were 81, 86 and 72. Two sets differ, both in the gradient-boosting design with tabular features, where the target moved by less than 0.005 across an endpoint. The numbers of sets excluding zero are the same on both scales, and no set had a wrong sign on either. These rates describe the plug-in set, not the coverage of a confidence procedure. Of the 49 sets that missed ψ^ε, 14 lay entirely below it and 35 entirely above it, 23 of these with the negative target. A plug-in set can thus miss the target on either side. M2 and ĝ, a perceptron or gradient boosting, were also fitted. We recorded the lesion-level slope of the calibrated gap on log ĝ. The population identity fixes at one the slope of the Bayes gap on log *g*. It fixes no slope for a gap between two separately calibrated logits (Section S6). Table S7 reports the sets and Table S8 the slopes.

In Table S7, disease risk is built from the perceptron or from gradient boosting on the ISIC-2024 inputs, and ψ and the oracle set are on the unclipped scale. The text above gives the counts with both clipped. Counts are over the 8 settings of each row. A wrong sign is a set excluding zero on the side opposite to a ψ beyond ±0.05. "Excludes zero, oracle does not" counts sets that exclude zero while the oracle set contains it. A tipping floor below the oracle one includes sets whose lower endpoint turns positive on the grid while the oracle one does not.

**TABLE S7. Semi-synthetic test of the plug-in set at the true floor.**

| Disease risk built from | Features | Estimate of *q* | Scenario | Mean ψ̂_L^ε minus oracle ψ_L | Contains ψ | Excludes zero | Oracle excludes zero | Excludes zero, oracle does not | Wrong sign | Tipping floor below oracle |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| perceptron | tabular | perceptron, Platt | positive target | −0.17 | 7 of 8 | 7 | 8 | 0 | 0 | 1 |
| perceptron | tabular | perceptron, Platt | near-zero target | −0.15 | 8 of 8 | 0 | 0 | 0 | 0 | 0 |
| perceptron | tabular | perceptron, Platt | negative target | −0.06 | 8 of 8 | 3 | 0 | 3 | 0 | 2 |
| perceptron | tabular | perceptron, isotonic | positive target | +0.06 | 5 of 8 | 8 | 8 | 0 | 0 | 4 |
| perceptron | tabular | perceptron, isotonic | near-zero target | −0.19 | 7 of 8 | 1 | 0 | 1 | 0 | 1 |
| perceptron | tabular | perceptron, isotonic | negative target | −0.06 | 7 of 8 | 3 | 0 | 3 | 0 | 2 |
| perceptron | tabular | gradient boosting, Platt | positive target | −0.31 | 8 of 8 | 5 | 8 | 0 | 0 | 0 |
| perceptron | tabular | gradient boosting, Platt | near-zero target | −0.13 | 8 of 8 | 0 | 0 | 0 | 0 | 2 |
| perceptron | tabular | gradient boosting, Platt | negative target | −0.00 | 7 of 8 | 1 | 0 | 1 | 0 | 2 |
| perceptron | image | perceptron, Platt | positive target | −0.23 | 7 of 8 | 4 | 8 | 0 | 0 | 0 |
| perceptron | image | perceptron, Platt | near-zero target | −0.08 | 8 of 8 | 0 | 0 | 0 | 0 | 2 |
| perceptron | image | perceptron, Platt | negative target | +0.02 | 7 of 8 | 2 | 0 | 2 | 0 | 0 |
| perceptron | image | perceptron, isotonic | positive target | −0.16 | 6 of 8 | 5 | 8 | 0 | 0 | 2 |
| perceptron | image | perceptron, isotonic | near-zero target | −0.10 | 8 of 8 | 0 | 0 | 0 | 0 | 2 |
| perceptron | image | perceptron, isotonic | negative target | −0.01 | 7 of 8 | 1 | 0 | 1 | 0 | 0 |
| perceptron | image | gradient boosting, Platt | positive target | −0.33 | 8 of 8 | 4 | 8 | 0 | 0 | 0 |
| perceptron | image | gradient boosting, Platt | near-zero target | −0.03 | 8 of 8 | 0 | 0 | 0 | 0 | 3 |
| perceptron | image | gradient boosting, Platt | negative target | +0.13 | 5 of 8 | 0 | 0 | 0 | 0 | 5 |
| gradient boosting | tabular | perceptron, Platt | positive target | −0.32 | 7 of 8 | 3 | 8 | 0 | 0 | 0 |
| gradient boosting | tabular | perceptron, Platt | near-zero target | −0.20 | 6 of 8 | 2 | 0 | 2 | 0 | 1 |
| gradient boosting | tabular | perceptron, Platt | negative target | −0.14 | 7 of 8 | 1 | 0 | 1 | 0 | 1 |
| gradient boosting | tabular | perceptron, isotonic | positive target | −0.43 | 6 of 8 | 3 | 8 | 0 | 0 | 0 |
| gradient boosting | tabular | perceptron, isotonic | near-zero target | −0.16 | 6 of 8 | 2 | 0 | 2 | 0 | 2 |
| gradient boosting | tabular | perceptron, isotonic | negative target | −0.06 | 6 of 8 | 0 | 0 | 0 | 0 | 2 |
| gradient boosting | tabular | gradient boosting, Platt | positive target | −0.51 | 6 of 8 | 3 | 8 | 0 | 0 | 0 |
| gradient boosting | tabular | gradient boosting, Platt | near-zero target | −0.01 | 5 of 8 | 3 | 0 | 3 | 0 | 4 |
| gradient boosting | tabular | gradient boosting, Platt | negative target | +0.18 | 4 of 8 | 0 | 0 | 0 | 0 | 5 |
| gradient boosting | image | perceptron, Platt | positive target | −0.08 | 8 of 8 | 6 | 8 | 0 | 0 | 2 |
| gradient boosting | image | perceptron, Platt | near-zero target | +0.03 | 8 of 8 | 0 | 0 | 0 | 0 | 5 |
| gradient boosting | image | perceptron, Platt | negative target | +0.11 | 6 of 8 | 0 | 0 | 0 | 0 | 3 |
| gradient boosting | image | perceptron, isotonic | positive target | −0.30 | 7 of 8 | 4 | 8 | 0 | 0 | 0 |
| gradient boosting | image | perceptron, isotonic | near-zero target | −0.00 | 8 of 8 | 0 | 0 | 0 | 0 | 5 |
| gradient boosting | image | perceptron, isotonic | negative target | +0.17 | 4 of 8 | 0 | 0 | 0 | 0 | 6 |
| gradient boosting | image | gradient boosting, Platt | positive target | −0.35 | 6 of 8 | 4 | 8 | 0 | 0 | 0 |
| gradient boosting | image | gradient boosting, Platt | near-zero target | +0.02 | 6 of 8 | 2 | 0 | 2 | 0 | 5 |
| gradient boosting | image | gradient boosting, Platt | negative target | +0.23 | 4 of 8 | 0 | 0 | 0 | 0 | 8 |

Table S8 reports the lesion-level slope of the calibrated gap on log ĝ in the same settings, where the population identity holds for the Bayes-optimal logits. The calibrated gap of finite trained learners need not have slope one even then: M0 and M2 are calibrated separately, and the model class of ĝ moves the slope. We therefore read the slopes on ISIC-2024 as agreement in direction and approximate size only.

In Table S8, the gap is calibrated and regressed on log ĝ in designs where Proposition 1 holds for the Bayes-optimal logits.

**TABLE S8. Lesion-level slope of the learner gap in the semi-synthetic designs.**

| Disease risk built from | Features | Slope on log ĝ, perceptron: median [range] | Gradient boosting: median [range] | Slope on true log g: median |
| --- | --- | --- | --- | ---: |
| perceptron | tabular | 0.83 [0.60, 1.00] | 1.35 [1.03, 1.96] | 0.80 |
| perceptron | image | 0.97 [0.67, 1.40] | 0.98 [0.66, 1.46] | 0.67 |
| gradient boosting | tabular | 0.76 [0.63, 0.94] | 1.35 [0.96, 1.98] | 0.74 |
| gradient boosting | image | 0.95 [0.60, 1.58] | 0.96 [0.53, 1.68] | 0.68 |

**Local violation of the floor.** The designs above satisfy the assumed floor everywhere. Running `vr34_semisynth.py` with the argument `local` keeps the perceptron design with one change. Malignant verification is set to 0.20 among the 30 percent of lesions with the lowest true overall verification propensity. This is below the assumed floor of 0.5 or 0.8, which still holds elsewhere. This mimics a floor that looks reasonable on average but fails where verification is rarest. The oracle set uses the true *q* and σ at the assumed floor, so its errors come from the assumption alone. Clipping at 10⁻⁷ did not bind for ψ or the oracle set in this design (`vr53_semisynth_target.py`). Table S9 reports containment and certification over the 24 settings per family.

In Table S9, sets are evaluated at the assumed floor. A wrong sign counts a certified sign opposite to a true ψ beyond ±0.05.

**TABLE S9. Semi-synthetic test with the floor violated where verification is rarest.**

| Features | Construction | Containment rate | Sign certified | Wrong sign certified |
| --- | --- | ---: | ---: | ---: |
| tabular | oracle, true nuisances | 0.75 | 0.42 | 0.00 |
| tabular | perceptron, Platt | 0.92 | 0.46 | 0.00 |
| tabular | perceptron, isotonic | 0.62 | 0.46 | 0.00 |
| tabular | gradient boosting, Platt | 0.92 | 0.25 | 0.00 |
| image | oracle, true nuisances | 0.50 | 0.50 | 0.00 |
| image | perceptron, Platt | 0.75 | 0.33 | 0.00 |
| image | perceptron, isotonic | 0.67 | 0.38 | 0.00 |
| image | gradient boosting, Platt | 0.79 | 0.21 | 0.00 |

## S3. Phase diagram design

The concept *c* is evaluated on a grid of 161 points on [−4, 4] with normal weights, and the hidden severity *h* on 16 Gauss-Hermite nodes. Every quantity is an expectation over this weighted grid, which discretizes the population; no sampling enters. The disease model is logit P(*D* | *c*, *h*) = α + β*c* + γ*h*, with α solved for the target prevalence. Benign verification is π⁰(*c*) = expit(*b*₀ + *b*′*c*), with *b*₀ solved for a mean of 0.3 percent. Malignant verification is π¹(*c*, *h*) = *s*_lo + (1 − *s*_lo)·expit(*a*′*c* + γ*h*). The grid crosses β ∈ {0.25, 0.5, 1}, *b*′ ∈ {0, 0.5, 1, 1.5, 2, 3}, *s*_lo ∈ {0.5, 0.7, 0.9}, *a*′ ∈ {−1, 0, 1}, prevalence ∈ {0.002, 0.02} and γ ∈ {0, 1}. Tertile cut points are ±0.4307. Population-optimal logistic learners are fitted by Newton iterations on the weighted grid. In most grid populations, such as those with *a*′ = γ = 0 and *b*′ ≠ 0, log(π¹/π⁰) is not linear in *c*, so the phase diagram does not test Lemma 2.

With no appearance-driven biopsy of benign lesions (*b*′ = 0), no population had a marginal association reversal. At *b*′ = 1, 84 percent had one, and at *b*′ of 1.5 or more, all did. The slope of the recorded-label learner had the sign of the disease slope in all 648 populations. The finite-sample check draws 300,000 lesions at each of 24 random grid points and trains M0 and M2 perceptrons on *c* plus two noise features. In the 15 populations predicted to reverse, the M2 contrast ranged from −4.60 to −0.23 and the M0 contrast from +0.51 to +2.85. In the 9 predicted not to reverse, both contrasts were positive, with M2 at least +0.11.

Whether the population-optimal verified-only learner reversed agreed with the region of Lemma 1 in 647 of 648 populations. The learner's target is a logistic slope on the grid, and Lemma 1 concerns the tertile log odds ratio, so the two can differ near the boundary. The remaining population lies close to the boundary δ = θ, on the attenuation side (Fig. S1). There log OR_{D|S} = θ − δ is +0.05, whereas the verified-only learner slope is −0.001. This disagreement is not an error of Lemma 1, whose identity is verified symbolically (Table S4).

In Fig. S1, each point is one of 648 simulated populations, shaded by the regions of Lemma 1. The circled point is the single population where the learner disagrees with the region. The figure file is `figures/figS1_phase_diagram.png`.

**Fig. S1.** Reversal boundary in simulation.

## S4. Sensitivity to the concept definition

Seven definitions were applied to the same predictions. Four split the concept: tertile (primary), quartile, quintile and median splits. Three are slopes of the logit: an ordinary least squares slope on the standardized concept, the same slope after removing each patient's mean, and a slope on the concept's cohort percentile rank. Table S10 reports the three primary concepts. Color variegation and lesion-skin contrast keep opposite point-estimate signs under every definition in every family; for color the within-patient slope shrinks the verified-only contrast but keeps its sign. These are point estimates, and the fine-tuned M0 contrast of lesion-skin contrast has a 95 percent interval that includes zero. Size keeps opposite point-estimate signs under every split-based definition and under the rank slope in every family. Under the ordinary and within-patient slopes its verified-only estimate is near zero or positive: −0.06 and −0.04 with tabular features, −0.02 and +0.01 with image features, and positive in the linear-probe and fine-tuned families. The size reversal thus holds for the split-based definitions and the rank slope, but not for slopes on the standardized measurement. This is a sensitivity of the estimand, not a failure of the primary inference, which is defined on tertiles.

Fig. S2 shows the tertile contrasts of the five concepts in all four families. The linear-probe and fine-tuned families, which are secondary, also reversed color variegation, and every resample of test patients kept the opposite signs. The other two primary concepts had opposite point signs in both, but the interval of Δ_M0 contained zero for lesion-skin contrast, as did that of Δ_M2 for size in the fine-tuned network. Asymmetry and border irregularity had positive contrasts under both learners in these two families. Opposite signs for all five concepts are thus a result for the two frozen-feature families.

In Fig. S2, M0 is shown as circles and M2 as triangles on panel-specific scales. The frozen-feature panels use clipped logits on all 78,625 test lesions. The linear-probe and fine-tuned panels use pre-sigmoid logits on a uniform sample of 30,000 test lesions from 207 patients (Table S12). Bars are 95 percent test-patient bootstrap intervals conditional on the fitted models, so they differ from the refitted quantiles of Table 1. The figure file is `figures/figS2_learner_families.png`.

**Fig. S2.** Learned contrasts of M0 and M2 in the four learner families.

In Table S10, each cell gives Δ_M0 / Δ_M2, and values condition on the fitted models.

**TABLE S10. Learned contrasts under seven concept definitions.**

| Family | Concept | tertile | quartile | quintile | median | slope | within-patient slope | rank slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Tabular | Color variegation | +1.02 / −0.95 | +1.23 / −1.08 | +1.42 / −1.16 | +0.72 / −0.71 | +0.61 / −0.37 | +0.69 / −0.19 | +1.55 / −1.41 |
| Tabular | Size | +0.65 / −0.46 | +0.90 / −0.54 | +1.08 / −0.59 | +0.42 / −0.33 | +0.65 / −0.06 | +0.70 / −0.04 | +1.13 / −0.69 |
| Tabular | Lesion-skin contrast | +0.52 / −1.50 | +0.71 / −1.66 | +0.86 / −1.74 | +0.34 / −1.14 | +0.38 / −0.64 | +0.52 / −0.42 | +0.88 / −2.20 |
| Image | Color variegation | +1.64 / −0.66 | +1.85 / −0.75 | +1.97 / −0.81 | +1.21 / −0.49 | +0.75 / −0.27 | +0.69 / −0.16 | +2.40 / −0.98 |
| Image | Size | +1.56 / −0.32 | +1.92 / −0.37 | +2.14 / −0.40 | +1.12 / −0.23 | +0.78 / −0.02 | +0.66 / +0.01 | +2.47 / −0.47 |
| Image | Lesion-skin contrast | +1.01 / −1.07 | +1.16 / −1.23 | +1.27 / −1.32 | +0.76 / −0.79 | +0.51 / −0.49 | +0.56 / −0.34 | +1.55 / −1.60 |
| Linear probe | Color variegation | +0.48 / −0.68 | +0.54 / −0.78 | +0.59 / −0.83 | +0.37 / −0.50 | +0.24 / −0.27 | +0.29 / −0.14 | +0.71 / −1.01 |
| Linear probe | Size | +0.67 / −0.23 | +0.81 / −0.27 | +0.90 / −0.30 | +0.48 / −0.16 | +0.41 / +0.01 | +0.40 / +0.04 | +1.07 / −0.34 |
| Linear probe | Lesion-skin contrast | +0.04 / −1.22 | +0.08 / −1.36 | +0.14 / −1.44 | +0.01 / −0.92 | +0.10 / −0.52 | +0.20 / −0.36 | +0.12 / −1.81 |
| Fine-tuned | Color variegation | +1.12 / −2.70 | +1.31 / −3.22 | +1.45 / −3.57 | +0.80 / −1.88 | +0.63 / −1.04 | +0.75 / −0.29 | +1.66 / −4.19 |
| Fine-tuned | Size | +1.57 / −0.23 | +1.94 / −0.27 | +2.22 / −0.33 | +1.11 / −0.10 | +1.06 / +0.62 | +1.02 / +0.73 | +2.55 / −0.30 |
| Fine-tuned | Lesion-skin contrast | +0.11 / −6.76 | +0.29 / −7.33 | +0.53 / −7.50 | +0.003 / −5.14 | +0.41 / −2.62 | +0.64 / −1.55 | +0.34 / −9.80 |

**Other summaries of the output.** The mean logit matches the offset of Proposition 1, which adds on the logit scale. A contrast of another summary is another estimand. Script `vr62_output_scale.py` computed two from the stored test logits of the original fits. The first is the difference of the tertile medians of the logit. The median of a tertile is the smallest logit at which the cumulative weight reaches one half. It is an order statistic, so within one fit the sign of the difference is the same on every strictly increasing scale of the output. A median that averages two middle values would not have this property. The reported value averages the three seeds on the logit scale, and that average is not invariant either. The second is the log ratio of mean predicted probabilities, which lesions with high scores dominate. Table S11 shows that the six primary cells kept opposite signs under both, in at least 99 percent of test-patient resamples for the median logit and 92 percent for the mean probability. Asymmetry and border irregularity kept them for the median logit only. On the probability scale, their contrasts were positive under both learners in both families. A reversal of these two concepts is therefore a statement about the logit scale. Both summaries were added after inspection. They use the raw scale, as in Table 1.

In Table S11, values average the original fits with seeds 0 to 2. The last column counts, for each summary, the resamples of test patients in which Δ_M0 and Δ_M2 have opposite signs, with the learners held fixed.

**TABLE S11. Learned contrasts under two other summaries of the output.**

| Features | Concept | Median logit, Δ_M0 / Δ_M2 | Mean probability, log ratio, Δ_M0 / Δ_M2 | Opposite signs, percent of 2,000 resamples: mean logit / median logit / mean probability |
| --- | --- | --- | --- | --- |
| tabular | Color variegation | +0.94 / −0.98 | +0.76 / −0.43 | 100.0 / 100.0 / 100.0 |
| tabular | Size | +0.58 / −0.49 | +0.65 / −0.21 | 100.0 / 100.0 / 100.0 |
| tabular | Lesion-skin contrast | +0.42 / −1.50 | +0.44 / −0.74 | 99.8 / 99.4 / 99.9 |
| tabular | Asymmetry | −0.25 / +1.37 | +0.19 / +0.67 | 97.0 / 95.0 / 5.9 |
| tabular | Border irregularity | −0.23 / +1.52 | +0.42 / +0.76 | 86.7 / 89.1 / 0.0 |
| image | Color variegation | +2.08 / −0.41 | +0.69 / −0.26 | 100.0 / 100.0 / 100.0 |
| image | Size | +1.86 / −0.19 | +1.08 / −0.13 | 100.0 / 100.0 / 100.0 |
| image | Lesion-skin contrast | +1.35 / −0.74 | +0.20 / −0.46 | 100.0 / 100.0 / 92.0 |
| image | Asymmetry | −0.62 / +0.73 | +0.04 / +0.46 | 99.7 / 99.7 / 44.1 |
| image | Border irregularity | −0.18 / +0.80 | +0.48 / +0.51 | 69.0 / 79.3 / 0.0 |

## S5. Learner settings and localization of the reversal

Table S12 lists the training settings. The diagnostics at the end of this section ask whether the reversal can be placed in the encoder or in the head. They do not show a representation-level reversal, and they cannot exclude a contribution of the representation.

In Table S12, M0 and M2 of each family share every setting and rule. The realized batch size and the validation set follow from their lesions. For the frozen-feature perceptrons, M0 trains, early-stops and is calibrated on all training and validation lesions, M2 on the verified ones only. The linear probe and the fine-tuned network run for a fixed number of steps, select the checkpoint by validation AUROC on the sets listed below and are not calibrated.

**TABLE S12. Training settings of the learner families.**

| Setting | Frozen-feature perceptrons | Linear probe | Fine-tuned ResNet-50 |
| --- | --- | --- | --- |
| Input | 47 tabular features, or 2,048 frozen ImageNet features | 128 × 128 tile | 128 × 128 tile |
| Architecture | two hidden layers of 128 (tabular) or 256 (image), GELU, dropout 0.1 | frozen ResNet-50, linear head | ResNet-50, linear head |
| Optimizer | AdamW, learning rate 0.001, weight decay 0.0001 | AdamW, head 0.001, one-cycle, weight decay 0.0001 | AdamW, backbone 0.0001, head 0.001, one-cycle, weight decay 0.0001 |
| Budget | up to 30 epochs, early stopping on validation loss | 2,000 steps of 64 | 4,000 steps of 64 |
| Validation set | all validation lesions for M0; verified validation lesions for M2 | M0: all recorded-positive validation lesions and 10,000 sampled recorded negatives; M2: verified validation lesions | same as linear probe |
| Checkpoint | lowest validation loss | highest validation AUROC, evaluated every 500 steps | same as linear probe |
| Output for Δ | logit of the predicted probability clipped to [10⁻⁷, 1 − 10⁻⁷] | pre-sigmoid logit, no clipping | same as linear probe |
| Evaluation set | all 78,625 test lesions, 209 patients | uniform sample of 30,000 test lesions, 207 patients | same as linear probe |
| Calibration | Platt on the validation set, for plug-in and gap analyses only | none | none |
| Sampling | natural | positive fraction at least 10 percent | positive fraction at least 10 percent |
| Augmentation | none | flips, 90-degree rotations, crops; no color change | same |
| Seeds | 0, 1, 2 | 0, 1, 2 | 0, 1, 2; seeds 3 and 4 added for the head swap |

**Inputs and units.** Table S13 lists the inputs; Section S8 lists the software versions. Each ISIC-2024 image crop is one lesion and has equal weight in every contrast. Patients are the unit of every split and resample. Tertile cut points are computed once on the whole cohort, with the lower tertile at or below the 1/3 quantile and the upper at or above the 2/3 quantile, and stay fixed in every resample. The outer tertiles hold 133,686 to 133,873 lesions, because ties at the cut points are kept, and no concept value is missing. The three splits hold 624, 209 and 209 patients, 241,485, 80,949 and 78,625 lesions, 622, 231 and 215 verified lesions, and 222, 92 and 79 recorded positives. The frozen-feature perceptrons use batches of 4,096 lesions, or one twentieth of a smaller training set with at least 64, early stopping with patience 5, and single precision.

**TABLE S13. Inputs of the learners.**

| Input | Columns | Processing |
| --- | --- | --- |
| Concepts | color variegation `tbp_lv_norm_color`, size `tbp_lv_areaMM2` (mm²), lesion-skin contrast `tbp_lv_deltaLBnorm`, asymmetry `tbp_lv_symm_2axis`, border irregularity `tbp_lv_norm_border` | z-scored on the whole cohort; part of the tabular input |
| Other measurements of the total-body photography system | `tbp_lv_A`, `Aext`, `B`, `Bext`, `C`, `Cext`, `H`, `Hext`, `L`, `Lext`, `area_perim_ratio`, `color_std_mean`, `deltaA`, `deltaB`, `deltaL`, `deltaLB`, `eccentricity`, `minorAxisMM`, `nevi_confidence`, `perimeterMM`, `radial_color_std_max`, `stdL`, `stdLExt`, `symm_2axis_angle` (each with the prefix `tbp_lv_`) | z-scored on the whole cohort without labels; missing values set to 0; `nevi_confidence` is the output of a convolutional network of the imaging system that scores how likely a lesion is a nevus (Kurtansky et al., 2024), so it is a model-derived input |
| Covariates | age, sex, anatomical site, acquisition site, skin-tone quartile of the individual typology angle | age centered at 50 and scaled by 10, median-imputed, with a missing indicator; categories one-hot with the first level dropped; 18 columns |
| Excluded | patient and lesion identifiers, the lesion identifier that defines *F*, 3D coordinates, location strings, the lesion-detection confidence (`tbp_lv_dnn_lesion_confidence`), and every diagnosis or histopathology field | not used by any learner |
| Image features | 2,048 pooled features of ResNet-50 with ImageNet weights (torchvision IMAGENET1K_V2) | crop resized bilinearly to 224 × 224, normalized with ImageNet means, stored in half precision, each feature z-scored on the whole cohort |

Test AUROC for the recorded label was 0.941 under M0 and 0.708 under M2 with tabular features. With frozen image features it was 0.815 and 0.689. With fine-tuning it was 0.912 to 0.918 and 0.731 to 0.752 for seeds 0 to 2.

**Common readout.** These diagnostics use the uniform sample of 30,000 test lesions of Table S12, the same for every encoder. On each encoder's penultimate features, we fitted a ridge regression to a target that is the same for both encoders. The first target is the logit of the recorded-label risk *q̂*. The second is the logit of verified-lesion risk *q̂*/σ̂. Here *q̂* and σ̂ are gradient-boosting models on the 47 tabular inputs of Table S13, fitted without the test patients. This σ̂ is the common σ̂ that defines the restricted test populations of Section IV-D and the nuisance of the tabular bounds of Section III-E. It serves here only to define a readout target that is the same for every encoder, and it does not enter the image-feature bounds. Because the two models are fitted separately, *q̂* exceeded σ̂ for 2,908 of the 30,000 lesions. There the ratio was set to 1 − 10⁻⁶ before the logit, a target of 13.8. In a post-inspection check that left these lesions out of the fit for this target, every alignment with it kept its sign in every seed, so M0 and M2 still agreed in sign in every seed (script `vr58_readout_ratio.py`). We also fitted a ridge direction for each concept, with its measured value of Table S13 as the target, not its image proxy. The alignment is the cosine between the readout direction and the concept direction. Opposite signs of this cosine between the M0 and M2 encoders would indicate a reversal in alignment under this diagnostic, not necessarily in the contrast after the head. For the layer-3 shift, a ridge regression of each standardized measured concept on the spatially pooled layer-3 activations gives a concept direction. It is fitted on the 30,000 lesions together with the test lesions that carry a manual tag. At every spatial location, the activations are shifted along that direction by plus and minus one standard deviation of their projection on it. The shifted activations pass through layer 4 and the head. The output change is half the difference of the two logits, averaged over 3,000 of the 30,000 lesions. Because this response includes layer 4 and the trained head, this diagnostic and the alignment can disagree on whether M0 and M2 differ in sign, as for lesion-skin contrast in Table S14.

In Table S14, values are averaged over seeds 0 to 2, and the last column counts the seeds in which M0 and M2 have opposite signs. Table S14 and Fig. S3 use the concept list of the image-proxy analyses of Section S6. That list leaves out size, whose image proxy did not track the measured size. The diagnostics here use measured values, so leaving out size is a choice of scope. Among the representation diagnostics, only the head swap covers size.

**TABLE S14. Representation diagnostics after fine-tuning.**

| Diagnostic | Concept | M0 | M2 | Seeds with opposite sign |
| --- | --- | ---: | ---: | ---: |
| Common readout, recorded-label risk | Color variegation | +0.404 | +0.454 | 0 of 3 |
| Common readout, recorded-label risk | Lesion-skin contrast | +0.278 | +0.324 | 0 of 3 |
| Common readout, recorded-label risk | Asymmetry | −0.050 | −0.040 | 0 of 3 |
| Common readout, recorded-label risk | Border irregularity | +0.061 | +0.088 | 0 of 3 |
| Common readout, verified-lesion risk | Color variegation | −0.139 | −0.166 | 0 of 3 |
| Common readout, verified-lesion risk | Lesion-skin contrast | −0.181 | −0.212 | 0 of 3 |
| Common readout, verified-lesion risk | Asymmetry | +0.130 | +0.122 | 0 of 3 |
| Common readout, verified-lesion risk | Border irregularity | +0.141 | +0.124 | 0 of 3 |
| Layer-3 shift, output change | Color variegation | +0.035 | +0.027 | 0 of 3 |
| Layer-3 shift, output change | Lesion-skin contrast | +0.037 | −0.027 | 3 of 3 |
| Layer-3 shift, output change | Asymmetry | −0.003 | +0.037 | 2 of 3 |
| Layer-3 shift, output change | Border irregularity | +0.001 | +0.046 | 2 of 3 |

Over the six fits of both regimes, cross-validated R² of the measured concept ranged from 0.44 to 0.48 for color variegation, 0.73 to 0.77 for lesion-skin contrast, 0.33 to 0.36 for asymmetry and 0.35 to 0.38 for border irregularity. The ranges under M0 and M2 overlapped for every concept. Linear centered kernel alignment between M0 and M2 features was 0.79, 0.22 and 0.74 across seeds 0 to 2. Alignment between two seeds of M0 was 0.39, against 0.98 for two seeds of M2. Fine-tuning under M0 is thus much less stable across seeds, and we treat alignment measures only as secondary diagnostics.

**Head swap.** For each of five seeds, both fine-tuned encoders were frozen. New linear heads were trained on their penultimate features under both regimes, with the linear-probe recipe of Table S12, and all four pairings were evaluated on the same 30,000 test lesions. The head effect is the mean contrast under M2 heads minus that under M0 heads, averaged over the two encoders. The encoder effect is the mean contrast on the M2 encoder minus that on the M0 encoder, averaged over the two heads. Retrained heads are new models, so these effects summarize the diagnostic on each head's own logit scale and are not a unique causal decomposition of the original networks. Table S15 reports the mean contrast of each pairing, both effects with their range over seeds, and the number of seeds in which the sign followed the head. Heads retrained under M0 learned contrasts close to zero, so the sign criterion is fragile. On seeds 0 to 2, where both exist, the retrained M0 pair gave +0.12 for color variegation and +0.17 for size, against +1.12 and +1.57 for the fine-tuned M0 networks. The retrained M2 pair gave −2.91 and −0.91, against −2.70 and −0.23. A retrained head thus does not reproduce the M0 network, and its output scale can differ. The diagnostic describes retrained heads on frozen encoders and does not locate the reversal within the original networks.

In Table S15, contrasts and effects are means over five seeds, and brackets give the range over seeds.

**TABLE S15. Head swap on fine-tuned encoders.**

| Concept | Encoder M0, head M0 | Encoder M0, head M2 | Encoder M2, head M0 | Encoder M2, head M2 | Head effect [seed range] | Encoder effect [seed range] | Seeds where sign follows the head |
| --- | ---: | ---: | ---: | ---: | --- | --- | ---: |
| Color variegation | +0.08 | −3.10 | +0.01 | −2.98 | −3.08 [−3.42, −2.74] | +0.03 [−0.29, 0.40] | 3 of 5 |
| Size | +0.14 | −2.01 | +0.08 | −0.98 | −1.61 [−1.89, −1.34] | +0.48 [0.22, 0.89] | 5 of 5 |
| Lesion-skin contrast | −0.01 | −3.78 | −0.09 | −5.72 | −4.70 [−5.18, −4.17] | −1.01 [−1.42, −0.57] | 1 of 5 |
| Asymmetry | +0.04 | +3.43 | +0.11 | +5.91 | +4.60 [4.17, 5.10] | +1.28 [0.81, 1.64] | 1 of 5 |
| Border irregularity | +0.10 | +3.44 | +0.15 | +6.66 | +4.92 [4.50, 5.41] | +1.64 [1.19, 1.99] | 1 of 5 |

In Fig. S3, the panels show the decision contrast, the layer-3 intervention and the two common readouts. The figure file is `figures/figS3_finetune.png`.

**Fig. S3.** Fine-tuned diagnostics per seed.

## S6. Joint bootstrap and tests of alternative explanations

**Joint bootstrap.** For the two primary families, each of 5,000 replicates resampled training patients with replacement and refitted M0 and M2. Early stopping used the validation loss on all validation lesions for M0 and on the verified validation lesions for M2, the same filter that defines each training set. Each replicate then Platt-calibrated M0 on the full validation set and M2 on the verified validation lesions, resampled test patients and recomputed Δ, the contrasts on propensity-restricted test lesions and, for tabular features, the plug-in set of Proposition 2. Calibrated contrasts serve only the plug-in analyses and the diagnostics; every separation label uses raw contrasts. Replicate *b* resampled patients with generator seed 50,000 + *b* and trained both learners with seed *b*. Optimizer randomness thus varies independently across replicates, and the bootstrap distribution mixes patient resampling with training randomness. These 5,000 replicates alone describe the randomized one-seed training procedure and serve as a check. Point estimates average the three original fits with seeds 0 to 2. They target the same expectation over seeds with less variance but do not have the sampling distribution of the one-seed statistic. Script `vr39_seed_variance.py` therefore refitted each of the 5,000 replicates per family with two further seeds, *b* + 100,000 and *b* + 200,000, on the same resampled patients. Script `vr43_three_seed_primary.py` then bootstraps the three-seed average, which is the statistic of the point estimate. These three-seed replicates give the primary intervals and labels of Table 1. A reversal is quantile-separated when one of the two contrasts has its 0.42 percent resampling quantile above zero and the other its 99.58 percent quantile below zero. These are the Bonferroni levels for six two-sided comparisons, used here only as quantile levels. Table S21 splits the variance of the primary contrasts and compares the 0.42 to 99.58 percent quantile intervals and labels of the one-seed and three-seed statistics on the same replicates. Table S22 gives 95 percent and 0.42 to 99.58 percent resampling quantile intervals for raw contrasts, and 95 percent intervals for calibrated ones. Platt slopes over seeds 0 to 2 were 0.95 to 0.98 for tabular M0 and 0.86 to 1.12 for tabular M2, so tabular learners were close to calibrated. For image M0 they were 0.44 to 0.45 and for image M2 0.49 to 0.85, so the image learners, and image M0 in particular, were overconfident. For one fit, a Platt transform with positive slope rescales the logit and adds a constant, so it keeps the sign of that fit's Δ. A seed average of calibrated contrasts weights each seed by its own slope and can differ in sign from the raw seed average, so every seed-averaged label uses raw contrasts.

Table S16 adds the two secondary concepts to the comparisons of Table 1. Their point estimates also have opposite signs, but their 95 percent intervals of Δ_M0 contain zero.

In Table S16, the primary rows show 0.42 and 99.58 percent quantiles of the 5,000 three-seed replicates, and the secondary rows and the gap show 2.5 and 97.5 percent quantiles. The secondary rows lie outside the six-comparison family and carry no separation label. "Unresolved" marks a label of the full replicate set that was reproduced in fewer than 95 percent of Monte Carlo resamples of the replicates. The same-sign count is the number of replicates with Δ_M0·Δ_M2 > 0. It is descriptive, not a test.

**TABLE S16. Learned contrasts of the frozen-feature learners for all five concepts, validation set fixed.**

| Block | Concept | Features | Δ_M0 [interval] | Δ_M2 [interval] | Δ_M0 − Δ_M2 [95%] | Same-sign resamples | Separated at 0.42 and 99.58% |
| --- | --- | --- | --- | --- | --- | ---: | --- |
| Primary | Color variegation | tabular | +1.02 [0.01, 1.88] | −0.95 [−1.50, −0.51] | +1.97 [1.23, 2.57] | 19 of 5,000 | unresolved (yes in the full set) |
| Primary | Size | tabular | +0.65 [−0.25, 1.38] | −0.46 [−0.79, −0.07] | +1.12 [0.37, 1.55] | 182 of 5,000 | no |
| Primary | Lesion-skin contrast | tabular | +0.52 [−0.76, 1.60] | −1.50 [−2.17, −0.92] | +2.02 [1.09, 2.68] | 815 of 5,000 | no |
| Primary | Color variegation | image | +1.64 [0.26, 2.33] | −0.66 [−1.24, −0.42] | +2.30 [1.36, 2.81] | 3 of 5,000 | yes |
| Primary | Size | image | +1.56 [0.55, 2.10] | −0.32 [−0.72, −0.16] | +1.89 [1.17, 2.35] | 0 of 5,000 | yes |
| Primary | Lesion-skin contrast | image | +1.01 [−0.63, 1.93] | −1.07 [−1.88, −0.73] | +2.09 [1.00, 2.78] | 481 of 5,000 | no |
| Secondary | Asymmetry | tabular | −0.29 [−1.28, 0.72] | +1.36 [0.99, 1.91] | −1.65 [−2.60, −0.84] | 1,518 of 5,000 | outside the family |
| Secondary | Border irregularity | tabular | −0.19 [−1.26, 0.86] | +1.51 [1.12, 2.09] | −1.71 [−2.73, −0.84] | 1,875 of 5,000 | outside the family |
| Secondary | Asymmetry | image | −0.50 [−0.97, 0.62] | +1.09 [0.90, 1.68] | −1.59 [−2.20, −0.71] | 1,651 of 5,000 | outside the family |
| Secondary | Border irregularity | image | −0.09 [−0.63, 1.04] | +1.18 [0.96, 1.80] | −1.27 [−1.93, −0.36] | 3,341 of 5,000 | outside the family |

**Output scale.** Every learned contrast of the two frozen-feature families uses the logit of the predicted probability after clipping to [10⁻⁷, 1 − 10⁻⁷], so logits are capped at ±16.12. The linear-probe and fine-tuned families use pre-sigmoid logits (Table S12). Script `vr50_logit_clip.py` refitted M0 and M2 with seeds 0 to 2, which reproduced the original point estimates, and compared this measure with the direct pre-sigmoid output (Table S17). The cap bound mainly for M0 with image features, whose direct logits reached about −51; with tabular features it bound for 0.08 percent of test lesions. With image features it raised the lowest logits, more often in the lower tertile of the three primary concepts, which shrank every contrast toward zero without changing its sign. Script `vr51_direct_indeterminate.py` then refitted the primary three-seed bootstrap on the same 5,000 replicates: the same patient resamples and seeds as Table 1, which it reproduced to within 1.4 × 10⁻⁵ over every contrast that it refitted. With direct logits, every quantile-separation label was unchanged and reproduced in every Monte Carlo resample where it was positive (Table S18). The intervals of Δ_M0 widened, for color variegation with image features to [0.15, 3.43] against [0.26, 2.33]. Those of color variegation and size with image features stayed above zero. The plug-in *q̂* of Proposition 2 is a Platt transform of the same clipped logits. The dose learners train on about 36 percent recorded positives, like M2, whose outputs never reached the cap; their lesion-level outputs were not stored, so this was not checked directly.

In Table S17, values average the refits with seeds 0 to 2 on the test population.

**TABLE S17. Learned contrasts with the clipped and the direct output logit.**

| Features | Learner | Share at the cap | Concept | Δ, clipped / direct | Share at the cap, lower / upper tertile |
| --- | --- | ---: | --- | --- | --- |
| tabular | M0 | 0.08 percent | Color variegation | +1.02 / +1.02 | 0.2 / 0.0 percent |
| tabular | M0 | 0.08 percent | Size | +0.65 / +0.65 | 0.1 / 0.1 percent |
| tabular | M0 | 0.08 percent | Lesion-skin contrast | +0.52 / +0.52 | 0.1 / 0.1 percent |
| tabular | M0 | 0.08 percent | Asymmetry | −0.29 / −0.29 | 0.0 / 0.2 percent |
| tabular | M0 | 0.08 percent | Border irregularity | −0.19 / −0.19 | 0.1 / 0.2 percent |
| tabular | M2 | 0.00 percent | Color variegation | −0.95 / −0.95 | 0.0 / 0.0 percent |
| tabular | M2 | 0.00 percent | Size | −0.46 / −0.46 | 0.0 / 0.0 percent |
| tabular | M2 | 0.00 percent | Lesion-skin contrast | −1.50 / −1.50 | 0.0 / 0.0 percent |
| tabular | M2 | 0.00 percent | Asymmetry | +1.36 / +1.36 | 0.0 / 0.0 percent |
| tabular | M2 | 0.00 percent | Border irregularity | +1.51 / +1.51 | 0.0 / 0.0 percent |
| image | M0 | 11.41 percent | Color variegation | +1.64 / +1.77 | 15.3 / 7.3 percent |
| image | M0 | 11.41 percent | Size | +1.56 / +1.68 | 13.7 / 7.9 percent |
| image | M0 | 11.41 percent | Lesion-skin contrast | +1.01 / +1.08 | 13.6 / 7.9 percent |
| image | M0 | 11.41 percent | Asymmetry | −0.50 / −0.58 | 8.7 / 13.4 percent |
| image | M0 | 11.41 percent | Border irregularity | −0.09 / −0.15 | 9.3 / 12.7 percent |
| image | M2 | 0.00 percent | Color variegation | −0.66 / −0.66 | 0.0 / 0.0 percent |
| image | M2 | 0.00 percent | Size | −0.32 / −0.32 | 0.0 / 0.0 percent |
| image | M2 | 0.00 percent | Lesion-skin contrast | −1.07 / −1.07 | 0.0 / 0.0 percent |
| image | M2 | 0.00 percent | Asymmetry | +1.09 / +1.09 | 0.0 / 0.0 percent |
| image | M2 | 0.00 percent | Border irregularity | +1.18 / +1.18 | 0.0 / 0.0 percent |

In Table S18, intervals come from the 5,000 three-seed replicates of Table 1, refitted. As in Table S16, they are 0.42 to 99.58 percent quantile intervals for the primary concepts and 95 percent quantile intervals for asymmetry and border irregularity, which lie outside the six-comparison family; the direct version is computed for image features only, where the cap binds, and reproduction is over 2,000 resamples of the replicates. Section S7 describes the rows without indeterminate biopsies.

**TABLE S18. Primary bootstrap with direct logits and with M2 trained without indeterminate biopsies.**

| Features | Concept | Version | Δ_M0 interval | Δ_M2 interval | Gap, 95% interval | Quantile-separated | Monte Carlo resamples reproducing the label |
| --- | --- | --- | --- | --- | --- | --- | ---: |
| tabular | Color variegation | clipped logit (Table 1) | [0.01, 1.88] | [−1.50, −0.51] | [1.23, 2.57] | yes | 0.72 |
| tabular | Color variegation | M2 without indeterminate | [0.01, 1.88] | [−1.80, −0.61] | [1.43, 2.79] | yes | 0.71 |
| tabular | Size | clipped logit (Table 1) | [−0.25, 1.38] | [−0.79, −0.07] | [0.37, 1.55] | no | 1.00 |
| tabular | Size | M2 without indeterminate | [−0.25, 1.38] | [−1.08, −0.16] | [0.53, 1.73] | no | 1.00 |
| tabular | Lesion-skin contrast | clipped logit (Table 1) | [−0.76, 1.60] | [−2.17, −0.92] | [1.09, 2.68] | no | 1.00 |
| tabular | Lesion-skin contrast | M2 without indeterminate | [−0.76, 1.60] | [−2.57, −1.09] | [1.38, 2.96] | no | 1.00 |
| tabular | Asymmetry | clipped logit (Table S16) | [−1.28, 0.72] | [0.99, 1.91] | [−2.60, −0.84] | outside the family | not applicable |
| tabular | Asymmetry | M2 without indeterminate | [−1.28, 0.72] | [1.13, 2.26] | [−2.83, −1.09] | outside the family | not applicable |
| tabular | Border irregularity | clipped logit (Table S16) | [−1.26, 0.86] | [1.12, 2.09] | [−2.73, −0.84] | outside the family | not applicable |
| tabular | Border irregularity | M2 without indeterminate | [−1.26, 0.86] | [1.25, 2.45] | [−2.97, −1.10] | outside the family | not applicable |
| image | Color variegation | clipped logit (Table 1) | [0.26, 2.33] | [−1.24, −0.42] | [1.36, 2.81] | yes | 1.00 |
| image | Color variegation | direct logit | [0.15, 3.43] | [−1.24, −0.42] | [1.28, 3.63] | yes | 1.00 |
| image | Color variegation | M2 without indeterminate | [0.26, 2.33] | [−1.27, −0.45] | [1.40, 2.83] | yes | 1.00 |
| image | Size | clipped logit (Table 1) | [0.55, 2.10] | [−0.72, −0.16] | [1.17, 2.35] | yes | 1.00 |
| image | Size | direct logit | [0.55, 2.82] | [−0.72, −0.16] | [1.19, 2.85] | yes | 1.00 |
| image | Size | M2 without indeterminate | [0.55, 2.10] | [−0.73, −0.18] | [1.19, 2.32] | yes | 1.00 |
| image | Lesion-skin contrast | clipped logit (Table 1) | [−0.63, 1.93] | [−1.88, −0.73] | [1.00, 2.78] | no | 1.00 |
| image | Lesion-skin contrast | direct logit | [−0.96, 2.94] | [−1.88, −0.73] | [0.79, 3.46] | no | 1.00 |
| image | Lesion-skin contrast | M2 without indeterminate | [−0.63, 1.93] | [−1.93, −0.79] | [1.05, 2.83] | no | 1.00 |
| image | Asymmetry | clipped logit (Table S16) | [−0.97, 0.62] | [0.90, 1.68] | [−2.20, −0.71] | outside the family | not applicable |
| image | Asymmetry | direct logit | [−1.54, 0.86] | [0.90, 1.68] | [−2.74, −0.51] | outside the family | not applicable |
| image | Asymmetry | M2 without indeterminate | [−0.97, 0.62] | [0.94, 1.73] | [−2.25, −0.74] | outside the family | not applicable |
| image | Border irregularity | clipped logit (Table S16) | [−0.63, 1.04] | [0.96, 1.80] | [−1.93, −0.36] | outside the family | not applicable |
| image | Border irregularity | direct logit | [−1.05, 1.33] | [0.96, 1.80] | [−2.36, −0.11] | outside the family | not applicable |
| image | Border irregularity | M2 without indeterminate | [−0.63, 1.04] | [1.01, 1.86] | [−2.00, −0.42] | outside the family | not applicable |

**Populations and intervals.** Every analysis conditions on unsupervised preprocessing fitted once on the whole cohort: the z-scores and median imputation of Table S13 and the tertile cut points. No label enters them. The principal components used by the image gradient-boosting model are fitted once on original training patients. In each bootstrap replicate *q̂* is refitted. For tabular features σ̂ is the fixed out-of-fold estimate; image-feature bounds use no σ̂. Results therefore describe this cohort-level protocol, not a pipeline that refits preprocessing on training patients only. Table S19 lists, for each quantity, the population, the randomness that its interval resamples or averages, what is held fixed, and how the interval should be read. Throughout the supplement, a bracketed 95 percent interval of a refitted or resampled quantity is a resampling quantile interval of the stated statistic, not a confidence interval with established coverage; the bootstrap intervals of τ̂ are intervals for the mean paired effect over replicates, and test-patient intervals condition on the fitted learners.

**TABLE S19. Populations, sources of randomness and meaning of the intervals.**

| Quantity | Target | Population | Resampled or averaged | Held fixed | Meaning of the interval |
| --- | --- | --- | --- | --- | --- |
| Δ_M0, Δ_M2, Table 1 and Table S16 | quantiles of *T*^⋆, the seed-averaged refitted contrast under pooled cluster resampling of patients within the observed splits; point estimate Δ_{m,k} on the realized split | ISIC-2024 test population, 209 patients | training and test patients with replacement within each split, 624 and 209 per replicate, pooled over malignant status and site, so the number of malignant patients and the site mix vary; three seeds | validation set; patient split; preprocessing and cut points | sign stability of refitted contrasts, conditional on the observed splits and validation set; not a confidence interval for a population contrast |
| Δ_M0, Δ_M2, Fig. S2 | contrast of the fitted learners | test population | test patients | fitted learners | conditional on the fitted learners |
| Gap and lesion-level slope, Fig. 2(b) | calibrated learner gap against the gap predicted from log ĝ | test population | training and test patients; one seed | validation set | diagnostic of Proposition 1, not a test of it |
| τ_j, dose experiment | τ_j(η₁, η₀) = E_ω[Δ_j(η₁, ω) − Δ_j(η₀, ω)] | test population | ω: inclusion uniforms, recorded-positive draw, validation draw and seed, 20 replicates | cohort, patient split, test population, expected number of recorded negatives | effect of the implemented rule on this pipeline; no patient sampling |
| τ_pool(*v*), shared-validation size-matched control | mean paired effect of biopsied against random training negatives, for validation source *v* | test population | recorded-positive training draw, training negatives of each arm, validation draw and seed, 20 replicates | cohort, patient split, test population, training size and class composition, validation source *v* | effect of the training-negative source, with every attribute in which the pools differ, on this pipeline for that validation source; no patient sampling |
| Clipped plug-in endpoint ψ̂_L^ε, its tipping floor (Table 2) and joint counts (Table S23) | ψ_L^ε of the stratum formula over the empirical test distribution, one nuisance specification; a joint count is the number of replicates *b* with ψ̂_{L,b}^ε(*s*) > 0 and Δ̂_{M2,b} < 0 at a common floor *s* | test population | training, validation and test patients, each within its split; one seed per replicate | estimator of *q*; σ̂ for tabular features | sampling variability of the plug-in for one nuisance specification; not a confidence bound |
| Contrasts and plug-in floors among lesions of at least 2.5 mm, Table 1 (last column) and Tables S25 and S57 | one-seed contrast, and clipped plug-in endpoint under the restricted source law *P*_≥ and evaluation law *E*_≥ | ISIC-2024 test lesions of at least 2.5 mm | training, validation and test patients; one seed; both learners refitted | preprocessing; cut points | stability of signs and plug-in floors in the restricted population; not comparable with the full release as a one-factor change |
| RR_Y and verified-only log OR, Section S7 | marginal tertile risk ratio and log odds ratio | whole cohort | patient clusters, not stratified by site | tertile cut points; standardization weights *w*_h | resampling stability of the marginal sign under an assumed floor |
| Labels with validation resampled, Table 1 and Tables S23, S24 and S25 | one-seed contrast; shares the expected target of the three-seed statistic only on average over seeds, with a different distribution | test population | training, validation and test patients; one seed | preprocessing; cut points | labels under a protocol that also resamples validation, with one seed and 1,000 replicates; the one-seed check with validation fixed has 5,000, so a change of label cannot be attributed to validation alone |

**Weight of patients.** Every contrast weights lesions equally, so patients with many lesions in a tertile count more. The 209 test patients contributed a median of 240 lesions (interquartile range 97 to 472, largest 2,859). The ten most-imaged patients held 23 percent of test lesions and the most-imaged tenth 38 percent. Script `vr54_scope_checks.py` recomputed the primary point estimates from the stored test logits of the original fits with every patient weighted equally: a patient with lesions in a tertile contributes the mean logit of those lesions. It also left out one patient at a time. Table S20 shows that no primary point estimate changed sign under either check. The patient-weighted contrast is a different estimand and is reported as a sensitivity analysis.

In Table S20, values average the original fits with seeds 0 to 2 on the test population.

**TABLE S20. Lesion-weighted and patient-weighted primary contrasts.**

| Concept | Features | Learner | Lesion-weighted Δ (Table 1) | Patient-weighted Δ | Leave one patient out, range | Patients in lower / upper tertile | Share of the tertile from the ten most-imaged patients, lower / upper |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Color variegation | tabular | M0 | +1.02 | +0.86 | [0.95, 1.04] | 208 / 208 | 29 / 20 percent |
| Color variegation | tabular | M2 | −0.95 | −0.58 | [−0.97, −0.93] | 208 / 208 | 29 / 20 percent |
| Color variegation | image | M0 | +1.64 | +1.09 | [1.59, 1.69] | 208 / 208 | 29 / 20 percent |
| Color variegation | image | M2 | −0.66 | −0.54 | [−0.68, −0.63] | 208 / 208 | 29 / 20 percent |
| Size | tabular | M0 | +0.65 | +0.81 | [0.60, 0.69] | 208 / 207 | 25 / 25 percent |
| Size | tabular | M2 | −0.46 | −0.24 | [−0.48, −0.45] | 208 / 207 | 25 / 25 percent |
| Size | image | M0 | +1.56 | +1.31 | [1.43, 1.60] | 208 / 207 | 25 / 25 percent |
| Size | image | M2 | −0.32 | −0.23 | [−0.34, −0.31] | 208 / 207 | 25 / 25 percent |
| Lesion-skin contrast | tabular | M0 | +0.52 | +0.07 | [0.43, 0.56] | 207 / 208 | 30 / 21 percent |
| Lesion-skin contrast | tabular | M2 | −1.50 | −1.10 | [−1.53, −1.46] | 207 / 208 | 30 / 21 percent |
| Lesion-skin contrast | image | M0 | +1.01 | +0.39 | [0.90, 1.07] | 207 / 208 | 30 / 21 percent |
| Lesion-skin contrast | image | M2 | −1.07 | −0.96 | [−1.10, −1.04] | 207 / 208 | 30 / 21 percent |

In Table S21, each of the 5,000 joint replicates per family has three seeds, and labels follow the primary rule on these replicates.

**TABLE S21. Seed and patient-resampling variability of the primary contrasts.**

| Features | Concept | Contrast | SD between seeds, same resample | SD of single-seed replicates | Share of variance from seeds | 0.42 to 99.58% quantile interval, single seed | 0.42 to 99.58% quantile interval, three-seed average | Label, single / three-seed |
| --- | --- | --- | ---: | ---: | ---: | --- | --- | --- |
| tabular | Color variegation | Δ_M0 | 0.28 | 0.42 | 0.43 | [−0.15, 2.08] | [0.01, 1.88] | 95 percent only / 0.42 percent (unresolved) |
| tabular | Color variegation | Δ_M2 | 0.09 | 0.20 | 0.19 | [−1.54, −0.46] | [−1.50, −0.51] | 95 percent only / 0.42 percent (unresolved) |
| tabular | Size | Δ_M0 | 0.23 | 0.36 | 0.41 | [−0.36, 1.53] | [−0.25, 1.38] | no / no |
| tabular | Size | Δ_M2 | 0.07 | 0.15 | 0.19 | [−0.83, −0.03] | [−0.79, −0.07] | no / no |
| tabular | Lesion-skin contrast | Δ_M0 | 0.27 | 0.49 | 0.31 | [−0.92, 1.68] | [−0.76, 1.60] | no / no |
| tabular | Lesion-skin contrast | Δ_M2 | 0.11 | 0.25 | 0.21 | [−2.24, −0.90] | [−2.17, −0.92] | no / no |
| image | Color variegation | Δ_M0 | 0.20 | 0.44 | 0.22 | [0.10, 2.40] | [0.26, 2.33] | 0.42 percent / 0.42 percent |
| image | Color variegation | Δ_M2 | 0.15 | 0.20 | 0.58 | [−1.37, −0.31] | [−1.24, −0.42] | 0.42 percent / 0.42 percent |
| image | Size | Δ_M0 | 0.16 | 0.33 | 0.25 | [0.38, 2.14] | [0.55, 2.10] | 0.42 percent / 0.42 percent |
| image | Size | Δ_M2 | 0.11 | 0.14 | 0.67 | [−0.81, −0.10] | [−0.72, −0.16] | 0.42 percent / 0.42 percent |
| image | Lesion-skin contrast | Δ_M0 | 0.25 | 0.54 | 0.20 | [−0.79, 2.00] | [−0.63, 1.93] | no / no |
| image | Lesion-skin contrast | Δ_M2 | 0.20 | 0.27 | 0.56 | [−2.01, −0.61] | [−1.88, −0.73] | no / no |

In Table S22, the 5,000 replicates per family target the randomized one-seed training procedure, the primary three-seed intervals are in Table 1, and sign separation is judged on the raw contrasts.

**TABLE S22. One-seed joint bootstrap intervals for the frozen-feature families.**

| Features | Concept | Δ_M0: estimate, 95% / 0.42 to 99.58% | Δ_M2: estimate, 95% / 0.42 to 99.58% | Calibrated Δ_M0 / Δ_M2, 95% | Signs separated, 95% / 0.42 to 99.58% |
| --- | --- | --- | --- | --- | --- |
| tabular | Color variegation | +1.02, [0.11, 1.77] / [−0.15, 2.08] | −0.95, [−1.37, −0.59] / [−1.54, −0.46] | [0.10, 1.58] / [−1.30, −0.59] | yes / no |
| tabular | Size | +0.65, [−0.13, 1.27] / [−0.36, 1.53] | −0.46, [−0.71, −0.13] / [−0.83, −0.03] | [−0.12, 1.11] / [−0.68, −0.13] | no / no |
| tabular | Lesion-skin contrast | +0.52, [−0.56, 1.35] / [−0.92, 1.68] | −1.50, [−2.00, −1.03] / [−2.24, −0.90] | [−0.50, 1.21] / [−1.86, −1.06] | no / no |
| tabular | Asymmetry | −0.29, [−1.35, 0.81] / [−1.71, 1.19] | +1.36, [0.96, 1.95] / [0.83, 2.15] | [−1.18, 0.73] / [0.99, 1.79] | no / outside the family |
| tabular | Border irregularity | −0.19, [−1.33, 0.95] / [−1.72, 1.36] | +1.51, [1.08, 2.14] / [0.94, 2.38] | [−1.19, 0.84] / [1.11, 1.96] | no / outside the family |
| image | Color variegation | +1.64, [0.44, 2.13] / [0.10, 2.40] | −0.66, [−1.21, −0.42] / [−1.37, −0.31] | [0.17, 0.82] / [−0.59, −0.25] | yes / yes |
| image | Size | +1.56, [0.69, 1.97] / [0.38, 2.14] | −0.32, [−0.70, −0.16] / [−0.81, −0.10] | [0.27, 0.77] / [−0.33, −0.10] | yes / yes |
| image | Lesion-skin contrast | +1.01, [−0.40, 1.69] / [−0.79, 2.00] | −1.07, [−1.79, −0.76] / [−2.01, −0.61] | [−0.17, 0.64] / [−0.91, −0.44] | no / no |
| image | Asymmetry | −0.50, [−1.06, 0.69] / [−1.33, 1.05] | +1.09, [0.80, 1.79] / [0.66, 2.00] | [−0.39, 0.28] / [0.47, 0.90] | no / outside the family |
| image | Border irregularity | −0.09, [−0.71, 1.11] / [−0.98, 1.42] | +1.18, [0.87, 1.90] / [0.70, 2.13] | [−0.26, 0.45] / [0.50, 0.96] | no / outside the family |

**Validation resampled, three estimates of *q*.** Early stopping and Platt calibration use the validation set, and M2 is calibrated on its verified lesions only. Script `vr30_q_bootstrap.py` repeated the analysis in 1,000 replicates per family that resampled training, validation and test patients independently within each split. In every replicate we computed the clipped plug-in endpoint ψ̂_L^ε for three estimates of *q*, with *p̄* for tabular features and with min{*q̂*/*s*, 1} for image features (`vr59_image_bounds.py`, Section S7). Two are the perceptron M0 with Platt or with isotonic calibration. The third is gradient boosting of *Y* on the tabular features, or on the first 64 principal components of the image features, with Platt calibration. In the image rows this third estimate is a reduced specification of the nuisance for the full-input target. With *Z* the 64 components, it targets *q*_Z = P(*Y* = 1 | *Z*), which equals *q* only if P(*Y* = 1 | *X̃*) is a function of *Z*. Otherwise it carries the error of the lost information, so these rows do not isolate the model or the calibration. Table S23 compares the separation labels. For each estimate, it also reports the plug-in tipping floor on the seed-averaged curve and the bootstrap stability threshold. The last columns give this floor on the test subsets restricted by the common tabular σ̂ (the Overlap paragraph below) and the number of replicates in which ψ̂_L^ε(*s*) > 0 and Δ_M2 < 0 held together. The bootstrap stability threshold is the smallest floor at which ψ̂_L^ε(*s*) > 0 in at least 95 percent of replicates. Here *s* denotes a grid floor, and *s*_b^⋆ is the first grid floor with ψ̂_{L,b}^ε(*s*) > 0 in replicate *b*, set above one if there is none. Because ψ̂_{L,b}^ε increases in *s*, the threshold is the smallest grid floor *s* at which at least 950 of the 1,000 replicates have ψ̂_{L,b}^ε(*s*) > 0, all evaluated at the same *s*. Equivalently, it is the 950th order statistic of the *s*_b^⋆; no interpolation is used. The threshold describes sampling variability for one specification of *q*. It is not a confidence bound for ψ or for the identified set, and it does not account for the choice among estimates of *q*. Its Monte Carlo range is the 2.5th to 97.5th percentile of the same statistic over 500 resamples of the stored replicates.

In Table S23, training, validation and test patients are resampled for three estimates of *q*. In the point-floor columns, "none" means that the lower endpoint of the seed-averaged curve was not positive at any floor up to one. In the threshold column, it means that no floor gave a positive lower endpoint in 95 percent of replicates, although some replicates can still have one; the joint event of the last column is narrower, so it fails too. "Unresolved" marks a label reproduced in fewer than 95 percent of Monte Carlo resamples (Table S24). The image rows with gradient boosting use *q̂* fitted on 64 principal components, a reduced specification of the nuisance for the full-input target.

**TABLE S23. Sign separation and plug-in tipping floor with all three splits resampled.**

| Features | Concept | Signs separated, one seed per replicate: train and test / all three splits | Estimate of *q* | Point tipping floor | Stability threshold, all three splits resampled | Restricted test subset, point floor at the 1st / 5th / 10th percentile | Joint count at *s* = 0.7 / 0.8 / 0.9 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| tabular | Color variegation | 95 percent only / 95 percent only | perceptron, Platt | 0.38 | 0.82 | 0.72 / none / none | 883 / 940 / 977 of 1,000 |
| tabular | Color variegation | 95 percent only / 95 percent only | perceptron, isotonic | 0.28 | 0.80 | 0.66 / none / none | 896 / 956 / 974 of 1,000 |
| tabular | Color variegation | 95 percent only / 95 percent only | gradient boosting, Platt | 0.75 | 0.97 | 0.79 / 0.84 / 0.88 | 83 / 174 / 380 of 1,000 |
| tabular | Size | no / no | perceptron, Platt | 0.54 | none | 0.72 / 0.73 / 0.76 | 664 / 805 / 886 of 1,000 |
| tabular | Size | no / no | perceptron, isotonic | 0.43 | 1.00 | 0.65 / 0.66 / 0.69 | 728 / 841 / 898 of 1,000 |
| tabular | Size | no / no | gradient boosting, Platt | 0.74 | 0.97 | 0.75 / 0.76 / 0.79 | 97 / 182 / 405 of 1,000 |
| tabular | Lesion-skin contrast | no / no | perceptron, Platt | 0.61 | none | none / none / none | 541 / 656 / 740 of 1,000 |
| tabular | Lesion-skin contrast | no / no | perceptron, isotonic | 0.51 | none | none / none / none | 541 / 656 / 745 of 1,000 |
| tabular | Lesion-skin contrast | no / no | gradient boosting, Platt | 0.85 | 0.99 | 0.91 / 0.98 / 1.00 | 19 / 61 / 188 of 1,000 |
| image | Color variegation | 0.42 percent / 95 percent only (unresolved) | perceptron, Platt | 0.49 | 0.82 | 0.71 / 0.95 / 0.86 | 794 / 931 / 981 of 1,000 |
| image | Color variegation | 0.42 percent / 95 percent only (unresolved) | perceptron, isotonic | 0.58 | 0.85 | 0.77 / 0.98 / 0.90 | 559 / 881 / 984 of 1,000 |
| image | Color variegation | 0.42 percent / 95 percent only (unresolved) | gradient boosting, Platt | 0.87 | 1.00 | 0.93 / 0.99 / 0.96 | 1 / 14 / 119 of 1,000 |
| image | Size | 0.42 percent / 0.42 percent | perceptron, Platt | 0.50 | 0.76 | 0.61 / 0.62 / 0.56 | 880 / 974 / 998 of 1,000 |
| image | Size | 0.42 percent / 0.42 percent | perceptron, isotonic | 0.57 | 0.79 | 0.65 / 0.67 / 0.61 | 674 / 960 / 999 of 1,000 |
| image | Size | 0.42 percent / 0.42 percent | gradient boosting, Platt | 0.83 | 0.99 | 0.86 / 0.86 / 0.83 | 0 / 23 / 230 of 1,000 |
| image | Lesion-skin contrast | no / no | perceptron, Platt | 0.64 | none | 0.97 / none / none | 328 / 544 / 747 of 1,000 |
| image | Lesion-skin contrast | no / no | perceptron, isotonic | 0.72 | none | 1.00 / none / none | 133 / 376 / 673 of 1,000 |
| image | Lesion-skin contrast | no / no | gradient boosting, Platt | 0.96 | none | none / none / none | 0 / 1 / 12 of 1,000 |

**Monte Carlo resolution with all splits resampled.** With 1,000 replicates, each 0.42 percent tail holds about four replicates. Script `vr47_counts_audit.py` therefore resampled the stored replicates 2,000 times (Table S24). Against the one-seed check with validation fixed, only the label of color variegation with image features changed, from quantile-separated to separated only at the 2.5 and 97.5 percent quantiles. Its lower 0.42 percent endpoint of Δ_M0 was −0.01, and the new label was reproduced in 57 percent of resamples, so the change is unresolved. Each other label was reproduced in at least 98 percent. Both checks use one seed, but the first has 5,000 replicates and the second 1,000. We therefore split the first into five disjoint blocks of 1,000 (`vr67_stored_checks.py`, added after inspection). For color variegation with image features, the 0.42 percent quantile of Δ_M0 was +0.10 over all 5,000 replicates and +0.13, +0.01, +0.22, +0.02 and +0.23 in the blocks. All five blocks were separated, the closest by 0.007. Δ_M0 was not positive in 12 of 5,000 replicates with validation fixed and in 5 of 1,000 with all splits resampled. The label thus differs between the two resampling protocols, and the tails are too coarse to attribute the change to validation alone.

In Table S24, labels use one seed per replicate and 1,000 replicates per family, and reproduction is over 2,000 resamples of the stored replicates.

**TABLE S24. Monte Carlo resolution of the labels with all three splits resampled.**

| Features | Concept | Label, all three splits resampled | 0.42 to 99.58% quantile interval of Δ_M0 | Monte Carlo resamples reproducing this label | Replicates in each 0.42% tail |
| --- | --- | --- | --- | ---: | ---: |
| tabular | Color variegation | 95 percent only | [−0.38, 2.22] | 0.99 | 4 |
| tabular | Size | no | [−0.35, 1.53] | 1.00 | 4 |
| tabular | Lesion-skin contrast | no | [−1.00, 1.80] | 1.00 | 4 |
| image | Color variegation | 95 percent only | [−0.01, 2.29] | 0.57 | 4 |
| image | Size | 0.42 percent | [0.34, 2.10] | 1.00 | 4 |
| image | Lesion-skin contrast | no | [−0.91, 1.92] | 1.00 | 4 |

**Endpoints that decide the labels.** With opposite point signs and a positive M0 contrast, a comparison is separated when the 0.42 percent quantile of Δ_M0 is above zero and the 99.58 percent quantile of Δ_M2 is below zero. Table S25 gives both endpoints in the full release and among the lesions with an estimated maximum diameter of at least 2.5 mm (the export-rule paragraph below). In this restricted cohort, four of the six primary comparisons met the resolved criterion with all three splits resampled: the three with image features, and lesion-skin contrast with tabular features. In the full release, one did, size with image features. The labels can hinge on one endpoint. For color variegation with tabular features among lesions of at least 2.5 mm, the upper endpoint of Δ_M2 was +0.013, and 6 of 1,000 replicates had an M2 contrast that was not negative. For size with tabular features it was +0.28. Each 0.42 percent tail holds about four of the 1,000 replicates. The labels describe sign stability under this resampling and are not tests. The comparison between the two populations was added after inspection.

In Table S25, both analyses resample training, validation and test patients in 1,000 replicates with one seed. The reproduced share comes from 2,000 resamples of the stored replicates (`vr47_counts_audit.py` and `vr61_export_rule.py`). The endpoints are collected by `vr63_stored_checks.py` without any refit.

**TABLE S25. Endpoints that decide sign separation with all three splits resampled, full release and lesions of at least 2.5 mm.**

| Features | Concept | Full release: Δ_M0, 0.42% quantile / Δ_M2, 99.58% quantile | Separated | Label reproduced, percent | Lesions ≥ 2.5 mm: Δ_M0, 0.42% quantile / Δ_M2, 99.58% quantile | Separated | Label reproduced, percent |
| --- | --- | --- | --- | ---: | --- | --- | ---: |
| tabular | Color variegation | −0.38 / −0.39 | no | 98.6 | +1.31 / +0.01 | no, unresolved | 61.3 |
| tabular | Size | −0.35 / +0.02 | no | 100.0 | +1.54 / +0.28 | no | 100.0 |
| tabular | Lesion-skin contrast | −1.00 / −0.67 | no | 100.0 | +0.13 / −0.70 | yes | 99.4 |
| image | Color variegation | −0.01 / −0.31 | no, unresolved | 56.9 | +1.54 / −0.26 | yes | 100.0 |
| image | Size | +0.34 / −0.09 | yes | 99.9 | +1.30 / −0.12 | yes | 100.0 |
| image | Lesion-skin contrast | −0.91 / −0.61 | no | 100.0 | +0.98 / −0.50 | yes | 100.0 |

**Subsampling.** Resampling patients with replacement and refitting networks with early stopping may not behave as the percentile bootstrap assumes. Script `vr36_subsample.py` drew half of the training patients and half of the test patients without replacement in 300 replicates per family, and refitted M0 and M2. It then formed descriptive percentile intervals of the m-out-of-n form (Politis et al., 1999), [Δ̂ − Q_{1−a/2}, Δ̂ − Q_{a/2}] for a = 0.05. Here Δ̂ is the point estimate of Table 1, Δ̂*_m the estimate from a half-sample, and Q_a the a-quantile of √(m/n)(Δ̂*_m − Δ̂) with m/n = 1/2. The rescaling assumes that the learned contrast converges at the root-n rate, which fitted networks with early stopping need not satisfy. It also omits the finite-sampling factor: for a sample mean, half-sampling without replacement has conditional variance (1 − m/n)S²/m, so the rescaled spread is half of S²/n even at the root-n rate. These intervals therefore carry no nominal coverage; Table 1 remains the primary descriptive comparison. With 300 half-samples, a 0.42 percent tail would hold about one of them, so we report 2.5 and 97.5 percent quantiles and sign frequencies and attach no separation label. A learner trained on half of the patients may also target a different contrast. As a descriptive frequency, Δ_M0 > 0 > Δ_M2 held in all 300 half-samples for color variegation and size with image features, and in 254 to 292 of 300 for the other four primary cells. Table S26 reports the results.

In Table S26, both learners are refitted on each half-sample of training patients and evaluated on a half-sample of test patients. Intervals are the descriptive rescaled half-sampling intervals defined above, with linearly interpolated quantiles over 300 half-samples per family.

**TABLE S26. Primary comparisons under half-sampling of patients, descriptive intervals.**

| Features | Concept | Δ_M0, rescaled 2.5 to 97.5% interval | Δ_M2, rescaled 2.5 to 97.5% interval | Half-samples with opposite signs of Δ_M0 and Δ_M2 |
| --- | --- | --- | --- | ---: |
| tabular | Color variegation | [0.71, 1.74] | [−1.20, −0.64] | 292 of 300 |
| tabular | Size | [0.42, 1.25] | [−0.70, −0.27] | 269 of 300 |
| tabular | Lesion-skin contrast | [−0.09, 1.19] | [−1.86, −1.12] | 254 of 300 |
| image | Color variegation | [1.26, 2.41] | [−0.88, −0.45] | 300 of 300 |
| image | Size | [1.17, 2.13] | [−0.41, −0.16] | 300 of 300 |
| image | Lesion-skin contrast | [0.42, 1.98] | [−1.46, −0.81] | 282 of 300 |

**Monte Carlo error.** The separation endpoints are the 0.42 and 99.58 percentiles of the replicates, so they rest on few replicates in each tail. For the primary three-seed bootstrap, script `vr43_three_seed_primary.py` resampled the 5,000 stored three-seed replicates per family 2,000 times and recomputed these endpoints and the label in each resample. It reports the Monte Carlo standard error of each endpoint and the share of resamples that reproduce the label of Table 1. A label is called resolved at the Monte Carlo resolution when this share is at least 0.95. Table S27 gives the results. Script `vr54_scope_checks.py` also averaged the refitted contrasts over the replicates. The mean had the sign of the point estimate in all six primary cells for both learners, with Monte Carlo standard errors of at most 0.008. For the one-seed check, script `vr29_bootstrap_audit.py` applied the same procedure to the 5,000 stored one-seed replicates. It reproduced every label in at least 99 percent of resamples, with Monte Carlo standard errors of the endpoints of at most 0.058 (`vr29_bootstrap_audit.json`).

In Table S27, the audit covers the replicates of Table 1 with 2,000 resamples of the stored replicates.

**TABLE S27. Monte Carlo audit of the primary three-seed bootstrap.**

| Features | Concept | Replicates | Quantile-separated | Monte Carlo resamples reproducing the label | Monte Carlo SE of endpoints, Δ_M0 lower / upper, Δ_M2 lower / upper | Resolved at the Monte Carlo resolution |
| --- | --- | ---: | --- | ---: | --- | --- |
| tabular | Color variegation | 5,000 | yes | 0.72 | 0.018 / 0.032, 0.016 / 0.014 | no |
| tabular | Size | 5,000 | no | 1.00 | 0.018 / 0.025, 0.008 / 0.009 | yes |
| tabular | Lesion-skin contrast | 5,000 | no | 1.00 | 0.049 / 0.051, 0.018 / 0.025 | yes |
| image | Color variegation | 5,000 | yes | 1.00 | 0.026 / 0.024, 0.017 / 0.013 | yes |
| image | Size | 5,000 | yes | 1.00 | 0.019 / 0.018, 0.012 / 0.005 | yes |
| image | Lesion-skin contrast | 5,000 | no | 1.00 | 0.033 / 0.066, 0.017 / 0.014 | yes |

**Center of the refitted contrasts.** Table S28 reports where the refitted contrasts are centered. For image features the mean of Δ_M0 lies below the point estimate for all three primary concepts, by 0.22 to 0.35. The reflected interval is [2Δ̂ − Q₉₉.₅₈, 2Δ̂ − Q₀.₄₂], with Q the quantiles of the replicates. With Q₅₀ the median of the replicates, the reflected upper endpoint exceeds the percentile one by 2(Δ̂ − Q₅₀), a part from the center, plus (Q₅₀ − Q₀.₄₂) − (Q₉₉.₅₈ − Q₅₀), a part from asymmetry. For the M2 contrast of size with image features, the upper endpoint moved from −0.16 to +0.07. Of this shift of 0.23, 0.14 came from the center and 0.08 from asymmetry. All 5,000 refits still gave size a positive M0 and a negative M2 contrast. A bias-corrected percentile interval would shift the quantile levels instead. With image features its upper endpoint would lie at a level with fewer than 0.2 of the 5,000 replicates expected beyond it, so the stored replicates cannot resolve it and we report no label from it. We use reflection as a sensitivity check; the labels of Table 1 keep the percentile rule. Under reflection, color variegation with both inputs and lesion-skin contrast with image features are sign-separated, and size with image features is not, because its M2 interval includes zero. The gap had the sign of its point estimate in at least 4,992 of 5,000 replicates in every cell. For border irregularity with image features, the refitted M0 contrast averaged +0.20 against a point estimate of −0.09, so the negative point sign of that cell is not stable.

In Table S28, values come from the 5,000 three-seed replicates of Table 1. All intervals are at the 0.42 and 99.58 percent quantiles, also for asymmetry and border irregularity, which lie outside the six-comparison family.

**TABLE S28. Center of the refitted contrasts, reflected intervals and the learner gap.**

| Features | Concept | Δ_M0: point / mean / median | Δ_M0, reflected interval | Δ_M2: point / mean / median | Δ_M2, reflected interval | Gap, 0.42 to 99.58% quantile interval | Replicates with opposite signs |
| --- | --- | --- | --- | --- | --- | --- | ---: |
| tabular | Color variegation | +1.02 / +0.93 / +0.92 | [0.15, 2.03] | −0.95 / −0.96 / −0.96 | [−1.40, −0.40] | [1.03, 2.80] | 4,981 of 5,000 |
| tabular | Size | +0.65 / +0.56 / +0.56 | [−0.07, 1.56] | −0.46 / −0.41 / −0.40 | [−0.85, −0.13] | [0.17, 1.76] | 4,818 of 5,000 |
| tabular | Lesion-skin contrast | +0.52 / +0.42 / +0.42 | [−0.55, 1.81] | −1.50 / −1.48 / −1.47 | [−2.07, −0.82] | [0.82, 2.93] | 4,185 of 5,000 |
| tabular | Asymmetry | −0.29 / −0.26 / −0.25 | [−1.62, 1.06] | +1.36 / +1.43 / +1.42 | [0.63, 1.85] | [−2.97, −0.55] | 3,482 of 5,000 |
| tabular | Border irregularity | −0.19 / −0.18 / −0.18 | [−1.56, 1.28] | +1.51 / +1.58 / +1.57 | [0.73, 2.06] | [−3.08, −0.54] | 3,125 of 5,000 |
| image | Color variegation | +1.64 / +1.32 / +1.34 | [0.95, 3.02] | −0.66 / −0.78 / −0.77 | [−0.90, −0.07] | [1.10, 3.06] | 4,997 of 5,000 |
| image | Size | +1.56 / +1.34 / +1.34 | [1.03, 2.57] | −0.32 / −0.40 / −0.40 | [−0.49, 0.07] | [0.99, 2.52] | 5,000 of 5,000 |
| image | Lesion-skin contrast | +1.01 / +0.67 / +0.67 | [0.09, 2.65] | −1.07 / −1.24 / −1.23 | [−1.41, −0.27] | [0.69, 3.13] | 4,519 of 5,000 |
| image | Asymmetry | −0.50 / −0.19 / −0.20 | [−1.90, 0.26] | +1.09 / +1.26 / +1.25 | [0.33, 1.40] | [−2.49, −0.44] | 3,349 of 5,000 |
| image | Border irregularity | −0.09 / +0.20 / +0.20 | [−1.51, 0.75] | +1.18 / +1.35 / +1.34 | [0.39, 1.51] | [−2.20, −0.11] | 1,659 of 5,000 |

**Summary of the tests of alternative explanations.** Table S29 collects the tests of alternative explanations for the learner reversal; the paragraphs below report each in full.

In Table S29, size-matched intervals are 2.5 and 97.5 percentiles over 20 replicates, and each arm drew its own validation set. Shared-validation rows give bootstrap intervals of the mean paired effect over 20 replicates for each validation source. Dose rows use paired-replicate bootstrap intervals and 320 expected recorded negatives unless they state another number. Their ratios are descriptive. Predicted-shift rows use 10 replicates per arm. Their calibration slope is the least-squares slope of the observed on the predicted shift across the five concepts, not a Platt slope. Lesion-level rows use 200 one-seed joint resamples, or 100 for the errors-in-variables diagnostic. Overlap rows are point estimates of the original fits, and the PAD-UFES-20 row uses 200 joint resamples.

**TABLE S29. Tests of alternative explanations for the learner reversal.**

| Check | Setting | Result |
| --- | --- | --- |
| Size-matched control, color variegation | tabular; recorded negatives from all / manually tagged without linked histopathology / biopsied lesions; validation drawn per arm | +1.22 [0.60, 2.14] / −0.79 [−1.21, −0.38] / −0.94 [−1.12, −0.70]; positive in 20 / 0 / 0 of 20 |
| Size-matched control, color variegation | image; same three sources | +0.59 [0.31, 0.90] / −0.82 [−1.05, −0.58] / −0.63 [−0.81, −0.40]; positive in 20 / 0 / 0 of 20 |
| Size-matched control with a shared validation set, τ_pool(*v*), biopsied − random training negatives | tabular; random / biopsied validation negatives | color variegation −1.97 [−2.14, −1.81] / −1.24 [−1.29, −1.18]; size −1.28 [−1.43, −1.14] / −0.68 [−0.73, −0.63]; positive random arm and negative biopsied arm in 20 of 20 replicates in each |
| Size-matched control with a shared validation set, τ_pool(*v*), biopsied − random training negatives | image; random / biopsied validation negatives | color variegation −1.25 [−1.36, −1.15] / −1.09 [−1.18, −1.00]; size −1.15 [−1.25, −1.04] / −0.86 [−0.92, −0.81]; positive random arm and negative biopsied arm in 20 of 20 replicates in each |
| Selection dose on training only; replicate-specific validation shared across doses | tabular; 320 expected recorded negatives; three primary concepts | τ̂(1, −1) −4.72 to −2.59; sign change in 60 of 60 replicates; descriptive slope ratio 0.99 to 1.14 |
| Selection dose on training only; replicate-specific validation shared across doses | image; 320 expected recorded negatives; three primary concepts, ridge conditional mean | τ̂(1, −1) −3.04 to −1.11; sign change in 60 of 60 replicates; descriptive slope ratio 0.88 to 1.10 |
| Selection dose with more recorded negatives; validation negatives and batch size also change | tabular; color variegation | 1,000: τ̂ −3.95 [−4.17, −3.72], sign change in 20 of 20, mean crosses zero, ratio 0.93; 3,000: τ̂ −3.69 [−3.90, −3.47], sign change in 19 of 20, mean crosses zero, ratio 0.86 |
| Selection dose with more recorded negatives; validation negatives and batch size also change | image; color variegation | 1,000: τ̂ −1.60 [−1.78, −1.44], sign change in 18 of 20, mean crosses zero, ratio 0.78; 3,000: τ̂ −1.79 [−2.05, −1.51], sign change in 8 of 20, mean does not cross zero, ratio 0.91 |
| Biopsied against random training negatives, predicted shift | tabular; five concepts | sign 5 of 5; calibration slope 1.38 |
| Biopsied against random training negatives, predicted shift | image; five concepts | sign 5 of 5; calibration slope 0.53 |
| Proposition 1, lesion-level gap on log ĝ | tabular; calibrated; least squares in 200 joint resamples; split-sample diagnostic in 100 other resamples, least squares on log ĝ_A / instrumented | 0.89 [0.67, 1.09]; 0.98 [0.72, 1.20] / 1.33 [1.01, 1.69] |
| Proposition 1, lesion-level gap on log ĝ | image; calibrated; least squares in 200 joint resamples; split-sample diagnostic in 100 other resamples, least squares on log ĝ_A / instrumented | 0.86 [0.66, 1.08]; 0.98 [0.72, 1.28] / 1.32 [0.92, 1.75] |
| Overlap sensitivity, color variegation, common tabular σ̂ | tabular; Δ_M0 against Δ_M2 | 1st percentile +0.35 against −1.04; 5th percentile −0.05 against −1.27; 10th percentile −0.13 against −1.31 |
| Overlap sensitivity, color variegation, common tabular σ̂ | image; Δ_M0 against Δ_M2 | 1st percentile +0.78 against −0.70; 5th percentile +0.13 against −0.81; 10th percentile +0.34 against −0.84 |
| PAD-UFES-20 learners | six symptoms / image color | smaller M2 point contrast in 6 of 6 symptoms, each with opposite signs in at most 4 percent of resamples / +2.06 [1.47, 2.84] to +0.70 [0.22, 1.23] |

**Size-matched control.** Every training lesion with a recorded positive label is verified, so M0 and M2 differ in the size of the training set and in the source of the recorded negatives. In each of 20 replicates we drew 178 of the 222 recorded-positive training lesions (*Y* = 1) and 320 recorded negatives. These are 80 percent of the 222 recorded-positive and 400 biopsied recorded-negative training lesions of M2, so every arm is close to the class composition of M2: recorded positives are 35.7 percent of both, to one decimal. The negatives came from one of three pools: all 241,263 recorded-negative training lesions, the 12,271 manually tagged without linked histopathology, or the 400 biopsied ones, which include indeterminate histopathology. The recorded-positive lesions were shared by the three arms within a replicate, and each arm drew its validation lesions from its own pool by the same rule: 74 recorded positives and 111 recorded negatives, 80 percent of the verified validation lesions. The arms therefore differ in the validation data used for early stopping as well as in the training negatives. Two uniform draws of 320 from the 400 biopsied recorded negatives share 256 lesions in expectation, so the replicates of the biopsied arm describe variability given that pool. Training used the same code, batch rule and early stopping as M2. Table S30 reports the mean learned contrast on the test population, the 2.5 and 97.5 percentiles over replicates and the number of positive replicates.

In Table S30, the learner of each arm was refitted in each of 20 replicates, brackets give the 2.5 and 97.5 percentiles over the replicates, and patients were not resampled.

**TABLE S30. Size-matched control, 20 replicates per arm.**

| Features | Concept | Recorded negatives from all lesions | Recorded negatives, manually tagged without linked histopathology | Biopsied recorded negatives (M2) |
| --- | --- | --- | --- | --- |
| tabular | Color variegation | +1.22 [0.60, 2.14], 20 of 20 positive | −0.79 [−1.21, −0.38], 0 of 20 positive | −0.94 [−1.12, −0.70], 0 of 20 positive |
| tabular | Size | +0.95 [0.42, 1.60], 20 of 20 positive | −0.11 [−0.46, 0.21], 6 of 20 positive | −0.41 [−0.55, −0.18], 0 of 20 positive |
| tabular | Lesion-skin contrast | +0.46 [−0.18, 1.11], 18 of 20 positive | −1.95 [−2.45, −1.34], 0 of 20 positive | −1.54 [−1.78, −1.29], 0 of 20 positive |
| tabular | Asymmetry | −0.19 [−1.00, 0.38], 8 of 20 positive | +1.88 [1.35, 2.27], 20 of 20 positive | +1.38 [1.08, 1.72], 20 of 20 positive |
| tabular | Border irregularity | +0.04 [−0.74, 0.68], 13 of 20 positive | +2.14 [1.59, 2.52], 20 of 20 positive | +1.56 [1.26, 1.90], 20 of 20 positive |
| image | Color variegation | +0.59 [0.31, 0.90], 20 of 20 positive | −0.82 [−1.05, −0.58], 0 of 20 positive | −0.63 [−0.81, −0.40], 0 of 20 positive |
| image | Size | +0.78 [0.35, 1.02], 20 of 20 positive | −0.28 [−0.47, −0.11], 0 of 20 positive | −0.34 [−0.46, −0.16], 0 of 20 positive |
| image | Lesion-skin contrast | +0.01 [−0.48, 0.28], 12 of 20 positive | −1.50 [−2.05, −1.01], 0 of 20 positive | −0.98 [−1.32, −0.67], 0 of 20 positive |
| image | Asymmetry | +0.31 [−0.18, 0.83], 17 of 20 positive | +1.58 [1.06, 2.13], 20 of 20 positive | +1.01 [0.71, 1.36], 20 of 20 positive |
| image | Border irregularity | +0.60 [−0.11, 1.18], 18 of 20 positive | +1.76 [1.16, 2.35], 20 of 20 positive | +1.07 [0.78, 1.46], 20 of 20 positive |

**Size-matched control with a shared validation set.** This version was designed after inspection. In each of 20 replicates, script `vr55_checks.py` drew 178 recorded-positive training lesions, one validation set and one optimizer seed, and shared them across arms. The validation set held 74 recorded positives and 111 recorded negatives. The negatives were drawn either at random from all recorded-negative validation lesions or from the 139 biopsied ones, giving two validation sources. Each arm then drew its 320 training negatives from its own pool, as above. Within a replicate and validation source, the arms differ only in the source of their training negatives. Table S31 reports the mean raw contrast on the test population, the paired effect of biopsied against random training negatives and the replicates in which the contrast was positive with random and negative with biopsied training negatives. Its interval is a percentile bootstrap of the mean over the 20 replicates, 10,000 resamples, conditional on the cohort, patient split and test population.

In Table S31, the validation source is shared by the three arms of a replicate. With random training negatives, biopsied validation negatives lowered the mean contrast of color variegation and size in both families, but it stayed positive in every replicate. Within a replicate, the two validation sources share the recorded-positive training lesions, the training negatives of each arm, the recorded-positive validation lesions and the seed, so their difference is paired too. For color variegation and size, the effect of biopsied training negatives was smaller in magnitude with biopsied validation negatives. With tabular features the difference was 0.74 [0.59, 0.89] for color variegation and 0.60 [0.47, 0.74] for size. With image features it was 0.16 [0.08, 0.25] and 0.28 [0.17, 0.39]. Intervals are bootstrap intervals over the 20 replicates. Differences use unrounded effects, so they can differ by 0.01 from differences of the rounded table entries. The table therefore reports the effect τ_pool(*v*) separately for each validation source *v*.

**TABLE S31. Size-matched control with a shared validation set, 20 replicates.**

| Features | Concept | Validation negatives | Training negatives random / manually tagged / biopsied: mean (positive replicates) | Paired effect, biopsied − random [95% bootstrap interval of the mean] | Replicates with positive random-arm and negative biopsied-arm contrasts |
| --- | --- | --- | --- | --- | ---: |
| tabular | Color variegation | random | +1.12 (20) / −0.75 (0) / −0.85 (0) | −1.97 [−2.14, −1.81] | 20 |
| tabular | Color variegation | biopsied | +0.27 (20) / −0.77 (0) / −0.96 (0) | −1.24 [−1.29, −1.18] | 20 |
| tabular | Size | random | +0.96 (20) / −0.09 (5) / −0.32 (0) | −1.28 [−1.43, −1.14] | 20 |
| tabular | Size | biopsied | +0.27 (20) / −0.19 (1) / −0.41 (0) | −0.68 [−0.73, −0.63] | 20 |
| tabular | Lesion-skin contrast | random | +0.29 (15) / −1.77 (0) / −1.44 (0) | −1.73 [−1.90, −1.56] | 15 |
| tabular | Lesion-skin contrast | biopsied | +0.16 (20) / −1.24 (0) / −1.54 (0) | −1.70 [−1.75, −1.63] | 20 |
| tabular | Asymmetry | random | −0.06 (9) / +1.83 (20) / +1.37 (20) | +1.43 [1.23, 1.63] | 0 |
| tabular | Asymmetry | biopsied | −0.02 (8) / +1.30 (20) / +1.46 (20) | +1.48 [1.42, 1.54] | 0 |
| tabular | Border irregularity | random | +0.20 (14) / +2.09 (20) / +1.55 (20) | +1.34 [1.14, 1.56] | 0 |
| tabular | Border irregularity | biopsied | +0.04 (14) / +1.45 (20) / +1.62 (20) | +1.58 [1.51, 1.65] | 0 |
| image | Color variegation | random | +0.61 (20) / −0.76 (0) / −0.64 (0) | −1.25 [−1.36, −1.15] | 20 |
| image | Color variegation | biopsied | +0.43 (20) / −0.80 (0) / −0.66 (0) | −1.09 [−1.18, −1.00] | 20 |
| image | Size | random | +0.80 (20) / −0.17 (3) / −0.34 (0) | −1.15 [−1.25, −1.04] | 20 |
| image | Size | biopsied | +0.51 (20) / −0.32 (0) / −0.35 (0) | −0.86 [−0.92, −0.81] | 20 |
| image | Lesion-skin contrast | random | +0.13 (15) / −1.55 (0) / −0.98 (0) | −1.12 [−1.24, −0.99] | 15 |
| image | Lesion-skin contrast | biopsied | +0.21 (18) / −1.30 (0) / −1.01 (0) | −1.22 [−1.36, −1.10] | 18 |
| image | Asymmetry | random | +0.14 (13) / +1.68 (20) / +0.98 (20) | +0.84 [0.68, 0.99] | 0 |
| image | Asymmetry | biopsied | −0.07 (4) / +1.30 (20) / +1.01 (20) | +1.09 [0.94, 1.23] | 0 |
| image | Border irregularity | random | +0.40 (16) / +1.91 (20) / +1.05 (20) | +0.64 [0.45, 0.83] | 0 |
| image | Border irregularity | biopsied | +0.06 (11) / +1.42 (20) / +1.08 (20) | +1.01 [0.84, 1.17] | 0 |

**Attributes of the negative pools.** The manipulated factor of both size-matched controls is the pool from which recorded negatives are drawn. The records of a pool bring their own sites, lighting, diameters and concepts, after the selection into the release. Table S32 describes the three training pools. In the order all, tagged and biopsied, 1.0, 19.4 and 15.0 percent of the lesions are below 2.5 mm, 31.4, 27.7 and 40.2 percent were imaged under white light, 11.3, 38.3 and 21.2 percent come from Site 4 and 34.5, 62.1 and 73.5 percent lie in the upper tertile of color variegation. Site 5 holds 75,449 of 75,667, 3,394 of 3,405 and 144 of 161 white-light lesions (99.7, 99.7 and 89.4 percent). This concentration limits a separate reading of lighting and site in each pool. The paired effect τ_pool(*v*) covers all of these differences together. An arm matched on site and lighting would estimate another effect, at a fixed composition. We did not run one.

In Table S32, entries are recorded-negative lesions of the training split, with percentages of the pool. Training negatives are drawn uniformly from a pool, so the percentages are the expected composition of a draw.

**TABLE S32. Attributes of the training pools of recorded negatives in the size-matched controls.**

| Attribute | All recorded negatives | Manually tagged, no linked histopathology | Biopsied |
| --- | ---: | ---: | ---: |
| Lesions | 241,263 | 12,271 | 400 |
| Patients | 623 | 547 | 284 |
| Diameter below 2.5 mm | 2,436 (1.0%) | 2,376 (19.4%) | 60 (15.0%) |
| White light | 75,667 (31.4%) | 3,405 (27.7%) | 161 (40.2%) |
| Site 1 | 15,066 (6.2%) | 908 (7.4%) | 10 (2.5%) |
| Site 2 | 59,755 (24.8%) | 988 (8.1%) | 56 (14.0%) |
| Site 3 | 5,813 (2.4%) | 96 (0.8%) | 10 (2.5%) |
| Site 4 | 27,177 (11.3%) | 4,705 (38.3%) | 85 (21.2%) |
| Site 5 | 84,253 (34.9%) | 3,740 (30.5%) | 154 (38.5%) |
| Site 6 | 42,912 (17.8%) | 1,789 (14.6%) | 81 (20.2%) |
| Site 7 | 6,287 (2.6%) | 45 (0.4%) | 4 (1.0%) |
| Color variegation, lower tertile | 76,861 (31.9%) | 2,137 (17.4%) | 57 (14.2%) |
| Color variegation, upper tertile | 83,187 (34.5%) | 7,623 (62.1%) | 294 (73.5%) |
| Size, lower tertile | 78,562 (32.6%) | 3,161 (25.8%) | 77 (19.2%) |
| Size, upper tertile | 81,553 (33.8%) | 7,066 (57.6%) | 269 (67.2%) |
| Lesion-skin contrast, lower tertile | 76,926 (31.9%) | 1,339 (10.9%) | 58 (14.5%) |
| Lesion-skin contrast, upper tertile | 84,327 (35.0%) | 8,466 (69.0%) | 295 (73.8%) |

**Quantitative prediction for the arms.** Relative to the random arm, the tagged and biopsied arms select recorded negatives with *r*₀(*x̃*) proportional to the probability that a recorded negative with input *x̃* belongs to the arm's pool. Proposition 1 then predicts the shift in Δ from the random arm as minus the stratum contrast of log ĝ_arm. Here ĝ_arm(*x̃*) is that probability, estimated with the same perceptron and input as the learner, from one seed and without Platt calibration. Script `vr21_dose_calibrated.py` reran the arms with 10 replicates and calibrated learners for this comparison and computed both shifts. Table S34 compares observed and predicted shifts for all five concepts. Its 20 combinations are 2 arms, 2 families and 5 concepts, on calibrated logits, so they are a diagnostic of direction rather than 20 repeated interventions. The predicted and observed shifts had the same sign in 20 of 20 combinations.

**Count benchmark for the arms.** This comparison was added after inspection (script `vr66_source_counts.py`). Let *n*_t be the number of recorded-negative training lesions in tertile *t* and *n*_{pool,t} the number of them in the pool of an arm. Each arm draws uniformly from its pool, so its sampling fraction cancels between the tertiles. The count prediction of the shift is −log[(*n*_{pool,1}/*n*₁)/(*n*_{pool,0}/*n*₀)]. For color variegation, size and lesion-skin contrast, the ratio was 4.77, 3.37 and 4.64 for the biopsied and 3.30, 2.15 and 5.77 for the tagged pool. The count uses recorded negatives of the training split and no input. The offset averages an estimated log ĝ_arm over the test inputs. Both predict a shift of the training law. Neither depends on the validation set, whereas the effect on a trained network does. Two configurations are compared. Both predictions had the observed sign in every cell of each, so the sign does not separate them.

*Shared validation, raw logits.* This is the effect τ_pool(*v*) of Section III-B, and its counterpart for the tagged arm, at a fixed validation source *v*. Table S33 gives the 12 cells of the three primary concepts, two arms and two families at each *v*. With random validation negatives, the mean absolute error of the offset was 0.26 against 0.21 with image features and 0.67 against 0.32 with tabular features, and the count benchmark was closer in 9 of 12 cells. With biopsied ones the errors were 0.22 against 0.25 with image features and 0.90 against 0.30 with tabular features, and the count benchmark was closer in 6 of 12. These counts include near ties. The two errors differed by less than 0.02 in four cells with random and three with biopsied validation negatives, the smallest difference being 0.002. In such cells the two predictions are about equally close. 

*Validation drawn per arm, calibrated logits.* Table S34 is a supplementary comparison over 10 other replicates. Over the same 12 cells, the mean absolute error was 0.26 for the offset and 0.32 for the count benchmark with image features, and 0.65 and 0.53 with tabular features. The offset was closer in 3 of 6 cells in each family. Over all five concepts it was closer in 5 of 10 cells with tabular and 4 of 10 with image features. 

*Reading.* With tabular features, the count benchmark had the smaller mean error in all three evaluations. With image features, the ranking varied across evaluation protocols. The second configuration changes the validation set, the output scale and the replicates together. Raw logits of its replicates were not stored, so the part due to calibration cannot be separated. The errors describe each configuration, and the offset had no consistent advantage. As a sensitivity check, ĝ_arm was refitted with seeds 0 to 2 and Platt-calibrated on the recorded-negative validation lesions, as the perceptron ĝ of Table S46, and the three predictions were averaged. The error of the offset became 0.34 and 0.20 with image and 0.65 and 0.85 with tabular features for random and biopsied validation negatives, and 0.17 and 0.64 in the second configuration. The reading did not change. Table S43 is a different comparison: there the rule is known and the outcome is the raw-logit effect of a dose.

In Table S33, effects are the paired means over 20 replicates of Table S31 and of the tagged arm of the same control, on the raw logit. The offset uses the single-seed ĝ_arm. Both predictions are the same for the two validation sources, because they describe the training law. Errors use unrounded values, and bold marks the smaller one. No two errors are equal.

**TABLE S33. Effect of the source of training negatives with a shared validation set, and the two predictions.**

| Features | Arm | Concept | Offset | Count benchmark | Effect, random validation negatives | Absolute error, offset / count benchmark | Effect, biopsied validation negatives | Absolute error, offset / count benchmark |
| --- | --- | --- | ---: | ---: | ---: | --- | ---: | --- |
| tabular | biopsied | Color variegation | −1.55 | −1.56 | −1.97 | 0.42 / **0.41** | −1.24 | **0.31** / 0.33 |
| tabular | biopsied | Size | −0.63 | −1.21 | −1.28 | 0.65 / **0.07** | −0.68 | **0.05** / 0.53 |
| tabular | biopsied | Lesion-skin contrast | −1.76 | −1.53 | −1.73 | **0.03** / 0.20 | −1.70 | **0.06** / 0.16 |
| tabular | tagged | Color variegation | −2.82 | −1.19 | −1.87 | 0.94 / **0.68** | −1.04 | 1.78 / **0.15** |
| tabular | tagged | Size | −2.27 | −0.77 | −1.04 | 1.22 / **0.28** | −0.46 | 1.80 / **0.30** |
| tabular | tagged | Lesion-skin contrast | −2.82 | −1.75 | −2.06 | 0.76 / **0.31** | −1.41 | 1.42 / **0.35** |
| image | biopsied | Color variegation | −1.57 | −1.56 | −1.25 | 0.32 / **0.31** | −1.09 | 0.48 / **0.47** |
| image | biopsied | Size | −1.09 | −1.21 | −1.15 | **0.06** / 0.07 | −0.86 | **0.23** / 0.35 |
| image | biopsied | Lesion-skin contrast | −1.66 | −1.53 | −1.12 | 0.55 / **0.42** | −1.22 | 0.44 / **0.31** |
| image | tagged | Color variegation | −1.19 | −1.19 | −1.37 | 0.18 / **0.18** | −1.23 | 0.04 / **0.04** |
| image | tagged | Size | −0.83 | −0.77 | −0.98 | **0.14** / 0.21 | −0.83 | **0.00** / 0.06 |
| image | tagged | Lesion-skin contrast | −1.37 | −1.75 | −1.68 | 0.32 / **0.07** | −1.51 | **0.14** / 0.24 |
| tabular | both | mean absolute error, six cells |  |  |  | 0.67 / **0.32** |  | 0.90 / **0.30** |
| image | both | mean absolute error, six cells |  |  |  | 0.26 / **0.21** |  | **0.22** / 0.25 |

In Table S34, observed shifts are means over the 10 replicates, with the validation set drawn per arm. The first offset column uses the single-seed ĝ_arm and enters the absolute errors. The next column is the sensitivity with a calibrated ĝ_arm. Errors use unrounded values, and bold marks the smaller one.

**TABLE S34. Observed and predicted shift of the learned contrast from the random arm, calibrated learners.**

| Features | Arm | Concept | Observed shift from random arm | Offset | Offset, calibrated ĝ, three seeds | Count benchmark | Absolute error, offset / count benchmark |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| tabular | biopsied | Color variegation | −2.19 | −1.55 | −1.47 | −1.56 | 0.64 / **0.62** |
| tabular | biopsied | Size | −1.32 | −0.63 | −0.66 | −1.21 | 0.69 / **0.11** |
| tabular | biopsied | Lesion-skin contrast | −2.04 | −1.76 | −1.59 | −1.53 | **0.28** / 0.51 |
| tabular | biopsied | Asymmetry | +1.60 | +0.99 | +0.93 | +1.17 | 0.61 / **0.43** |
| tabular | biopsied | Border irregularity | +1.60 | +1.13 | +1.07 | +1.15 | 0.46 / **0.45** |
| tabular | tagged | Color variegation | −2.07 | −2.82 | −2.70 | −1.19 | **0.75** / 0.88 |
| tabular | tagged | Size | −1.02 | −2.27 | −2.15 | −0.77 | 1.25 / **0.25** |
| tabular | tagged | Lesion-skin contrast | −2.56 | −2.82 | −2.78 | −1.75 | **0.26** / 0.81 |
| tabular | tagged | Asymmetry | +2.12 | +1.98 | +1.95 | +1.29 | **0.14** / 0.83 |
| tabular | tagged | Border irregularity | +2.23 | +1.79 | +1.79 | +1.39 | **0.45** / 0.85 |
| image | biopsied | Color variegation | −1.01 | −1.57 | −1.00 | −1.56 | 0.56 / **0.55** |
| image | biopsied | Size | −0.90 | −1.09 | −0.69 | −1.21 | **0.20** / 0.32 |
| image | biopsied | Lesion-skin contrast | −0.88 | −1.66 | −1.03 | −1.53 | 0.78 / **0.65** |
| image | biopsied | Asymmetry | +0.66 | +1.44 | +0.87 | +1.17 | 0.77 / **0.51** |
| image | biopsied | Border irregularity | +0.51 | +1.35 | +0.80 | +1.15 | 0.84 / **0.64** |
| image | tagged | Color variegation | −1.20 | −1.19 | −0.98 | −1.19 | 0.01 / **0.00** |
| image | tagged | Size | −0.84 | −0.83 | −0.69 | −0.77 | **0.01** / 0.07 |
| image | tagged | Lesion-skin contrast | −1.40 | −1.37 | −1.13 | −1.75 | **0.03** / 0.35 |
| image | tagged | Asymmetry | +1.24 | +1.14 | +0.94 | +1.29 | 0.10 / **0.05** |
| image | tagged | Border irregularity | +1.20 | +1.09 | +0.91 | +1.39 | **0.11** / 0.19 |

**Controlled selection dose.** Script `vr46_dose_fixed_val.py` gives the primary version. For each of the three primary concepts and both frozen-feature families, 20 replicates drew 178 recorded-positive training lesions and a replicate-specific validation set. The validation set held 74 recorded positives, 80 percent of those in the validation split, and uniformly drawn recorded negatives: 111 with 320 expected training negatives, 347 with 1,000 and 1,041 with 3,000. Both draws were shared by all doses of the replicate and were not selected by η. Each recorded-negative training lesion *i* received one uniform variable *u*_i per replicate. It entered training at dose η when *u*_i < ρ_η,i = min{1, κ_η exp(η*z*_k,i)}, for η ∈ {−1, −0.5, 0, 0.5, 1}, with κ_η set so that 320 are expected. These common random numbers couple the draws at different doses. Realized counts per fit ranged from 282 to 360 at 320 expected, from 933 to 1,068 at 1,000 and from 2,911 to 3,120 at 3,000. The optimizer seed was also shared, so a replicate fixes ω of Section III-B and the five fits are paired potential outcomes. Color variegation was repeated with 1,000 and 3,000 expected recorded negatives. These configurations also change the number of validation negatives and, at 3,000, the batch size, so they do not vary training size alone. Early stopping used the cross-entropy on the replicate-specific validation set, with patience 5 and at most 30 epochs, and the batch rule of Section S5 gave batches of 64 lesions with 320 and 1,000 expected negatives and of 154 to 164 with 3,000. The outcome is the raw logit contrast. Platt calibration on this validation set, sampled by class and shared by all doses, would not follow the training distribution selected at each dose in Proposition 1. At η = 1, and at no other dose, its fitted slope was negative in 29 of 200 fits, which reverses the sign of a calibrated contrast. We report calibrated contrasts for completeness only. The prediction for the tabular learner is minus the stratum contrast of log ρ_η(*z*_k) on the test population, including the cap, which is the exact Bayes-optimal shift of the training distribution. For the image learner the prediction is the first-order input-aware form of Section S1. The mean contrast of the selected concept decreased at each step between the five doses in all six combinations, and single replicates did so in 50 to 90 percent of cases. For the image learner, each replicate fits one ridge regression, with penalty 10, of *z*_k on the image features. Its data are the recorded-negative training lesions of training patients resampled with replacement from the whole training split, before any selection by η, subsampled to at most 60,000 lesions. This draw enters no learner, and the same ridge serves all five doses of the replicate. The predicted slope of a replicate is minus the stratum contrast of the ridge prediction on the test population. For the tabular learner it is the least-squares slope over η of the exact shift. The predicted slope of Tables S35 and S36, the denominator of the ratio of observed to predicted slope and the slope of the dashed line in Fig. 2(a) are its mean over the 20 replicates. The observed slope is the least-squares slope of the raw contrast over the five doses, averaged over the replicates, and the ratio bootstrap resamples the replicates. The dashed line passes through the mean observed contrast at η = 0. The estimate τ̂_k(1, −1) is the mean over replicates of the paired difference Δ_k(1, ω) − Δ_k(−1, ω), with a percentile bootstrap over the 20 replicates, 10,000 resamples; ratio intervals use 2,000. These intervals are conditional on the realized cohort, patient split and test population and summarize the paired pipeline randomness across replicates, including the validation-set draw used for early stopping. Table S35 reports all cells, and Table S36 compares observed and predicted slopes for all five concepts.

In Table S35, the replicate-specific validation set is shared across doses, and replicates are paired. The rule fixes the expected number of recorded negatives, 320, 1,000 or 3,000; with 320 the realized counts were 282 to 360, so training sets held 460 to 538 lesions against 622 for M2, and τ includes this variation. Slopes and τ̂(1, −1) are for the raw logit contrast of the selected concept. Ranges are 2.5 and 97.5 percentiles over replicates, and bracketed intervals are bootstrap intervals over the 20 replicates. The prediction is the Bayes-optimal training-distribution shift, exact for tabular features and to first order for image features. Raw finite-network logits need not equal the Bayes-optimal log-odds of the selected training distribution, so the observed-over-predicted ratio is descriptive. It does not test the magnitude predicted by Proposition 1. It is also conditional on the validation design: one set per replicate, shared by all doses, with uniformly drawn recorded negatives. The dose design did not vary the validation source. "Replicates changing sign" counts replicates ω with Δ_k(−1, ω) > 0 and Δ_k(+1, ω) < 0 on the raw logit scale, both doses coming from the same replicate. For size with image features at 320 expected recorded negatives, Δ_k ranged from +0.57 to +1.64 at η = −1 and from −0.20 to −0.02 at η = +1, so every replicate changed sign although the mean at η = +1 was −0.09.

**TABLE S35. Selection dose on training lesions only.**

| Features, selected concept | Expected recorded negatives | Mean raw Δ at η = −1 / −0.5 / 0 / +0.5 / +1 | Observed slope [range] | Predicted slope | Observed over predicted [95% interval] | τ̂(1, −1) [95% interval] | Replicates changing sign | Calibrated τ̂(1, −1) |
| --- | ---: | --- | --- | ---: | --- | --- | ---: | ---: |
| tabular, color variegation | 320 | +2.79 / +2.12 / +1.19 / +0.03 / −1.32 | −2.06 [−2.39, −1.43] | −2.09 | 0.99 [0.94, 1.04] | −4.10 [−4.35, −3.83] | 20 of 20 | −2.86 |
| tabular, color variegation | 1,000 | +2.97 / +2.14 / +1.06 / +0.30 / −0.98 | −1.94 [−2.25, −1.62] | −2.09 | 0.93 [0.89, 0.97] | −3.95 [−4.17, −3.72] | 20 of 20 | −2.50 |
| tabular, color variegation | 3,000 | +2.97 / +1.90 / +1.15 / +0.33 / −0.72 | −1.79 [−2.14, −1.41] | −2.09 | 0.86 [0.81, 0.90] | −3.69 [−3.90, −3.47] | 19 of 20 | −2.27 |
| tabular, size | 320 | +2.25 / +1.93 / +1.07 / +0.21 / −0.34 | −1.38 [−1.80, −0.94] | −1.38 | 1.00 [0.92, 1.08] | −2.59 [−2.78, −2.40] | 20 of 20 | −1.40 |
| tabular, lesion-skin contrast | 320 | +2.74 / +1.58 / +0.66 / −0.66 / −1.99 | −2.34 [−2.80, −1.98] | −2.05 | 1.14 [1.09, 1.20] | −4.72 [−4.99, −4.47] | 20 of 20 | −3.33 |
| image, color variegation | 320 | +1.49 / +1.12 / +0.64 / −0.03 / −0.76 | −1.13 [−1.33, −0.93] | −1.03 | 1.10 [1.05, 1.15] | −2.26 [−2.37, −2.14] | 20 of 20 | −1.81 |
| image, color variegation | 1,000 | +1.32 / +0.87 / +0.48 / +0.08 / −0.29 | −0.80 [−1.15, −0.54] | −1.03 | 0.78 [0.71, 0.85] | −1.60 [−1.78, −1.44] | 18 of 20 | −1.26 |
| image, color variegation | 3,000 | +1.81 / +1.32 / +0.93 / +0.25 / +0.03 | −0.93 [−1.38, −0.38] | −1.03 | 0.91 [0.78, 1.03] | −1.79 [−2.05, −1.51] | 8 of 20 | −1.09 |
| image, size | 320 | +1.02 / +0.92 / +0.79 / +0.03 / −0.09 | −0.63 [−0.89, −0.41] | −0.71 | 0.88 [0.79, 0.98] | −1.11 [−1.25, −0.99] | 20 of 20 | −0.90 |
| image, lesion-skin contrast | 320 | +1.57 / +0.98 / +0.19 / −1.01 / −1.47 | −1.61 [−1.86, −1.38] | −1.46 | 1.10 [1.06, 1.15] | −3.04 [−3.17, −2.91] | 20 of 20 | −2.21 |

In Table S36, entries are observed / predicted slopes of raw logit contrasts with 320 expected recorded negatives and the validation set shared across doses within each replicate.

**TABLE S36. Dose slopes of all five concepts under the training-only dose.**

| Features | Selected concept | Color variegation | Size | Lesion-skin contrast | Asymmetry | Border irregularity |
| --- | --- | --- | --- | --- | --- | --- |
| tabular | Color variegation | −2.06 / −2.09 | −1.38 / −1.45 | −1.44 / −1.40 | +0.75 / +0.82 | +0.60 / +0.65 |
| tabular | Size | −1.18 / −1.06 | −1.38 / −1.38 | −0.56 / −0.61 | +0.24 / +0.31 | −0.11 / −0.05 |
| tabular | Lesion-skin contrast | −1.50 / −1.40 | −0.63 / −0.84 | −2.34 / −2.05 | +1.26 / +1.19 | +1.29 / +1.18 |
| image | Color variegation | −1.13 / −1.03 | −0.63 / −0.67 | −1.32 / −1.08 | +0.98 / +0.64 | +0.98 / +0.59 |
| image | Size | −0.44 / −0.54 | −0.63 / −0.71 | −0.25 / −0.42 | +0.11 / +0.27 | −0.07 / +0.10 |
| image | Lesion-skin contrast | −1.25 / −1.11 | −0.67 / −0.65 | −1.61 / −1.46 | +1.24 / +0.93 | +1.27 / +0.93 |

**Effects from the neutral rule.** The effect τ(1, −1) compares two rules that both favor one end of the concept. Script `vr60_stored_checks.py` also computed, from the same paired replicates, the effects of η = 0.5 and η = 1 against η = 0, which draws recorded negatives uniformly (Table S37).

In Table S37, contrasts are raw, intervals are bootstrap intervals of the mean over the 20 paired replicates, and "positive to negative" counts replicates with Δ_k(0, ω) > 0 > Δ_k(η, ω).

**TABLE S37. Effects of the selection dose against the neutral rule η = 0.**

| Features | Selected concept | Expected recorded negatives | Replicates with Δ > 0 at η = 0 | τ̂(0.5, 0) [95% bootstrap interval]; positive to negative | τ̂(1, 0) [95% bootstrap interval]; positive to negative |
| --- | --- | ---: | ---: | --- | --- |
| tabular | Color variegation | 320 | 20 of 20 | −1.16 [−1.31, −1.01]; 10 of 20 | −2.51 [−2.68, −2.34]; 20 of 20 |
| tabular | Color variegation | 1,000 | 20 of 20 | −0.75 [−0.89, −0.61]; 5 of 20 | −2.03 [−2.21, −1.86]; 20 of 20 |
| tabular | Color variegation | 3,000 | 20 of 20 | −0.82 [−0.98, −0.65]; 3 of 20 | −1.87 [−2.01, −1.72]; 19 of 20 |
| tabular | Size | 320 | 20 of 20 | −0.86 [−1.00, −0.71]; 4 of 20 | −1.41 [−1.56, −1.25]; 20 of 20 |
| tabular | Lesion-skin contrast | 320 | 20 of 20 | −1.32 [−1.48, −1.16]; 19 of 20 | −2.64 [−2.87, −2.39]; 20 of 20 |
| image | Color variegation | 320 | 20 of 20 | −0.66 [−0.79, −0.52]; 10 of 20 | −1.40 [−1.53, −1.27]; 20 of 20 |
| image | Color variegation | 1,000 | 17 of 20 | −0.40 [−0.59, −0.22]; 5 of 20 | −0.77 [−0.98, −0.56]; 15 of 20 |
| image | Color variegation | 3,000 | 20 of 20 | −0.68 [−0.99, −0.36]; 6 of 20 | −0.90 [−1.17, −0.65]; 8 of 20 |
| image | Size | 320 | 20 of 20 | −0.76 [−0.86, −0.66]; 10 of 20 | −0.88 [−0.98, −0.78]; 20 of 20 |
| image | Lesion-skin contrast | 320 | 16 of 20 | −1.20 [−1.33, −1.08]; 16 of 20 | −1.67 [−1.82, −1.50]; 16 of 20 |

**Joint training-and-validation dose.** Script `vr32_dose_nuisance.py` ran a second design in which validation negatives were drawn under the same rule as training negatives, without common random numbers. Each learner was Platt-calibrated on its own validation lesions. The dose then acts on training, early stopping and calibration together. This design estimates the effect of a joint selection rule for development data, not the training-selection effect, and its agreement in magnitude with Proposition 1 is only diagnostic. Its calibrated contrast crossed zero in the same six combinations, and script `vr44_dose_estimand.py` gives its paired effects. Table S38 reports it. With 320 expected recorded negatives, the paired effects τ̂_joint(1, −1) on the calibrated contrast of the selected concept ranged from −5.29 to −1.22. Every bootstrap interval over the 20 replicates lay below zero, and the contrast changed sign in at least 18 of 20 replicates. The slopes of the five concepts had the predicted direction in 28 of 30 combinations (`vr44_dose_estimand.json`, `vr32_dose_nuisance.json`). Script `vr26_dose_poisson.py` ran the same joint design with 10 replicates and the ridge prediction only, with the same pattern.

In Table S38, contrasts are calibrated, there are 20 replicates, and ranges are 2.5 and 97.5 percentiles over replicates. For image features, both predictions are first-order forms, with the mean of *z*_k given the image features estimated by ridge regression or by a perceptron regression.

**TABLE S38. Joint training-and-validation dose.**

| Features | Selected concept | Expected recorded negatives | Observed slope [range] | Prediction | Predicted slope [range] | Observed over predicted [95% interval] |
| --- | --- | ---: | --- | --- | --- | --- |
| tabular | Color variegation | 320 | −2.58 [−3.37, −2.01] | Bayes-optimal shift, concept in input | −2.09 [−2.09, −2.09] | 1.24 [1.16, 1.32] |
| tabular | Size | 320 | −1.80 [−2.26, −1.31] | Bayes-optimal shift, concept in input | −1.38 [−1.38, −1.38] | 1.31 [1.21, 1.40] |
| tabular | Lesion-skin contrast | 320 | −2.65 [−3.45, −2.23] | Bayes-optimal shift, concept in input | −2.05 [−2.05, −2.05] | 1.30 [1.23, 1.37] |
| tabular | Color variegation | 1,000 | −2.38 [−2.80, −1.97] | Bayes-optimal shift, concept in input | −2.09 [−2.09, −2.09] | 1.14 [1.09, 1.19] |
| tabular | Color variegation | 3,000 | −2.10 [−2.63, −1.63] | Bayes-optimal shift, concept in input | −2.09 [−2.09, −2.09] | 1.01 [0.95, 1.06] |
| image | Color variegation | 320 | −1.01 [−1.22, −0.85] | ridge conditional mean | −1.03 [−1.04, −1.02] | 0.99 [0.95, 1.03] |
| image | Color variegation | 320 | −1.01 [−1.22, −0.85] | perceptron conditional mean | −1.02 [−1.09, −0.93] | 0.99 [0.94, 1.05] |
| image | Size | 320 | −0.67 [−0.79, −0.54] | ridge conditional mean | −0.71 [−0.72, −0.70] | 0.94 [0.89, 0.98] |
| image | Size | 320 | −0.67 [−0.79, −0.54] | perceptron conditional mean | −0.68 [−0.72, −0.62] | 0.97 [0.92, 1.02] |
| image | Lesion-skin contrast | 320 | −1.41 [−1.63, −1.10] | ridge conditional mean | −1.46 [−1.48, −1.44] | 0.97 [0.91, 1.02] |
| image | Lesion-skin contrast | 320 | −1.41 [−1.63, −1.10] | perceptron conditional mean | −1.51 [−1.57, −1.45] | 0.93 [0.88, 0.98] |
| image | Color variegation | 1,000 | −0.71 [−1.10, −0.52] | ridge conditional mean | −1.03 [−1.04, −1.01] | 0.70 [0.64, 0.78] |
| image | Color variegation | 1,000 | −0.71 [−1.10, −0.52] | perceptron conditional mean | −1.01 [−1.05, −0.96] | 0.70 [0.64, 0.78] |
| image | Color variegation | 3,000 | −0.73 [−1.06, −0.35] | ridge conditional mean | −1.03 [−1.04, −1.01] | 0.72 [0.63, 0.80] |
| image | Color variegation | 3,000 | −0.73 [−1.06, −0.35] | perceptron conditional mean | −1.04 [−1.10, −1.00] | 0.70 [0.61, 0.79] |

**Sampling without replacement.** Script `vr21_dose_calibrated.py` ran a joint design with exactly 320 recorded negatives drawn without replacement by the Gumbel top-*k* construction, for η up to 3. Its inclusion probabilities are not proportional to *w* (Section S1). Script `vr26_dose_poisson.py` computed Table S39, which compares the nominal and actual expected number of upper-tertile lesions, checked by 300 Monte Carlo draws, and the predicted change in the contrast. For size, a few lesions with extreme area would have nominal probabilities above one, so the composition of the sample differs from the nominal one at η = 0.5. The predicted contrast changes by less than one percent in every case, because it averages the log inclusion probability of this design over the test population. Table S40 gives the results of this design, which also drew validation lesions by the same rule and agrees with Table S38. Table S41 gives the effective sample size of its selection weights, which fell steeply for η > 1.

**TABLE S39. Inclusion probabilities under sampling without replacement, recorded-negative training pool of 241,263 lesions, 320 draws.**

| Concept | η | Expected upper-tertile draws, nominal / actual / Monte Carlo | Predicted contrast change, nominal / actual |
| --- | ---: | --- | --- |
| Color variegation | −1.0 | 31.8 / 31.9 / 31.9 | +2.086 / +2.085 |
| Color variegation | +0.5 | 180.3 / 180.2 / 180.4 | −1.043 / −1.042 |
| Color variegation | +1.0 | 253.2 / 253.0 / 252.7 | −2.086 / −2.085 |
| Size | −1.0 | 58.3 / 58.3 / 58.0 | +1.384 / +1.384 |
| Size | +0.5 | 318.1 / 226.8 / 225.8 | −0.692 / −0.690 |
| Size | +1.0 | 320.0 / 317.2 / 317.0 | −1.384 / −1.374 |
| Lesion-skin contrast | −1.0 | 33.0 / 33.1 / 33.6 | +2.049 / +2.048 |
| Lesion-skin contrast | +0.5 | 186.4 / 186.3 / 186.7 | −1.024 / −1.024 |
| Lesion-skin contrast | +1.0 | 268.9 / 267.7 / 268.2 | −2.049 / −2.047 |

In Table S40, ranges are 2.5 and 97.5 percentiles over 10 replicates. The crossing is the dose at which the mean calibrated contrast changes sign, by linear interpolation between the tested doses. Its prediction is the mean contrast at η = 0 divided by minus the predicted slope.

**TABLE S40. Selection dose under sampling without replacement.**

| Features | Selected concept | Calibrated slope, η in [−1, 1] [replicate range] | Raw slope | Predicted from input | Predicted if z_k observed | Crossing, observed / predicted | Concepts moving as predicted |
| --- | --- | --- | ---: | ---: | ---: | --- | ---: |
| tabular | Color variegation | −2.58 [−3.19, −2.28] | −2.83 | −2.09 | −2.09 | 0.47 / 0.63 | 5 of 5 |
| tabular | Size | −1.90 [−2.19, −1.63] | −1.95 | −1.38 | −1.38 | 0.59 / 0.73 | 4 of 5 |
| tabular | Lesion-skin contrast | −2.51 [−3.03, −1.95] | −2.78 | −2.05 | −2.05 | 0.07 / 0.06 | 5 of 5 |
| image | Color variegation | −1.03 [−1.22, −0.90] | −1.15 | −1.03 | −2.09 | 0.43 / 0.52 | 5 of 5 |
| image | Size | −0.67 [−0.75, −0.57] | −0.74 | −0.71 | −1.38 | 0.51 / 0.87 | 3 of 5 |
| image | Lesion-skin contrast | −1.46 [−1.75, −1.26] | −1.74 | −1.46 | −2.05 | 0.07 / 0.08 | 5 of 5 |

In Table S41, the effective sample size is Kish's (Kish, 1965), as a share of the 241,263 recorded-negative training lesions. Shares are the selection weight falling in the lower and upper tertiles.

**TABLE S41. Support of the selection dose for color variegation.**

| η | Effective sample size, share of pool | Share of selection weight in lower tertile | Share in upper tertile |
| ---: | ---: | ---: | ---: |
| −1.0 | 0.605 | 0.621 | 0.100 |
| −0.5 | 0.845 | 0.476 | 0.192 |
| 0.0 | 1.000 | 0.319 | 0.345 |
| 0.5 | 0.681 | 0.170 | 0.563 |
| 1.0 | 0.210 | 0.063 | 0.791 |
| 1.5 | 0.073 | 0.016 | 0.932 |
| 2.0 | 0.040 | 0.003 | 0.983 |
| 3.0 | 0.023 | 0.000 | 0.999 |

**Strength of the designed dose.** Script `vr54_scope_checks.py` computed, on the recorded-negative training pool with 320 expected draws, the ratio of the mean inclusion probability between the upper and the lower outer tertile of the selected concept. Table S42 compares it with the release-level verification ratio *B*_V among recorded negatives. *B*_V lies between the ratios at η = 0.5 and η = 1 for color variegation and lesion-skin contrast, and between η = 0, where the ratio is one, and η = 0.5 for size. For η > 0 the cap min{1, ·} can only lower the ratio relative to the uncapped weights exp(η*z*), because the factor by which it shrinks a lesion's weight does not increase with *z*. Size is strongly right-skewed, so its uncapped ratio is very large, and the cap, which binds for under 0.1 percent of the pool, reduces it to the values shown. At η = 1, 213 of the 320 expected recorded negatives for size enter with probability one, so this dose concentrates on the right tail of size. This compares one aggregate of each rule. The designed rule depends on one concept, whereas verification in the release also varies with other features, so the two rules select different lesions within a tertile. The contrast was not measured at a dose whose ratio equals *B*_V.

In Table S42, inclusion ratios use the Poisson design of the primary dose; the uncapped ratio uses exp(η*z*) on the same pool; *B*_V is the share of biopsied lesions among recorded negatives of the upper over the lower tertile.

**TABLE S42. Tertile inclusion ratio of the designed dose against the release-level verification ratio.**

| Concept | Inclusion ratio, upper / lower tertile, at η = −1 / −0.5 / 0.5 / 1 | Uncapped ratio at η = 0.5 / 1 | Share of the pool at the cap, η = 1 | *B*_V, training pool | *B*_V, whole cohort |
| --- | --- | --- | ---: | ---: | ---: |
| Color variegation | 0.15 / 0.37 / 3.07 / 11.56 | 3.07 / 11.56 | 0.00 percent | 4.77 | 4.96 |
| Size | 0.39 / 0.59 / 5.54 / 334 | 358 / 8.4 × 10⁹ | 0.09 percent | 3.37 | 3.60 |
| Lesion-skin contrast | 0.16 / 0.38 / 3.14 / 14.71 | 3.14 / 14.75 | 0.00 percent | 4.64 | 4.93 |

**Offset and count benchmark as predictions of the dose effects.** The rule of the dose is known, so its two predictions can be compared on the same pairs of doses. The offset prediction is minus the change in the stratum contrast of log ρ_η on the test population, exact with the cap for tabular features and of first order without the cap for image features. The count prediction is minus the change in the log ratio of Table S42. Script `vr63_stored_checks.py` compares both with the paired effects on the raw logit for the steps from −1 to 0, 0 to 0.5 and 0 to 1 (Table S43). Averaged over the three concepts, the offset had the smaller absolute error for every pair of doses in both families. The offset was closer in 12 of the 18 cells. Much of the difference in the averages came from one cell, size from 0 to 1. Without it, the mean absolute error over the other eight cells was 0.29 for the offset and 0.25 for the count benchmark with tabular features, and 0.29 and 0.72 with image features. The count benchmark was closer in the other six: in five of the six for color variegation and lesion-skin contrast with tabular features, where the offset is the exact Bayes shift, and for lesion-skin contrast with image features from 0 to 0.5. Trained networks can thus miss the offset by more than a cruder quantity does. The result was similar on the Platt-calibrated logits of the same fits (`vr68_family_contrast.py`). The offset was closer in all nine cells with image features and in five of nine with tabular ones. Its mean absolute error was 0.25 against 1.39 for the count benchmark with image features, and 0.42 against 1.00 with tabular ones. Without size from 0 to 1, the values were 0.29 and 0.93, and 0.41 and 0.51. The calibrated scale has a defect for size. At η = 1, the Platt slope was negative in 17 of 20 tabular and 12 of 20 image fits, which reverses the sign of a calibrated contrast. This comparison was added after inspection and is descriptive. Errors also reflect approximation, early stopping and the scale of the fitted logits, so they do not test Proposition 1 and cannot be assigned to one cause.

**No estimate with the cap for image features.** A direct estimate of *r*₀(*x̃*) = E[ρ_η(*z*_k) | *x̃*, *Y* = 0] would include the cap and the terms of higher order. Script `vr71_offset_cap_check.py` checked one such estimator on the tabular input, where *r*₀ = ρ_η(*z*_k) is known. It fitted a fractional logit of ρ_η on the 47 features among the 241,263 recorded negatives of the training split. The ridge penalty was chosen by the quasi-deviance on the 80,857 recorded negatives of the validation split. In the seven cells with at most one capped lesion, the stratum contrast of the log fitted probability over the test lesions was within 0.005 of the exact one. For size at η = 0.5 and η = 1, where 46 and 213 of the 320 expected negatives are capped, it gave 0.59 against 0.69 and 0.80 against 1.38, the exact values. The contrast is a difference of mean logs and is sensitive to small fitted probabilities. We did not examine the cause further. The estimator thus failed where the cap binds, the case it was meant for, even with the concept among its inputs. We therefore report no estimate with the cap for image features. Every statement about the image-feature offset of a dose concerns the first-order prediction. This check was added after inspection.

In Table S43, the 20 paired replicates of Table S35 with 320 expected recorded negatives are used. Intervals are bootstrap intervals of the mean effect. The error is the absolute difference between a prediction and the mean observed effect. The two predictions average over different lesions. With tabular features, the offset is minus the change in the contrast of mean log ρ_η between the outer tertiles of the test lesions: the Bayes shift of the fixed rule under the source law, evaluated on the test lesions. With image features, it is the first-order prediction: minus the dose step times the contrast of the ridge estimate of E[*z*_k | *x̃*, *Y* = 0] over the same test lesions, without the cap and without the terms of higher order in η. The count benchmark uses the mean of ρ_η in the outer tertiles of the recorded-negative training pool and no input.

**TABLE S43. Observed effects of the designed dose against the offset and the count benchmark.**

| Features | Selected concept | Doses | Observed mean effect [95%] | Offset | Count benchmark | Absolute error, offset / count benchmark | Replicates with the offset closer |
| --- | --- | --- | --- | ---: | ---: | --- | ---: |
| tabular | Color variegation | −1 to 0 | −1.59 [−1.90, −1.27] | −2.09 | −1.91 | 0.49 / **0.32** | 9 of 20 |
| tabular | Color variegation | 0 to 0.5 | −1.16 [−1.31, −1.01] | −1.04 | −1.12 | 0.12 / **0.04** | 8 of 20 |
| tabular | Color variegation | 0 to 1 | −2.51 [−2.68, −2.34] | −2.09 | −2.45 | 0.42 / **0.06** | 4 of 20 |
| tabular | Size | −1 to 0 | −1.19 [−1.43, −0.97] | −1.38 | −0.94 | **0.20** / 0.25 | 11 of 20 |
| tabular | Size | 0 to 0.5 | −0.86 [−1.00, −0.71] | −0.69 | −1.71 | **0.17** / 0.86 | 17 of 20 |
| tabular | Size | 0 to 1 | −1.41 [−1.56, −1.25] | −1.38 | −5.81 | **0.03** / 4.40 | 20 of 20 |
| tabular | Lesion-skin contrast | −1 to 0 | −2.08 [−2.31, −1.84] | −2.05 | −1.83 | **0.03** / 0.25 | 11 of 20 |
| tabular | Lesion-skin contrast | 0 to 0.5 | −1.32 [−1.48, −1.16] | −1.02 | −1.14 | 0.30 / **0.18** | 5 of 20 |
| tabular | Lesion-skin contrast | 0 to 1 | −2.64 [−2.87, −2.39] | −2.05 | −2.69 | 0.59 / **0.05** | 4 of 20 |
| tabular | mean over the three concepts | −1 to 0 |  |  |  | 0.24 / 0.27 |  |
| tabular | mean over the three concepts | 0 to 0.5 |  |  |  | 0.19 / 0.36 |  |
| tabular | mean over the three concepts | 0 to 1 |  |  |  | 0.35 / 1.50 |  |
| image | Color variegation | −1 to 0 | −0.86 [−0.97, −0.74] | −1.03 | −1.91 | **0.17** / 1.05 | 20 of 20 |
| image | Color variegation | 0 to 0.5 | −0.66 [−0.79, −0.52] | −0.51 | −1.12 | **0.15** / 0.46 | 14 of 20 |
| image | Color variegation | 0 to 1 | −1.40 [−1.53, −1.27] | −1.03 | −2.45 | **0.37** / 1.05 | 17 of 20 |
| image | Size | −1 to 0 | −0.23 [−0.33, −0.13] | −0.71 | −0.94 | **0.48** / 0.71 | 20 of 20 |
| image | Size | 0 to 0.5 | −0.76 [−0.86, −0.66] | −0.35 | −1.71 | **0.41** / 0.95 | 18 of 20 |
| image | Size | 0 to 1 | −0.88 [−0.98, −0.78] | −0.71 | −5.81 | **0.17** / 4.93 | 20 of 20 |
| image | Lesion-skin contrast | −1 to 0 | −1.38 [−1.50, −1.24] | −1.46 | −1.83 | **0.09** / 0.45 | 17 of 20 |
| image | Lesion-skin contrast | 0 to 0.5 | −1.20 [−1.33, −1.08] | −0.73 | −1.14 | 0.47 / **0.06** | 3 of 20 |
| image | Lesion-skin contrast | 0 to 1 | −1.67 [−1.82, −1.50] | −1.46 | −2.69 | **0.20** / 1.02 | 18 of 20 |
| image | mean over the three concepts | −1 to 0 |  |  |  | 0.25 / 0.74 |  |
| image | mean over the three concepts | 0 to 0.5 |  |  |  | 0.34 / 0.49 |  |
| image | mean over the three concepts | 0 to 1 |  |  |  | 0.25 / 2.33 |  |

**Order of averaging and choice of lesions.** Script `vr64_stored_checks.py` computed both orders of averaging from the known rule on both groups of lesions (Table S44). The choice of lesions moved a prediction by at most 0.27. The order of averaging moved it by 4.51 on the training pool and 4.70 on the test lesions for size from 0 to 1, and by at most 1.20 in the other cells. For this dose, the order of averaging thus explains most of the difference between the two predictions computed from the known rule, and the choice of lesions a small part. Script `vr65_stored_checks.py` gives *J*_t by tertile. At η = 1 for size, it was 4.71 in the upper tertile on the test lesions and 4.52 on the training pool, and below 0.01 in the lower tertile on both. At η = 0 the rule is constant and *J*_t = 0. For image features, a third difference enters. The offset replaces *z*_k by its ridge estimate from the input, which gave −0.71 instead of −1.38 in this cell. These numbers compare predictions. They do not explain why a trained network is closer to one of them.

In Table S44, entries are minus the change of the stated contrast between two doses, from ρ_η with the cap and 320 expected draws. No learner is involved. The first column equals the tabular offset of Table S43, and the last equals its count benchmark.

**TABLE S44. Predictions from the known rule by order of averaging and group of lesions.**

| Selected concept | Doses | Mean of the log, test lesions | Mean of the log, training pool | Log of the mean, test lesions | Log of the mean, training pool |
| --- | --- | ---: | ---: | ---: | ---: |
| Color variegation | −1 to 0 | −2.09 | −2.08 | −1.92 | −1.91 |
| Color variegation | 0 to 0.5 | −1.04 | −1.04 | −1.12 | −1.12 |
| Color variegation | 0 to 1 | −2.09 | −2.08 | −2.44 | −2.45 |
| Size | −1 to 0 | −1.38 | −1.30 | −0.97 | −0.94 |
| Size | 0 to 0.5 | −0.69 | −0.65 | −1.89 | −1.71 |
| Size | 0 to 1 | −1.38 | −1.30 | −6.08 | −5.81 |
| Lesion-skin contrast | −1 to 0 | −2.05 | −2.06 | −1.83 | −1.83 |
| Lesion-skin contrast | 0 to 0.5 | −1.02 | −1.03 | −1.13 | −1.14 |
| Lesion-skin contrast | 0 to 1 | −2.05 | −2.06 | −2.63 | −2.69 |

**Sign of the designed contrast.** Table S43 compares shifts. A reversal concerns the sign of a contrast. Script `vr69_stored_checks.py` therefore added each predicted shift to the observed mean contrast at η = 0 and compared the sign of the sum with that of the observed mean contrast at the other dose of the pair (Table S45). Each prediction gave the sign of the observed mean in 16 of the 18 cells. The mean contrast changed sign from η = 0 in 9 cells. The offset predicted 7 of these changes and none that did not occur. Its two misses were color variegation at η = 0.5 and size at η = 1 with image features, where the observed mean contrasts were −0.03 and −0.09. The count benchmark predicted all 9 changes and 2 that did not occur, both for size at η = 0.5, where the observed mean contrasts were +0.21 and +0.03. The offset thus erred toward no change and the count benchmark toward a change. In all four misses the observed mean contrast lay within 0.21 of zero. A mean near zero does not have a settled sign. In three cells the 95 percent interval of the mean contained zero and 10 of the 20 fits were negative: color variegation at η = 0.5 with both inputs and size at η = 0.5 with image features. One miss of each prediction fell in these cells. In the other 15 cells each prediction gave the sign in 14. There the offset missed size at η = 1 with image features, where 20 of 20 fits were negative, and the count benchmark missed size at η = 0.5 with tabular features, where 4 of 20 were. The sign of the mean and the paired sign-change frequency of Table S37 are different summaries. The intervals and the counts of fits come from `vr70_stored_checks.py`. The anchor is an observed mean and the cells share their fits, so the 18 cells are dependent. This is a within-cohort diagnostic, added after inspection, and not a test of either prediction. With image features, the offset is the first-order prediction: it ignores the cap, drops the terms beyond first order in η and carries the error of the ridge fit (Section S1).

In Table S45, mean contrasts are raw logit contrasts of the selected concept over the 20 paired replicates with 320 expected negatives, and each prediction adds a shift of Table S43 to the mean contrast at η = 0. Intervals are 2.5 and 97.5 percent quantiles of the mean over 10,000 resamples of the 20 replicates. With image features, the offset column is the first-order prediction, not the exact Bayes shift.

**TABLE S45. Sign of the mean contrast at a designed dose, predicted from the contrast at the neutral dose.**

| Selected concept, features | Dose η | Mean contrast at η = 0 | Mean contrast at η [95% interval] | Fits negative at η, of 20 | Predicted, offset | Predicted, count benchmark | Sign of the mean predicted: offset / count benchmark |
| --- | ---: | ---: | --- | ---: | ---: | ---: | --- |
| Color variegation, tabular | −1 | +1.19 | +2.79 [2.52, 3.06] | 0 | +3.28 | +3.10 | yes / yes |
| Color variegation, tabular | 0.5 | +1.19 | +0.03 [−0.09, 0.15] | 10 | +0.15 | +0.07 | yes / yes |
| Color variegation, tabular | 1 | +1.19 | −1.32 [−1.45, −1.19] | 20 | −0.89 | −1.25 | yes / yes |
| Size, tabular | −1 | +1.07 | +2.25 [2.07, 2.44] | 0 | +2.45 | +2.01 | yes / yes |
| Size, tabular | 0.5 | +1.07 | +0.21 [0.06, 0.35] | 4 | +0.37 | −0.65 | yes / no |
| Size, tabular | 1 | +1.07 | −0.34 [−0.37, −0.31] | 20 | −0.31 | −4.74 | yes / yes |
| Lesion-skin contrast, tabular | −1 | +0.66 | +2.74 [2.55, 2.94] | 0 | +2.71 | +2.49 | yes / yes |
| Lesion-skin contrast, tabular | 0.5 | +0.66 | −0.66 [−0.83, −0.49] | 19 | −0.37 | −0.49 | yes / yes |
| Lesion-skin contrast, tabular | 1 | +0.66 | −1.99 [−2.18, −1.77] | 20 | −1.39 | −2.03 | yes / yes |
| Color variegation, image | −1 | +0.64 | +1.49 [1.39, 1.59] | 0 | +1.66 | +2.55 | yes / yes |
| Color variegation, image | 0.5 | +0.64 | −0.03 [−0.14, 0.09] | 10 | +0.12 | −0.49 | no / yes |
| Color variegation, image | 1 | +0.64 | −0.76 [−0.84, −0.69] | 20 | −0.39 | −1.81 | yes / yes |
| Size, image | −1 | +0.79 | +1.02 [0.90, 1.16] | 0 | +1.50 | +1.73 | yes / yes |
| Size, image | 0.5 | +0.79 | +0.03 [−0.02, 0.08] | 10 | +0.44 | −0.92 | yes / no |
| Size, image | 1 | +0.79 | −0.09 [−0.11, −0.07] | 20 | +0.08 | −5.02 | no / yes |
| Lesion-skin contrast, image | −1 | +0.19 | +1.57 [1.51, 1.63] | 0 | +1.65 | +2.02 | yes / yes |
| Lesion-skin contrast, image | 0.5 | +0.19 | −1.01 [−1.15, −0.87] | 20 | −0.54 | −0.95 | yes / yes |
| Lesion-skin contrast, image | 1 | +0.19 | −1.47 [−1.59, −1.35] | 20 | −1.27 | −2.50 | yes / yes |
| cells with the sign of the mean predicted, of 18 |  |  |  |  | 16 | 16 |  |
| the same among the 15 cells whose interval excludes zero |  |  |  |  | 14 | 14 |  |
| changes of sign from η = 0 predicted, of 9 observed |  |  |  |  | 7 | 9 |  |
| changes of sign predicted but not observed, of 9 cells without one |  |  |  |  | 0 | 2 |  |

**Proposition 1 at the lesion level.** Script `vr22_pointwise_bridge.py` ran 200 joint bootstrap replicates for each frozen-feature family. Each replicate resampled training patients and trained M0, M2 and a propensity model ĝ with the same perceptron and input. Each model was Platt-calibrated on validation lesions from its own population: all validation lesions for M0, verified ones for M2, and recorded negatives for ĝ, with *S* as the label. Each raw probability was first clipped to [10⁻⁷, 1 − 10⁻⁷] before the logit. Log ĝ is the log of the calibrated probability, so it is finite at every test lesion even where *g* may be zero, and its agreement with the observed gap on the full test population is a plug-in diagnostic under this rule. After resampling test patients, the lesion-level gap between the calibrated logits of M0 and M2 was regressed on log ĝ. Proposition 1 gives slope one for the gap of the unclipped Bayes logits on log *g*. It fixes no slope for the gap of two separately Platt-calibrated logits. With Platt slopes *a*₀ and *a*₂ and raw logits ℓ₀ and ℓ₂, that gap is *a*₂ log *g* + (*a*₀ − *a*₂)ℓ₀ plus a constant even where ℓ₀ − ℓ₂ = log *g*. The slopes below are association diagnostics. The concept-level observed gap was compared with the stratum contrast of log ĝ. Table S46 reports medians and 95 percent percentile intervals over replicates.

In Table S46, each replicate resamples training and test patients and refits M0, M2 and ĝ with one seed; the validation set is fixed.

**TABLE S46. Observed and predicted learner gap Δ_M0 − Δ_M2, calibrated learners, 200 joint resamples.**

| Features | Concept | Observed gap [95% interval] | Predicted gap [95% interval] | Same sign in resamples |
| --- | --- | --- | --- | ---: |
| tabular | Color variegation | +1.83 [1.01, 2.53] | +1.43 [0.92, 1.97] | 1.000 |
| tabular | Size | +0.90 [0.33, 1.46] | +0.73 [0.23, 1.16] | 0.995 |
| tabular | Lesion-skin contrast | +1.84 [0.92, 2.72] | +1.55 [1.03, 2.08] | 1.000 |
| tabular | Asymmetry | −1.56 [−2.54, −0.75] | −0.96 [−1.70, −0.42] | 0.995 |
| tabular | Border irregularity | −1.64 [−2.66, −0.77] | −1.03 [−1.79, −0.41] | 1.000 |
| tabular | lesion-level slope, median R² | 0.89 [0.67, 1.09] | R² 0.53 | |
| image | Color variegation | +0.92 [0.57, 1.31] | +1.05 [0.73, 1.29] | 1.000 |
| image | Size | +0.72 [0.48, 0.97] | +0.72 [0.53, 0.89] | 1.000 |
| image | Lesion-skin contrast | +0.89 [0.43, 1.40] | +1.14 [0.76, 1.40] | 1.000 |
| image | Asymmetry | −0.71 [−1.19, −0.34] | −0.92 [−1.16, −0.63] | 1.000 |
| image | Border irregularity | −0.60 [−1.12, −0.18] | −0.85 [−1.09, −0.57] | 0.995 |
| image | lesion-level slope, median R² | 0.86 [0.66, 1.08] | R² 0.71 | |

These gaps are calibrated and come from one-seed resamples, so they are not on the scale of the raw gaps of Table 1. In the three original fits, Platt calibration left the gaps with tabular features nearly unchanged. With image features it reduced them from +2.30 to +1.17 for color variegation; +1.89 to +0.90 for size; +2.09 to +1.17 for lesion-skin contrast. The median calibrated gap of color variegation over the resamples was +0.92, so the change to one-seed joint resamples accounts for the smaller remaining part.

**A count benchmark for the sign.** Script `vr60_stored_checks.py` asks whether the input-specific Ĝ_k carries information beyond a count. In each of the same 200 replicates it computes the log ratio of verification shares among recorded negatives between the upper and lower tertiles, on the resampled training lesions. Both quantities are compared with the observed calibrated gap on the resampled test patients. They are different objects: the count benchmark is the marginal log *B*_V, and Ĝ_k averages log ĝ over the evaluation population. In Table S47, each has the observed sign in at least 199 of 200 resamples in every cell. The error of a concept is the absolute difference between the prediction and the observed gap on the calibrated scale, averaged over the 200 resamples, none of which was missing. The last row of each family averages the five concepts with equal weight. Ĝ_k counts as closer in a resample when its error averaged over the five concepts is the smaller one. With image features this mean error was 0.21 for Ĝ_k against 0.55, and Ĝ_k was closer in 194 resamples. With tabular features it was 0.51 against 0.44, and Ĝ_k was closer in 76. These errors describe one-seed calibrated learners and cannot be combined with the raw three-seed contrasts of Table 1.

**TABLE S47. Sign and magnitude of the gap from the predicted offset and from counts, 200 joint resamples.**

| Features | Concept | Observed gap, median | Ĝ_k, median | Count benchmark, median | Resamples with the observed sign: Ĝ_k / count benchmark | Mean absolute error: Ĝ_k / count benchmark |
| --- | --- | ---: | ---: | ---: | --- | --- |
| tabular | Color variegation | +1.83 | +1.43 | +1.57 | 200 / 200 of 200 | 0.45 / 0.36 |
| tabular | Size | +0.90 | +0.73 | +1.23 | 199 / 200 of 200 | 0.30 / 0.37 |
| tabular | Lesion-skin contrast | +1.84 | +1.55 | +1.53 | 200 / 200 of 200 | 0.43 / 0.42 |
| tabular | Asymmetry | −1.56 | −0.96 | −1.16 | 199 / 199 of 200 | 0.68 / 0.49 |
| tabular | Border irregularity | −1.64 | −1.03 | −1.15 | 200 / 200 of 200 | 0.68 / 0.57 |
| tabular | mean over the five concepts and the 200 resamples |  |  |  |  | 0.51 / 0.44; Ĝ_k closer in 76 of 200 |
| image | Color variegation | +0.92 | +1.05 | +1.57 | 200 / 200 of 200 | 0.18 / 0.65 |
| image | Size | +0.72 | +0.72 | +1.23 | 200 / 200 of 200 | 0.11 / 0.51 |
| image | Lesion-skin contrast | +0.89 | +1.14 | +1.53 | 200 / 200 of 200 | 0.27 / 0.64 |
| image | Asymmetry | −0.71 | −0.92 | −1.16 | 200 / 200 of 200 | 0.23 / 0.44 |
| image | Border irregularity | −0.60 | −0.85 | −1.15 | 199 / 199 of 200 | 0.25 / 0.51 |
| image | mean over the five concepts and the 200 resamples |  |  |  |  | 0.21 / 0.55; Ĝ_k closer in 194 of 200 |

**Output scale of the observed gap.** The errors of Table S47 are on calibrated logits. Script `vr71_stored_checks.py` repeated the comparison on the raw logits of the same fits. Raw contrasts are stored for the first 50 of the 200 joint resamples of each family, the ones that `vr55_checks.py` ran again with the same seeds. The raw logit is the logit of the clipped probability before Platt scaling. M0 and M2 are calibrated separately, each on its own validation lesions. With Platt slopes *a*₀ and *a*₂, the calibrated gap of a concept is *a*₂ times the raw gap plus (*a*₀ − *a*₂) times the raw M0 contrast, so it is not a rescaled raw gap. The median Platt slopes of M0, M2 and ĝ were 0.93, 1.02 and 0.76 with tabular features and 0.39, 0.54 and 0.38 with image features. With image features, the mean error over the five concepts was 0.83 for Ĝ_k against 0.51 for log *B*_V on the raw logit, and 0.20 against 0.53 on the calibrated logit. Ĝ_k was the closer one in 35 of 250 pairs of concept and resample on the raw logit and in 245 on the calibrated one. With tabular features the errors were 0.49 against 0.44 and 0.48 against 0.44, and Ĝ_k was closer in 100 and 106 pairs. With image features, the order of the two predictions thus turned with the output scale. Proposition 1 concerns unclipped Bayes-optimal logits, and neither scale is that object. With image features the raw logits of the fitted networks are too extreme, as their Platt slopes show, and clipping can also move a raw gap. Separate Platt scaling does not preserve a difference of logits. The errors of 0.21 and 0.55 with image features therefore describe the calibrated pipeline and are not evidence about the identity. This comparison was added after inspection.

In Table S48, gaps are medians over the 50 resamples, and errors are mean absolute differences between a prediction and the gap of the same resample. Ĝ_k and log *B*_V are the same on both scales.

**TABLE S48. Observed M0–M2 gap on the raw and on the calibrated logit, with the errors of the two predictions, 50 joint resamples.**

| Features | Concept | Raw gap | Calibrated gap | Ĝ_k | log *B*_V | Error on the raw logit: Ĝ_k / log *B*_V | Error on the calibrated logit: Ĝ_k / log *B*_V |
| --- | --- | ---: | ---: | ---: | ---: | --- | --- |
| tabular | Color variegation | +1.76 | +1.81 | +1.40 | +1.58 | 0.44 / 0.36 | 0.40 / 0.34 |
| tabular | Size | +0.94 | +0.90 | +0.69 | +1.27 | 0.30 / 0.36 | 0.27 / 0.40 |
| tabular | Lesion-skin contrast | +1.79 | +1.76 | +1.55 | +1.53 | 0.39 / 0.42 | 0.39 / 0.40 |
| tabular | Asymmetry | −1.56 | −1.58 | −1.03 | −1.16 | 0.66 / 0.48 | 0.67 / 0.49 |
| tabular | Border irregularity | −1.57 | −1.69 | −1.11 | −1.14 | 0.67 / 0.56 | 0.67 / 0.58 |
| tabular | all five concepts |  |  |  |  | 0.49 / 0.44 | 0.48 / 0.44 |
| image | Color variegation | +2.05 | +0.94 | +1.03 | +1.58 | 1.11 / 0.57 | 0.18 / 0.65 |
| image | Size | +1.78 | +0.74 | +0.72 | +1.27 | 1.03 / 0.52 | 0.11 / 0.51 |
| image | Lesion-skin contrast | +1.85 | +0.91 | +1.10 | +1.53 | 0.87 / 0.53 | 0.26 / 0.61 |
| image | Asymmetry | −1.36 | −0.74 | −0.89 | −1.16 | 0.65 / 0.46 | 0.22 / 0.41 |
| image | Border irregularity | −1.03 | −0.63 | −0.81 | −1.14 | 0.49 / 0.46 | 0.23 / 0.48 |
| image | all five concepts |  |  |  |  | 0.83 / 0.51 | 0.20 / 0.53 |

**Difference between the two pipelines.** This comparison was added after inspection (script `vr68_family_contrast.py`, stored outputs only). The count benchmark uses no learner input, so it predicts the same effect in both feature families, that is, a difference of zero. The offset is computed on each learner's own input and can predict a difference. For each concept we took the effect in the tabular pipeline minus the effect in the image pipeline and compared it with the difference of the two offsets (Table S49). Within a replicate, the two families use the same training and validation lesions, because every draw is made before any step that depends on the input. In the joint resamples they also use the same test patients. The differences are therefore paired. They compare two fitted pipelines, not two inputs. The perceptrons also differ in hidden width, 128 and 256 units (Table S12), and in the scale of their output. Multiplying the logits of one pipeline by a positive constant keeps every sign within it but can change which pipeline has the larger effect. 

In the dose experiment, the mean effect was smaller in magnitude in the image pipeline in all nine cells, and the offsets predicted this order in each of them. On the raw logit, the offset was closer than zero in seven cells, with a mean absolute error of 0.19 against 0.64 for no difference. The 95 percent bootstrap interval over the paired replicates for the difference between these two errors was [−0.53, −0.34]. On the Platt-calibrated logit of the same fits, the order was again the same in all nine cells, but the offset was closer in five only, with errors of 0.31 and 0.39 and an interval of [−0.18, 0.01]. One calibrated cell, size from 0 to 1, carries the defect of the Platt slope noted above. The offset thus predicted which pipeline had the weaker effect on both scales, but its advantage in magnitude was clear on the raw logit only. The cells share doses and replicates, so they show one pattern, not nine independent tests. The design does not show why the effect is weaker in the image pipeline. 

For the calibrated M0–M2 gap, the two errors were computed within each joint resample and averaged over the five concepts. Their means over the 200 resamples were 0.63 and 0.81, and the offset was closer in 154 of 200. The interval [−0.67, 0.22] gives the 2.5 and 97.5 percent quantiles of the error difference over the resamples, each of which redraws training and test patients and refits the models with one seed. It describes the spread of this difference from one resample to the next, not the precision of its mean, and it contained zero. 

When the source of the negatives changed, no difference was the better prediction. The mean errors were 0.90 against 0.40 with random and 1.00 against 0.24 with biopsied validation negatives, and the offset was closer in one of six cells in each case. With the calibrated three-seed ĝ_arm, its errors were 0.73 and 1.01. The three designs differ in the rule, in how its probability is obtained and in the response of the learners. The comparison therefore does not isolate the error of ĝ_arm.

In Table S49, every entry is the fitted tabular pipeline minus the fitted image pipeline. The offset is the exact Bayes shift of the rule for tabular features in the dose rows, its first-order approximation for image features, and the estimate from ĝ or ĝ_arm in the other rows. The rows aggregate errors in two ways. Dose and source rows compare the prediction with the mean effect over the 20 paired replicates, and the summary rows average these errors over the cells. They ask how well the mean effect is predicted. Gap rows compare prediction and gap within each of the 200 joint resamples and average the errors over the resamples. They ask how well a single refit is predicted. The observed differences of dose and source rows are means with percentile bootstrap intervals over the paired replicates. Those of the gap rows are medians with 2.5 and 97.5 percent quantiles over the resamples. These intervals describe the observed difference, not the error of a prediction. In the source rows, the offsets come from one fit of ĝ_arm, so neither the intervals nor the errors reflect the uncertainty of that fit. Dose rows use the replicates of Table S43, gap rows the resamples of Table S47 on calibrated logits, and source rows the replicates of Table S33 on raw logits, with *v* the source of the validation negatives. The last column counts single replicates or resamples in which the offset was closer. Bold marks the smaller error before rounding.

**TABLE S49. Difference between the tabular and the image pipeline, observed and predicted.**

| Design | Comparison | Concept | Observed difference [95%] | Difference of the offsets | Absolute error, offset / no difference | Replicates with the offset closer |
| --- | --- | --- | --- | ---: | --- | ---: |
| dose, raw | doses −1 to 0 | Color variegation | −0.74 [−1.01, −0.46] | −1.06 | **0.32** / 0.74 | 12 of 20 |
| dose, raw | doses 0 to 0.5 | Color variegation | −0.50 [−0.66, −0.36] | −0.53 | **0.02** / 0.50 | 14 of 20 |
| dose, raw | doses 0 to 1 | Color variegation | −1.11 [−1.34, −0.90] | −1.06 | **0.05** / 1.11 | 17 of 20 |
| dose, raw | doses −1 to 0 | Size | −0.95 [−1.20, −0.72] | −0.67 | **0.28** / 0.95 | 17 of 20 |
| dose, raw | doses 0 to 0.5 | Size | −0.09 [−0.27, 0.07] | −0.34 | 0.24 / **0.09** | 8 of 20 |
| dose, raw | doses 0 to 1 | Size | −0.52 [−0.71, −0.34] | −0.67 | **0.14** / 0.52 | 13 of 20 |
| dose, raw | doses −1 to 0 | Lesion-skin contrast | −0.70 [−0.97, −0.44] | −0.59 | **0.12** / 0.70 | 15 of 20 |
| dose, raw | doses 0 to 0.5 | Lesion-skin contrast | −0.12 [−0.32, 0.07] | −0.29 | 0.17 / **0.12** | 9 of 20 |
| dose, raw | doses 0 to 1 | Lesion-skin contrast | −0.98 [−1.27, −0.66] | −0.59 | **0.39** / 0.98 | 18 of 20 |
| dose, raw | mean over the nine cells |  |  |  | **0.19** / 0.64 |  |
| dose, calibrated | doses −1 to 0 | Color variegation | −0.08 [−0.30, 0.12] | −1.06 | 0.97 / **0.08** | 4 of 20 |
| dose, calibrated | doses 0 to 0.5 | Color variegation | −0.47 [−0.61, −0.35] | −0.53 | **0.06** / 0.47 | 14 of 20 |
| dose, calibrated | doses 0 to 1 | Color variegation | −0.96 [−1.12, −0.81] | −1.06 | **0.09** / 0.96 | 18 of 20 |
| dose, calibrated | doses −1 to 0 | Size | −0.39 [−0.59, −0.20] | −0.67 | **0.28** / 0.39 | 10 of 20 |
| dose, calibrated | doses 0 to 0.5 | Size | −0.16 [−0.36, 0.03] | −0.34 | 0.18 / **0.16** | 9 of 20 |
| dose, calibrated | doses 0 to 1 | Size | −0.11 [−0.34, 0.09] | −0.67 | 0.55 / **0.11** | 6 of 20 |
| dose, calibrated | doses −1 to 0 | Lesion-skin contrast | −0.25 [−0.42, −0.09] | −0.59 | 0.34 / **0.25** | 9 of 20 |
| dose, calibrated | doses 0 to 0.5 | Lesion-skin contrast | −0.24 [−0.40, −0.09] | −0.29 | **0.05** / 0.24 | 11 of 20 |
| dose, calibrated | doses 0 to 1 | Lesion-skin contrast | −0.86 [−1.10, −0.58] | −0.59 | **0.28** / 0.86 | 17 of 20 |
| dose, calibrated | mean over the nine cells |  |  |  | **0.31** / 0.39 |  |
| gap | M0 minus M2 | Color variegation | +0.88 [−0.04, 1.62] | +0.36 | **0.55** / 0.88 | 170 of 200 |
| gap | M0 minus M2 | Size | +0.20 [−0.52, 0.76] | −0.01 | 0.32 / **0.31** | 99 of 200 |
| gap | M0 minus M2 | Lesion-skin contrast | +0.91 [−0.10, 1.74] | +0.41 | **0.60** / 0.95 | 168 of 200 |
| gap | M0 minus M2 | Asymmetry | −0.79 [−1.94, 0.07] | −0.03 | **0.83** / 0.88 | 104 of 200 |
| gap | M0 minus M2 | Border irregularity | −0.96 [−2.15, −0.10] | −0.19 | **0.86** / 1.04 | 140 of 200 |
| gap | mean over the five concepts |  |  |  | **0.63** / 0.81 | 154 of 200 |
| source, *v* random | biopsied arm | Color variegation | −0.72 [−0.92, −0.52] | +0.02 | 0.74 / **0.72** | 1 of 20 |
| source, *v* random | biopsied arm | Size | −0.13 [−0.31, 0.04] | +0.46 | 0.59 / **0.13** | 5 of 20 |
| source, *v* random | biopsied arm | Lesion-skin contrast | −0.61 [−0.84, −0.39] | −0.09 | **0.52** / 0.61 | 19 of 20 |
| source, *v* random | tagged arm | Color variegation | −0.50 [−0.67, −0.33] | −1.63 | 1.12 / **0.50** | 3 of 20 |
| source, *v* random | tagged arm | Size | −0.07 [−0.24, 0.09] | −1.44 | 1.37 / **0.07** | 1 of 20 |
| source, *v* random | tagged arm | Lesion-skin contrast | −0.38 [−0.57, −0.19] | −1.46 | 1.08 / **0.38** | 4 of 20 |
| source, *v* random | mean over the six cells |  |  |  | 0.90 / **0.40** |  |
| source, *v* biopsied | biopsied arm | Color variegation | −0.15 [−0.25, −0.03] | +0.02 | 0.17 / **0.15** | 4 of 20 |
| source, *v* biopsied | biopsied arm | Size | +0.18 [0.10, 0.26] | +0.46 | 0.28 / **0.18** | 8 of 20 |
| source, *v* biopsied | biopsied arm | Lesion-skin contrast | −0.47 [−0.61, −0.33] | −0.09 | **0.38** / 0.47 | 17 of 20 |
| source, *v* biopsied | tagged arm | Color variegation | +0.19 [0.07, 0.30] | −1.63 | 1.81 / **0.19** | 0 of 20 |
| source, *v* biopsied | tagged arm | Size | +0.36 [0.28, 0.45] | −1.44 | 1.80 / **0.36** | 0 of 20 |
| source, *v* biopsied | tagged arm | Lesion-skin contrast | +0.10 [−0.06, 0.27] | −1.46 | 1.56 / **0.10** | 0 of 20 |
| source, *v* biopsied | mean over the six cells |  |  |  | 1.00 / **0.24** |  |

**Same-replicate prediction of the M2 sign.** This check was added after inspection. Script `vr55_checks.py` ran the first 50 of the 200 joint resamples per family again with the same seeds. The calibrated contrasts of these replicates matched those of `vr22_pointwise_bridge.py` in the same replicates to within 6.6 × 10⁻¹⁴. In each replicate it predicted the calibrated M2 contrast as the calibrated M0 contrast minus the stratum contrast Ĝ_k of log ĝ, both from that replicate, and compared the signs. Table S50 reports medians and 95 percent percentile intervals over replicates. The predicted and observed contrasts share the training patients, validation set and test resample, so the agreement is a within-cohort check, not an independent test. A reversal is observed when the calibrated M0 and M2 contrasts have opposite signs, and predicted when Δ̂_M0 − Ĝ_k has the sign opposite to Δ̂_M0, the calibrated M0 contrast of the replicate. Signs are compared strictly. No contrast was zero: the smallest absolute values were 0.0009 for the M0, 0.09 for the M2 and 0.01 for the predicted M2 contrast. Over the 500 pairs, a reversal was observed and predicted in 371, observed only in 18, neither in 111 and predicted only in 0. Every miss was thus a reversal that the prediction did not reach. In the misses the predicted M2 contrast kept the M0 sign, at most 0.28 from zero. The M2 sign was the same in all 50 replicates of every cell. Separately, the sign of −Ĝ_k alone matched it in 500 of 500 pairs, and with the sign of Δ̂_M0 it classified every pair correctly. Because the M2 sign never changed within a cell, these replicates could not test a prediction of a change in the M2 sign itself. Keeping the sign of the M0 contrast matched the M2 sign in 111. These replicates support the direction of the gap, but its magnitude did not improve the prediction of the M2 sign over the direction alone. With log *B*_V of the same training resample in place of Ĝ_k, the sign matched in 496 of the 500 pairs (`vr70_stored_checks.py`). A reversal was observed and predicted in 385, observed only in 4, neither in 111 and predicted only in 0. The count benchmark matched at least as often as the offset in every cell except asymmetry with tabular features (48 against 49 of 50). The largest difference was size with tabular features, 50 against 39. Over the 500 pairs, the offset therefore matched the sign less often than the count benchmark. The sign of −log *B*_V alone matched the M2 sign in all 500 pairs, like that of −Ĝ_k. Because the M2 sign did not vary within a cell, the counts above measure how often a shift from the calibrated M0 contrast of the same fit crossed zero, within this cohort. The pairs share resamples and correlated concepts, so they are dependent. Errors of magnitude are those of Tables S47 and S48.

In Table S50, each of the 50 replicates per family resamples training and test patients and refits M0, M2 and ĝ with one seed; the validation set is fixed. The count benchmark uses log *B*_V among the recorded negatives of the resampled training patients of the same replicate.

**TABLE S50. Calibrated M2 contrast predicted within the same replicate.**

| Features | Concept | Calibrated M0 contrast | Calibrated M2 contrast | Predicted M2 contrast, Δ̂_M0 − Ĝ_k | M2 sign matched: by Δ̂_M0 − Ĝ_k / by Δ̂_M0 − log *B*_V / by −Ĝ_k / by Δ̂_M0 | Reversal observed and predicted / observed only / neither / predicted only: offset | same four counts: count benchmark |
| --- | --- | --- | --- | --- | --- | --- | --- |
| tabular | Color variegation | +0.79 [0.20, 1.40] | −0.99 [−1.33, −0.69] | −0.65 [−1.46, −0.07] | 49 / 49 / 50 / 0 | 49 / 1 / 0 / 0 | 49 / 1 / 0 / 0 |
| tabular | Size | +0.44 [−0.07, 0.97] | −0.43 [−0.72, −0.18] | −0.27 [−1.16, 0.25] | 39 / 50 / 50 / 3 | 36 / 11 / 3 / 0 | 47 / 0 / 3 / 0 |
| tabular | Lesion-skin contrast | +0.34 [−0.29, 0.91] | −1.48 [−1.96, −1.17] | −1.18 [−2.02, −0.58] | 50 / 50 / 50 / 10 | 40 / 0 / 10 / 0 | 40 / 0 / 10 / 0 |
| tabular | Asymmetry | −0.07 [−0.94, 0.60] | +1.42 [0.92, 1.83] | +0.72 [0.12, 1.71] | 49 / 48 / 50 / 19 | 30 / 1 / 19 / 0 | 29 / 2 / 19 / 0 |
| tabular | Border irregularity | +0.03 [−0.97, 0.70] | +1.58 [1.04, 2.00] | +0.91 [0.17, 1.90] | 49 / 49 / 50 / 26 | 23 / 1 / 26 / 0 | 23 / 1 / 26 / 0 |
| image | Color variegation | +0.52 [0.25, 0.84] | −0.40 [−0.58, −0.26] | −0.46 [−0.86, −0.10] | 49 / 50 / 50 / 0 | 49 / 1 / 0 / 0 | 50 / 0 / 0 / 0 |
| image | Size | +0.51 [0.31, 0.70] | −0.20 [−0.33, −0.10] | −0.18 [−0.43, 0.05] | 47 / 50 / 50 / 0 | 47 / 3 / 0 / 0 | 50 / 0 / 0 / 0 |
| image | Lesion-skin contrast | +0.26 [−0.10, 0.62] | −0.67 [−0.87, −0.45] | −0.76 [−1.30, −0.45] | 50 / 50 / 50 / 6 | 44 / 0 / 6 / 0 | 44 / 0 / 6 / 0 |
| image | Asymmetry | −0.05 [−0.39, 0.29] | +0.68 [0.51, 0.88] | +0.77 [0.48, 1.24] | 50 / 50 / 50 / 16 | 34 / 0 / 16 / 0 | 34 / 0 / 16 / 0 |
| image | Border irregularity | +0.09 [−0.24, 0.43] | +0.72 [0.55, 0.95] | +0.86 [0.58, 1.36] | 50 / 50 / 50 / 31 | 19 / 0 / 31 / 0 | 19 / 0 / 31 / 0 |

**Split-sample errors-in-variables diagnostic.** The regressor log ĝ is estimated. Under classical measurement error, a least-squares slope can be attenuated toward zero. Script `vr27_bridge_eiv.py` ran 100 joint replicates per family in which two propensity models, ĝ_A and ĝ_B, were fitted on disjoint halves of the resampled training patients. The slope of the calibrated gap on log ĝ_A was instrumented by log ĝ_B, averaged over both orders. The two halves split the unique patients of the resampled training set, so no patient enters both. The instrumented slope is consistent only if the estimation errors of the two halves are independent of each other, of the true log *g* and of the residual of the gap. Both halves share the validation set used for early stopping. M0, M2 and ĝ also use the same resampled patients, and biopsied recorded negatives enter both ĝ and M2, which can make their errors dependent in an unknown direction. The correlation of log ĝ_A and log ĝ_B estimates the reliability of a single estimate. Table S51 reports the results. The instrumented point estimates exceed one. The lesion-level regression is an association diagnostic rather than a test that the slope equals one.

In Table S51, the slope is that of the learner gap on log ĝ. Each of 100 replicates per family resamples training and test patients and refits every model with one seed.

**TABLE S51. Split-sample errors-in-variables diagnostic for the lesion-level slope.**

| Features | Least-squares slope on log ĝ_A [95% interval] | Instrumented slope [95% interval] | Reliability of log ĝ [95% interval] |
| --- | --- | --- | --- |
| tabular | 0.98 [0.72, 1.20] | 1.33 [1.01, 1.69] | 0.74 [0.61, 0.83] |
| image | 0.98 [0.72, 1.28] | 1.32 [0.92, 1.75] | 0.76 [0.57, 0.85] |

Models of the same class can also share systematic error. The instrumented slope is therefore a sensitivity diagnostic, not a correction that recovers the true slope. Script `vr33_bridge_alt.py` repeated the lesion-level analysis in 100 joint replicates per family, with a second model class for ĝ and on test lesions at or above the 1st-percentile cutoff of σ̂. The second class is gradient boosting of *S* among recorded negatives, with its probability clipped and calibrated in the same way. Table S52 reports the results. The restricted rows change the evaluation population, so they are a sensitivity analysis to it. A threshold on σ̂ does not ensure *g* > 0, because σ = *q* + (1 − *q*)*g* can be large where *g* is zero. Section S2 gives the slope that the same trained learners attain in a semi-synthetic design where the population identity holds exactly.

In Table S52, the concept calibration slope is the least-squares slope of the observed gap on Ĝ_k across the five concepts within a replicate, and sign agreement is the share of replicates in which Ĝ_k has the sign of the observed gap. The gap is calibrated, slopes are shown on all test lesions and on those at or above the cutoff, and each of 100 replicates per family resamples training and test patients and refits every model with one seed.

**TABLE S52. Lesion-level slope of the learner gap for two model classes of ĝ.**

| Features | Model for ĝ | Test population | Slope [95% interval] | Median R² | Concepts with sign agreement ≥ 97.5% | Concept calibration slope [95% interval] |
| --- | --- | --- | --- | ---: | ---: | --- |
| tabular | perceptron | all lesions | 0.87 [0.66, 1.13] | 0.50 | 5 of 5 | 1.43 [0.89, 2.26] |
| tabular | perceptron | σ̂ at or above the 1st-percentile cutoff | 0.85 [0.66, 1.12] | 0.46 | 4 of 5 | 1.46 [0.69, 2.68] |
| tabular | gradient boosting | all lesions | 1.29 [0.91, 2.20] | 0.30 | 5 of 5 | 1.97 [1.14, 4.41] |
| tabular | gradient boosting | σ̂ at or above the 1st-percentile cutoff | 1.17 [0.86, 2.09] | 0.23 | 5 of 5 | 1.90 [0.77, 4.24] |
| image | perceptron | all lesions | 0.86 [0.66, 1.03] | 0.69 | 5 of 5 | 0.82 [0.50, 1.29] |
| image | perceptron | σ̂ at or above the 1st-percentile cutoff | 0.83 [0.64, 1.01] | 0.65 | 5 of 5 | 0.70 [0.30, 1.34] |
| image | gradient boosting | all lesions | 0.85 [0.62, 2.52] | 0.23 | 5 of 5 | 1.81 [0.86, 8.36] |
| image | gradient boosting | σ̂ at or above the 1st-percentile cutoff | 0.76 [0.54, 1.98] | 0.20 | 5 of 5 | 1.50 [0.53, 6.45] |

**Clip of ĝ.** This check was added after inspection. Script `vr57_g_support.py` refitted both models for ĝ on the original split with seeds 0 to 2, as in `vr22_pointwise_bridge.py` and `vr33_bridge_alt.py`, without refitting M0 or M2. No raw probability was exactly zero or at the upper clip. The lower clip of 10⁻⁷ bound for 0.9 to 5.3 percent of test lesions with the image-feature perceptron, for 0.001 to 0.022 percent with the tabular one, and for none with gradient boosting. With the image-feature perceptron, the share in an outer tertile ranged from 0.8 to 8.1 percent. It was higher in the tertile with the lower mean log ĝ in 14 of 15 combinations of seed and concept. The smallest calibrated ĝ was 2.3 × 10⁻⁷ with the tabular perceptron, 2.7 × 10⁻⁵ with the image-feature one and 6.6 × 10⁻⁵ with gradient boosting. Refitting Platt calibration after a clip at 10⁻⁹ or 10⁻⁵ left the sign of Ĝ_k unchanged in all 60 combinations of family, model for ĝ, seed and concept. Ĝ_k changed by at most 0.012 at 10⁻⁹ and 0.22 at 10⁻⁵. These checks describe the plug-in rule; they cannot show that *g* > 0 at the test inputs.

**Verification pattern.** Among recorded negatives, verification was regressed, in a logistic model, on each concept split into its deviation from the patient's mean and the patient's mean, with age, sex, anatomical site, acquisition site and skin tone. Standard errors are clustered by patient. Table S53 reports the coefficients per standard deviation, to three decimals. The between-patient coefficients of asymmetry and border irregularity nearly coincide. The two measurements are highly correlated (Spearman 0.94).

**TABLE S53. Within-patient and between-patient dependence of verification on appearance among recorded negatives.**

| Concept | Within patient (SE) | Between patients (SE) |
| --- | --- | --- |
| Color variegation | +0.933 (0.037) | +0.101 (0.146) |
| Size | +0.312 (0.014) | −0.358 (0.229) |
| Lesion-skin contrast | +0.958 (0.033) | −0.102 (0.107) |
| Asymmetry | −0.518 (0.073) | −0.699 (0.152) |
| Border irregularity | −0.329 (0.072) | −0.700 (0.148) |

**Tagging and linkage.** Every lesion with linked histopathology carries a manual tag. For any stratum, therefore, P(*S* = 1 | *Y* = 0, *t*) = P(*F* = 1 | *Y* = 0, *t*)·P(*S* = 1 | *F* = 1, *Y* = 0, *t*). The ratio *B*_V is therefore the product of a tag ratio and a link ratio. Table S54 reports both from whole-cohort counts, with 2,000 patient-cluster resamples (`vr60_stored_checks.py`). For color variegation and size both ratios exceed one. For lesion-skin contrast, asymmetry and border irregularity, the link ratio lies on the other side of one from *B*_V, so the departure of *B*_V from one comes from the tag ratio. The factorization describes the release. It depends on how tags and reports were recorded and on which lesions were released, so it does not attribute either step to a clinical decision. Among malignant lesions *A* factors in the same way into a tag ratio and a link ratio, and neither is observed. Using the link ratio of Table S54 for *A* would assume that malignant lesions are tagged equally often in both tertiles and linked in the ratio seen among recorded negatives.

In Table S54, intervals are 2.5 and 97.5 percent quantiles over 2,000 patient-cluster resamples of the whole cohort, without any learner.

**TABLE S54. Factorization of the verification ratio among recorded negatives.**

| Concept | Tagged share of recorded negatives, lower / upper tertile | Tag ratio [95% interval] | Linked share of tagged recorded negatives, lower / upper tertile | Link ratio [95% interval] | *B*_V, their product |
| --- | --- | --- | --- | --- | ---: |
| Color variegation | 3.01 / 9.87 percent | 3.28 [2.89, 3.73] | 2.49 / 3.77 percent | 1.51 [1.21, 1.94] | 4.96 |
| Size | 4.43 / 9.04 percent | 2.04 [1.80, 2.35] | 2.18 / 3.84 percent | 1.77 [1.40, 2.28] | 3.60 |
| Lesion-skin contrast | 1.89 / 11.01 percent | 5.83 [5.12, 6.58] | 3.97 / 3.35 percent | 0.85 [0.67, 1.08] | 4.93 |
| Asymmetry | 9.19 / 2.51 percent | 0.27 [0.24, 0.31] | 3.18 / 3.70 percent | 1.16 [0.91, 1.45] | 0.32 |
| Border irregularity | 9.32 / 2.23 percent | 0.24 [0.21, 0.27] | 2.94 / 3.97 percent | 1.35 [1.06, 1.67] | 0.32 |

**The recorded label by layer.** The same two steps act on the association of the recorded label with a concept. Every recorded positive is tagged and linked. Restricting to *Z* = 1, with *Z* either *F* or *S*, therefore keeps all recorded positives and a part of the recorded negatives, and log OR_{Y|Z=1} = log OR_Y − log[P(*Z* = 1 | *Y* = 0, *t* = 1)/P(*Z* = 1 | *Y* = 0, *t* = 0)] exactly. The subtracted terms are the logs of the tag ratio and of *B*_V in Table S54. Table S55 reports the three log odds ratios from whole-cohort counts (`vr69_stored_checks.py`, added after inspection). For the three primary concepts, the log odds ratio was positive among all lesions and negative among lesions with linked histopathology, with intervals that excluded zero. For color variegation and lesion-skin contrast it was already negative among tagged lesions. For size the interval among tagged lesions contained zero. For asymmetry and border irregularity the point estimates were positive in all three layers and larger among tagged and among linked lesions than among all lesions. The table describes the recorded label in the release and is not a statement about disease. It also differs from Table S64, which evaluates fitted learners on the tagged test lesions.

In Table S55, counts are whole-cohort counts in the outer tertiles. Intervals are 2.5 and 97.5 percent quantiles over the 2,000 patient-cluster resamples of Table S85, shared by the three layers, so the last column equals the verified-only log odds ratio of that table.

**TABLE S55. Log odds ratio of the recorded label between the outer tertiles, by layer of the release.**

| Concept | Recorded positives, lower / upper tertile | Recorded negatives, lower / upper tertile: all lesions | tagged, *F* = 1 | linked, *S* = 1 | Log OR of *Y*, all lesions [95% interval] | tagged, *F* = 1 | linked, *S* = 1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Color variegation | 118 / 232 | 133,569 / 133,455 | 4,018 / 13,166 | 100 / 496 | +0.68 [0.39, 0.95] | −0.51 [−0.79, −0.21] | −0.93 [−1.26, −0.57] |
| Size | 122 / 241 | 133,751 / 133,486 | 5,923 / 12,068 | 129 / 464 | +0.68 [0.43, 0.95] | −0.03 [−0.31, 0.28] | −0.60 [−0.92, −0.27] |
| Lesion-skin contrast | 128 / 172 | 133,559 / 133,515 | 2,520 / 14,695 | 100 / 493 | +0.30 [0.01, 0.60] | −1.47 [−1.75, −1.16] | −1.30 [−1.63, −0.95] |
| Asymmetry | 121 / 151 | 133,650 / 133,540 | 12,280 / 3,353 | 390 / 124 | +0.22 [−0.08, 0.51] | +1.52 [1.24, 1.79] | +1.37 [1.03, 1.70] |
| Border irregularity | 97 / 158 | 133,589 / 133,529 | 12,448 / 2,975 | 366 / 118 | +0.49 [0.21, 0.78] | +1.92 [1.62, 2.21] | +1.62 [1.28, 1.97] |

**Export rule.** Section S1 describes the release stage. Crops were exported for automatically detected lesions larger than 2.5 mm and for manually tagged lesions of any size (Kurtansky et al., 2024). In the release, 4,563 lesions have an estimated maximum diameter below 2.5 mm. All of them are tagged, and 204 have linked histopathology, 101 of them malignant. The training, validation and test splits hold 2,492, 895 and 1,176 of these lesions. Below 2.5 mm a tag is thus a condition for release, not a recorded choice among released lesions. The release holds 3,473 lesions recorded at exactly 2.50 mm, 3,418 of them untagged, although the documentation states the rule as larger than 2.5 mm. We therefore cut at 2.5 mm or more, which matches the released data. No diameter is missing. Recorded diameters carry two decimals, and 3,363 lesions are recorded at 2.51 mm. Rounding may thus explain the lesions at 2.50 mm, but the release does not settle this. The population at or above the cut holds 396,496 lesions, 864 linked and 292 malignant. The rule that chooses the capture still uses the tag there, so the restriction removes the lesions recorded below the cut and not every effect of the release. This analysis was added after inspection, with its protocol written before any learner was refitted on this population. Table S56 repeats the counts of Tables S54 and S85 there. For color variegation and size, most linked lesions of the lower tertile are below 2.5 mm, so *B*_V and RR_Y rise several-fold without them. For asymmetry, RR_Y moves from above to below one.

In Table S56, entries are whole-cohort counts, and intervals are 2.5 and 97.5 percent quantiles over 2,000 patient-cluster resamples without any learner. Cut points are those of the whole cohort. The threshold is the smallest floor, on a grid of step 0.05, at which RR_Y·*s*_T > 1 and a negative verified-only log odds ratio held together in 95 percent of resamples.

**TABLE S56. Verification ratios and marginal analysis among lesions of at least 2.5 mm.**

| Concept | Lower-tertile linked lesions below 2.5 mm, recorded positives / negatives | Tag ratio [95%] | Link ratio [95%] | *B*_V [95%] | RR_Y [95%] | Verified-only log odds ratio [95%] | Joint threshold |
| --- | --- | --- | --- | --- | --- | --- | ---: |
| Color variegation | 95 of 118 / 78 of 100 | 11.68 [10.12, 13.52] | 1.86 [1.25, 2.98] | 21.70 [14.63, 35.49] | 9.85 [6.27, 16.95] | −0.79 [−1.47, −0.11] | 0.20 |
| Size | 101 of 122 / 103 of 129 | 7.71 [6.61, 9.06] | 2.24 [1.56, 3.61] | 17.29 [12.40, 27.99] | 11.10 [7.20, 20.20] | −0.44 [−1.10, 0.24] | none |
| Lesion-skin contrast | 78 of 128 / 60 of 100 | 11.98 [10.53, 13.60] | 0.96 [0.72, 1.35] | 11.51 [8.55, 16.53] | 3.27 [2.24, 4.84] | −1.26 [−1.73, −0.80] | 0.45 |
| Asymmetry | 9 of 121 / 16 of 390 | 0.19 [0.17, 0.21] | 1.02 [0.77, 1.34] | 0.19 [0.14, 0.25] | 0.82 [0.59, 1.14] | 1.45 [1.07, 1.85] | none |
| Border irregularity | 23 of 97 / 38 of 366 | 0.25 [0.22, 0.29] | 1.21 [0.94, 1.53] | 0.30 [0.24, 0.38] | 1.77 [1.28, 2.48] | 1.76 [1.40, 2.16] | none |

Script `vr61_export_rule.py` then repeated the main comparison without the lesions below 2.5 mm. The original learners were first evaluated on the 77,449 remaining test lesions. All five concepts kept opposite point signs in both families, and every primary cell kept them in all 2,000 test-patient resamples. Both learners and ĝ were then refitted without these lesions in training, validation and test. Cut points, z-scores, patient split and settings were unchanged. M2 trained on 506 verified lesions, 166 of them malignant. Point estimates average seeds 0 to 2. Intervals come from 1,000 one-seed replicates per family that resample the patients of all three splits, so they compare with Table S23 and not with the intervals of Table 1. In these replicates the calibrated gap had a mean absolute error over the five concepts of 0.28 for Ĝ_k and 1.28 for the count benchmark with image features, and 0.63 and 0.48 with tabular ones. In Table S57, "unresolved" marks a label reproduced in fewer than 95 percent of Monte Carlo resamples of the replicates. Only the primary concepts belong to the six-comparison family; the labels of asymmetry and border irregularity are descriptive.

In Table S57, refitted intervals are 2.5 and 97.5 percent quantiles over one-seed replicates that resample training, validation and test patients and refit M0, M2 and ĝ. The column with original learners uses no refit. It gives their contrasts first on all test lesions and then on test lesions of at least 2.5 mm.

**TABLE S57. Learned contrasts among lesions of at least 2.5 mm.**

| Features | Concept | Original learners, Δ_M0 / Δ_M2: all test lesions; restricted | Refitted Δ_M0 [95%] | Refitted Δ_M2 [95%] | Opposite signs | Separated at 95% / at 0.42 and 99.58% | Calibrated gap / Ĝ_k / count benchmark, medians | Point tipping floor / stability threshold |
| --- | --- | --- | --- | --- | ---: | --- | --- | --- |
| tabular | Color variegation | +1.02 / −0.95; +1.10 / −0.97 | +2.54 [1.63, 3.79] | −0.75 [−1.39, −0.29] | 994 of 1,000 | yes / no, unresolved | +2.96 / +2.61 / +2.91 | 0.10 / 0.25 |
| tabular | Size | +0.65 / −0.46; +0.73 / −0.51 | +2.39 [1.68, 3.33] | −0.31 [−0.75, 0.08] | 948 of 1,000 | no / no | +2.29 / +2.21 / +2.69 | 0.11 / 0.26 |
| tabular | Lesion-skin contrast | +0.52 / −1.50; +0.59 / −1.48 | +1.68 [0.62, 2.94] | −1.36 [−2.06, −0.83] | 999 of 1,000 | yes / yes | +2.83 / +2.19 / +2.25 | 0.21 / 0.53 |
| tabular | Asymmetry | −0.29 / +1.36; −0.33 / +1.35 | −0.72 [−1.80, 0.33] | +1.32 [0.80, 1.95] | 906 of 1,000 | no / no; outside the family | −1.86 / −1.11 / −1.72 | outside the analysis |
| tabular | Border irregularity | −0.19 / +1.51; −0.19 / +1.50 | −0.20 [−1.29, 0.90] | +1.47 [0.88, 2.14] | 595 of 1,000 | no / no; outside the family | −1.61 / −0.85 / −1.22 | outside the analysis |
| image | Color variegation | +1.64 / −0.66; +1.68 / −0.66 | +2.61 [1.70, 2.81] | −0.61 [−1.02, −0.34] | 1,000 of 1,000 | yes / yes | +1.02 / +1.22 / +2.91 | 0.41 / 0.58 |
| image | Size | +1.56 / −0.32; +1.60 / −0.35 | +2.05 [1.51, 2.30] | −0.42 [−0.70, −0.19] | 1,000 of 1,000 | yes / yes | +0.81 / +0.90 / +2.69 | 0.50 / 0.63 |
| image | Lesion-skin contrast | +1.01 / −1.07; +1.05 / −1.07 | +2.22 [1.22, 2.57] | −0.91 [−1.49, −0.57] | 1,000 of 1,000 | yes / yes | +1.06 / +1.36 / +2.25 | 0.47 / 0.67 |
| image | Asymmetry | −0.50 / +1.09; −0.53 / +1.09 | −1.32 [−1.71, −0.50] | +0.94 [0.61, 1.55] | 999 of 1,000 | yes / yes; outside the family | −0.82 / −1.09 / −1.72 | outside the analysis |
| image | Border irregularity | −0.09 / +1.18; −0.11 / +1.17 | −0.95 [−1.40, −0.08] | +0.98 [0.65, 1.63] | 987 of 1,000 | yes / no; outside the family | −0.72 / −1.01 / −1.22 | outside the analysis |

The training data of M2 are thin in this population. M2 trained on 622 verified lesions from 396 patients in the full release, and on 506 from 343 in the restricted cohort, 340 recorded negatives and 166 positives. The restriction removes most verified lesions of the lower tertiles. For color variegation, 14 negatives from 14 patients and 11 positives from 11 remain. The lower-tertile contrast of M2 in this cohort therefore rests on few training lesions of that tertile. In the full release, 93 of 118 (78.8 percent) of the lower-tertile training lesions of M2 for color variegation and 116 of 142 (81.7 percent) for size are below 2.5 mm. For size, recorded positives made up 65 of 142 (45.8 percent) of the lower tertile in the full release and 9 of 26 (34.6 percent) in the restricted cohort, against 144 of 413 (34.9 percent) of the upper tertile in both. The restriction thus changes the composition of the training data and not only its size. These shares are descriptive and are not adjusted for other features. An equal share of recorded positives in the two outer tertiles is a marginal property of the training data. It does not determine the difference in mean logit on the test lesions, and it does not show that a correlated feature drives the M2 contrast. The three protocols separate two changes. For the six primary comparisons, restricting only the test lesions of the original learners moved Δ_M0 by at most 0.08 and Δ_M2 by at most 0.05. On the same restricted test lesions, refitting with filtered training and validation data raised Δ_M0 by 0.45 to 1.65 and moved Δ_M2 by at most 0.22, and all six M2 point estimates stayed negative. These changes use unrounded contrasts and can differ by 0.01 from differences of the rounded entries of Table S57. Training and validation changed together, so this step does not isolate the effect of the training lesions. Opposite-sign point estimates thus remained in this post-inspection analysis after both learners were refitted. It does not show which lesions produce the reversal in the full release.

In Table S58, entries are verified training lesions, with the number of patients in parentheses. Cut points are those of the whole cohort. Middle-tertile lesions are not shown.

**TABLE S58. Training lesions of M2 in the outer tertiles, full release and lesions of at least 2.5 mm.**

| Training lesions of M2 | Concept | Lower tertile, recorded negatives | Lower tertile, recorded positives | Upper tertile, recorded negatives | Upper tertile, recorded positives |
| --- | --- | ---: | ---: | ---: | ---: |
| full release | Color variegation | 57 (53) | 61 (52) | 294 (223) | 138 (108) |
| full release | Size | 77 (69) | 65 (53) | 269 (210) | 144 (112) |
| full release | Lesion-skin contrast | 58 (53) | 70 (57) | 295 (219) | 107 (90) |
| at least 2.5 mm | Color variegation | 14 (14) | 11 (11) | 285 (216) | 137 (107) |
| at least 2.5 mm | Size | 17 (17) | 9 (9) | 269 (210) | 144 (112) |
| at least 2.5 mm | Lesion-skin contrast | 26 (26) | 28 (25) | 271 (204) | 101 (85) |

The last column of Table S57 concerns another law. Write *P*_≥ for *P* conditional on an estimated maximum diameter of at least 2.5 mm, *E*_≥ for the empirical distribution of the remaining test lesions, and *q̂*_≥ for the risk fitted and Platt-calibrated on the remaining training and validation lesions. The floor of this analysis is a pointwise floor on malignant verification under *P*_≥. The column gives the plug-in tipping floor and the bootstrap stability threshold of the clipped endpoint with *q̂*_≥, averaged over *E*_≥, for the floor-only bound min{*q̂*_≥/*s*, 1} in both families. For color variegation they were 0.10 and 0.25 with the tabular input, and 0.41 and 0.58 with image features. In the full release, the floor-only bound gives a point floor of 0.38 with the tabular input, the same as *p̄* (Section S7). Because the floor-only bound is never below *p̄*, its stability threshold there is at least the 0.82 of Table 2. The lower values in the restricted cohort thus do not come from the change of bound. The source law, the evaluation lesions and the fitted risk all change with the restriction, and this analysis does not separate them. It does not show that particular lesions raise the floor of the full release.

**Acquisition sites.** Table S59 reports, per acquisition site, the adjusted log odds ratio of verification among recorded negatives between the upper and lower tertiles. It comes from a logistic model with age, sex, anatomical site and skin tone. Rare verification makes it close to a log risk ratio conditional on the same covariates, not to the crude log *B*_V of Table S85, because the covariate mix can differ between the tertiles. Table S59 covers sites with at least ten biopsied recorded negatives in the two outer tertiles. Site 3 had 15 biopsied recorded negatives, all in the upper tertile, so its contrast is not estimable. Site 7 had 7 biopsied recorded negatives and falls below the threshold. Sites are numbered alphabetically by name in Tables S59 and S61. Values are given to three decimals. Color variegation and lesion-skin contrast give similar values at Sites 4 and 5. The two measurements are correlated (Spearman 0.65), and the fits use different lesions, for example 230 and 221 biopsied recorded negatives at Site 5. Table S60 pools the estimable sites with a DerSimonian-Laird random-effects model (DerSimonian & Laird, 1986). τ²_site is the DerSimonian-Laird between-site variance. Table S61 retrains M0 and M2, three seeds each, after removing one site's patients from training, validation and test. Both color variegation contrasts kept their signs for every left-out site in both families. Lesion-skin contrast with image features did not: its M0 contrast was −0.08 without Site 2 or Site 6.

**TABLE S59. Adjusted log odds ratio of verification among recorded negatives by acquisition site, with standard errors.**

| Site | Biopsied recorded negatives in the outer tertiles of color variegation | Color variegation | Size | Lesion-skin contrast |
| --- | ---: | --- | --- | --- |
| Site 1 | 28 | +3.317 (1.026) | +1.445 (0.492) | +3.077 (1.052) |
| Site 2 | 82 | +2.862 (0.458) | +2.457 (0.458) | +2.971 (0.590) |
| Site 3 | 15 | separated | separated | separated |
| Site 4 | 114 | +1.496 (0.231) | +1.228 (0.208) | +1.501 (0.233) |
| Site 5 | 230 | +1.206 (0.167) | +1.187 (0.166) | +1.214 (0.171) |
| Site 6 | 120 | +1.308 (0.275) | +0.972 (0.217) | +1.791 (0.361) |
| Site 7 | 7 in all tertiles | fewer than ten biopsied recorded negatives | fewer than ten biopsied recorded negatives | fewer than ten biopsied recorded negatives |

In Table S60, the pooled value has a normal-approximation interval with the DerSimonian-Laird variance, without resampling or any learner.

**TABLE S60. Heterogeneity of the adjusted log odds ratio of verification across acquisition sites.**

| Concept | Estimable sites | Q (df) | I² | Between-site variance τ²_site | Pooled adjusted log OR [95% interval] | Site range |
| --- | ---: | --- | ---: | ---: | --- | --- |
| Color variegation | 5 | 15.2 (4) | 0.74 | 0.232 | 1.70 [1.17, 2.23] | [1.21, 3.32] |
| Size | 5 | 8.8 (4) | 0.55 | 0.076 | 1.30 [0.96, 1.65] | [0.97, 2.46] |
| Lesion-skin contrast | 5 | 11.9 (4) | 0.66 | 0.199 | 1.75 [1.23, 2.28] | [1.21, 3.08] |

**TABLE S61. Learned contrasts with one acquisition site left out, mean over seeds 0 to 2.**

| Features | Site left out | Color Δ_M0 / Δ_M2 | Size Δ_M0 / Δ_M2 | Contrast Δ_M0 / Δ_M2 |
| --- | --- | --- | --- | --- |
| tabular | Site 1 | +0.85 / −1.05 | +0.52 / −0.49 | +0.18 / −1.70 |
| tabular | Site 2 | +0.59 / −1.06 | +0.39 / −0.46 | +0.09 / −1.69 |
| tabular | Site 3 | +1.02 / −1.01 | +0.58 / −0.48 | +0.50 / −1.55 |
| tabular | Site 4 | +1.19 / −0.96 | +0.75 / −0.32 | +0.72 / −1.59 |
| tabular | Site 5 | +0.79 / −0.83 | +0.41 / −0.37 | +0.74 / −1.22 |
| tabular | Site 6 | +1.03 / −1.08 | +0.58 / −0.58 | +0.58 / −1.56 |
| tabular | Site 7 | +0.81 / −0.95 | +0.48 / −0.42 | +0.35 / −1.51 |
| image | Site 1 | +1.15 / −0.68 | +1.18 / −0.36 | +0.38 / −1.08 |
| image | Site 2 | +0.70 / −0.80 | +0.98 / −0.41 | −0.08 / −1.26 |
| image | Site 3 | +0.92 / −0.69 | +1.00 / −0.34 | +0.21 / −1.09 |
| image | Site 4 | +1.50 / −0.62 | +1.42 / −0.37 | +0.75 / −0.92 |
| image | Site 5 | +2.19 / −0.59 | +1.74 / −0.28 | +1.84 / −0.90 |
| image | Site 6 | +0.62 / −0.56 | +0.81 / −0.29 | −0.08 / −0.93 |
| image | Site 7 | +1.31 / −0.75 | +1.32 / −0.39 | +0.59 / −1.17 |

**Capture lighting.** Each released capture was taken under cross-polarized or white light (`tbp_tile_type`), a field that no learner uses. In the release, 285,903 lesions were imaged under cross-polarized light and 115,156 under white light, 114,545 of these at Site 5. Lighting is the main technical source of variation in color measurements (Kurtansky et al., 2024), and here it is concentrated by site. Site 5 also holds 14,523 cross-polarized lesions, but few patients. In the outer tertiles of color variegation of the test set, its cross-polarized lesions come from 5 patients per tertile with no recorded malignancy, against 73 patients per tertile and 25 recorded malignancies under white light. The two factors are thus not identical, but the concentration by site and the few patients in the crossed cells limit a separate reading of them here. Table S62 reports the color variegation contrasts of the original fits, averaged over seeds 0 to 2, within lighting subsets of the test population. Intervals and the share of resamples with opposite M0 and M2 signs come from 2,000 resamples of test patients within each subset, conditional on the fitted learners. This analysis was added after inspection.

In Table S62, learners are fixed and test patients are resampled 2,000 times.

**TABLE S62. Color variegation contrasts by capture lighting, original fits.**

| Test population | Lesions, lower / upper | Patients, lower / upper | Malignant, lower / upper | M0 tabular | M2 tabular | M0 image | M2 image | Opposite signs, tabular / image |
| --- | --- | ---: | --- | --- | --- | --- | --- | --- |
| all test | 27,316 / 25,451 | 208 / 208 | 25 / 47 | +1.02 [0.75, 1.27] | −0.95 [−1.07, −0.82] | +1.64 [1.40, 1.87] | −0.66 [−0.76, −0.56] | 100.0 / 100.0 percent |
| cross-polarized | 21,903 / 18,913 | 135 / 135 | 11 / 31 | +1.16 [0.88, 1.46] | −0.91 [−1.05, −0.77] | +1.82 [1.58, 2.04] | −0.61 [−0.71, −0.50] | 100.0 / 100.0 percent |
| white light | 5,413 / 6,538 | 79 / 79 | 14 / 16 | +0.42 [0.11, 0.77] | −1.03 [−1.29, −0.79] | +0.72 [0.14, 1.19] | −0.76 [−1.03, −0.54] | 99.5 / 99.1 percent |
| Site 5, cross-polarized | 1,746 / 1,311 | 5 / 5 | 0 / 0 | +0.34 [−0.24, 1.21] | −1.61 [−1.83, −0.68] | +2.90 [1.11, 3.60] | −0.72 [−0.95, −0.27] | 86.7 / 100.0 percent |
| Site 5, white light | 5,405 / 6,517 | 73 / 73 | 12 / 13 | +0.41 [0.09, 0.75] | −1.03 [−1.29, −0.80] | +0.72 [0.21, 1.17] | −0.76 [−1.03, −0.54] | 99.4 / 99.6 percent |

**Overlap.** The common verification propensity σ̂ is a gradient-boosting model on the tabular features, used as one common restriction variable for both families and estimated without using the test fold. The cutoffs are the 1st, 5th and 10th percentiles of σ̂ among verified lesions of the original training set. σ̂ and the cutoffs are held fixed in every replicate, and each replicate restricts its resampled test lesions to those with σ̂ at or above a cutoff. The intervals therefore condition on this restriction and do not reflect variation in it. σ = P(*S* = 1 | *x̃*) pools both recorded labels. Proposition 1 needs both classes, 0 < *q* < 1 and *g* > 0, and a cutoff on σ̂ does not check that. These are therefore sensitivity analyses to the evaluation population. The restriction changes the evaluation law only. The risk functions *q*, σ and *p* stay those of the full release, and the fits are unchanged. For the image-feature target the cutoff is a function of the tabular features, so the risk given the image features among the retained lesions can differ from the risk under the full release. The restricted analyses do not estimate that risk. They average the source-law risk over the retained test lesions. The restriction to lesions of at least 2.5 mm with refitting (Table S57) is different: it changes the source law, the fits and the evaluation lesions together. The training data of M2 are sparse in the lower tertiles. For color variegation they hold 57 recorded negatives from 53 patients and 61 positives from 52 there. For size they hold 77 from 69 and 65 from 53. No restriction on σ̂ adds lesions of a class that is missing. Table S63 reports the contrasts. Table S64 reports all test lesions, those at or above the 1st-percentile cutoff and the manually tagged ones for the original fits.

In Table S63, intervals come from the one-seed joint bootstrap with 5,000 replicates per family, with σ̂ and the cutoffs fixed from the original training set.

**TABLE S63. Learned contrasts in a verification-propensity-restricted test population, joint intervals.**

| Features | Concept | Threshold percentile | Δ_M0 [95% interval] | Δ_M2 [95% interval] | Signs separated at 95% |
| --- | --- | ---: | --- | --- | --- |
| tabular | Color variegation | 1 | +0.35 [−0.64, 1.07] | −1.04 [−1.48, −0.68] | no |
| tabular | Color variegation | 5 | −0.05 [−1.13, 0.71] | −1.27 [−1.73, −0.82] | no |
| tabular | Color variegation | 10 | −0.13 [−1.22, 0.67] | −1.31 [−1.79, −0.81] | no |
| tabular | Size | 1 | +0.35 [−0.43, 0.88] | −0.47 [−0.73, −0.14] | no |
| tabular | Size | 5 | +0.34 [−0.52, 0.88] | −0.55 [−0.88, −0.15] | no |
| tabular | Size | 10 | +0.29 [−0.60, 0.91] | −0.58 [−0.96, −0.13] | no |
| tabular | Lesion-skin contrast | 1 | −0.11 [−1.27, 0.72] | −1.61 [−2.14, −1.15] | no |
| tabular | Lesion-skin contrast | 5 | −0.57 [−1.84, 0.33] | −1.84 [−2.40, −1.31] | no |
| tabular | Lesion-skin contrast | 10 | −0.61 [−1.90, 0.32] | −1.88 [−2.45, −1.33] | no |
| image | Color variegation | 1 | +0.78 [−0.43, 1.52] | −0.70 [−1.27, −0.45] | no |
| image | Color variegation | 5 | +0.13 [−1.08, 1.02] | −0.81 [−1.46, −0.52] | no |
| image | Color variegation | 10 | +0.34 [−0.91, 1.25] | −0.84 [−1.55, −0.53] | no |
| image | Size | 1 | +1.14 [0.28, 1.69] | −0.31 [−0.70, −0.13] | yes |
| image | Size | 5 | +1.09 [0.21, 1.69] | −0.29 [−0.73, −0.06] | yes |
| image | Size | 10 | +1.34 [0.35, 2.00] | −0.31 [−0.82, −0.04] | yes |
| image | Lesion-skin contrast | 1 | +0.08 [−1.33, 0.99] | −1.14 [−1.89, −0.82] | no |
| image | Lesion-skin contrast | 5 | −0.77 [−2.12, 0.22] | −1.27 [−2.10, −0.90] | no |
| image | Lesion-skin contrast | 10 | −0.66 [−2.02, 0.33] | −1.31 [−2.19, −0.92] | no |

In Table S64, the cutoff is the 1st percentile of σ̂ among verified training lesions, which 68 percent of test lesions reach. Intervals are patient bootstrap intervals conditional on the fitted models. The tagged rows keep the learners fixed and change only the evaluation law, to *F* = 1. Because *S* = 1 implies *F* = 1, no untagged lesion is verified. *F* is not a learner input, so this alone does not show at which inputs *g* is zero, and restricting the evaluation to tagged lesions does not ensure the class support of Proposition 1.

**TABLE S64. Learned contrasts on all test lesions, on those above the verification-propensity cutoff and on manually tagged ones.**

| Features | Population (share of test) | Concept | Δ_M0 [95% interval] | Δ_M2 [95% interval] | Share of resamples with opposite signs |
| --- | --- | --- | --- | --- | ---: |
| tabular | all test lesions (100 percent) | Color variegation | +1.02 [0.77, 1.28] | −0.95 [−1.08, −0.83] | 1.000 |
| tabular | all test lesions (100 percent) | Size | +0.65 [0.47, 0.87] | −0.46 [−0.56, −0.37] | 1.000 |
| tabular | all test lesions (100 percent) | Lesion-skin contrast | +0.52 [0.19, 0.85] | −1.50 [−1.65, −1.34] | 1.000 |
| tabular | σ̂ at or above the 1st-percentile cutoff (68 percent) | Color variegation | +0.35 [0.06, 0.66] | −1.04 [−1.18, −0.90] | 0.991 |
| tabular | σ̂ at or above the 1st-percentile cutoff (68 percent) | Size | +0.35 [0.16, 0.56] | −0.47 [−0.59, −0.34] | 1.000 |
| tabular | σ̂ at or above the 1st-percentile cutoff (68 percent) | Lesion-skin contrast | −0.11 [−0.48, 0.28] | −1.61 [−1.78, −1.44] | 0.273 |
| tabular | manually tagged lesions (6 percent) | Color variegation | −0.22 [−0.55, 0.12] | −0.97 [−1.15, −0.74] | 0.105 |
| tabular | manually tagged lesions (6 percent) | Size | +0.59 [0.24, 0.93] | −0.36 [−0.61, −0.09] | 0.998 |
| tabular | manually tagged lesions (6 percent) | Lesion-skin contrast | −1.64 [−2.06, −1.26] | −1.75 [−1.92, −1.56] | 0.000 |
| image | all test lesions (100 percent) | Color variegation | +1.64 [1.38, 1.86] | −0.66 [−0.76, −0.56] | 1.000 |
| image | all test lesions (100 percent) | Size | +1.56 [1.31, 1.87] | −0.32 [−0.40, −0.26] | 1.000 |
| image | all test lesions (100 percent) | Lesion-skin contrast | +1.01 [0.63, 1.36] | −1.07 [−1.21, −0.96] | 1.000 |
| image | σ̂ at or above the 1st-percentile cutoff (68 percent) | Color variegation | +0.78 [0.45, 1.09] | −0.70 [−0.81, −0.59] | 1.000 |
| image | σ̂ at or above the 1st-percentile cutoff (68 percent) | Size | +1.14 [0.87, 1.43] | −0.31 [−0.39, −0.23] | 1.000 |
| image | σ̂ at or above the 1st-percentile cutoff (68 percent) | Lesion-skin contrast | +0.08 [−0.31, 0.46] | −1.14 [−1.28, −1.01] | 0.665 |
| image | manually tagged lesions (6 percent) | Color variegation | +1.32 [0.92, 1.69] | −0.77 [−0.94, −0.57] | 1.000 |
| image | manually tagged lesions (6 percent) | Size | +1.95 [1.58, 2.33] | −0.39 [−0.61, −0.15] | 1.000 |
| image | manually tagged lesions (6 percent) | Lesion-skin contrast | +0.03 [−0.55, 0.56] | −1.23 [−1.41, −1.04] | 0.503 |

**Other estimates of σ.** The retained lesions depend on the estimate of σ. Proposition 2 defines σ on each learner's input, so the perceptron trained on that input is the theory-matched definition. The tabular gradient-boosting estimate is a common restriction for both families and the only one with joint intervals. Script `vr37_overlap_sigma.py` repeated the overlap analysis with two further estimates: perceptrons trained on the tabular or on the image features, Platt-calibrated on validation data and averaged over seeds 0 to 2. It also reran the common estimate under the same procedure, with the original fits of M0 and M2 averaged over seeds 0 to 2 and 2,000 bootstrap resamples of test patients. These intervals condition on the fitted learners and are narrower than the joint intervals of Table S63. Table S65 reports the share of test lesions retained and the share that changed membership relative to the common estimate. With the learners held fixed, color variegation kept separate 95 percent intervals at the 1st percentile under all three estimates, and in 5 of 9 settings with tabular and 5 of 9 with image features. With σ̂ fitted on the learner's own input, its M0 contrast was between −0.82 and −0.29 at the 5th and 10th percentiles, the same sign as M2. With σ̂ fitted on image features, the tabular-feature M0 contrast stayed between +0.85 and +1.10. Size with image features kept separate intervals in all nine settings. The result for color variegation thus depends on the estimate of σ.

In Table S65, learners are fixed and test patients are resampled 2,000 times.

**TABLE S65. Verification-propensity-restricted analysis under three estimates of σ, test-patient bootstrap conditional on the fitted learners.**

| Features | Estimate of σ | Threshold | Test retained | Changed membership | Color Δ_M0 [95% interval] | Color Δ_M2 [95% interval] | Signs separated at 95%: color / size / contrast |
| --- | --- | ---: | ---: | ---: | --- | --- | --- |
| tabular | gradient boosting, tabular (common) | 1st | 0.68 | 0.00 | +0.35 [0.05, 0.67] | −1.04 [−1.18, −0.91] | yes / yes / no |
| tabular | gradient boosting, tabular (common) | 5th | 0.36 | 0.00 | −0.05 [−0.41, 0.35] | −1.27 [−1.44, −1.08] | no / yes / no |
| tabular | gradient boosting, tabular (common) | 10th | 0.23 | 0.00 | −0.13 [−0.52, 0.32] | −1.31 [−1.51, −1.08] | no / no / no |
| tabular | perceptron, tabular | 1st | 0.62 | 0.23 | +0.23 [0.06, 0.42] | −1.07 [−1.20, −0.94] | yes / yes / no |
| tabular | perceptron, tabular | 5th | 0.28 | 0.19 | −0.40 [−0.60, −0.18] | −1.30 [−1.46, −1.13] | no / yes / no |
| tabular | perceptron, tabular | 10th | 0.19 | 0.13 | −0.68 [−0.92, −0.44] | −1.38 [−1.57, −1.19] | no / no / no |
| tabular | perceptron, image | 1st | 0.73 | 0.28 | +0.85 [0.60, 1.12] | −1.02 [−1.15, −0.90] | yes / yes / no |
| tabular | perceptron, image | 5th | 0.42 | 0.31 | +0.88 [0.59, 1.18] | −1.13 [−1.27, −0.99] | yes / yes / no |
| tabular | perceptron, image | 10th | 0.22 | 0.23 | +1.10 [0.73, 1.48] | −1.21 [−1.37, −1.04] | yes / yes / yes |
| image | gradient boosting, tabular (common) | 1st | 0.68 | 0.00 | +0.78 [0.45, 1.07] | −0.70 [−0.80, −0.59] | yes / yes / no |
| image | gradient boosting, tabular (common) | 5th | 0.36 | 0.00 | +0.13 [−0.36, 0.52] | −0.81 [−0.94, −0.67] | no / yes / no |
| image | gradient boosting, tabular (common) | 10th | 0.23 | 0.00 | +0.34 [−0.20, 0.78] | −0.84 [−1.00, −0.68] | no / yes / no |
| image | perceptron, tabular | 1st | 0.62 | 0.23 | +1.23 [0.97, 1.49] | −0.74 [−0.85, −0.64] | yes / yes / yes |
| image | perceptron, tabular | 5th | 0.28 | 0.19 | +0.84 [0.52, 1.15] | −0.90 [−1.04, −0.76] | yes / yes / no |
| image | perceptron, tabular | 10th | 0.19 | 0.13 | +0.70 [0.32, 1.07] | −0.95 [−1.12, −0.78] | yes / yes / no |
| image | perceptron, image | 1st | 0.73 | 0.28 | +0.68 [0.46, 0.85] | −0.69 [−0.80, −0.59] | yes / yes / no |
| image | perceptron, image | 5th | 0.42 | 0.31 | −0.29 [−0.54, −0.06] | −0.76 [−0.88, −0.64] | no / yes / no |
| image | perceptron, image | 10th | 0.22 | 0.23 | −0.82 [−1.10, −0.56] | −0.83 [−0.98, −0.69] | no / yes / no |

**Composition of the retained test lesions.** Restricting the test population to σ̂ ≥ *c* changes the joint distribution of the concepts within each tertile, so Δ can change even when the prediction function does not. Within each tertile, script `vr40_support_composition.py` reweights the retained lesions by the inverse of their estimated probability of being retained given the five standardized concepts. That probability comes from a logistic model fitted on the lesions of the tertile in the full test population, and the weights are truncated at their 99th percentile. The reweighted contrast compares retained lesions with the concept composition of the full population. Intervals come from 300 test-patient bootstrap resamples, refitting the weighting model, conditional on the fitted learners. Table S66 reports color variegation. The reweighting did not restore the full-population M0 contrast in any setting, and M2 stayed negative. It changed the sign of the M0 point contrast in 4 of 18 settings, all with a σ̂ on the tabular features. With tabular features and the common estimate at the 10th percentile, it moved from −0.13 to +0.22 [−0.17, 0.78]. In three settings with image features it moved from positive to negative. The sign thus has to be read with the estimate of σ and the threshold. Residual imbalance remained after the reweighting (Table S68). This weighting model does not balance unmeasured appearance, patient or site variables. The analysis changes the evaluation population and does not isolate extrapolation by M2.

In Table S66, reweighting targets the full-population concept composition within each tertile, and original fits are averaged over seeds 0 to 2. Learners are fixed; 300 resamples of test patients refit only the weighting model.

**TABLE S66. Contrasts of color variegation among the retained test lesions, unweighted and reweighted.**

| Features | Estimate of σ | Threshold | Share of test | M0: unweighted / reweighted [95% interval] | M2: unweighted / reweighted [95% interval] |
| --- | --- | ---: | ---: | --- | --- |
| tabular | full population | none | 1.00 | +1.02 [0.75, 1.27] | −0.95 [−1.07, −0.84] |
| tabular | perceptron, tabular | 1st | 0.62 | +0.23 / +0.23 [0.04, 0.40] | −1.07 / −1.02 [−1.15, −0.91] |
| tabular | perceptron, tabular | 5th | 0.28 | −0.40 / −0.40 [−0.60, −0.20] | −1.30 / −1.18 [−1.33, −1.05] |
| tabular | perceptron, tabular | 10th | 0.19 | −0.68 / −0.44 [−0.79, −0.10] | −1.38 / −1.25 [−1.45, −1.07] |
| tabular | perceptron, image | 1st | 0.73 | +0.85 / +0.78 [0.53, 1.03] | −1.02 / −0.98 [−1.10, −0.87] |
| tabular | perceptron, image | 5th | 0.42 | +0.88 / +0.63 [0.36, 0.87] | −1.13 / −1.04 [−1.16, −0.92] |
| tabular | perceptron, image | 10th | 0.22 | +1.10 / +0.58 [0.29, 0.85] | −1.21 / −1.05 [−1.19, −0.90] |
| tabular | gradient boosting, tabular | 1st | 0.68 | +0.35 / +0.26 [−0.01, 0.54] | −1.04 / −1.02 [−1.15, −0.90] |
| tabular | gradient boosting, tabular | 5th | 0.36 | −0.05 / −0.12 [−0.39, 0.16] | −1.27 / −1.10 [−1.23, −0.95] |
| tabular | gradient boosting, tabular | 10th | 0.23 | −0.13 / +0.22 [−0.17, 0.78] | −1.31 / −1.11 [−1.27, −0.90] |
| image | full population | none | 1.00 | +1.64 [1.41, 1.87] | −0.66 [−0.76, −0.55] |
| image | perceptron, tabular | 1st | 0.62 | +1.23 / +1.00 [0.78, 1.22] | −0.74 / −0.68 [−0.79, −0.57] |
| image | perceptron, tabular | 5th | 0.28 | +0.84 / +0.13 [−0.16, 0.38] | −0.90 / −0.76 [−0.89, −0.62] |
| image | perceptron, tabular | 10th | 0.19 | +0.70 / −0.44 [−0.96, −0.00] | −0.95 / −0.81 [−1.01, −0.62] |
| image | perceptron, image | 1st | 0.73 | +0.68 / +0.66 [0.45, 0.85] | −0.69 / −0.65 [−0.75, −0.55] |
| image | perceptron, image | 5th | 0.42 | −0.29 / −0.31 [−0.53, −0.10] | −0.76 / −0.68 [−0.79, −0.58] |
| image | perceptron, image | 10th | 0.22 | −0.82 / −0.82 [−1.07, −0.56] | −0.83 / −0.70 [−0.83, −0.60] |
| image | gradient boosting, tabular | 1st | 0.68 | +0.78 / +0.74 [0.42, 1.05] | −0.70 / −0.67 [−0.78, −0.56] |
| image | gradient boosting, tabular | 5th | 0.36 | +0.13 / −0.09 [−0.47, 0.34] | −0.81 / −0.66 [−0.78, −0.55] |
| image | gradient boosting, tabular | 10th | 0.23 | +0.34 / −0.30 [−0.68, 0.27] | −0.84 / −0.66 [−0.84, −0.51] |

**Marginal and conditional contrasts.** The tertile contrast is marginal over the other concepts. The same script also balanced the two tertiles of each primary concept on the other four concepts by inverse probability weighting on the full test population. Its target is a different estimand, the contrast with the other concepts held at a common distribution. Table S67 is a sensitivity analysis to this weighting. The balance diagnostics of Table S68 show large residual imbalance and few effective lesions, so the differences from the marginal contrast cannot be attributed to concept correlation alone. The primary estimand stays the marginal tertile contrast of Section III-B, which is not the effect of one concept with the others held fixed.

In Table S67, original fits are averaged over seeds 0 to 2. Learners are fixed; 300 resamples of test patients refit only the weighting model.

**TABLE S67. Marginal tertile contrasts and a weighting sensitivity analysis toward balance on the other concepts.**

| Features | Concept | Δ_M0: marginal / weighted toward the other concepts [95% interval] | Δ_M2: marginal / weighted toward the other concepts [95% interval] |
| --- | --- | --- | --- |
| tabular | Color variegation | +1.02 / +1.09 [0.75, 1.38] | −0.95 / −0.42 [−0.63, −0.19] |
| tabular | Size | +0.65 / −0.06 [−0.37, 0.21] | −0.46 / −0.07 [−0.33, 0.17] |
| tabular | Lesion-skin contrast | +0.52 / −1.12 [−1.61, −0.68] | −1.50 / −0.59 [−0.79, −0.40] |
| image | Color variegation | +1.64 / +0.73 [−0.29, 1.71] | −0.66 / −0.07 [−0.25, 0.11] |
| image | Size | +1.56 / +0.09 [−0.55, 0.77] | −0.32 / +0.30 [0.12, 0.51] |
| image | Lesion-skin contrast | +1.01 / +0.35 [−0.36, 0.89] | −1.07 / −0.06 [−0.25, 0.13] |

**Balance achieved by the weights.** Script `vr54_scope_checks.py` recomputed the weights of Tables S66 and S67 and measured balance on the five standardized concepts. For the contrasts among retained lesions, the reference is the full tertile, and the largest absolute standardized mean difference is taken over the five concepts. For color variegation the weights reached a largest difference of at most 0.11 in six of the nine settings. In the other three, all with a σ̂ on the tabular features at the 5th or 10th percentile, differences of 0.35 to 0.90 remained, and the effective sample size of the lower tertile fell to 288 to 1,624 lesions. In two of them, both at the 10th percentile, weighting increased the largest difference, from 0.35 to 0.70 with the common σ̂ and from 0.51 to 0.90 with the tabular perceptron. The reweighted values of those settings are therefore sensitivity values only. The contrast balanced on the other four concepts left largest differences between the tertiles of 0.24 for color variegation and 1.45 for size, with about 230 to 250 effective lesions in the lower tertile, so those balanced values are not interpretable as balanced contrasts.

In Table S68, differences are in units of the standard deviation of the reference distribution, and the effective sample size is Kish's.

**TABLE S68. Balance of the reweighted contrasts among retained lesions and of the balanced contrasts.**

| Concept | Estimate of σ | Threshold | Tertile | Supported / all lesions | Largest standardized difference, unweighted / weighted | Effective sample size |
| --- | --- | ---: | --- | --- | --- | ---: |
| Color variegation | common, gradient boosting on tabular features | 1st percentile | lower | 13,066 / 27,316 | 0.08 / 0.01 | 12,914 |
| Color variegation | common, gradient boosting on tabular features | 1st percentile | upper | 23,577 / 25,451 | 0.07 / 0.00 | 23,092 |
| Color variegation | common, gradient boosting on tabular features | 5th percentile | lower | 4,508 / 27,316 | 0.18 / 0.11 | 4,078 |
| Color variegation | common, gradient boosting on tabular features | 5th percentile | upper | 17,042 / 25,451 | 0.28 / 0.04 | 12,068 |
| Color variegation | common, gradient boosting on tabular features | 10th percentile | lower | 2,413 / 27,316 | 0.35 / 0.70 | 1,325 |
| Color variegation | common, gradient boosting on tabular features | 10th percentile | upper | 12,163 / 25,451 | 0.46 / 0.09 | 6,371 |
| Color variegation | perceptron on tabular features | 1st percentile | lower | 14,164 / 27,316 | 0.19 / 0.07 | 11,712 |
| Color variegation | perceptron on tabular features | 1st percentile | upper | 20,455 / 25,451 | 0.13 / 0.01 | 19,434 |
| Color variegation | perceptron on tabular features | 5th percentile | lower | 4,792 / 27,316 | 0.39 / 0.35 | 1,624 |
| Color variegation | perceptron on tabular features | 5th percentile | upper | 12,721 / 25,451 | 0.35 / 0.04 | 8,939 |
| Color variegation | perceptron on tabular features | 10th percentile | lower | 2,659 / 27,316 | 0.51 / 0.90 | 288 |
| Color variegation | perceptron on tabular features | 10th percentile | upper | 9,546 / 25,451 | 0.50 / 0.07 | 5,490 |
| Color variegation | perceptron on image features | 1st percentile | lower | 17,333 / 27,316 | 0.03 / 0.00 | 17,302 |
| Color variegation | perceptron on image features | 1st percentile | upper | 21,479 / 25,451 | 0.07 / 0.00 | 21,319 |
| Color variegation | perceptron on image features | 5th percentile | lower | 7,993 / 27,316 | 0.07 / 0.01 | 7,951 |
| Color variegation | perceptron on image features | 5th percentile | upper | 14,897 / 25,451 | 0.19 / 0.01 | 14,013 |
| Color variegation | perceptron on image features | 10th percentile | lower | 3,616 / 27,316 | 0.07 / 0.01 | 3,587 |
| Color variegation | perceptron on image features | 10th percentile | upper | 8,766 / 25,451 | 0.34 / 0.03 | 7,199 |
| Size | common, gradient boosting on tabular features | 1st percentile | lower | 14,351 / 26,841 | 0.22 / 0.02 | 13,426 |
| Size | common, gradient boosting on tabular features | 1st percentile | upper | 22,459 / 26,150 | 0.14 / 0.01 | 20,958 |
| Size | common, gradient boosting on tabular features | 5th percentile | lower | 5,529 / 26,841 | 0.45 / 0.14 | 3,643 |
| Size | common, gradient boosting on tabular features | 5th percentile | upper | 15,510 / 26,150 | 0.40 / 0.07 | 9,147 |
| Size | common, gradient boosting on tabular features | 10th percentile | lower | 2,937 / 26,841 | 0.58 / 0.43 | 1,147 |
| Size | common, gradient boosting on tabular features | 10th percentile | upper | 11,378 / 26,150 | 0.59 / 0.12 | 4,943 |
| Size | perceptron on tabular features | 1st percentile | lower | 15,949 / 26,841 | 0.08 / 0.02 | 14,767 |
| Size | perceptron on tabular features | 1st percentile | upper | 18,286 / 26,150 | 0.27 / 0.02 | 15,339 |
| Size | perceptron on tabular features | 5th percentile | lower | 5,919 / 26,841 | 0.24 / 0.10 | 4,112 |
| Size | perceptron on tabular features | 5th percentile | upper | 10,817 / 26,150 | 0.61 / 0.08 | 5,343 |
| Size | perceptron on tabular features | 10th percentile | lower | 3,368 / 26,841 | 0.41 / 0.23 | 1,638 |
| Size | perceptron on tabular features | 10th percentile | upper | 8,196 / 26,150 | 0.76 / 0.12 | 3,259 |
| Size | perceptron on image features | 1st percentile | lower | 18,111 / 26,841 | 0.07 / 0.00 | 17,959 |
| Size | perceptron on image features | 1st percentile | upper | 21,041 / 26,150 | 0.10 / 0.00 | 20,657 |
| Size | perceptron on image features | 5th percentile | lower | 8,794 / 26,841 | 0.22 / 0.01 | 8,404 |
| Size | perceptron on image features | 5th percentile | upper | 14,305 / 26,150 | 0.25 / 0.01 | 12,891 |
| Size | perceptron on image features | 10th percentile | lower | 3,862 / 26,841 | 0.25 / 0.03 | 3,636 |
| Size | perceptron on image features | 10th percentile | upper | 8,825 / 26,150 | 0.38 / 0.03 | 7,087 |
| Color variegation | weighted toward the other four concepts, full population | none | lower / upper | 27,316 / 25,451 | 1.66 / 0.24 | 228 / 6,501 |
| Size | weighted toward the other four concepts, full population | none | lower / upper | 26,841 / 26,150 | 1.76 / 1.45 | 251 / 7,455 |

**PAD-UFES-20.** The release holds 2,298 images of 1,641 lesions from 1,373 patients, and each learner was trained and evaluated on images. Basal cell carcinoma, squamous cell carcinoma and melanoma form the malignant class, and actinic keratosis, nevus and seborrheic keratosis the non-malignant one. Placing actinic keratosis, a premalignant lesion, in the second class is a choice made for this analysis. The association analysis of Fig. S4 uses eleven features: six symptoms, an age tertile and four image measures. The learner analysis evaluates ten features, because age and body region enter the clinical learner as inputs and the age tertile is not evaluated separately. Patients were split 60/20/20 with a fixed seed. M0 was trained on all 1,402 training images with the recorded diagnosis, and M2 on the 814 biopsied training images. Both used L2-regularized logistic regression on frozen image features or on clinical features, namely age, body region and six symptoms, and were evaluated on the same 463 test images. Intervals and probabilities come from 200 joint bootstrap resamples of training and test patients, with refitting. Table S69 reports each feature. Every image has equal weight, so a lesion with several images contributes several. Categories classify point estimates, except that a feature with |Δ_M0| of at most 0.1 is labeled unresolved. This applies to image lesion-skin contrast, whose point estimates have opposite signs with both intervals containing zero. For image asymmetry and border irregularity, the M2 interval contains zero and opposite signs occurred in 19 and 39 percent of resamples, so their attenuation is not a stable conclusion.

In Table S69, both learners are refitted in each of 200 joint resamples of training and test patients.

**TABLE S69. Learned contrasts on PAD-UFES-20.**

| Feature | Δ_M0 [95% interval] | Δ_M2 [95% interval] | Category by point estimates | Share of resamples with opposite signs |
| --- | --- | --- | --- | ---: |
| Itch | +1.57 [1.04, 2.35] | +0.91 [0.27, 1.66] | attenuation | 0.00 |
| Grew | +2.64 [2.07, 3.39] | +2.32 [1.65, 3.28] | attenuation | 0.00 |
| Hurt | +3.35 [2.58, 4.37] | +1.76 [1.13, 2.74] | attenuation | 0.00 |
| Changed | +1.76 [0.51, 3.00] | +0.99 [−0.18, 2.19] | attenuation | 0.04 |
| Bleeding | +3.71 [3.18, 4.59] | +2.36 [1.86, 3.14] | attenuation | 0.00 |
| Elevation | +2.96 [2.36, 3.81] | +2.37 [1.80, 3.14] | attenuation | 0.00 |
| Image color variegation | +2.06 [1.47, 2.84] | +0.70 [0.22, 1.23] | attenuation | 0.00 |
| Image lesion-skin contrast | −0.06 [−0.64, 0.52] | +0.06 [−0.31, 0.59] | unresolved (Δ_M0 near 0) | 0.28 |
| Image asymmetry | +0.53 [−0.11, 1.13] | +0.21 [−0.26, 0.61] | attenuation | 0.19 |
| Image border irregularity | +0.73 [0.02, 1.33] | +0.09 [−0.50, 0.49] | attenuation | 0.39 |

**Features of the PAD-UFES-20 association analysis.** Script `vr6_pad_boundary.py` uses images as units, each with equal weight. Six symptoms are binary as recorded, with unknown values excluded feature by feature. Age is split at its tertiles. The four image measures come from `vl0_embed.py` on each image resized to 224 × 224. A lesion mask is the connected component at the image center of the region darker than an Otsu threshold on smoothed L\*, after morphological opening and hole filling. Color variegation is measured by √(var *a*\* + var *b*\*) inside the mask, lesion-skin contrast is the mean L\* outside minus inside, asymmetry is one minus the overlap of the mask with its mirror image about the principal axis, and border irregularity is perimeter²/(4π·area). Each is split at its tertiles, and the outer tertiles are compared. On ISIC-2024, the four retained proxies had Spearman correlations of 0.42 to 0.68 with the total-body-photography measurements, whereas the size proxy had −0.003, so size was excluded. An image without a valid mask gets missing proxies: the Otsu threshold fails, no component remains after opening, or the component has fewer than 30 pixels or more than 98 percent of the image. Such an image drops out of the image features, which happened for 1 of 2,298 PAD-UFES-20 images. *D*_rec is the recorded diagnosis: histopathology when biopsied and clinical diagnosis otherwise. It takes the place of *D* here. Every recorded malignancy was biopsied, so *A* = 1, δ = log *B*, and Lemma 1 holds exactly with observed quantities. Table S70 reports the eleven points of Fig. S4. If some clinically diagnosed lesions were malignant, *A* for latent disease could differ from one in either direction.

In Fig. S4, the PAD-UFES-20 features are placed at *A* = 1 for *D*_rec. Each ISIC-2024 path computes θ and δ exactly from whole-cohort counts for π₀¹ = 0.5 and *A* from 0.5 to 2. Every point satisfies θ − δ = log OR_{D|S}, so each path has slope one, keeps the verified-only sign and crosses θ = 0 at *A* = RR_Y. Open circles mark *A* = 1, which moves by less than 0.01 for π₀¹ from 0.25 to 1. The paths are sensitivity paths, not confidence intervals. The figure file is `figures/figS4_lemma1_plane.png`.

**Fig. S4.** ISIC-2024 and PAD-UFES-20 in the plane of Lemma 1.

In Table S70, images are counted in the two outer strata of each feature, or in the two answers of a symptom; intervals come from 2,000 patient-cluster resamples; the region is read from the unrounded point estimates; and the last column is the share of resamples in which the verified-only and full associations have opposite signs. Because *A* = 1, δ = log *B*.

**TABLE S70. The eleven PAD-UFES-20 features in the plane of Lemma 1.**

| Feature | Images compared | θ = log OR_D [95% interval] | δ = log *B* [95% interval] | Verified-only log OR_{D\|S} [95% interval] | Region of Lemma 1 at the point estimates | Resamples with reversed sign |
| --- | ---: | --- | --- | --- | --- | ---: |
| itch | 2,292 | +0.86 [0.64, 1.07] | +0.117 [−0.142, 0.390] | +0.74 [0.38, 1.07] | attenuation | 0.000 |
| grew | 1,896 | +1.74 [1.48, 2.01] | +0.175 [−0.180, 0.489] | +1.56 [1.14, 2.00] | attenuation | 0.000 |
| hurt | 2,288 | +2.29 [1.93, 2.68] | +1.188 [0.861, 1.453] | +1.10 [0.65, 1.65] | attenuation | 0.000 |
| changed | 1,902 | +1.53 [1.13, 1.99] | +0.916 [0.381, 1.263] | +0.61 [0.07, 1.35] | attenuation | 0.010 |
| bleed | 2,292 | +2.33 [2.02, 2.67] | +0.759 [0.340, 1.092] | +1.57 [1.15, 2.11] | attenuation | 0.000 |
| elevation | 2,296 | +1.67 [1.43, 1.92] | +0.285 [0.033, 0.550] | +1.38 [1.06, 1.73] | attenuation | 0.000 |
| age, upper against lower tertile | 1,584 | +0.76 [0.49, 1.02] | +0.294 [−0.037, 0.614] | +0.46 [0.06, 0.86] | attenuation | 0.008 |
| image color variegation | 1,532 | +2.01 [1.77, 2.27] | +0.750 [0.460, 1.044] | +1.26 [0.87, 1.65] | attenuation | 0.000 |
| image lesion-skin contrast | 1,532 | −0.15 [−0.36, 0.07] | +0.002 [−0.294, 0.293] | −0.15 [−0.52, 0.20] | amplification | 0.181 |
| image asymmetry | 1,532 | +0.57 [0.37, 0.78] | +0.266 [−0.022, 0.552] | +0.30 [−0.06, 0.66] | attenuation | 0.045 |
| image border irregularity | 1,532 | +0.39 [0.18, 0.64] | +0.130 [−0.122, 0.410] | +0.26 [−0.09, 0.60] | attenuation | 0.065 |

**Slope version of the gap.** A simpler check compares the slope of the learned logit gap on each concept, adjusted for covariates, with the logistic slope of the indicator *N* of a biopsied recorded negative. This descriptive approximation is not needed for Proposition 1. With ν = P(*N* = 1 | *x̃*) = (1 − *q*)*g*, logit ν − log *g* = log(1 − *q*) − log(1 − ν), which is small only where both *q* and ν are small, and logistic slopes are projections onto the fitted model class. Across the five concepts, the correlation between the two slopes, each fitted with one concept at a time, was 0.97 in each of the four learner families. With the five concepts entered jointly, it was 0.89 for the tabular perceptron, 0.21 for the image-feature perceptron, 0.34 for the linear probe and 0.86 for the fine-tuned network, and the signs agreed for 5, 3, 4 and 4 of the five concepts. Correlations over five fixed concepts are descriptive and are not inference over a population of concepts.

## S7. Plug-in estimates of the bounds for the disease target

**Proposition 2 on ISIC-2024.** The disease analyses use *Y* = *D*·*S* under the measurement assumption of Section III-A. The nuisance *q* was the Platt-calibrated M0 on the learner's input. For tabular features, σ was an out-of-fold gradient-boosting model on the same input, and the upper bound on disease risk is *p̄*. For image features, we use min{*q̂*/*s*, 1}, which needs no estimate of σ (Section S1). Isotonic estimates *q̂* are first bounded to [*q*_min, 1 − *q*_min], with *q*_min = 10⁻⁶. This happens before division by the floor and is part of the estimator. For every estimator, *q̂* and the upper bound are then clipped to [10⁻⁷, 1 − 10⁻⁷] before the logit, so the reported endpoints are ψ̂_L^ε and ψ̂_U^ε for the clipped target ψ_k^ε of Section S1. All sets in this section use the stratum formula, except the estimated-weight column of Table S73. Because *q* and σ are estimated, these are plug-in estimates of the endpoints and not the population set of Proposition 2. An estimated lower endpoint need not lie below the target (Section S1). Table S71 reports them at three floors with the plug-in tipping floor, the smallest floor on a grid of step 0.01 at which ψ̂_L^ε > 0 on the seed-averaged curve. It is written *ŝ*∗, and *s*∗ is kept for the oracle floor of Section S1. Table S23 gives the bootstrap stability thresholds for three estimates of *q*.

In Table S71, estimated endpoints are averaged over seeds 0 to 2 of the Platt-calibrated perceptron. They are close to Δ̂_q ± |log *s*_min|, as the expansion of Section S1 implies when *q̂*/*s*_min is small.

**TABLE S71. Clipped plug-in endpoints for the disease target on the learner's scale.**

| Features | Upper bound on disease risk | Concept | [ψ̂_L^ε, ψ̂_U^ε] at *s*_min = 0.5 | at *s*_min = 0.7 | at *s*_min = 0.9 | Plug-in tipping floor |
| --- | --- | --- | --- | --- | --- | ---: |
| tabular | *p̄* with σ̂ on the same input | Color variegation | [0.28, 1.67] | [0.62, 1.33] | [0.87, 1.08] | 0.38 |
| tabular | *p̄* with σ̂ on the same input | Size | [−0.07, 1.32] | [0.27, 0.98] | [0.52, 0.73] | 0.54 |
| tabular | *p̄* with σ̂ on the same input | Lesion-skin contrast | [−0.19, 1.20] | [0.14, 0.86] | [0.40, 0.61] | 0.61 |
| image | min{*q̂*/*s*_min, 1} | Color variegation | [0.04, 1.43] | [0.38, 1.09] | [0.63, 0.84] | 0.49 |
| image | min{*q̂*/*s*_min, 1} | Size | [0.00, 1.39] | [0.34, 1.06] | [0.59, 0.80] | 0.50 |
| image | min{*q̂*/*s*_min, 1} | Lesion-skin contrast | [−0.24, 1.15] | [0.09, 0.81] | [0.35, 0.56] | 0.64 |

**Without a floor.** From *Y* = *D*·*S* alone, *q* ≤ *p* ≤ *q* + 1 − σ (Section S1). Script `vr69_stored_checks.py` computed the plug-in set of this bound for the three primary concepts and the three estimates of *q* of the original fits, after inspection (Table S72). For tabular features, σ̂ is the out-of-fold gradient-boosting estimate used above. For image features, it is a Platt-calibrated perceptron for *S* on the image input, averaged over three seeds (`vr40_support_composition.py`). It is not out-of-fold, but the endpoints use test lesions only. The upper bound on risk is min{1, *q̂* + 1 − σ̂}, then clipped to [ε, 1 − ε]. Fifteen of the 18 specifications pair *q̂* and σ̂ on one input: the nine with tabular features and the six with image features and a perceptron *q̂*. In the other three, gradient boosting fitted *q̂* on the 64 principal components *Z* of the image features, whereas σ̂ uses the full image input. That *q̂* targets *q*_Z = P(*Y* = 1 | *Z*), and *q*_Z ≤ σ need not hold even for the true functions. Take two inputs with the same *Z* and equal weight, with (*q*, σ) equal to (0.18, 0.20) and (0.02, 0.03): then *q*_Z = 0.10 exceeds σ = 0.03 at the second. These three sets are a descriptive check with two levels of information and are summarized apart. In the fifteen, every lower endpoint lay below −15 and every upper endpoint above 14, whereas Δ̂_q lay between 0.17 and 1.29. None excluded zero. The lower endpoint is the mean clipped logit of *q̂* in the upper tertile minus that of the bound in the lower tertile. For color variegation with Platt *q̂*, these were −8.44 and +9.68 with tabular features and −7.32 and +8.16 with image features. The bound was at least 0.99 for 98.2 to 98.7 percent of lower-tertile test lesions, and only 0.27 percent of the test lesions have linked histopathology. The upper clip was reached less often: at 18.5 and 7.4 percent of lower-tertile lesions in these two configurations, and at 7.2 to 81.0 percent across the fifteen. At these lesions *q̂* + 1 − σ̂ ≥ 1 − ε. Lesions at the clip with *q̂* ≤ σ̂ made up at most 0.02 percent of a tertile. The others have *q̂* > σ̂, a strict violation of *q* ≤ σ by two separately fitted nuisances on one input. Capping the bound at one and raising σ̂ to max{*q̂*, σ̂} are the same operation, so the second is not a separate check. To see whether the sign stays open only through risks near one, the upper bound was replaced by max{*q̂*, min{*q̂* + 1 − σ̂, 0.99}}, with the same ε (`vr71_stored_checks.py`). This capped set is a subset of the plug-in set. It contained zero in all fifteen, with lower endpoints between −14.7 and −11.4 and upper endpoints between 11.6 and 15.4. For color variegation with Platt *q̂* it was [−13.0, 13.9] with tabular and [−11.9, 12.6] with image features. The three mixed-input sets also contained zero, capped or not. Their bound was at least 0.99 for 96.5 to 97.1 percent of lower-tertile lesions, and *q̂* exceeded σ̂ at 42.0 to 46.4 percent of them, which is not evidence that the two nuisances are incompatible. The capped bound stays at *q̂* where *q̂* exceeds 0.99. No lesion of an outer tertile had such a *q̂* with the two perceptron estimates, and at most three per tertile had one with gradient boosting (`vr72_stored_checks.py`). Apart from these lesions, risks above 0.99 are not needed for both signs in the fitted specifications. We assign no share of the width to the clip, to rare verification or to rare events. These are plug-in sets of the fitted specifications, with the limits stated in Section S1. They do not show that the oracle set of the source law contains zero. Where verification is frequent, the second branch alone can exclude zero, as in the example of Section S1.

**What the observed law implies for a floor.** From *p* ≤ *q* + 1 − σ, *s* = *q*/*p* ≥ *q*/(*q* + 1 − σ) wherever *q* > 0. This lower bound is sharp and needs only *Y* = *D*·*S*. A pointwise floor *s*_min therefore follows from the observed law only if the bound is at least *s*_min almost everywhere on {*q* > 0} under the evaluation law. On a fixed test sample, this condition concerns the oracle values at the test inputs. Where *q* = 0 and σ < 1, the observed law allows disease among the unverified lesions, with *s* = 0, so no positive floor follows from it. Where *q* = 0 and σ = 1, the risk is zero and a floor is vacuous. No observed law refutes a floor, because *p* = *q* satisfies each. Script `vr72_stored_checks.py` computed the fitted value *q̂*/min{1, *q̂* + 1 − σ̂} of the bound at the test lesions, with the nuisances of Table S72, after inspection. For color variegation with Platt *q̂*, it was below 0.01 for 98.6 and 99.0 percent of lower-tertile test lesions with tabular and image features, with medians of 0.00008 and 0.00030. Across the fifteen specifications with *q̂* and σ̂ on one input, it was below 0.01 for 98.2 to 99.6 percent of lower-tertile lesions, and it reached the plug-in tipping floor of the same specification for at most 0.03 percent. In the three mixed-input specifications it was below 0.01 for 99.6 to 99.8 percent. These shares describe the fitted functions. Separately fitted *q̂* and σ̂ can violate *q* ≤ σ, and the cap at one only keeps the value a probability. How close the fitted value lies to the oracle bound depends on the error of both nuisances, which this check does not assess. The diagnostic verifies none of the floors examined in Table 2 and Table S23. A floor remains an assumption about lesions whose disease status the release does not record.

In Table S72, endpoints are averaged over seeds 0 to 2 and use the stratum formula with the bound min{1, *q̂* + 1 − σ̂} in place of *p̄*, clipped to [10⁻⁷, 1 − 10⁻⁷]. The estimate σ̂ is the out-of-fold gradient-boosting fit for tabular features and the Platt-calibrated perceptron for image features. The capped set replaces the upper bound by max{*q̂*, min{*q̂* + 1 − σ̂, 0.99}} and comes from `vr71_stored_checks.py`. The last two columns come from `vr70_stored_checks.py`. The upper clip is reached where the bound is at least 1 − 10⁻⁷. In the three image rows with gradient boosting, *q̂* was fitted on 64 principal components and σ̂ on the full image input. These rows are a descriptive check with two levels of information, and their last column does not measure a violation of *q* ≤ σ.

**TABLE S72. Clipped plug-in endpoints without a floor on malignant verification.**

| Features | Concept | Estimate of *q* | Δ̂_q | [ψ̂_L^ε, ψ̂_U^ε] without a floor | The same, bound capped at 0.99 | Test lesions with bound ≥ 0.99, lower / upper tertile (percent) | Test lesions at the upper clip, lower / upper tertile (percent) |
| --- | --- | --- | ---: | --- | --- | --- | --- |
| tabular | Color variegation | perceptron, Platt | 0.98 | [−18.1, 16.9] | [−13.0, 13.9] | 98.6 / 91.1 | 18.5 / 9.5 |
| tabular | Color variegation | perceptron, isotonic | 1.29 | [−18.6, 18.3] | [−14.2, 15.4] | 98.6 / 91.2 | 11.6 / 8.6 |
| tabular | Color variegation | gradient boosting, Platt | 0.30 | [−21.3, 16.8] | [−11.4, 11.6] | 98.5 / 89.3 | 81.0 / 34.1 |
| tabular | Size | perceptron, Platt | 0.63 | [−18.2, 16.9] | [−13.2, 13.8] | 98.3 / 91.0 | 19.1 / 9.0 |
| tabular | Size | perceptron, isotonic | 0.87 | [−18.8, 18.2] | [−14.4, 15.2] | 98.3 / 91.2 | 12.1 / 8.1 |
| tabular | Size | gradient boosting, Platt | 0.31 | [−20.8, 17.6] | [−11.4, 11.6] | 98.2 / 89.3 | 76.4 / 42.6 |
| tabular | Lesion-skin contrast | perceptron, Platt | 0.50 | [−18.4, 16.7] | [−13.4, 13.9] | 98.7 / 91.3 | 17.3 / 7.6 |
| tabular | Lesion-skin contrast | perceptron, isotonic | 0.68 | [−19.0, 18.0] | [−14.7, 15.3] | 98.7 / 91.4 | 11.2 / 6.7 |
| tabular | Lesion-skin contrast | gradient boosting, Platt | 0.17 | [−21.2, 16.8] | [−11.5, 11.6] | 98.4 / 90.1 | 79.5 / 33.5 |
| image | Color variegation | perceptron, Platt | 0.73 | [−15.5, 15.3] | [−11.9, 12.6] | 98.7 / 94.0 | 7.4 / 7.2 |
| image | Color variegation | perceptron, isotonic | 0.56 | [−15.9, 15.2] | [−11.9, 12.4] | 98.7 / 93.8 | 13.5 / 9.0 |
| image | Color variegation | gradient boosting, Platt, PCA-64 | 0.15 | [−18.1, 15.6] | [−11.5, 11.6] | 97.1 / 91.1 | 46.4 / 23.8 |
| image | Size | perceptron, Platt | 0.70 | [−15.3, 15.4] | [−11.9, 12.6] | 98.7 / 93.8 | 7.2 / 7.3 |
| image | Size | perceptron, isotonic | 0.57 | [−15.6, 15.4] | [−11.8, 12.4] | 98.6 / 93.7 | 12.2 / 10.4 |
| image | Size | gradient boosting, Platt, PCA-64 | 0.19 | [−17.6, 16.1] | [−11.5, 11.6] | 97.1 / 90.1 | 42.0 / 28.5 |
| image | Lesion-skin contrast | perceptron, Platt | 0.45 | [−15.6, 15.0] | [−12.1, 12.5] | 98.6 / 93.8 | 7.6 / 6.0 |
| image | Lesion-skin contrast | perceptron, isotonic | 0.33 | [−15.9, 15.0] | [−12.0, 12.3] | 98.6 / 93.6 | 13.0 / 8.1 |
| image | Lesion-skin contrast | gradient boosting, Platt, PCA-64 | 0.05 | [−18.0, 15.4] | [−11.6, 11.6] | 96.5 / 91.5 | 44.9 / 22.5 |

**Estimated-weight approximation for the image-feature target.** Script `vr42_sharp_weighted.py` refitted M0 with seeds 0 to 2 and Platt calibration; `vr59_image_bounds.py` computed the image rows with the bound without σ and the same resamples. P(*t* | *x̃*) was estimated by gradient boosting on the tabular features or on 64 principal components of the image features, cross-fitted over five folds of test patients. On the seed-averaged curve, the scripts then computed the stratum formula and an estimated-weight version. This version keeps the stratum averages over the outer-tertile test lesions but gives each lesion the endpoint selected by the sign of its estimated weight. Stability thresholds use 1,000 test-patient resamples conditional on the fitted learners and weights, so they are not comparable to the refitted stability thresholds of Table S23. Table S73 reports the results. The agreement column is the share of outer-tertile test lesions whose estimated weight has the sign of their observed stratum. Because the stratum is not a function of the image input, the sign of *a*_k need not match a lesion's observed stratum. This share measures how well the input predicts the stratum; it is not the accuracy of the weight sign. The estimated-weight result is exploratory. Write â for the estimated weight of a lesion, and let *L*_w equal logit *q̂* where â > 0 and the logit of the upper risk bound elsewhere. The last column of Table S73 is the mean of *L*_w over upper-tertile test lesions minus its mean over lower-tertile ones. The stratum formula instead takes logit *q̂* in the whole upper tertile and the upper bound in the whole lower one. Each lesion whose weight sign departs from its stratum raises the value, so the last column is never below the stratum formula. With *Z* the 64 components, which are a function of *X̃*, the estimated weight targets *a*_k^Z(*Z*) = E_E[*a*_k(*X̃*) | *Z*]. It equals the full-input weight if and only if *a*_k(*X̃*) = E_E[*a*_k(*X̃*) | *Z*] almost surely. P_E(*t* | *X̃*) = P_E(*t* | *Z*) is sufficient for this but not necessary, because *a*_k is a normalized difference of two stratum probabilities. The condition can fail in the population even with perfectly estimated weights. Let *X̃* = (*Z*, *Z*′), with *Z* constant and *Z*′ fixing the stratum, recorded-label risks of 0.10 and 0.20 in the lower and upper tertile, and no second branch. The proxy weight is zero everywhere, so every lesion receives the upper bound, and the estimated-weight value is logit(0.20/*s*_min) − logit(0.10/*s*_min). At *s*_min = 0.5 this is 0.98, whereas the sharp lower endpoint is logit 0.20 − logit 0.20 = 0. At *s*_min = 1 the bounds coincide and both values equal logit 0.20 − logit 0.10 ≈ 0.81. The last column is therefore not a lower bound for the full-input target. Its lower tipping floors do not show that the sharp set of that target is narrower.

In Table S73, M0 is Platt-calibrated, and stability thresholds resample test patients only, with the learners and weights fixed, unlike the refitted thresholds of Table 2. Both columns average over the outer-tertile test lesions of each observed stratum. They differ in the endpoint given to a lesion: by its observed stratum in the first, and by the sign of its estimated weight in the second. The stratum formula is computed on the test sample. In the image rows, the last column uses PCA-based proxy weights from gradient boosting on 64 principal components of the image features, and in the tabular rows weights estimated from the tabular features. It approximates the full-input weights only under the condition stated above, and its finite-sample validity is not established. It does not narrow the bounds of the test-sample target or of the full-input population target.

**TABLE S73. Plug-in tipping floor from the stratum formula and an estimated-weight approximation.**

| Features | Concept | Agreement of estimated weight sign with observed stratum | Stratum formula on the test sample: point floor / stability threshold, test patients resampled | Estimated-weight version: point floor / stability threshold, test patients resampled |
| --- | --- | ---: | --- | --- |
| tabular | Color variegation | 1.00 | 0.38 / 0.47 | 0.38 / 0.47 |
| tabular | Size | 1.00 | 0.54 / 0.63 | 0.54 / 0.63 |
| tabular | Lesion-skin contrast | 1.00 | 0.61 / 0.80 | 0.61 / 0.80 |
| image | Color variegation | 0.79 | 0.49 / 0.54 | 0.29 / 0.34 |
| image | Size | 0.74 | 0.50 / 0.55 | 0.24 / 0.29 |
| image | Lesion-skin contrast | 0.87 | 0.64 / 0.74 | 0.55 / 0.66 |

**Inputs, branches and clipping.** For tabular features, σ̂ enters only through the second branch *q̂* + 1 − σ̂. For color variegation with Platt *q̂*, that branch was active for at most 0.02 percent of lower-tertile lesions at any floor from 0.3 to 1, and for none from 0.6 to 1. Replacing σ̂ by a Platt-calibrated perceptron on the same input, or dropping the branch, left the point floor at 0.38 (scripts `vr48_nuisance_audit.py` and `vr54_scope_checks.py`). Because *Y* ≤ *S*, *q* ≤ σ holds in the population when both condition on the same input. The two estimates are fitted separately, and *q̂* exceeded σ̂ for 12.7 percent of test lesions. There the second branch exceeds one and leaves the clipped bound unchanged. Isotonic calibration put 41.7 percent of tabular test lesions at its lower bound *q*_min = 10⁻⁶. Its point floor was 0.28, and 0.40 or 0.20 with a bound of 10⁻⁵ or 10⁻⁷, so this floor depends on an arbitrary constant. With image features the isotonic fit never reached its bound, and the three bounds gave the same floor.

Script `vr59_image_bounds.py` computed the image-feature bounds for the full release, those of Table 2 and of the tables listed for it in Table S86, with min{*q̂*/*s*, 1}, in the original fits and in 1,000 replicates with the patient draws and seeds of `vr30_q_bootstrap.py`. It reproduced the learned contrasts of that script exactly. The bound uses no estimate of σ. As a check only, we also computed *p̄* with the tabular σ̂, which does not condition on the image input. This gave the same sign of the lower endpoint at every grid floor in all 9,027 combinations of fit or replicate, primary concept and estimator of *q*, and changed the endpoint by at most 0.002 at floors from 0.2 up.

At a point floor, some lower-tertile lesions can have *q̂* ≥ *s*. For them the floor-only bound min{*q̂*/*s*, 1} equals one, and for image features the lower endpoint would be −∞ without clipping. For tabular features the second branch *q̂* + 1 − σ̂ can keep the two-branch bound below one, and the endpoint is then finite without clipping as well. Clipping caps a logit at log((1 − 10⁻⁷)/10⁻⁷), about 16.1. Table S74 counts the lesions with *q̂* ≥ *s*, then those among them whose final bound before clipping is at least 1 − ε, so that the upper clip binds. It also gives the part of the lesions with *q̂* ≥ *s* in the lower-stratum mean of the logit of the final bound. The floors of Table 2 are therefore floors for the clipped target.

In Table S74, tabular rows come from the refit of `vr55_checks.py`, with the final two-branch bound recomputed by `vr60_stored_checks.py`, and image rows from the original fits of `vr59_image_bounds.py`, both with seeds 0 to 2. The final bound before clipping is min{*q̂*/*s*, *q̂* + 1 − σ̂} for tabular and min{*q̂*/*s*, 1} for image features.

**TABLE S74. Lower-tertile lesions with *q̂* ≥ *s* at the point floor, and lesions whose final bound reaches the upper clip.**

| Features | Estimate of *q* | Concept | Point tipping floor | Lesions with *q̂* ≥ *s* at that floor, seeds 0 / 1 / 2 | Of these, final bound before clipping at or above 1 − ε, seeds 0 / 1 / 2 | Part of the lower-stratum mean from lesions with *q̂* ≥ *s*, largest over seeds |
| --- | --- | --- | ---: | --- | --- | ---: |
| tabular | perceptron, Platt | Color variegation | 0.38 | 2 / 1 / 1 | 1 / 0 / 0 | 0.0006 |
| tabular | perceptron, Platt | Size | 0.54 | 0 / 0 / 0 | 0 / 0 / 0 | 0.0000 |
| tabular | perceptron, isotonic | Color variegation | 0.28 | 2 / 0 / 3 | 1 / 0 / 2 | 0.0012 |
| tabular | perceptron, isotonic | Size | 0.43 | 2 / 0 / 2 | 1 / 0 / 1 | 0.0007 |
| tabular | gradient boosting, Platt | Color variegation | 0.75 | 6 / 9 / 3 | 6 / 9 / 3 | 0.0053 |
| tabular | gradient boosting, Platt | Size | 0.74 | 7 / 9 / 5 | 7 / 9 / 5 | 0.0054 |
| image | perceptron, Platt | Color variegation | 0.49 | 0 / 0 / 0 | 0 / 0 / 0 | 0.0000 |
| image | perceptron, Platt | Size | 0.50 | 0 / 0 / 0 | 0 / 0 / 0 | 0.0000 |
| image | perceptron, isotonic | Color variegation | 0.58 | 0 / 0 / 0 | 0 / 0 / 0 | 0.0000 |
| image | perceptron, isotonic | Size | 0.57 | 0 / 0 / 0 | 0 / 0 / 0 | 0.0000 |
| image | gradient boosting, Platt | Color variegation | 0.87 | 1 / 0 / 0 | 1 / 0 / 0 | 0.0006 |
| image | gradient boosting, Platt | Size | 0.83 | 1 / 0 / 0 | 1 / 0 / 0 | 0.0006 |

**Calibration and nuisance choices.** Script `vr25_psi_sensitivity.py` recomputed *ŝ*∗ on the original tabular fits with estimates built on the perceptron M0, and `vr59_image_bounds.py` did so for the image fits. Four vary the calibration: none, Platt (Platt, 2000), isotonic (Zadrozny & Elkan, 2002) or beta calibration (Kull et al., 2017). A fifth uses Platt calibration with both logits winsorized at the 1st and 99th percentiles. For tabular features, replacing σ̂ by a perceptron on the same input, raised to *q̂* where smaller, gave the Platt floors for all three concepts. On the logit scale a Platt slope multiplies the concept contrast, so the calibration step moves *ŝ*∗. Table S78 reports the results, and Table S23 gives gradient boosting under the bootstrap. Beta calibration and winsorizing left the Platt value almost unchanged. Isotonic calibration moved it by about 0.1. The uncalibrated image learner, whose Platt slope was about 0.45, lowered it to 0.17 for color variegation, 0.18 for size and 0.33 for lesion-skin contrast.

**Fit of the estimates of *q*.** Table S75 reports the test log-loss and Brier score of each estimate of *q* for the original fits, averaged over seeds 0 to 2. It also shows calibration by bins of predicted risk: the number of lesions and the expected and observed numbers of malignant lesions in each bin. Most test lesions fall below a predicted risk of 0.002, where the bins hold few malignant lesions, so these diagnostics cannot tell the estimates apart where ψ̂_L^ε is decided. Event counts by tertile in Table S76 are diagnostics, not tests: they ignore patient clustering and nuisance uncertainty. For the tabular input, *t* is a function of *x̃*, so a correct *q* matches the expected count of each tertile in the population. For image features *t* can carry information on *Y* beyond *x̃*, so even a correct *q* need not match it.

In Table S75, original fits are averaged over seeds 0 to 2.

**TABLE S75. Fit of the estimates of *q* on the test population.**

| Features | Estimate of *q* | Log-loss | Brier | Predicted risk below 0.0005: lesions; expected / observed malignant | 0.0005 to 0.002 | 0.002 to 0.01 | Above 0.01 |
| --- | --- | ---: | ---: | --- | --- | --- | --- |
| tabular | perceptron, Platt | 0.00582 | 0.000979 | 62,003; 6.5 / 5.3 | 10,080; 10.0 / 15.0 | 4,812; 20.9 / 17.3 | 1,731; 53.3 / 41.3 |
| tabular | perceptron, isotonic | 0.00598 | 0.000987 | 65,733; 4.4 / 9.0 | 6,641; 6.6 / 12.7 | 4,452; 24.9 / 16.7 | 1,800; 64.4 / 40.7 |
| tabular | gradient boosting, Platt | 0.00740 | 0.001051 | 9,642; 2.2 / 2.7 | 66,182; 62.9 / 42.3 | 2,468; 8.3 / 22.0 | 332; 25.2 / 12.0 |
| tabular | perceptron, uncalibrated | 0.00583 | 0.000980 | 64,099; 5.9 / 6.7 | 8,680; 8.6 / 14.7 | 4,255; 18.5 / 17.7 | 1,591; 50.6 / 40.0 |
| image | perceptron, Platt | 0.00713 | 0.000999 | 40,705; 7.3 / 9.7 | 24,370; 25.4 / 20.3 | 12,398; 50.5 / 31.7 | 1,152; 16.5 / 17.3 |
| image | perceptron, isotonic | 0.00714 | 0.001002 | 35,376; 6.6 / 8.0 | 33,261; 31.0 / 26.7 | 9,266; 42.4 / 30.7 | 723; 25.0 / 13.7 |
| image | gradient boosting, Platt | 0.00752 | 0.001031 | 10,040; 2.3 / 3.3 | 64,786; 62.6 / 45.0 | 3,434; 10.8 / 22.7 | 365; 35.1 / 8.0 |
| image | perceptron, uncalibrated | 0.00802 | 0.001024 | 64,875; 3.6 / 29.7 | 6,966; 7.2 / 9.3 | 4,638; 20.9 / 16.0 | 2,146; 66.6 / 24.0 |

**Why the estimates differ.** Table S76 works within the outer tertiles of color variegation on the test population. It compares the observed number of malignant lesions, the expected number under each estimate of *q*, the mean of *q* and the mean of logit *q*. Calibration fits the predictions to the recorded labels of the validation set, and the table checks event totals on the test population. Neither compares an estimate with the unknown function *q*. The contrast Δ_q averages logit *q* within each stratum, and the logit is steep and concave near zero. Estimates with nearly the same expected events can therefore differ widely in mean logit when most lesions have a very small estimated risk, and this shifts the plug-in endpoints. Agreement between predicted and observed event totals thus does not establish agreement in mean logit, least of all in the low-risk tail.

In Table S76, tabular rows come from `vr38_logit_tail.py` and image rows from the fits of `vr59_image_bounds.py`, averaged over seeds 0 to 2.

**TABLE S76. Events and logit-scale mean of *q* in the outer tertiles of color variegation.**

| Features | Estimate of *q* | Tertile | Lesions | Observed malignant | Expected (sum of *q*) | Mean *q* | Mean logit *q* | Share with *q* < 0.0005 |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| tabular | perceptron, Platt | lower | 27,316 | 25 | 26.9 | 0.00098 | −9.41 | 0.82 |
| tabular | perceptron, Platt | upper | 25,451 | 47 | 53.6 | 0.00211 | −8.44 | 0.66 |
| tabular | perceptron, isotonic | lower | 27,316 | 25 | 25.3 | 0.00092 | −10.89 | 0.87 |
| tabular | perceptron, isotonic | upper | 25,451 | 47 | 58.7 | 0.00231 | −9.60 | 0.73 |
| tabular | gradient boosting, Platt | lower | 27,316 | 25 | 34.4 | 0.00126 | −7.12 | 0.16 |
| tabular | gradient boosting, Platt | upper | 25,451 | 47 | 36.7 | 0.00144 | −6.82 | 0.06 |
| image | perceptron, Platt | lower | 27,316 | 25 | 26.6 | 0.00098 | −8.06 | 0.61 |
| image | perceptron, Platt | upper | 25,451 | 47 | 42.5 | 0.00167 | −7.32 | 0.40 |
| image | perceptron, isotonic | lower | 27,316 | 25 | 27.2 | 0.00099 | −7.83 | 0.55 |
| image | perceptron, isotonic | upper | 25,451 | 47 | 42.8 | 0.00168 | −7.27 | 0.34 |
| image | gradient boosting, Platt | lower | 27,316 | 25 | 28.3 | 0.00104 | −7.08 | 0.15 |
| image | gradient boosting, Platt | upper | 25,451 | 47 | 37.0 | 0.00145 | −6.93 | 0.10 |

**The rare-event tail.** Script `vr55_checks.py` splits each outer tertile of color variegation at *q̂* = 5 × 10⁻⁴ (Table S77). For the perceptron estimates, most lower-tertile lesions lie below this value. They hold few expected events but most of the stratum mean of logit *q̂*, and Δ̂_q is decided there. Event counts cannot check *q̂* in this region. The last two columns are diagnostics. Each tertile's part of Δ̂_q weights the range by its share of the tertile, so the remainder is not a contrast within the other range. For tabular features with Platt *q̂*, take i.i.d. lesions from one law, with the tertile a function of the input. Taken within the tertile, the residual part of the influence function of a stratum mean of logit *q* then has conditional variance 1/[*q*(1 − *q*)], close to 1/*q* here. In this example, the mean of 1/*q̂* was 88,645 in the lower and 38,078 in the upper tertile, against 27,316 and 25,451 lesions. For image features the tertile can carry information beyond the input, so this reading does not apply, and the column is only a descriptive indicator of how extreme *q̂* is. We do not turn these values into a standard error, which would ignore patient clustering, the estimation of *q* and the min branch of the bound. For the isotonic rows they depend on the clipping bound. The share of isotonic estimates at the lower bound counts values within a relative 10⁻⁴ of 10⁻⁶, because estimates are stored in single precision.

In Table S77, tabular rows come from `vr55_checks.py` and image rows from `vr59_image_bounds.py`. The last column is the mean of 1/*q̂* in each seed, with *q̂* clipped below at 10⁻⁷, averaged over seeds 0 to 2; it is not the inverse of the seed-averaged *q̂*.

**TABLE S77. Lesions with *q̂* below 5 × 10⁻⁴ in the outer tertiles of color variegation.**

| Features | Estimate of *q* | Tertile | Share with *q̂* < 5 × 10⁻⁴ | Expected events there / in the tertile | Observed events in the tertile | Its part of the mean logit *q̂* / mean logit *q̂* | Δ̂_q (part from *q̂* < 5 × 10⁻⁴) | Mean 1/*q̂* in the tertile |
| --- | --- | --- | ---: | --- | ---: | --- | --- | ---: |
| tabular | perceptron, Platt | lower | 82.2 percent | 2.2 / 26.9 | 25 | −8.28 / −9.41 | 0.98 (+1.87) | 88,645 |
| tabular | perceptron, Platt | upper | 66.3 percent | 2.1 / 53.6 | 47 | −6.41 / −8.44 |  | 38,078 |
| tabular | perceptron, isotonic | lower | 86.7 percent | 1.5 / 25.3 | 25 | −10.07 / −10.89 | 1.29 (+2.07) | 459,072 |
| tabular | perceptron, isotonic | upper | 72.5 percent | 1.6 / 58.7 | 47 | −8.00 / −9.60 |  | 303,071 |
| tabular | gradient boosting, Platt | lower | 16.1 percent | 1.8 / 34.4 | 25 | −1.27 / −7.12 | 0.30 (+0.77) | 1,460 |
| tabular | gradient boosting, Platt | upper | 6.3 percent | 0.6 / 36.7 | 47 | −0.49 / −6.82 |  | 1,044 |
| image | perceptron, Platt | lower | 61.5 percent | 2.8 / 26.6 | 25 | −5.56 / −8.06 | 0.73 (+2.05) | 7,378 |
| image | perceptron, Platt | upper | 39.7 percent | 2.0 / 42.5 | 47 | −3.51 / −7.32 |  | 4,291 |
| image | perceptron, isotonic | lower | 54.6 percent | 2.7 / 27.2 | 25 | −4.77 / −7.83 | 0.56 (+1.86) | 4,288 |
| image | perceptron, isotonic | upper | 33.5 percent | 1.7 / 42.8 | 47 | −2.90 / −7.27 |  | 2,830 |
| image | gradient boosting, Platt | lower | 14.7 percent | 1.4 / 28.3 | 25 | −1.17 / −7.08 | 0.15 (+0.34) | 1,437 |
| image | gradient boosting, Platt | upper | 10.4 percent | 1.0 / 37.0 | 47 | −0.83 / −6.93 |  | 1,894 |

In Table S78, all rows use the perceptron M0 and the seed-averaged curve.

**TABLE S78. Plug-in tipping floor under calibration and nuisance choices.**

| Estimate of *q* | tabular, color | tabular, size | tabular, contrast | image, color | image, size | image, contrast |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| uncalibrated M0 | 0.37 | 0.53 | 0.60 | 0.17 | 0.18 | 0.33 |
| Platt | 0.38 | 0.54 | 0.61 | 0.49 | 0.50 | 0.64 |
| isotonic | 0.28 | 0.43 | 0.51 | 0.58 | 0.57 | 0.72 |
| beta calibration | 0.38 | 0.54 | 0.61 | 0.48 | 0.50 | 0.64 |
| Platt, winsorized at 1 and 99 percent | 0.39 | 0.54 | 0.61 | 0.49 | 0.51 | 0.64 |

**Two floors.** A single floor on the lower stratum must hold even where verification is rarest. Let the floor be *s*_low for test lesions whose σ̂ lies below the 1st or 5th percentile threshold of Section S6 and *s*_high elsewhere. Table S79 gives, on a grid of step 0.05, the smallest *s*_low at which ψ̂_L^ε > 0 for each *s*_high. A strong floor outside the low-propensity region lets a weaker one suffice inside it. The groups come from the common tabular σ̂ for both families, which here only defines two groups of test lesions and enters no bound for image features. The assumption is pointwise on the test inputs, *s*(*x̃*_i) ≥ *s*_low or *s*_high according to the group of lesion *i*; no test input occurs twice, so it is consistent. For the image-feature target, the group is not a function of the image input under a population law, so this is not a floor on P(*S* = 1 | *D* = 1, *x̃*, group) in that law. This analysis uses the Platt-calibrated M0 only and is exploratory; the dependence on the estimator of *q* shown in Table S23 applies to it as well.

In Table S79, the floor elsewhere is given, and M0 is Platt-calibrated.

**TABLE S79. Smallest floor in the low-propensity region that keeps ψ̂_L^ε positive.**

| Features | Concept | Low-propensity region | *s*_low needed at *s*_high = 0.5 / 0.6 / 0.7 / 0.8 / 0.9 / 1.0 |
| --- | --- | --- | --- |
| tabular | Color variegation | below the 1st percentile, 32 percent of test lesions | 0.30 / 0.25 / 0.25 / 0.20 / 0.20 / 0.20 |
| tabular | Color variegation | below the 5th percentile, 64 percent of test lesions | 0.40 / 0.35 / 0.35 / 0.35 / 0.35 / 0.35 |
| tabular | Size | below the 1st percentile, 32 percent of test lesions | 0.60 / 0.50 / 0.40 / 0.35 / 0.30 / 0.30 |
| tabular | Size | below the 5th percentile, 64 percent of test lesions | 0.55 / 0.55 / 0.50 / 0.50 / 0.50 / 0.50 |
| tabular | Lesion-skin contrast | below the 1st percentile, 32 percent of test lesions | 0.75 / 0.65 / 0.55 / 0.45 / 0.40 / 0.35 |
| tabular | Lesion-skin contrast | below the 5th percentile, 64 percent of test lesions | 0.65 / 0.65 / 0.60 / 0.60 / 0.60 / 0.55 |
| image | Color variegation | below the 1st percentile, 32 percent of test lesions | 0.50 / 0.40 / 0.35 / 0.35 / 0.30 / 0.25 |
| image | Color variegation | below the 5th percentile, 64 percent of test lesions | 0.50 / 0.50 / 0.45 / 0.45 / 0.45 / 0.45 |
| image | Size | below the 1st percentile, 32 percent of test lesions | 0.50 / 0.45 / 0.35 / 0.30 / 0.30 / 0.25 |
| image | Size | below the 5th percentile, 64 percent of test lesions | 0.50 / 0.50 / 0.50 / 0.45 / 0.45 / 0.45 |
| image | Lesion-skin contrast | below the 1st percentile, 32 percent of test lesions | 0.85 / 0.70 / 0.60 / 0.50 / 0.45 / 0.40 |
| image | Lesion-skin contrast | below the 5th percentile, 64 percent of test lesions | 0.70 / 0.65 / 0.65 / 0.65 / 0.60 / 0.60 |

**Marginal risk ratio.** By the marginal identity of Section S1, the disease risk ratio between the outer tertiles is above one exactly when *A* < RR_Y. A floor *s*_T on the average malignant verification in the lower tertile alone implies *A* ≤ 1/*s*_T. This analysis was specified after color variegation had emerged as the central case and is a post-inspection sensitivity analysis. Script `vr35_marginal_rr.py` computes RR_Y directly from counts, with no learner, on the test population and on the whole cohort, with 2,000 patient-cluster bootstrap replicates. At the point estimate, lower-tertile floors above 1/RR_Y imply RR_D > 1; below them its sign depends on *A*. Table S85 gives this floor, and its next column replaces RR_Y by its 5th percentile over resamples. It also gives the log odds ratio of the recorded label between the tertiles among verified lesions, the verified-only association of Lemma 1. The 95 percent joint resampling threshold is the smallest floor at which two plug-in events held together in at least 95 percent of the same patient-cluster resamples: RR_Y·*s*_T > 1, and a negative verified-only log odds ratio. This joint event is the marginal association reversal, conditional on that floor. The next column gives the same threshold on the scale of *A*. Both are thresholds of a resampling procedure, not lower confidence bounds for malignant verification, and nothing controls error for the post-inspection choice of concept and analysis. The last column is *B*_V = *g*₁/*g*₀, the verification ratio among recorded negatives. It is a reference value for a scenario, not an estimate of *A*. *B*_V describes recorded negatives, and *A* describes malignant lesions. Reading *A* against *B*_V needs an assumption that links the two groups on a stated scale, such as *A* = *B*_V on the ratio scale. The data do not support or refute it, because malignant and benign lesions may reach biopsy through different routes. The whole cohort is used because the estimand needs no fitted learner; the test population, on which the learner analyses are evaluated, is reported alongside. RR_D is a different estimand from ψ on a different scale and population, so it is neither an estimator nor a check of ψ and does not validate Proposition 2. The site-standardized rows of Table S84 describe the observed mixture of sites under a common within-site floor; they are mixture estimands and do not show a reversal in each site.

*Dependence on the population.* For color variegation in the whole cohort, RR_Y was 1.97 and the verified-only log odds ratio −0.93 [−1.26, −0.57]. At the point estimates, a floor above the estimated 1/RR_Y, about 0.509, on the average verification of malignant lesions in the lower tertile thus implies a marginal association reversal. The joint threshold was 0.65, as for size. Of the 118 recorded positives in the lower tertile of color variegation, 95 are below 2.5 mm. Among lesions of at least 2.5 mm, RR_Y rests on the remaining 23 and was 9.85 [6.27, 16.95], so 1/RR_Y was about 0.101. For size, the interval of the verified-only log odds ratio contained zero there (Table S56). These are floors on an average rate. They cannot be compared with the pointwise floors of Section IV-E, and the association is not a contrast on the learner's scale.

**Indeterminate histopathology.** The release records 114 biopsied lesions as Indeterminate, and its binary target counts them as not malignant (Table S81). Script `vr49_indeterminate.py` repeats the whole-cohort count analysis under three codings. The first is the binary rule of the release, used throughout. The second treats indeterminate lesions as unverified for disease, so the verified set holds only Malignant and Benign histopathology. The third counts them as malignant. Table S82 reports the results with 2,000 patient-cluster resamples. Every coding kept RR above one and the verified-only log odds ratio below zero for the three primary concepts, and the thresholds changed by at most 0.10. The learners are trained on the released label, and this table recomputes only the count analyses. Of the 400 biopsied recorded negatives that train M2, 70 are indeterminate. Recoding them changes the counts, for example *B*_V for color variegation from 4.96 to 6.03. Script `vr51_direct_indeterminate.py` therefore retrained M2 without the indeterminate lesions in training and early stopping, on the 5,000 three-seed replicates of Table 1. Every quantile-separation label was unchanged (Table S18), with color variegation for tabular features still unresolved. Per replicate, the three-seed M2 contrast changed sign only for size with tabular features, in 3 of 5,000 replicates; with tabular features the M2 contrasts moved further from zero, for example color variegation from −0.95 to −1.19 in the original fits, while image features barely moved. Counting the indeterminate lesions as malignant and retraining both learners kept the sign of every point estimate of the original fits (Table S80).

In Table S80, entries are tertile contrasts of the original fits averaged over seeds 0 to 2 on the test population.

**TABLE S80. Learned contrasts under three codings of indeterminate histopathology.**

| Features | Concept | M0 | M2 | M2 without indeterminate | M0, indeterminate as malignant | M2, indeterminate as malignant |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| tabular | Color variegation | +1.02 | −0.95 | −1.19 | +1.26 | −0.90 |
| tabular | Size | +0.65 | −0.46 | −0.64 | +0.66 | −0.64 |
| tabular | Lesion-skin contrast | +0.52 | −1.50 | −1.86 | +0.90 | −1.28 |
| tabular | Asymmetry | −0.29 | +1.36 | +1.61 | −0.41 | +1.05 |
| tabular | Border irregularity | −0.19 | +1.51 | +1.78 | −0.41 | +1.11 |
| image | Color variegation | +1.64 | −0.66 | −0.66 | +1.17 | −0.65 |
| image | Size | +1.56 | −0.32 | −0.33 | +0.96 | −0.35 |
| image | Lesion-skin contrast | +1.01 | −1.07 | −1.06 | +0.75 | −1.09 |
| image | Asymmetry | −0.50 | +1.09 | +1.07 | −0.42 | +1.12 |
| image | Border irregularity | −0.09 | +1.18 | +1.15 | −0.18 | +1.21 |

In Proposition 2, excluding indeterminate lesions from verification changes only σ, which enters the second branch of *p̄*; that branch enters only the tabular bounds, where it was almost never active under the release coding. Counting them as malignant would also change *q*. The endpoints and floors of Table 2 and the counts of Table S23 were not recomputed under either coding.

In Table S81, counts are lesions with a linked histopathology diagnosis, by patient split and by outer tertile over the whole cohort.

**TABLE S81. Histopathology diagnoses of biopsied lesions.**

| Group | Malignant | Benign, biopsied | Indeterminate, biopsied |
| --- | ---: | ---: | ---: |
| training patients | 222 | 330 | 70 |
| validation patients | 92 | 116 | 23 |
| test patients | 79 | 115 | 21 |
| Color variegation, lower tertile | 118 | 71 | 29 |
| Color variegation, upper tertile | 232 | 428 | 68 |
| Size, lower tertile | 122 | 95 | 34 |
| Size, upper tertile | 241 | 402 | 62 |

In Table S82, values come from whole-cohort counts with patient-cluster bootstrap intervals, and the threshold lies on a grid of step 0.05.

**TABLE S82. Marginal analysis under three codings of indeterminate histopathology.**

| Concept | Coding | RR [95% interval] | Verified-only log OR [95% interval] | *B*_V | 95% joint resampling threshold |
| --- | --- | --- | --- | ---: | ---: |
| Color variegation | binary rule of the release | 1.97 [1.48, 2.59] | −0.93 [−1.26, −0.57] | 4.96 | 0.65 |
| Color variegation | indeterminate as unverified | 1.97 [1.48, 2.59] | −1.12 [−1.50, −0.75] | 6.03 | 0.65 |
| Color variegation | indeterminate as malignant | 2.04 [1.58, 2.63] | −1.08 [−1.46, −0.71] | 6.04 | 0.65 |
| Size | binary rule of the release | 1.98 [1.54, 2.59] | −0.60 [−0.92, −0.27] | 3.60 | 0.65 |
| Size | indeterminate as unverified | 1.98 [1.54, 2.59] | −0.76 [−1.11, −0.40] | 4.24 | 0.65 |
| Size | indeterminate as malignant | 1.94 [1.56, 2.47] | −0.78 [−1.11, −0.44] | 4.24 | 0.65 |
| Lesion-skin contrast | binary rule of the release | 1.34 [1.01, 1.82] | −1.30 [−1.63, −0.95] | 4.93 | 0.95 |
| Lesion-skin contrast | indeterminate as unverified | 1.34 [1.01, 1.82] | −1.53 [−1.91, −1.16] | 6.22 | 0.95 |
| Lesion-skin contrast | indeterminate as malignant | 1.51 [1.16, 1.98] | −1.41 [−1.77, −1.06] | 6.22 | 0.85 |

**Marginal risk ratio and the learner-scale target.** RR_D is a ratio of mean risks between the outer tertiles, whereas ψ contrasts mean logits of *p*(*x̃*) on the test population. For the tabular input, *t* is a function of *x̃*, so E[*p*(*X̃*) | *t*] = P(*D* = 1 | *t*) under the same law, and the ratio of these means is RR_D on that population. If *p* is taken from the source law P and the expectation from the evaluation law E, the identity holds if *p*_P = *p*_E on the support of E, or if their means agree within each tertile. For image features it holds if P(*D* = 1 | *x̃*, *t*) = P(*D* = 1 | *x̃*), or if the two agree on average within each tertile. If the input carries no information, for example, the ratio of mean *p*(*x̃*) is one while RR_D can be three. Even when the mean risks agree, a contrast of mean logits and a log ratio of mean risks can differ in sign. The marginal analysis also uses the whole cohort, whereas Table 2 uses the test population.

**Sites and the scale of the scenario.** Script `vr41_marginal_site.py` repeats the marginal analysis by acquisition site, standardized across sites and with one site left out at a time. The standardized risk ratio is Σ_h *w*_h P(*Y* = 1 | *t* = 1, site *h*) / Σ_h *w*_h P(*Y* = 1 | *t* = 0, site *h*), with one reference distribution *w*_h, the share of outer-tertile lesions in site *h*, used for both tertiles. Suppose the lower-tertile floor π₀¹(*h*) ≥ *s*_T holds in every site *h*. Then the standardized disease risk ratio is at least *s*_T times the standardized RR_Y. Each site's upper-tertile disease risk is at least its recorded risk, its lower-tertile disease risk is at most its recorded risk divided by *s*_T, and the common weights carry both inequalities to the sums. The same one-sided argument applies with site-specific verification. The result describes the observed mixture of sites and does not by itself identify the corresponding result at a new site. The verified-only association is pooled with the Mantel-Haenszel odds ratio (Mantel & Haenszel, 1959), so the two sides use different weights. Table S83 therefore also standardizes the verified-only side with the same weights *w*_h, as a risk ratio among verified lesions. It uses the six sites with verified lesions in both outer tertiles. Site 3 has none in the lower tertile and is excluded from both sides. In a resample where another site loses verified lesions in one tertile, that site is dropped from both sides. Script `vr47_counts_audit.py` computes this version. The threshold in Table S83 is thus for an adaptive procedure whose site set can change between resamples. If a resample that drops a site counts as undetermined, so that the six-site mixture stays fixed, color variegation never reaches 95 percent, and size reaches it only at the margin. No floor gave both signs for color variegation in more than 1,728 of 2,000 resamples. For size, a floor of 0.72 gave them in 1,900, exactly 95 percent, and only 52 percent of Monte Carlo resamples of these 2,000 reached that share. The threshold of 0.72 is therefore not stable at the Monte Carlo resolution (Table S83). Table S84 reports the results for color variegation and size. For color variegation, the 95 percent joint resampling threshold was 0.65 with crude pooled whole-cohort counts and 0.62 with site standardization and Mantel-Haenszel pooling. The association also differed across sites. For color variegation, the two sites with the most malignant lesions would need floors near 0.8 on their own.

The script also compares two scenarios that carry the appearance dependence of verification among recorded negatives over to malignant lesions. On the ratio scale, *A* = *B*_V is impossible once π₀¹ > 1/*B*_V. On the logit scale, a common gradient γ = log *B*_V gives *A*(π₀¹, γ) = expit(logit π₀¹ + γ)/π₀¹, which falls below the largest *A* of Table S85 once π₀¹ exceeds the value marked in Fig. S5. Neither link is identified, and clinicians may use information that differs between malignant and benign lesions. Both are scenarios, not evidence on the value of *A*.

In Fig. S5, the horizontal axis is lower-tertile malignant verification π₀¹ and the vertical axis its logit gradient γ. *A*_95 is the largest *A* on the grid that meets the 95 percent joint resampling threshold of Table S85. Each curve shows the pairs (π₀¹, γ) for which *A*(π₀¹, γ) = *A*_95, for color variegation and size. To the right of and below each curve, the logit-scale scenario gives *A* < *A*_95, so the rule is met under that scenario. At the point estimates a positive disease sign needs only *A* < RR_Y, a weaker condition that the figure does not draw. As γ grows the curve approaches π₀¹ = 1/*A*_95, which is 1/1.55 = 0.645 for color variegation and 1/1.60 = 0.625 for size. The floor column of Table S85 lies on a grid of step 0.05 and shows 0.65 for both. Points mark γ = log *B*_V. The figure file is `figures/figS5_logit_benchmark.png`.

**Fig. S5.** Pairs of lower-tertile malignant verification and logit gradient for which the logit-scale scenario gives *A* = *A*_95, the largest *A* that meets the 95 percent joint resampling threshold of the marginal analysis.

In Table S83, weights are shares of outer-tertile lesions renormalized over the six sites, and thresholds use 2,000 patient-cluster resamples on a grid of step 0.01. The adaptive mixture drops, within a resample, a site without verified lesions in a tertile. The fixed mixture keeps all six sites and counts such a resample as undetermined. Both assume the floor in every site. The Monte Carlo share resamples the 2,000 stored resample indicators 2,000 times.

**TABLE S83. Site standardization with common weights on both sides.**

| Quantity | Color variegation | Size |
| --- | --- | --- |
| Sites used | 6 | 6 |
| Excluded | Site 3 | Site 3 |
| Standardized RR_Y [95% resampling quantile interval, adaptive mixture] | 2.02 [1.53, 2.65] | 2.12 [1.66, 2.77] |
| Point floor | 0.49 | 0.47 |
| Standardized verified-only log RR [95% resampling quantile interval, adaptive mixture] | −0.50 [−0.70, −0.30] | −0.33 [−0.54, −0.12] |
| Threshold, adaptive mixture | 0.63 | 0.59 |
| Fixed mixture: determined resamples | 1,728 of 2,000 | 1,905 of 2,000 |
| Fixed mixture: largest joint count among determined / of all 2,000 | 1,728 of 1,728 / 1,728 of 2,000 | 1,900 of 1,905 / 1,900 of 2,000 |
| Fixed mixture: smallest floor met by all determined resamples | 0.77 | none |
| Fixed mixture: threshold [share of Monte Carlo resamples reaching 95 percent] | none [0.00] | 0.72 [0.52] |
| Weights of Sites 1, 2, 4, 5, 6, 7 | 0.07 / 0.27 / 0.14 / 0.32 / 0.16 / 0.03 | 0.07 / 0.27 / 0.14 / 0.32 / 0.16 / 0.03 |

In Table S84, floors are point values; Site 3 has no malignant lesion in the lower tertile, so its RR_Y and floor are not defined; the 95 percent joint resampling threshold without a site uses 500 patient-cluster resamples and the standardized row 2,000.

**TABLE S84. Marginal analysis by acquisition site.**

| Concept | Site | Malignant, lower / upper tertile | Biopsied recorded negatives, lower / upper | RR_Y | Floor 1/RR_Y | Verified-only log OR | 95% joint resampling threshold without this site |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| Color variegation | Site 1 | 4 / 25 | 1 / 27 | 9.35 | 0.11 | −1.46 | 0.69 |
| Color variegation | Site 2 | 10 / 56 | 5 / 77 | 6.35 | 0.16 | −1.01 | 0.76 |
| Color variegation | Site 3 | 0 / 5 | 0 / 15 | none | none | not estimable | 0.62 |
| Color variegation | Site 4 | 35 / 33 | 28 / 86 | 1.31 | 0.76 | −1.18 | 0.58 |
| Color variegation | Site 5 | 65 / 93 | 47 / 183 | 1.26 | 0.79 | −1.00 | 0.40 |
| Color variegation | Site 6 | 3 / 9 | 18 / 102 | 2.22 | 0.45 | −0.64 | 0.62 |
| Color variegation | Site 7 | 1 / 11 | 1 / 6 | 10.08 | 0.10 | +0.61 | 0.63 |
| Color variegation | standardized across sites | | | 2.05 [1.56, 2.75] | | −1.02 [−1.40, −0.66] | 0.62 (all sites) |
| Size | Site 1 | 6 / 25 | 5 / 23 | 4.84 | 0.21 | −0.10 | 0.61 |
| Size | Site 2 | 9 / 56 | 5 / 77 | 5.33 | 0.19 | −0.91 | 0.67 |
| Size | Site 3 | 0 / 5 | 0 / 15 | none | none | not estimable | 0.58 |
| Size | Site 4 | 36 / 34 | 36 / 77 | 1.51 | 0.66 | −0.82 | 0.54 |
| Size | Site 5 | 67 / 99 | 54 / 175 | 1.52 | 0.66 | −0.79 | 0.43 |
| Size | Site 6 | 3 / 9 | 27 / 93 | 2.63 | 0.38 | −0.14 | 0.58 |
| Size | Site 7 | 1 / 13 | 2 / 4 | 10.49 | 0.10 | +1.87 | 0.59 |
| Size | standardized across sites | | | 2.15 [1.67, 2.82] | | −0.68 [−1.04, −0.36] | 0.58 (all sites) |

In Table S85, values come from counts with patient-cluster bootstrap intervals, and floors refer to the average malignant verification in the lower tertile. The joint resampling threshold and the largest *A* are thresholds of the resampling procedure, not confidence bounds. The threshold lies on a grid of step 0.05 and the largest *A* on a grid of step 0.01, so they are not exact reciprocals. *B*_V is the verification ratio among recorded negatives, a reference value for scenarios that link the two groups.

**TABLE S85. Marginal risk ratio of the recorded label between the outer tertiles.**

| Population | Concept | Malignant, lower / upper tertile | RR_Y [95% interval] | Floor 1/RR_Y | Floor 1/(5th percentile of RR_Y) | Verified-only log OR [95% interval] | 95% joint resampling threshold | Largest *A* at 95% | *B*_V [95% interval] |
| --- | --- | --- | --- | ---: | ---: | --- | ---: | ---: | --- |
| whole cohort | Color variegation | 118 / 232 | 1.97 [1.48, 2.59] | 0.51 | 0.64 | −0.93 [−1.26, −0.57] | 0.65 | 1.55 | 4.96 [3.94, 6.25] |
| whole cohort | Size | 122 / 241 | 1.98 [1.54, 2.59] | 0.51 | 0.62 | −0.60 [−0.92, −0.27] | 0.65 | 1.60 | 3.60 [2.94, 4.45] |
| whole cohort | Lesion-skin contrast | 128 / 172 | 1.34 [1.01, 1.82] | 0.74 | 0.95 | −1.30 [−1.63, −0.95] | 0.95 | 1.05 | 4.93 [3.89, 6.28] |
| whole cohort | Asymmetry | 121 / 151 | 1.25 [0.93, 1.66] | 0.80 | none | +1.37 [1.03, 1.70] | none | none | 0.32 [0.25, 0.40] |
| whole cohort | Border irregularity | 97 / 158 | 1.63 [1.23, 2.18] | 0.61 | 0.78 | +1.62 [1.28, 1.97] | none | none | 0.32 [0.26, 0.40] |
| test population | Color variegation | 25 / 47 | 2.02 [1.11, 4.13] | 0.50 | 0.82 | −0.79 [−1.61, 0.00] | 0.95 | 1.10 | 4.44 [2.89, 7.91] |
| test population | Size | 25 / 45 | 1.85 [1.04, 3.68] | 0.54 | 0.89 | −0.52 [−1.30, 0.24] | none | none | 3.12 [2.08, 5.08] |
| test population | Lesion-skin contrast | 21 / 34 | 1.75 [0.89, 4.21] | 0.57 | none | −0.91 [−1.80, 0.03] | none | none | 4.38 [2.82, 7.75] |
| test population | Asymmetry | 23 / 35 | 1.41 [0.78, 2.47] | 0.71 | none | +1.31 [0.61, 2.07] | none | none | 0.38 [0.22, 0.61] |
| test population | Border irregularity | 15 / 35 | 2.13 [1.20, 4.15] | 0.47 | 0.76 | +2.02 [1.28, 2.87] | none | none | 0.28 [0.16, 0.47] |

## S8. Reproducibility

Table S86 maps each computed result to the script that produces it. The analysis lock, which fixed primary and secondary outcomes before the tests of alternative explanations, is in `analysis_lock.md`. It is dated 25 September 2026 and is part of the first public commit of the repository, 5e4612f of 27 September 2026; its later sections log each post-inspection change with its date.

**Environment.** The results were produced with Python 3.13.9, PyTorch 2.10.0 with CUDA 12.8, torchvision 0.25.0, scikit-learn 1.7.2, NumPy 2.3.5, SciPy 1.18.0, pandas 2.3.3, scikit-image 0.25.2, h5py 3.15.1, Pillow 12.0.0, Matplotlib 3.10.6 and SymPy 1.14.0 on one NVIDIA A100 GPU, in single precision for training; image features were extracted in half precision. `requirements.txt` lists the minimum versions, and `requirements-lock.txt` pins the versions above for the refit path. Building the text from the stored results needs only NumPy. The principal components for gradient boosting on image features are computed with one BLAS thread in `vr59_image_bounds.py`, because their values depend on the number of threads.

**Two ways to reproduce the set without a floor.** The first rebuilds Table S72 from `vr69_stored_checks.json`, `vr70_stored_checks.json` and `vr71_stored_checks.json` with `build_supplementary.py` and needs no data. The second recomputes these files from the per-lesion estimates, which are not distributed. It needs the ISIC-2024 data and, from `Code/`, in this order: `python3 vl1_identification.py` for the out-of-fold σ̂ on tabular features (`Result/vl_nuisance.npz`, field `sigma`); `python3 vr40_support_composition.py` for σ̂ on each learner's input (`Result/vr40_sigma.npz`, field `mlp_img`); `python3 vr55_checks.py table2 --family tabular --start -3 --end 0` for *q̂* of the original tabular fits (`Result/vr55/qhat_tabular_s0.npz` to `s2.npz`); `python3 vr59_image_bounds.py prep` and `python3 vr59_image_bounds.py boot --start -3 --end 0` for the image fits (`Result/vr59/qhat_image_s0.npz` to `s2.npz`); then `python3 vr69_stored_checks.py`, `python3 vr70_stored_checks.py`, `python3 vr71_stored_checks.py` and `python3 vr72_stored_checks.py`. The two σ̂ arrays hold one value per lesion in the row order of the cohort table. Each *q̂* file holds the row indices `te` of the test lesions and the three estimates `mlp_platt`, `mlp_iso` and `gbm_platt` in that order, for seed 0, 1 or 2. The scripts check that `te` equals the frozen test split, index σ̂ by `te`, and average the endpoints over the three seeds. Seeds are fixed in every script.

**Rebuilding the main results.** The driver `Code/run_vr_pipeline.sh` and the other `Code/run_*.sh` scripts record the order and arguments of the long training and bootstrap runs. The other scripts are listed in Table S86. A minimal chain for Table 1 and Table S35 is as follows. `vl0_embed.py --datasets isic2024` computes the image features from the ISIC-2024 archive with ResNet-50 weights IMAGENET1K_V2, pinned in the script and recorded in the output file. It needs only the ISIC-2024 archive; `--datasets padufes` adds the PAD-UFES-20 features of Section IV-D. `vr52_embed_provenance.py` recomputed the features of 256 ISIC-2024 and 64 PAD-UFES-20 images, drawn at random, under both torchvision weight sets. The stored features matched IMAGENET1K_V2 to half-precision rounding (cosine similarity at least 0.999999, largest absolute difference 0.0078). IMAGENET1K_V1 gave median cosine similarities of 0.08 and 0.13. Run from a copy of the release with an empty weight cache and a data folder holding only ISIC-2024 and PAD-UFES-20, `vl0_embed.py --datasets isic2024` downloaded IMAGENET1K_V2, recorded it in the output and reproduced all 401,059 stored feature vectors and concept proxies exactly. In the same copy, `vr50_logit_clip.py` refitted M0 and M2 with seeds 0 to 2 in both families from these rebuilt features and reproduced the point estimates of Δ_M0 and Δ_M2 for all five concepts in both families, 20 values, to within 7 × 10⁻⁷. These are the two point-estimate columns of Table S16, and the primary rows are those of Table 1. `vl1_identification.py` fits the nuisances, and `vl_common.py` freezes the patient split. `vr19_primary_bootstrap.py --family tabular --start -3 --end 0` fits the three original models (seeds 0 to 2) that give the point estimates, and `--start 0 --end 5000` the one-seed replicates; the same for `image`, then `vr19_primary_bootstrap.py --summarize`. Running this chain from the data regenerates every replicate; building the text from the stored JSON needs only the last step below. `vr39_seed_variance.py` adds two seeds per replicate, and `vr43_three_seed_primary.py` gives the intervals of Table 1 and its labels with validation fixed. The labels with all splits resampled need two further runs. For the full release, `vr30_q_bootstrap.py --family tabular --start -3 --end 1000`, the same for `image`, then `--summarize`, and then `vr47_counts_audit.py`. For lesions of at least 2.5 mm, `vr61_export_rule.py counts`, `vr61_export_rule.py fixed`, `supervise_vr61.sh`, then `vr61_export_rule.py summarize`. After both, `vr63_stored_checks.py` collects the endpoints of Table S25. From the stored outputs, `paper/build_paper.py` alone rebuilds every column of Table 1. `vr46_dose_fixed_val.py --family tabular --cells color_variegation:320 size:320 lesion_skin_contrast:320 color_variegation:1000 color_variegation:3000`, the same for `image`, then `--summarize`, give every row of Table S35; the cells with 1,000 and 3,000 expected recorded negatives give the rows with more recorded negatives. `paper/build_paper.py` and `paper/build_supplementary.py` rebuild the text. Embeddings, nuisance arrays and checkpoints are not distributed because of their size, but these scripts regenerate them from the public data. Three checks have different scopes. The point estimates were reproduced from the data on the reported environment. The Monte Carlo audit of the primary bootstrap (Table S27) is conditional on the stored replicates, and one label, color variegation with tabular features, is unresolved there. Monte Carlo resamples index stored replicates by number, not by file order. The bootstrap replicates were not rerun on other hardware, where refits can differ slightly. Tabular rows of Table 2 come from the stored output of one run of `vr30_q_bootstrap.py`, and image rows from one run of `vr59_image_bounds.py`. In both, Δ̂_q is the seed-averaged curve of ψ̂_L^ε at a floor of one. `paper/build_paper.py` reads the stored JSON, so Tables 1 and 2 are rebuilt without any refit. The image-feature gradient boosting uses 64 principal components, fitted on every fourth original training lesion with a randomized solver. With fixed seeds, the solver gave identical components in repeated runs with the same number of linear-algebra threads, but components that differed by up to 0.014 between one thread and the default. The boosting step gave identical output with 1, 8 and 16 threads. `vr59_image_bounds.py` therefore computes the components on one thread. `vr56_stored_checks.py`, `vr60_stored_checks.py`, `vr63_stored_checks.py`, `vr64_stored_checks.py`, `vr65_stored_checks.py`, `vr67_stored_checks.py` and `vr68_family_contrast.py` recompute, from stored outputs and cohort counts, the checks that need no refit.

**Role and time of specification.** The role of an analysis and the time at which it was specified are different things. The lock itself followed a first inspection of the primary comparison, so nothing here is preregistered. In Table 1, the six comparisons, their learners, concepts and cut points are primary and were fixed by the lock. The three-seed statistic, the Monte Carlo rule for the labels and the last two columns were added later. The size-matched control with validation drawn per arm (Table S30) was added after the lock, on the same day, as a test of an alternative explanation. The control with shared validation (Table S31), the dose experiment (Table S35), their comparisons with the two predictions (Tables S33, S43, S45, S49 and S48), the method check of Section S6 for an offset estimate with the cap, the restriction by diameter, the layer analysis of Table S55, the disease analyses of Table 2 and Table S72 and the fitted lower bound on malignant verification (Section S7) came later. In the controls and the dose experiment, the analyst set the rule, so the effects are identified by design whatever the date of the analysis. The decision to run them and the choice of summaries remain post-inspection.

In Table S86, scripts are in `Code/` and outputs in `Result/` of the repository.

**TABLE S86. Where each result comes from.**

| Result | Script | Output |
| --- | --- | --- |
| Table S3: Lemma 1 and 2 checks; slope identity | `vr1_reversal_theory.py` | `vr1_reversal_theory.json` |
| Table S29, a summary of the tables it cites | `paper/build_supplementary.py`, no refit | outputs of those tables |
| Table S4 | `vr10_symbolic.py` | `vr10_symbolic.json` |
| Unit tests | `test_reversal_theory.py` | 30 tests |
| Table S5 | `vr23_psi_sim.py` | `vr23_psi_sim.json` |
| Table S6 | `vr28_psi_stress.py` | `vr28_psi_stress.json` |
| Fig. S1 | `vr2_phase_diagram.py` | `vr2_phase_diagram.json` |
| Fig. S2; Table S10 | `vr9_closing.py` | `vr9_closing.json`; `closing_heads.npz`, not distributed |
| Table 1 point estimates (original fits, seeds 0 to 2); one-seed check in Tables S22 and S63; tabular bounds in Table S71 | `vr19_primary_bootstrap.py` | `vr19_primary_bootstrap.json`, `vr19/` |
| Tabular point tipping floor in Table S71 | `vr24_full_bootstrap.py` | `vr24_full_bootstrap.json` |
| Observed shifts and first offset column of Table S34; Tables S40 and S41 | `vr21_dose_calibrated.py` | `vr21_dose_calibrated.json` |
| Count benchmark, calibrated ĝ and errors of Tables S33 and S34 and Section IV-C | `vr66_source_counts.py`; refits the pool propensity only | `vr66_source_counts.json`, `vr66/` |
| Table S39 | `vr26_dose_poisson.py` | `vr26_dose_poisson.json` |
| Paired effects of the joint training-and-validation dose, Section S6 | `vr44_dose_estimand.py` | `vr44_dose_estimand.json` |
| Table S51 | `vr27_bridge_eiv.py` | `vr27_bridge_eiv.json` |
| Table 2, tabular rows, with Δ̂_q from the per-fit curves in `vr30/`; tabular rows of Tables S23 and S75 | `vr30_q_bootstrap.py` | `vr30_q_bootstrap.json`, `vr30/` |
| Table 2, image rows; every image-feature bound in Tables S23, S71, S73, S74, S75, S76, S77, S78 and S79 | `vr59_image_bounds.py` (parts `prep`, `boot`, `point`, then `summarize`) with `vr59_summary.py`, driven by `supervise_vr59.sh` | `vr59_image_bounds.json`, `vr59_image_points.json`, `vr59/`; per-lesion *q̂* of the original fits not distributed |
| Tables S28, S37, S47 and S54; same-seed comparison of Table S15; containment counts of Table S7; final two-branch bound of Table S74 | `vr60_stored_checks.py`, no refit | `vr60_stored_checks.json` |
| Tables S56 and S57; last column of Table 1; results of Sections III-F, IV-D, IV-E and S7 for lesions of at least 2.5 mm, with every disease bound in that population | `vr61_export_rule.py` (parts `counts`, `fixed`, `boot`, then `summarize`), driven by `supervise_vr61.sh` | `vr61_export_rule.json`, `vr61/` |
| Table S11 | `vr62_output_scale.py`, no refit | `vr62_output_scale.json` |
| Tables S25, S58 and S43; counts at exactly 2.5 mm; parts of the reflected interval | `vr63_stored_checks.py`, no refit | `vr63_stored_checks.json` |
| Table S44; cells of Table S43 with the offset closer and errors without one cell; raw and calibrated gap of the same fits; composition of the lower tertiles; counts at 2.50 and 2.51 mm | `vr64_stored_checks.py`, no refit | `vr64_stored_checks.json` |
| Table S32; *J*_t of the designed dose; changes between the three protocols around 2.5 mm; below-cut shares of the training pools | `vr65_stored_checks.py`, no refit | `vr65_stored_checks.json` |
| Containment counts on the clipped scale, Section IV-E; one-seed quantiles in blocks of 1,000 replicates, Section IV-A | `vr67_stored_checks.py`, no refit | `vr67_stored_checks.json` |
| Tables S45, S55 and S72; set without a floor in Section IV-E | `vr69_stored_checks.py`, no refit | `vr69_stored_checks.json`; the set without a floor reads the per-lesion *q̂* and σ̂ of the original fits, not distributed |
| Table S48; capped set of Table S72 | `vr71_stored_checks.py`, no refit | `vr71_stored_checks.json`; the capped set reads the same per-lesion arrays as `vr70_stored_checks.py` |
| Method check of an offset estimate with the cap (Section S6) | `vr71_offset_cap_check.py`, tabular input, no learner | `vr71_offset_cap_check.json` |
| Fitted lower bound on malignant verification and fitted risks above 0.99 (Section S7); prevalence under the two readings (Section S1) | `vr72_stored_checks.py`, no refit | `vr72_stored_checks.json`; reads the same per-lesion arrays as `vr70_stored_checks.py` |
| Count-benchmark columns of Table S50; intervals and counts of fits in Table S45; last two columns of Table S72 | `vr70_stored_checks.py`, no refit | `vr70_stored_checks.json`; the columns of Table S72 read the same per-lesion arrays |
| Table S49, the difference between the two pipelines in Section IV-C, and the dose effects on calibrated logits | `vr22_pointwise_bridge.py`, `vr46_dose_fixed_val.py` and `vr55_checks.py` fit the replicates; `vr68_family_contrast.py --replicates` collects them in one file, and `vr68_family_contrast.py` reads that file | `vr68_family_replicates.csv` (1,600 lines, one per replicate, comparison, scale and concept, no lesion-level data); `vr68_family_contrast.json` |
| Table S26 | `vr36_subsample.py` | `vr36_subsample.json`, `vr36/` |
| Fig. 2(a); dose results of Section IV-B; Tables S35 and S36 | `vr46_dose_fixed_val.py` | `vr46_dose_fixed_val.json`, `vr46/` |
| Table S38 and the five-concept slopes of the joint training-and-validation dose | `vr32_dose_nuisance.py` | `vr32_dose_nuisance.json` |
| Table S52 | `vr33_bridge_alt.py` | `vr33_bridge_alt.json` |
| Table S8; simulated draws of Table S7 | `vr34_semisynth.py` (argument `mlp` or `gbm`) | `vr34_semisynth.json`, `vr34_semisynth_gbm.json` |
| Table S7; unclipped ψ and oracle sets | `vr53_semisynth_target.py` | `vr53_semisynth_target.json` |
| Table S65 | `vr37_overlap_sigma.py` | `vr37_overlap_sigma.json` |
| Tabular rows of Table S76 | `vr38_logit_tail.py` | `vr38_logit_tail.json` |
| Two further seeds per replicate for the three-seed bootstrap; Table S21 | `vr39_seed_variance.py` | `vr39/`, `vr39_seed_variance.json` |
| Table S9 | `vr34_semisynth.py` (argument `local`) | `vr34_semisynth_local.json` |
| Tables S66 and S67 | `vr40_support_composition.py` | `vr40_support_composition.json`; `vr40_sigma.npz`, not distributed |
| Table S84, Fig. S5 | `vr41_marginal_site.py` | `vr41_marginal_site.json` |
| Table S2; tabular rows of Table S73 | `vr42_sharp_weighted.py` | `vr42_sharp_weighted.json` |
| Table 1 intervals and labels (primary three-seed bootstrap, from `vr19/` and `vr39/`); Tables S16 and S27 | `vr43_three_seed_primary.py` | `vr43_three_seed_primary.json` |
| Table S85 | `vr35_marginal_rr.py` | `vr35_marginal_rr.json` |
| Monte Carlo audit of the one-seed check, Section S6 | `vr29_bootstrap_audit.py` | `vr29_bootstrap_audit.json` |
| Tabular rows of Tables S78 and S79 | `vr25_psi_sensitivity.py` | `vr25_psi_sensitivity.json` |
| Fig. 2(b); Table S46 | `vr22_pointwise_bridge.py` | `vr22_pointwise_bridge.json` |
| Tables S53, S59 and S64 | `vr16_mechanism.py` | `vr16_mechanism.json` |
| Tables S60 and S61; PAD-UFES-20 counts | `vr20_audit.py` | `vr20_audit.json` |
| Tables S30 and S69 | `vr12_claim_validation.py` | `vr12_claim_validation.json` |
| Slope version of the gap | `vr12_claim_validation.py --parts b` | `vr12_quantitative.json` |
| Fine-tuned and linear-probe models | `vr4_finetune.py` | `vr4_finetune.json`; `finetune/*.npz` and checkpoints, not distributed |
| Table S14; Fig. S3 | `vr5_representation.py` | `vr5_representation.json` |
| Verified-lesion target of the common readout, Section S5 | `vr58_readout_ratio.py` (CPU only, no argument), after `vr5_representation.py` | `vr58_readout_ratio.json` |
| Table S15 | `vr13_headswap.py` | `vr13_headswap.json` |
| Fig. S4; PAD-UFES-20 associations | `vr6_pad_boundary.py`; ISIC-2024 paths from `vr47_counts_audit.py` | `vr6_pad_boundary.json`, `vr47_counts_audit.json` |
| Tables S24 and S83; labels of Table 1 with all splits resampled; sharp marginal interval | `vr47_counts_audit.py` | `vr47_counts_audit.json` |
| Table S17 | `vr50_logit_clip.py` | `vr50_logit_clip.json` |
| Tables S18 and S80 | `vr51_direct_indeterminate.py`, driven by `supervise_vr51.sh` | `vr51_direct_indeterminate.json`, `vr51/` |
| Branches, input-matched σ̂ and isotonic bounds for tabular features, Section S7 | `vr48_nuisance_audit.py` (no argument) | `vr48_nuisance_audit.json` |
| Tables S20, S42 and S68; fixed-mixture columns of Table S83; second branch and tabular point floors under alternative σ̂ in Section S7 | `vr54_scope_checks.py` (parts `dose`, `patient`, `balance`, `site`, `branch`) | `vr54_scope_checks.json` |
| Table S70 | `vr6_pad_boundary.py` | `vr6_pad_boundary.json` |
| Tables S31, S50 and S62; tabular rows of Tables S74 and S77; isotonic share in Section S7 | `vr55_checks.py` (parts `matched`, `bridge`, `table2`, then `summarize`), driven by `supervise_vr55.sh` | `vr55_checks.json`, `vr55/` |
| Simple sign rules and reversal counts of Table S50 (field `bridge`; misses and smallest absolute contrasts under `bridge.total`); validation-source difference of Table S31 (field `matched`) | `vr56_stored_checks.py`, from stored outputs only | `vr56_stored_checks.json` |
| Clip of ĝ on the original split, Section S6 | `vr57_g_support.py` (CPU only, no argument) | `vr57_g_support.json` |
| Tables S81 and S82 | `vr49_indeterminate.py` | `vr49_indeterminate.json` |
| Patient split; nuisance estimates of *q* and σ | `vl_common.py`, `vl1_identification.py`, `vl3_learning.py` | `vl_split.json`; `vl_nuisance.npz` and `vl_nuisance_image.npz`, not distributed |
| Test AUROC of the tabular and frozen-image learners | `vl3_learning.py` | `vl3_learning.json` |
| Frozen ResNet-50 embeddings | `vl0_embed.py` | `embeddings/`, not distributed |
| Weights of the stored embeddings | `vr52_embed_provenance.py` | `vr52_embed_provenance.json` |
| Interval for *B* on ISIC-2024 | `vl1_identification.py` | `vl1_identification.json` |
| Figs. 1, 2 and S1 to S4, drawing | `vr11_paper_figures.py` | `paper/figures/` |
| Tables and result sentences | `paper/build_paper.py`, `paper/build_supplementary.py`, `paper/paper_numbers.py` | generated from the files above |

The patient split is frozen in `Result/vl_split.json`. Rebuilding it without retraining every model breaks the patient-disjoint property.

## Supplementary references

DerSimonian, R., & Laird, N. (1986). Meta-analysis in clinical trials. *Controlled Clinical Trials*, *7*(3), 177–188.

Kish, L. (1965). *Survey Sampling*. Wiley.

Kool, W., van Hoof, H., & Welling, M. (2019). Stochastic beams and where to find them: The Gumbel-top-k trick for sampling sequences without replacement. In *Proceedings of the 36th International Conference on Machine Learning* (pp. 3499–3508).

Kull, M., Silva Filho, T., & Flach, P. (2017). Beta calibration: A well-founded and easily implemented improvement on logistic calibration for binary classifiers. In *Proceedings of the 20th International Conference on Artificial Intelligence and Statistics*, PMLR 54 (pp. 623–631).

Kurtansky, N. R., D'Alessandro, B. M., Gillis, M. C., Betz-Stablein, B., Cerminara, S. E., Garcia, R., … & Rotemberg, V. (2024). The SLICE-3D dataset: 400,000 skin lesion image crops extracted from 3D TBP for skin cancer detection. *Scientific Data*, *11*(1), 884.

Mantel, N., & Haenszel, W. (1959). Statistical aspects of the analysis of data from retrospective studies of disease. *Journal of the National Cancer Institute*, *22*(4), 719–748.

Meurer, A., Smith, C. P., Paprocki, M., Čertík, O., Kirpichev, S. B., Rocklin, M., … & Scopatz, A. (2017). SymPy: Symbolic computing in Python. *PeerJ Computer Science*, *3*, e103.

Platt, J. C. (2000). Probabilities for SV machines. In A. J. Smola, P. Bartlett, B. Schölkopf, & D. Schuurmans (Eds.), *Advances in Large-Margin Classifiers* (pp. 61–74). MIT Press.

Politis, D. N., Romano, J. P., & Wolf, M. (1999). *Subsampling*. Springer.

Prentice, R. L., & Pyke, R. (1979). Logistic disease incidence models and case-control studies. *Biometrika*, *66*(3), 403–411.

Zadrozny, B., & Elkan, C. (2002). Transforming classifier scores into accurate multiclass probability estimates. In *Proceedings of the 8th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 694–699).
