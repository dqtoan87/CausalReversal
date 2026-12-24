# Supplementary Material

**Causal Analysis of Learning Reversal under Selective Verification in Skin Cancer Classification**

## S1. Notation and proofs

Table {{T:notation}} fixes the notation. The code uses the same names, so each symbol can be traced to its implementation.

**TABLE {{T:notation}}. Notation used in the paper and in the code.**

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

*Two stages.* Every recorded positive is tagged and linked, and *S* = 1 implies *F* = 1. Let *g*_tag(*x̃*) = P(*F* = 1 | *x̃*, *Y* = 0) and *g*_link(*x̃*) = P(*S* = 1 | *x̃*, *Y* = 0, *F* = 1). Then *g* = *g*_tag·*g*_link wherever *g*_tag > 0. Consider the Bayes-optimal learner of the law restricted to tagged lesions, *R* = *F*. Proposition 1 with *r*₁ = 1 and *r*₀ = *g*_tag gives its logit as that of M0 minus log *g*_tag. Applied again within the tagged lesions, with *r*₀ = *g*_link, it gives the logit of M2 as that of the tagged-only learner minus log *g*_link. On the common support, with the same evaluation law and tertiles, the Bayes contrast of M0 minus that of the tagged-only learner is the stratum contrast of log *g*_tag. That of the tagged-only learner minus that of M2 is the stratum contrast of log *g*_link. Their sum is *G*_k. The factors of Table {{T:stage60}} are the count versions of the two terms: log *B*_V is the log tag ratio plus the log link ratio. No learner was trained on all tagged lesions, so the decomposition is a statement about Bayes-optimal learners. Three results of the paper concern other objects. The tagged arm of Section IV-B draws a fixed number of tagged recorded negatives without linked histopathology. Table {{T:overlap}} changes the evaluation lesions with the learners held fixed. Table {{T:layers69}} describes the recorded label.

*Controlled selection dose.* Recorded-positive training lesions are drawn uniformly, so *r*₁ is constant. Each recorded-negative training lesion enters independently with probability ρ_η(*z*_k) = min{1, κ_η exp(η*z*_k)}. Here *z*_k is the standardized concept read from the lesion's released capture, and κ_η is chosen so that the expected number equals the target. The rule gives P(*R* = 1 | *z*_k, *x̃*, *Y* = 0) = ρ_η(*z*_k), so *r*₀(*x̃*) = E[ρ_η(*z*_k) | *X̃* = *x̃*, *Y* = 0] with no condition on *X*. If *z*_k is a function of *x̃*, then *r*₀(*x̃*) = ρ_η(*z*_k(*x̃*)) exactly, and the predicted change of Δ^Bayes_j is minus the stratum contrast of log ρ_η(*z*_k) on the evaluation population. Exactness refers to the Bayes shift when this rule, with κ_η fixed on the recorded negatives of the training pool, is applied to a source law with common class support. It does not refer to the empirical law of the pool, in which every lesion has its own input and *q* is zero or one. The effects of Section IV-B come from finite training draws and use the shift as a benchmark. Without the cap this is −η·μ_{kj}, with μ_{kj} = E[*z*_k | *t*_j = 1] − E[*z*_k | *t*_j = 0]. If the input determines *z*_k only partly, this average must be estimated. Ignoring the cap and treating *z*_k given *x̃* and *Y* = 0 as normal with mean *m*_k(*x̃*) and variance Var_k(*x̃*), log *r*₀(*x̃*) = log κ_η + η*m*_k(*x̃*) + η²Var_k(*x̃*)/2. The first-order prediction uses *m*_k only, which is exact when Var_k does not depend on *x̃*. The second-order prediction adds the stratum contrast of Var_k. Both are approximations. We estimate *m*_k by ridge regression of *z*_k on the input among recorded-negative training lesions, and Var_k by ridge regression of the squared residual on a held-out half.

*Sampling without replacement.* A second design drew exactly *n* recorded negatives by the Gumbel top-*k* construction (Kool et al., 2019) with weights *w* = exp(η*z*). Its inclusion probabilities are not proportional to *w*. They are well approximated by 1 − exp(−λ_G*w*), with λ_G fixed by the expected count, which is proportional to *w* only while λ_G*w* is small. Section S6 reports the size of the deviation.

**Proof of Lemma 1.** Among verified lesions in stratum *t*, P(*D* = 1, *S* = 1 | *t*) = *p*ₜπₜ¹ and P(*D* = 0, *S* = 1 | *t*) = (1 − *p*ₜ)πₜ⁰. The odds of disease among verified lesions are therefore odds(*p*ₜ)·πₜ¹/πₜ⁰. Taking the ratio across strata gives OR_{D|S} = OR_D·*A*/*B*, the classical multiplicative selection bias factor with the four selection probabilities grouped into a malignant and a benign ratio. Logarithms give log OR_{D|S} = θ − δ. For θ > 0, the association keeps its sign exactly when δ < θ. It is weaker when 0 < δ < θ and stronger when δ < 0. It reverses when δ > θ, which is equivalent to *B*/*A* > OR_D. For θ < 0 the same argument gives reversal for δ < θ, attenuation for θ < δ < 0 and amplification for δ > 0. If *A* = *B*, then OR_{D|S} = OR_D. If θ = 0, then log OR_{D|S} = −δ.

**Relation between *g*_t and *g*(*x̃*).** By iterated expectations, *g*_t = E[P(*S* = 1 | *X̃*, *Y* = 0, *t*) | *Y* = 0, *t*]. This equals E[*g*(*X̃*) | *Y* = 0, *t*] when *t* is a function of *x̃*, as for the tabular input, or when *S* is independent of *t* given *X̃* and *Y* = 0. Otherwise the two can differ. For example, if *X̃* carries no information, the three tertiles hold equally many recorded negatives and their verification rates are 0.10, 0.20 and 0.30, then *g*(*X̃*) = 0.20 in every tertile while *B*_V = 3. *B*_V is also a ratio of means, whereas *G*_k of Proposition 1 contrasts means of log *g* over the evaluation population. Only *G*_k equals the Bayes-optimal gap. We use *B*_V for Lemma 1, for the marginal analysis and to describe the strength of the designed dose. Its logarithm also serves as a count benchmark for the learner gap, without a theoretical claim (Table {{T:sign60}}). The count benchmark of a designed dose replaces *g* by ρ_η in the same way. Two steps separate the two benchmarks. The first is the order of averaging. For one inclusion probability ρ and one distribution of lesions, let *J*_t = log E[ρ | *t*] − E[log ρ | *t*]. By Jensen's inequality *J*_t ≥ 0, with equality only if ρ is almost surely constant within the tertile. The log ratio of means minus the contrast of mean logs is *J*₁ − *J*₀, which can have either sign. It is large when a few lesions of one tertile carry most of its inclusion probability (Table {{T:dosepairs63}}). The second is the choice of probability and lesions. The count uses inclusion given the tertile, among recorded negatives of the training pool. The offset uses inclusion given the input, on test lesions. In the example above, *g*(*X̃*) is constant, so both *J*_t are zero and the contrast of mean log *g* is zero, while log *B*_V = log 3. Little variation of *g* within a tertile therefore does not make the two benchmarks agree. Table {{T:aggregation64}} separates the two differences for the designed doses.

**Relation between *B* and *B*_V.** *g*ₜ = P(*S* = 1 | *Y* = 0, *t*) = (1 − *p*ₜ)πₜ⁰ / (1 − *p*ₜπₜ¹). Hence *B*_V = *B*·[(1 − *p*₁)(1 − *p*₀π₀¹)] / [(1 − *p*₀)(1 − *p*₁π₁¹)]. When disease is rare, each factor is close to one. Without the rare-disease approximation, *B* is partially identified. Write *N* = *S*(1 − *Y*), the indicator of a biopsied recorded negative, and νₜ = P(*N* = 1 | *t*) = (1 − *p*ₜ)πₜ⁰. Then *B* = [ν₁/(1 − *p*₁)] / [ν₀/(1 − *p*₀)], which is decreasing in *p*₀ and increasing in *p*₁. With each *p*ₜ in a known interval, the extremes of *B* are attained at the corners.

**Marginal risk ratio.** Because *Y* = *D*·*S*, P(*Y* = 1 | *t*) = *p*ₜπₜ¹, and hence RR_Y = RR_D·*A* exactly. The disease risk ratio exceeds one exactly when *A* < RR_Y, which is the most direct sensitivity parameter. A floor is one way to bound *A*. Because π₁¹ ≤ 1, the one-sided condition π₀¹ ≥ *s*_T on the lower stratum alone gives *A* ≤ 1/*s*_T. RR_D > 1 is then identified when RR_Y·*s*_T > 1. Here *s*_T is a floor on the stratum average π₀¹, not the pointwise floor *s*_min of Proposition 2. If the floor holds in both strata, the observed law bounds each disease risk by *p*_t ∈ [*q*_t, *p̄*_t], with *q*_t = P(*Y* = 1 | *t*), σ_t = P(*S* = 1 | *t*) and *p̄*_t = min{*q*_t/*s*_T, *q*_t + 1 − σ_t}. The second term holds because unverified malignant lesions cannot outnumber unverified lesions. For *q*₀, *q*₁ > 0 the sharp interval is RR_D ∈ [*q*₁/*p̄*₀, *p̄*₁/*q*₀]. When the floor branch *q*_t/*s*_T is active in both strata, it equals [*s*_T·RR_Y, RR_Y/*s*_T], that is *A* ∈ [*s*_T, 1/*s*_T]. Otherwise [*s*_T·RR_Y, RR_Y/*s*_T] is only an outer interval. For example, with *q*_t = 0.10 and σ_t = 0.95 in both strata and *s*_T = 0.5, the sharp interval is [2/3, 1.5], against [0.5, 2]. On ISIC-2024 the floor branch was active in both outer tertiles of every primary concept at every floor above 0.002 (script `vr47_counts_audit.py`), so the two intervals coincide there. RR_D > 1 needs only *q*₁ > *p̄*₀, which holds when RR_Y·*s*_T > 1 and uses only the lower-stratum floor. For two strata, log RR_D and θ = log OR_D have the same sign, because both are positive exactly when *p*₁ > *p*₀. The condition concerns the average malignant verification within a stratum. When the concept is a function of the learner's input, the pointwise floor *s*(*x̃*) ≥ *s*_min of Proposition 2 implies π_t¹ ≥ *s*_min, but not conversely, so the marginal result rests on a weaker assumption. With covariate-adjusted in place of crude risk ratios, the same argument holds within each covariate cell, so we report the adjusted version only as a sensitivity analysis.

**Lemma 2 (logistic learners).** Let *x* be a generic input. If logit *p*(*x*) = α + βᵀ*x* and π¹(*x*)/π⁰(*x*) = exp(ℓ₀ + λᵀ*x*) for a coefficient vector λ, then logit P(*D* = 1 | *x*, *S* = 1) = α + ℓ₀ + (β + λ)ᵀ*x*. A correctly specified logistic model fitted by maximum likelihood on verified lesions therefore has population optimum (α + ℓ₀, β + λ), unique when the verified design has full rank, and its estimator converges to it under the usual conditions. If the design has full rank on the support of *x*, λ = 0 exactly when π¹/π⁰ is constant in *x*; otherwise a constant ratio only means that λᵀ*x* is constant on that support. Verification that depends on the outcome only is one such case, not the only one.

**Proof of Lemma 2.** By Bayes' rule, odds(*D* = 1 | *x*, *S* = 1) = odds(*D* = 1 | *x*)·π¹(*x*)/π⁰(*x*). Under the log-linear likelihood ratio, logit P(*D* = 1 | *x*, *S* = 1) = α + ℓ₀ + (β + λ)ᵀ*x*. A logistic learner fitted on the verified population is then correctly specified, so its population optimum is β + λ. When λ = 0, the ratio π¹/π⁰ is constant and the slope is unchanged. Outcome-only verification is one such case, the setting of Prentice and Pyke (1979) for case-control sampling. A constant ratio does not imply outcome-only verification. For example, π⁰(*x*) = 0.1 + 0.1*x* and π¹ = 2π⁰ on *x* ∈ {0, 1} give λ = 0, although both depend on *x*. The odds identity at the start of this proof needs only Bayes' rule and positive verification probabilities. The additive shift of the coefficients by λ also needs the log-linear ratio and is not guaranteed without it.

**Proof of Proposition 2.** Because *Y* = *D*·*S*, *q*(*x̃*) = *p*(*x̃*)·*s*(*x̃*), so *p* = *q*/*s*. With *s* ∈ [*s*_min, 1], *p* ∈ [*q*, *q*/*s*_min]. In addition, P(*D* = 1, *S* = 0 | *x̃*) ≤ P(*S* = 0 | *x̃*), so *p* ≤ *q* + 1 − σ. Hence *p*(*x̃*) ∈ [*q*(*x̃*), *p̄*(*x̃*)]. The upper limit *q* + 1 − σ holds without any floor; the floor tightens it to *q*/*s*_min. The set without a floor is stated separately below. Setting *s* = 1 attains the lower endpoint. This choice, in which every malignant lesion is verified and *p* = *q*, satisfies every floor. Hence Δ_q, the contrast of logit *q* under *E*, lies in the set for every *s*_min, and ψ_L ≤ Δ_q ≤ ψ_U. With Δ_q > 0, no common floor can identify a negative sign of ψ_k, and with Δ_q < 0 none can identify a positive one. With Δ_q = 0, zero lies in the set at every floor. The same holds on the clipped scale. Setting *s* = *s*_min attains the upper endpoint when *q*/*s*_min binds, and assigning every unverified lesion with input *x̃* to disease attains it otherwise. Both choices are compatible with the observed distribution of (*X̃*, *t*, *S*, *Y*). The choice can differ across values of *x̃*, but not across lesions that share *x̃*, because *p* is a function of *x̃*. The risk functions *q*, σ and *p* belong to the source law *P*, and the target averages over the evaluation law *E*. Both the tertile probabilities and the expectation must come from *E*: by iterated expectations, E_E[*f*(*X̃*) | *t* = *j*] = E_E[*f*(*X̃*)·P_E(*t* = *j* | *X̃*)]/P_E(*t* = *j*), so ψ_k(*E*) = E_E[*a*_k(*X̃*) logit *p*(*X̃*)], with *a*_k computed under *E*. Weights taken from another law can change the sign of the functional even when the marginal law of *X̃* is the same. This functional is increasing in logit *p*(*x̃*) where *a*_k(*x̃*) > 0 and decreasing where *a*_k(*x̃*) < 0. Its smallest value, ψ_L, takes the lower endpoint where *a*_k > 0 and the upper endpoint where *a*_k < 0. Its largest value does the reverse. Where *a*_k(*x̃*) = 0 the endpoint chosen does not affect ψ_k. Every value between the two extremes is attained. *L* and *H* are already on the logit scale. For φ ∈ [0, 1], set *p*_φ = expit((1 − φ)*L* + φ*H*) pointwise. Then *p*_φ ∈ [*q*, *p̄*] at every input, so *s* = *q*/*p*_φ lies in [*s*_min, 1] and *p*_φ ≤ *q* + 1 − σ. Where *p*_φ > *q*, the excess risk *p*_φ − *q* is assigned to unverified lesions with that input, which is possible because *p*_φ − *q* ≤ 1 − σ. The target is linear in logit *p*, so it equals (1 − φ)ψ_L + φψ_U and takes every value in between. The interval is thus sharp relative to the nonparametric model of the observed data that satisfies *Y* = *D*·*S* and the pointwise floor. Sharpness relative to the observed law needs that law to fix *q* and σ on the inputs that *E* weights. This holds *E*-almost everywhere when the input law of *E* is absolutely continuous with respect to that of *P*. A fixed test sample can have probability zero under *P*, for example when the input distribution is continuous. There the interval is sharp given oracle values of *q* and σ at the test inputs, not identified from the observed law. Any further restriction on *s*(*x̃*), such as smoothness, monotonicity or links across inputs, can only narrow the interval. If *t* is a function of *x̃* under *E*, then *a*_k > 0 exactly on the upper stratum and *a*_k < 0 exactly on the lower one, which gives the stratum formulas. In general, the stratum formula for the lower endpoint equals E[*a*_k⁺ logit *q* − *a*_k⁻ logit *p̄*] minus a nonnegative term, with *a*_k⁺ and *a*_k⁻ the positive and negative parts of *a*_k. It assigns logit *p̄* ≥ logit *q* with weight P(*t* = 0 | *x̃*)/P(*t* = 0) also where *a*_k > 0, and logit *q* with weight P(*t* = 1 | *x̃*)/P(*t* = 1) also where *a*_k < 0. It is therefore a valid lower bound, and the same argument covers the upper endpoint. Its validity needs *p* ≤ *p̄*, and thus the floor, at every input with P(*t* = 0 | *x̃*) > 0. The sharp endpoint needs it only where *a*_k(*x̃*) < 0. A floor on the average verification rate of malignant lesions in the lower tertile, as in Section S7, would not suffice for either. Where *q*/*s*_min binds, logit *p̄* = logit *q* − log *s*_min + log[(1 − *q*)/(1 − *q*/*s*_min)], and the last term is nonnegative. The next statements concern the endpoints of the stratum formula. They are the sharp endpoints ψ_L and ψ_U when *t* is a function of *x̃* under *E*. If *q*/*s* binds throughout the lower stratum at floor *s*, the lower endpoint of the stratum formula is Δ_q + log *s* − ζ₀(*s*), with ζ₀(*s*) = E[log{(1 − *q*)/(1 − *q*/*s*)} | *t* = 0] ≥ 0. If it binds throughout the upper stratum, the same step gives the upper endpoint Δ_q − log *s* + ζ₁(*s*), with ζ₁ the same mean over *t* = 1. When *q*/*s* is small in both strata, this interval is close to Δ_q ± |log *s*|. Suppose Δ_q > 0 and *q*/*s* binds throughout the lower stratum at *s*₀ = exp(−Δ_q). Then the lower endpoint of the stratum formula at *s*₀ is −ζ₀(*s*₀) ≤ 0. It increases with *s*, so the tipping floor of the stratum formula is at least *s*₀, with near equality when *q* is small in the lower stratum. When *t* is a function of *x̃* under *E*, this floor is *s*∗. Otherwise the stratum formula is an outer bound and its tipping floor can exceed *s*∗. A valid floor strictly above it is then sufficient for ψ_k > 0. At that tipping floor itself the lower endpoint can equal zero. Take two inputs with *q* = 0.001 and 0.002 and σ = 0.20 at both, where the second input carries 75 percent of the upper tertile and 25 percent of the lower. On the unclipped logit, the sharp lower endpoint is half of logit 0.002 − logit(0.001/*s*), which is positive exactly above *s*∗ = 0.50. The lower endpoint of the stratum formula is zero at 0.7071, its tipping floor, and positive only above it. That floor is close to exp(−Δ_q) = 0.7068. The branch matters as well. In the next two examples risk is constant within each tertile, so the stratum formula is sharp. If the branch *q* + 1 − σ binds, ψ_L can be positive at every floor. For example, *q*₀ = 0.10, σ₀ = 0.99 and *q*₁ = 0.20, with constant risk within each tertile, give *p̄*₀ ≤ 0.11 and ψ_L ≥ logit 0.20 − logit 0.11 > 0 for every *s*, so *s*∗ = 0 although exp(−Δ_q) = 4/9. Where the floor branch binds, *s*∗ can still exceed exp(−Δ_q). With *q*₀ = 0.01, *q*₁ = 0.02, σ = 0.1 and *s*_min = 0.497, the floor exp(−Δ_q) = 0.495 is exceeded, yet ψ_L = logit 0.02 − logit 0.02012 < 0; the exact floor is *q*₀/*q*₁ = 0.5. *Bound without σ.* Dropping the second branch gives *p* ≤ min{*q*/*s*_min, 1}. This bound needs only the floor and *q* on the learner's input. It is never below *p̄* and equals it wherever *q*/*s*_min ≤ *q* + 1 − σ, so the resulting set is an outer set. Replacing σ(*x̃*) by a probability that conditions on another input, such as the tabular features for an image learner, is not valid in general. For example, take *q* = 0.20 and σ = 0.25 at an image input and *s*_min = 0.20. The bound is *p̄* = 0.95. A lesion with that image but a tabular verification probability of 0.90 would be given the bound 0.30, below risks that the data allow. Where min{*q*/*s*_min, 1} reaches one on inputs of positive mass with *a*_k < 0, the unclipped lower endpoint is −∞. Floors for tabular features use the two-branch bound and floors for image features the bound without σ, both clipped as in Section S7. The proposition assumes that *q* and *p̄* lie in (0, 1) and that logit *q* and logit *p̄* are integrable within each outer tertile, so that ψ_k, ψ_L and ψ_U are finite. The oracle tipping floor is *s*∗ = inf{*s* : ψ_L(*s*) > 0}, with *s*∗ undefined when no floor up to one gives ψ_L > 0. It is a property of the true *q* and σ. It is zero when the set without a floor already lies above zero, as in the first example above. Because ψ_L increases in *s*, a positive sign is identified for every floor strictly above *s*∗; at *s*∗ itself ψ_L can equal zero, as in the example. On ISIC-2024 we report the plug-in tipping floor *ŝ*∗, the smallest point of a grid of step 0.01 with ψ̂_L^ε > 0, which lies within 0.01 above the crossing of the clipped plug-in curve. Neither *ŝ*∗ nor the stability threshold *ŝ*₉₅ bounds *s*∗. For image features under a population law, the tipping floor of the outer set can exceed that of the sharp set, and a valid floor strictly above it is sufficient. The lower endpoint uses *p̄* only where *a*_k < 0, or, for the stratum formula, only on inputs in the lower stratum. Without a floor elsewhere, the smallest value of logit *p* there is still logit *q*, attained at *s* = 1. Identifying a positive sign thus needs the floor only on that part of the input space. The same holds for ψ_U with the roles reversed.

**Set without a floor.** Write *p*(*x̃*) = *q*(*x̃*) + *u*(*x̃*), where *u*(*x̃*) = P(*D* = 1, *S* = 0 | *x̃*) is the disease mass among unverified lesions. The observed law fixes *q* and σ. It leaves *u* free in [0, 1 − σ(*x̃*)], because any share of the unverified lesions with input *x̃* can be malignant. From *Y* = *D*·*S* alone, the pointwise set is therefore *p* ∈ [*q*, *q* + 1 − σ], endpoints included. This also holds where *q* = 0 and where *q* + 1 − σ = 1. A floor adds the constraint *q* ≥ *s*_min·*p*. Where *p* > 0 this is *s* ≥ *s*_min. Where *p* = 0 no lesion with that input is malignant and the constraint holds trivially. The two constraints together give [*q*, *p̄*]. Where *q* > 0, the set without a floor is the limit of [*q*, *p̄*] as *s*_min tends to zero. Where *q* = 0 it is not. With *q* = 0 and σ = 0.2, for example, every positive floor gives *p* = 0, whereas the set without a floor is [0, 0.8]. If *q* and *q* + 1 − σ lie in (0, 1) with integrable logits, the proof above applies with *q* + 1 − σ in place of *p̄* and gives a sharp interval for ψ_k. At the boundaries a logit is infinite, and the statement is made for the clipped target below.

**What a floor gives.** A floor does not by itself sign the target. The sign is identified as positive when ψ_L > 0 at that floor and as negative when ψ_U < 0, on the same scale, input and evaluation law. If *q* is constant on the support of *E*, for example, the floor *s*_min = 1 gives *p* = *q* and ψ_k = 0. Nor is a floor necessary. Where verification is frequent, the set without a floor can exclude zero, as in the example with *s*∗ = 0 above. A floor is a strong statement where verification is rare. On the support 0 < *q* < σ, π¹/π⁰ = (*s* − *q*)/(σ − *q*), with π^d(*x̃*) = P(*S* = 1 | *D* = *d*, *x̃*). This ratio is at least *s*_min/σ(*x̃*) when *s*_min ≥ σ(*x̃*). The floor then asserts that malignant lesions with input *x̃* are verified at least *s*_min/σ(*x̃*) times as often as non-malignant ones. The marginal verification rate of the release does not give σ at an input, so we attach no number to this ratio. The observed law itself gives *s* ≥ *q*/(*q* + 1 − σ) where *q* > 0, because *p* ≤ *q* + 1 − σ. Section S7 reports the fitted value of this bound.

**Proof of the corollary (two compatible readings).** On the common class support of Proposition 1, 0 < *q* < σ, so *q*/σ lies in (0, 1). Both *p* = *q* and *p* = *q*/σ lie in [*q*, *q* + 1 − σ], because *q* + 1 − σ − *q*/σ = (1 − σ)(1 − *q*/σ) ≥ 0. By the mass allocation above, each is compatible with the observed law. Under *p* = *q*, *s* = 1 and every malignant lesion is verified. Under *p* = *q*/σ, P(*D* = 1 | *x̃*) = P(*D* = 1 | *x̃*, *S* = 1), so *D* and *S* are independent given *x̃*. The Bayes-optimal M0 predicts *q*, and the Bayes-optimal M2 predicts P(*Y* = 1 | *x̃*, *S* = 1) = *q*/σ. With finite and integrable logits, ψ_k therefore equals Δ^Bayes_{M0,k} under the first reading and Δ^Bayes_{M2,k} under the second, for the same input, evaluation law and tertiles. If these two contrasts have strictly opposite signs, the set without a floor contains values of both signs. So does every set with a floor that does not exceed σ on the support, because *q*/σ ≤ *q*/*s*_min there. With clip_ε applied to *q* and to *q*/σ before the logit, the same holds for ψ_k^ε and the clipped Bayes contrasts. In general, the odds of disease among verified lesions are odds(*p*)·π¹/π⁰, as in the proof of Lemma 2. Hence Δ^Bayes_{M2,k} is ψ_k plus the stratum contrast of log(π¹/π⁰), and Δ^Bayes_{M0,k} = Δ^Bayes_{M2,k} + *G*_k. The first correction involves the unobserved verification of malignant and benign lesions. The corollary concerns Bayes-optimal learners. The contrasts of Table 1 come from finite networks with clipping, early stopping and their own validation sets, and do not establish its premise.

**Width of the set without a floor.** Both readings lie in the identified set of ψ_k without a floor. Its diameter is therefore at least |Δ^Bayes_{M0,k} − Δ^Bayes_{M2,k}| = |*G*_k|. The conditions are those of the corollary: common class support, finite and integrable logits, and the same input, evaluation law and tertiles. On a fixed test sample the statement concerns the oracle set at the test inputs. It holds whatever the signs of the two contrasts. A reversal of the Bayes-optimal learners is the case in which the two values have strictly opposite signs, and only then does the argument give both signs of ψ_k. If one contrast is zero, the set contains zero and need not contain values of both signs. Let the tertile be a function of the input, with *q* = 0.10 in both tertiles, σ = 1 in the lower and σ = 0.20 in the upper. Then Δ^Bayes_{M0,k} = 0 and Δ^Bayes_{M2,k} = logit 0.50 − logit 0.10 > 0. Without a floor, *p* = 0.10 in the lower tertile and *p* ∈ [0.10, 0.90] in the upper, so the set is [0, logit 0.90 − logit 0.10] and holds no negative value. On the clipped scale the same argument gives the absolute difference of the two Bayes contrasts after the common clip_ε, which need not equal |*G*_k|. The gap between two trained networks and the estimate Ĝ_k are empirical quantities. They give no guaranteed lower bound on the width of the oracle set.

**Scale of the two readings.** The two readings can imply different amounts of disease. {{N:readings72}} Where σ > 0, *q*/σ = P(*Y* = 1 | *x̃*, *S* = 1), the Bayes target of M2, so the second value needs no ratio of two fitted nuisances. It is the mean of that probability over the chosen law, given enough support and a model that estimates the conditional probability. We report no such value. Calibration among verified lesions does not show accuracy at inputs that are rarely verified. A mean over the test lesions would also be a model-based estimate for the test law, not for the release.

**Disease-relative reversal of each learner.** Let Λ_k be the stratum contrast of log(π¹/π⁰). On the unclipped Bayes scale, Δ^Bayes_{M2,k} = ψ_k + Λ_k and Δ^Bayes_{M0,k} = ψ_k + Λ_k + *G*_k. M2 is reversed relative to disease when ψ_k(ψ_k + Λ_k) < 0, and M0 when ψ_k(ψ_k + Λ_k + *G*_k) < 0. For an evaluation law that is absolutely continuous with respect to *P*, *G*_k is identified from the records. Λ_k is not in general, because it separates the verification of malignant and of benign lesions. Where every lesion is verified, both are zero. For a fitted learner *m* the definition is Δ_{m,k}·ψ_k^ε < 0 on the clipped logit. Two statements about the direction must be kept apart. At the oracle level, *p* = *q* satisfies every floor, so if Δ_q > 0 no floor identifies a negative ψ_k. The same holds for ψ_k^ε with the clipped logit of *q*. At the plug-in level, every Δ̂_q of Table 2 is positive, so with those fits the estimated set can exclude zero only on the positive side, whatever the floor. That is a property of the procedure. An estimated endpoint above zero does not establish the sign of ψ_k^ε. In the semi-synthetic designs of Section S2, plug-in sets excluded zero while every oracle set contained it. Table 2 therefore does not show which learner agrees with disease.

**Clipped target.** The data analysis passes every probability through clip_ε(*u*) = min{1 − ε, max{ε, *u*}} with ε = 10⁻⁷ before the logit, as for the learned contrasts. Its target is ψ_k^ε = E[logit clip_ε(*p*(*X̃*)) | *t* = 1] − E[logit clip_ε(*p*(*X̃*)) | *t* = 0]. Because clip_ε is nondecreasing, *q* ≤ *p* ≤ *p̄* gives clip_ε(*q*) ≤ clip_ε(*p*) ≤ clip_ε(*p̄*). The proof above then applies with the clipped endpoints, which are attained by the same choices of *s*, and clip_ε is continuous, so every value in between is attained. Integrability holds for any *q*, because the clipped logit is bounded by 16.12. The same argument covers the set without a floor, with clip_ε(*q* + 1 − σ) as the upper endpoint, also where *q* = 0 or *q* + 1 − σ = 1. In the example with *q* = 0 and σ = 0.2, the clipped risk ranges over [ε, 0.8] without a floor and equals ε under every positive floor. The two targets can have opposite signs, even for known risks. Take two equally likely inputs with risks 10⁻¹² and 10⁻³ in the upper tertile and one input with risk 10⁻⁶ in the lower. Then ψ_k = −3.45, while ψ_k^ε = +2.30, because the first risk is raised to 10⁻⁷. A statement about the sign of ψ̂_L^ε thus concerns ψ_k^ε, and carries over to ψ_k only if risks outside [ε, 1 − ε] contribute little. Isotonic estimates of *q* are also bounded below at *q*_min = 10⁻⁶ before any other step (Section S7). That bound belongs to the estimator. ε, and with it the target, is the same for every estimator. On the clipped scale, a learner-scale disease-relative reversal of learner *m* is Δ_{m,k}·ψ_k^ε < 0, and the plug-in statements of Sections IV-E and S7 use this version. The oracle statements of Proposition 2 concern ψ_k. One could instead assume *p* ∈ [ε, 1 − ε], but that assumption has to agree with the observed law and the floor. With *q*(*x̃*) = 10⁻⁹ and *s*_min = 0.5, for example, *p*(*x̃*) ≤ 2 × 10⁻⁹ < ε.

**Estimated endpoints.** Proposition 2 guarantees ψ_L ≤ ψ_k, and ψ_L^ε ≤ ψ_k^ε on the clipped scale, for endpoints computed from the true *q* and σ when the stated assumptions hold. It gives no such guarantee for an estimated endpoint. At *s*_min = 1, for example, *p* = *q* and the target and the oracle endpoint coincide. An estimate of *q* whose tertile contrast is larger than the true one then puts ψ̂_L^ε above the target. A positive ψ̂_L^ε, and the share of refits in which it is positive, are therefore properties of the plug-in procedure.

**Estimated weights.** The sharp set needs the sign of *a*_k, which for image features is a further nuisance. A plug-in with an estimate â_k whose sign is wrong on part of the input space is no longer guaranteed to be a lower bound for ψ_k, because it can assign logit *q* where the true weight is negative. We have not established the finite-sample validity of such a plug-in. Sharpness is a property of the population set with the true *a*_k. The stratum formula needs no such estimate. Under a population evaluation law in which images determine the tertile only partly, it is a valid outer bound. Under the empirical test distribution, every image has its own input and one tertile, so *t* is a function of *x̃* there and the stratum formula is the sharp set for the test-sample target, given oracle values of *q* and σ at the test inputs. The estimated-weight approximation keeps the stratum averages and gives each lesion the endpoint selected by the sign of a proxy weight, estimated by cross-fitting on the test patients. It remains exploratory. Script `vr42_sharp_weighted.py` checks both statements on a known population and compares the two on ISIC-2024 (Section S7). Table {{T:theory42}} uses a one-dimensional input on a grid and a concept equal to the input plus Gaussian noise of the stated scale. Disease and malignant verification are known functions of the input. With no noise the two sets coincide. With noise the stratum formula is wider, both sets contain the true ψ, and the sharp set is attained. Reversing the sign of the weight moves the lower endpoint above the true ψ. Each floor is paired with one disease slope, 0.3, 0 and −0.2 for floors of 0.5, 0.7 and 0.9, so the true ψ changes with the floor.

**TABLE {{T:theory42}}. Stratum formula and sharp set on a known population.**

{{TABLE:theory42}}

## S2. Validation of the theory

Table {{T:theory}} summarizes the checks. Identity errors are maximum absolute errors on the log odds scale. Agreement is the fraction of cases in which the observed region or reversal matches the statement. The Lemma 2 rows use 48 designs each, with a concept and a covariate whose correlation is 0 or 0.5 (script `vr1_reversal_theory.py`). In the log-linear rows, π¹ and π⁰ are exponential in the concept. In the floor rows, π¹ is a logistic function of the concept with a floor of 0.5, which is not log-linear in general. There λ is replaced by the mean derivative of log(π¹/π⁰) in the concept among malignant lesions, so the coefficient error measures this approximation. The row "prediction from observables" compares the sign of the population logistic slope of M2 with the prediction β_M0 − β_N, where β_N is the slope of a logistic model for *N* = *S*(1 − *Y*) on the same input (script `vr2_phase_diagram.py`). The row "ISIC-2024 slope identity" fits logistic models on the five standardized concepts and the covariates for *Y* on all lesions, *Y* on verified lesions and *N* on all lesions, and reports β_M0 − β_M2 − β_N (script `vr1_reversal_theory.py`). Proposition 1 makes this difference zero only for the Bayes-optimal logits and with log *g* in place of logit P(*N* = 1 | *x̃*), so the residual measures these approximations, not an error of the identity.

**TABLE {{T:theory}}. Validation of the identities.**

{{TABLE:theory}}

Script `vr10_symbolic.py` checks each statement with sympy (Meurer et al., 2017) on a declared positive domain. Table {{T:symbolic}} lists the statements. All were verified. Checks L1.12, L2.3 and L2.4 are auxiliary: the marginal identity of Section S1 and two elementary relations between the logit and the log of a probability. For the attenuation sets, sympy does not reduce the intersection when θ is symbolic, so they were confirmed at |θ| ∈ {0.1, 1, 7/3, 50}.

**TABLE {{T:symbolic}}. Symbolic checks.**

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

**Simulation of Proposition 2.** Script `vr23_psi_sim.py` draws populations of 300,000 lesions with prevalence 0.5 percent, five concepts and three noise features. Malignant verification is π¹(*x*) = *s*_true + (1 − *s*_true)·expit(*w*₁ᵀ*c*), where *c* is the vector of the five concepts and *w*₁ a fixed vector of weights, with true floors 0.5, 0.7 and 0.9. Benign lesions are tagged and verified with probabilities that depend on appearance, with a mean verification rate of 0.3 percent. Concepts are independent or have pairwise correlation 0.5. Nuisance models are fitted on 200,000 lesions and the sets are evaluated on the other 100,000, at assumed floors 0.3, 0.5, 0.7 and 0.9. The oracle set uses the true *q* and σ, and the plug-in set uses gradient-boosting estimates of both. Table {{T:psisim}} reports how often each set contained the true ψ and how often it certified a sign. A set certifies a sign when it excludes zero; the term describes the set, not a statistical guarantee. No false-sign certification occurred in this design. Containment fell when the assumed floor exceeded the true one, as the proposition allows.

In Table {{T:psisim}}, entries are fractions over settings and concepts. The second row is the part of the first with correlated concepts.

**TABLE {{T:psisim}}. Proposition 2 in simulation.**

{{TABLE:psisim}}

**Stress test of Proposition 2.** Script `vr28_psi_stress.py` searches for the failure that matters most, a certified sign opposite to the true one. It uses true floors of 0.1, 0.3, 0.5 and 0.9 and assumed floors from 0.1 to 0.9, so that many settings overstate the floor. Besides the design above, an adversarial design sets the disease effects of four concepts to 0, −0.3, 0.05 and −0.2. Malignant verification rises steeply with these concepts, so the recorded label has a positive contrast while ψ is zero or negative. Three constructions are compared: the oracle set, a gradient-boosting plug-in, and a two-layer perceptron trained for 30 epochs and Platt-calibrated on a held-out validation split, which mirrors the analysis of ISIC-2024. Table {{T:psistress}} reports the results. With a valid floor, no construction certified the wrong sign in either design. With an overstated floor in the adversarial design, all three did in some settings, mostly when the true floor was 0.1 and the assumed one was 0.5 or more. Several of these settings have ψ close to zero, and the others have ψ of −0.44 and −0.65. A conclusion that rests on the floor branch therefore needs the floor assumption. An overstated floor can lose containment, and the simulation offers no protection against it.

In Table {{T:psistress}}, entries are fractions over settings and concepts, and ψ ≤ 0 counts pairs of a setting and a concept whose true target is not positive.

**TABLE {{T:psistress}}. Stress test of Proposition 2.**

{{TABLE:psistress}}

**Semi-synthetic test on the ISIC-2024 inputs.** The simulations above use eight synthetic features and do not reproduce the rare-event and support structure of ISIC-2024. Script `vr34_semisynth.py` keeps the real learner inputs and the real patient split. It also keeps three functions of the input, estimated once from the real data: a calibrated risk logit, a ridge prediction of color variegation, and the verification propensity among recorded negatives. The risk logit comes from the perceptron M0 in one design and from gradient boosting in a second, so that neither estimator of *q* is favored by the data-generating process. Disease is drawn with logit *p*(*x̃*) = α + ℓ(*x̃*) + *b*·*m*(*x̃*). Here ℓ is the standardized risk logit and *m* the standardized color prediction. The intercept α sets the prevalence to 0.2 or 0.5 percent, and *b* sets the true ψ for color variegation to about 0.6, 0 or −0.3. Malignant verification is *s*(*x̃*) = *s*_true + (1 − *s*_true)·expit(−1 + 1.5*m*(*x̃*)), with *s*_true of 0.5 or 0.8, so it rises with the concept, and benign verification is the real propensity. Recorded labels follow *Y* = *D*·*S*. For each of 24 settings per family and design, the same three estimates of *q* as in Section S6 were fitted to the simulated labels. As in the analysis of ISIC-2024, the plug-in endpoints are clipped: Platt and gradient-boosting estimates are clipped at 10⁻⁷ before the logit, and isotonic estimates are bounded at 10⁻⁶ before the floor is applied. σ̂ is a perceptron trained on the simulated *S* and Platt-calibrated on the validation set. It is raised to *q̂* where it falls below it, which keeps the second branch at most one. The three estimates of *q* share each simulated draw and σ̂. The plug-in set was evaluated at the true floor. For both inputs it uses the two branches of *p̄*. The image rows of Table 2 drop the second branch, which can only widen the set for the same *q̂* and clipping, so the rates below are not those of that procedure. The set uses the stratum formula, which is sharp for the tabular input and, on the test sample, for image features. {{N:semi53}} The containment rate is the share of simulated settings in which the plug-in set contained the true target. {{N:contain60}} These rates describe the plug-in set, not the coverage of a confidence procedure. {{N:miss53}} M2 and ĝ, a perceptron or gradient boosting, were also fitted. We recorded the lesion-level slope of the calibrated gap on log ĝ. The population identity fixes at one the slope of the Bayes gap on log *g*. It fixes no slope for a gap between two separately calibrated logits (Section S6). Table {{T:semi34}} reports the sets and Table {{T:semibridge34}} the slopes.

In Table {{T:semi34}}, disease risk is built from the perceptron or from gradient boosting on the ISIC-2024 inputs, and ψ and the oracle set are on the unclipped scale. The text above gives the counts with both clipped. Counts are over the 8 settings of each row. A wrong sign is a set excluding zero on the side opposite to a ψ beyond ±0.05. "Excludes zero, oracle does not" counts sets that exclude zero while the oracle set contains it. A tipping floor below the oracle one includes sets whose lower endpoint turns positive on the grid while the oracle one does not.

**TABLE {{T:semi34}}. Semi-synthetic test of the plug-in set at the true floor.**

{{TABLE:semi34}}

{{N:semi_bridge}}

In Table {{T:semibridge34}}, the gap is calibrated and regressed on log ĝ in designs where Proposition 1 holds for the Bayes-optimal logits.

**TABLE {{T:semibridge34}}. Lesion-level slope of the learner gap in the semi-synthetic designs.**

{{TABLE:semibridge34}}

**Local violation of the floor.** The designs above satisfy the assumed floor everywhere. Running `vr34_semisynth.py` with the argument `local` keeps the perceptron design with one change. Malignant verification is set to 0.20 among the 30 percent of lesions with the lowest true overall verification propensity. This is below the assumed floor of 0.5 or 0.8, which still holds elsewhere. This mimics a floor that looks reasonable on average but fails where verification is rarest. The oracle set uses the true *q* and σ at the assumed floor, so its errors come from the assumption alone. Clipping at 10⁻⁷ did not bind for ψ or the oracle set in this design (`vr53_semisynth_target.py`). Table {{T:local34}} reports containment and certification over the 24 settings per family.

In Table {{T:local34}}, sets are evaluated at the assumed floor. A wrong sign counts a certified sign opposite to a true ψ beyond ±0.05.

**TABLE {{T:local34}}. Semi-synthetic test with the floor violated where verification is rarest.**

{{TABLE:local34}}

## S3. Phase diagram design

The concept *c* is evaluated on a grid of 161 points on [−4, 4] with normal weights, and the hidden severity *h* on 16 Gauss-Hermite nodes. Every quantity is an expectation over this weighted grid, which discretizes the population; no sampling enters. The disease model is logit P(*D* | *c*, *h*) = α + β*c* + γ*h*, with α solved for the target prevalence. Benign verification is π⁰(*c*) = expit(*b*₀ + *b*′*c*), with *b*₀ solved for a mean of 0.3 percent. Malignant verification is π¹(*c*, *h*) = *s*_lo + (1 − *s*_lo)·expit(*a*′*c* + γ*h*). The grid crosses β ∈ {0.25, 0.5, 1}, *b*′ ∈ {0, 0.5, 1, 1.5, 2, 3}, *s*_lo ∈ {0.5, 0.7, 0.9}, *a*′ ∈ {−1, 0, 1}, prevalence ∈ {0.002, 0.02} and γ ∈ {0, 1}. Tertile cut points are ±0.4307. Population-optimal logistic learners are fitted by Newton iterations on the weighted grid. In most grid populations, such as those with *a*′ = γ = 0 and *b*′ ≠ 0, log(π¹/π⁰) is not linear in *c*, so the phase diagram does not test Lemma 2.

With no appearance-driven biopsy of benign lesions (*b*′ = 0), no population had a marginal association reversal. At *b*′ = 1, 84 percent had one, and at *b*′ of 1.5 or more, all did. The slope of the recorded-label learner had the sign of the disease slope in all 648 populations. The finite-sample check draws 300,000 lesions at each of 24 random grid points and trains M0 and M2 perceptrons on *c* plus two noise features. In the 15 populations predicted to reverse, the M2 contrast ranged from −4.60 to −0.23 and the M0 contrast from +0.51 to +2.85. In the 9 predicted not to reverse, both contrasts were positive, with M2 at least +0.11.

Whether the population-optimal verified-only learner reversed agreed with the region of Lemma 1 in 647 of 648 populations. The learner's target is a logistic slope on the grid, and Lemma 1 concerns the tertile log odds ratio, so the two can differ near the boundary. {{N:phase_disagree}} This disagreement is not an error of Lemma 1, whose identity is verified symbolically (Table {{T:symbolic}}).

In Fig. S1, each point is one of 648 simulated populations, shaded by the regions of Lemma 1. The circled point is the single population where the learner disagrees with the region. The figure file is `figures/figS1_phase_diagram.png`.

**Fig. S1.** Reversal boundary in simulation.

## S4. Sensitivity to the concept definition

Seven definitions were applied to the same predictions. Four split the concept: tertile (primary), quartile, quintile and median splits. Three are slopes of the logit: an ordinary least squares slope on the standardized concept, the same slope after removing each patient's mean, and a slope on the concept's cohort percentile rank. Table {{T:definitions}} reports the three primary concepts. Color variegation and lesion-skin contrast keep opposite point-estimate signs under every definition in every family; for color the within-patient slope shrinks the verified-only contrast but keeps its sign. These are point estimates, and the fine-tuned M0 contrast of lesion-skin contrast has a 95 percent interval that includes zero. Size keeps opposite point-estimate signs under every split-based definition and under the rank slope in every family. Under the ordinary and within-patient slopes its verified-only estimate is near zero or positive: −0.06 and −0.04 with tabular features, −0.02 and +0.01 with image features, and positive in the linear-probe and fine-tuned families. The size reversal thus holds for the split-based definitions and the rank slope, but not for slopes on the standardized measurement. This is a sensitivity of the estimand, not a failure of the primary inference, which is defined on tertiles.

Fig. S2 shows the tertile contrasts of the five concepts in all four families. {{N:families63}}

In Fig. S2, M0 is shown as circles and M2 as triangles on panel-specific scales. The frozen-feature panels use clipped logits on all 78,625 test lesions. The linear-probe and fine-tuned panels use pre-sigmoid logits on a uniform sample of 30,000 test lesions from 207 patients (Table {{T:settings}}). Bars are 95 percent test-patient bootstrap intervals conditional on the fitted models, so they differ from the refitted quantiles of Table 1. The figure file is `figures/figS2_learner_families.png`.

**Fig. S2.** Learned contrasts of M0 and M2 in the four learner families.

In Table {{T:definitions}}, each cell gives Δ_M0 / Δ_M2, and values condition on the fitted models.

**TABLE {{T:definitions}}. Learned contrasts under seven concept definitions.**

{{TABLE:definitions}}

**Other summaries of the output.** The mean logit matches the offset of Proposition 1, which adds on the logit scale. A contrast of another summary is another estimand. Script `vr62_output_scale.py` computed two from the stored test logits of the original fits. The first is the difference of the tertile medians of the logit. The median of a tertile is the smallest logit at which the cumulative weight reaches one half. It is an order statistic, so within one fit the sign of the difference is the same on every strictly increasing scale of the output. A median that averages two middle values would not have this property. The reported value averages the three seeds on the logit scale, and that average is not invariant either. The second is the log ratio of mean predicted probabilities, which lesions with high scores dominate. {{N:scale62}} Both summaries were added after inspection. They use the raw scale, as in Table 1.

In Table {{T:scale62}}, values average the original fits with seeds 0 to 2. The last column counts, for each summary, the resamples of test patients in which Δ_M0 and Δ_M2 have opposite signs, with the learners held fixed.

**TABLE {{T:scale62}}. Learned contrasts under two other summaries of the output.**

{{TABLE:scale62}}

## S5. Learner settings and localization of the reversal

Table {{T:settings}} lists the training settings. The diagnostics at the end of this section ask whether the reversal can be placed in the encoder or in the head. They do not show a representation-level reversal, and they cannot exclude a contribution of the representation.

In Table {{T:settings}}, M0 and M2 of each family share every setting and rule. The realized batch size and the validation set follow from their lesions. For the frozen-feature perceptrons, M0 trains, early-stops and is calibrated on all training and validation lesions, M2 on the verified ones only. The linear probe and the fine-tuned network run for a fixed number of steps, select the checkpoint by validation AUROC on the sets listed below and are not calibrated.

**TABLE {{T:settings}}. Training settings of the learner families.**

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

**Inputs and units.** Table {{T:manifest}} lists the inputs; Section S8 lists the software versions. Each ISIC-2024 image crop is one lesion and has equal weight in every contrast. Patients are the unit of every split and resample. Tertile cut points are computed once on the whole cohort, with the lower tertile at or below the 1/3 quantile and the upper at or above the 2/3 quantile, and stay fixed in every resample. {{N:tertiles61}} The three splits hold 624, 209 and 209 patients, 241,485, 80,949 and 78,625 lesions, 622, 231 and 215 verified lesions, and 222, 92 and 79 recorded positives. The frozen-feature perceptrons use batches of 4,096 lesions, or one twentieth of a smaller training set with at least 64, early stopping with patience 5, and single precision.

**TABLE {{T:manifest}}. Inputs of the learners.**

| Input | Columns | Processing |
| --- | --- | --- |
| Concepts | color variegation `tbp_lv_norm_color`, size `tbp_lv_areaMM2` (mm²), lesion-skin contrast `tbp_lv_deltaLBnorm`, asymmetry `tbp_lv_symm_2axis`, border irregularity `tbp_lv_norm_border` | z-scored on the whole cohort; part of the tabular input |
| Other measurements of the total-body photography system | `tbp_lv_A`, `Aext`, `B`, `Bext`, `C`, `Cext`, `H`, `Hext`, `L`, `Lext`, `area_perim_ratio`, `color_std_mean`, `deltaA`, `deltaB`, `deltaL`, `deltaLB`, `eccentricity`, `minorAxisMM`, `nevi_confidence`, `perimeterMM`, `radial_color_std_max`, `stdL`, `stdLExt`, `symm_2axis_angle` (each with the prefix `tbp_lv_`) | z-scored on the whole cohort without labels; missing values set to 0; `nevi_confidence` is the output of a convolutional network of the imaging system that scores how likely a lesion is a nevus (Kurtansky et al., 2024), so it is a model-derived input |
| Covariates | age, sex, anatomical site, acquisition site, skin-tone quartile of the individual typology angle | age centered at 50 and scaled by 10, median-imputed, with a missing indicator; categories one-hot with the first level dropped; 18 columns |
| Excluded | patient and lesion identifiers, the lesion identifier that defines *F*, 3D coordinates, location strings, the lesion-detection confidence (`tbp_lv_dnn_lesion_confidence`), and every diagnosis or histopathology field | not used by any learner |
| Image features | 2,048 pooled features of ResNet-50 with ImageNet weights (torchvision IMAGENET1K_V2) | crop resized bilinearly to 224 × 224, normalized with ImageNet means, stored in half precision, each feature z-scored on the whole cohort |

Test AUROC for the recorded label was 0.941 under M0 and 0.708 under M2 with tabular features. With frozen image features it was 0.815 and 0.689. With fine-tuning it was 0.912 to 0.918 and 0.731 to 0.752 for seeds 0 to 2.

**Common readout.** These diagnostics use the uniform sample of 30,000 test lesions of Table {{T:settings}}, the same for every encoder. On each encoder's penultimate features, we fitted a ridge regression to a target that is the same for both encoders. The first target is the logit of the recorded-label risk *q̂*. The second is the logit of verified-lesion risk *q̂*/σ̂. Here *q̂* and σ̂ are gradient-boosting models on the 47 tabular inputs of Table {{T:manifest}}, fitted without the test patients. This σ̂ is the common σ̂ that defines the restricted test populations of Section IV-D and the nuisance of the tabular bounds of Section III-E. It serves here only to define a readout target that is the same for every encoder, and it does not enter the image-feature bounds. {{N:readout_ratio}} We also fitted a ridge direction for each concept, with its measured value of Table {{T:manifest}} as the target, not its image proxy. The alignment is the cosine between the readout direction and the concept direction. Opposite signs of this cosine between the M0 and M2 encoders would indicate a reversal in alignment under this diagnostic, not necessarily in the contrast after the head. For the layer-3 shift, a ridge regression of each standardized measured concept on the spatially pooled layer-3 activations gives a concept direction. It is fitted on the 30,000 lesions together with the test lesions that carry a manual tag. At every spatial location, the activations are shifted along that direction by plus and minus one standard deviation of their projection on it. The shifted activations pass through layer 4 and the head. The output change is half the difference of the two logits, averaged over 3,000 of the 30,000 lesions. Because this response includes layer 4 and the trained head, this diagnostic and the alignment can disagree on whether M0 and M2 differ in sign, as for lesion-skin contrast in Table {{T:repr}}.

In Table {{T:repr}}, values are averaged over seeds 0 to 2, and the last column counts the seeds in which M0 and M2 have opposite signs. Table {{T:repr}} and Fig. S3 use the concept list of the image-proxy analyses of Section S6. That list leaves out size, whose image proxy did not track the measured size. The diagnostics here use measured values, so leaving out size is a choice of scope. Among the representation diagnostics, only the head swap covers size.

**TABLE {{T:repr}}. Representation diagnostics after fine-tuning.**

{{TABLE:repr}}

{{N:r2_vr5}} Linear centered kernel alignment between M0 and M2 features was 0.79, 0.22 and 0.74 across seeds 0 to 2. Alignment between two seeds of M0 was 0.39, against 0.98 for two seeds of M2. Fine-tuning under M0 is thus much less stable across seeds, and we treat alignment measures only as secondary diagnostics.

**Head swap.** For each of five seeds, both fine-tuned encoders were frozen. New linear heads were trained on their penultimate features under both regimes, with the linear-probe recipe of Table {{T:settings}}, and all four pairings were evaluated on the same 30,000 test lesions. The head effect is the mean contrast under M2 heads minus that under M0 heads, averaged over the two encoders. The encoder effect is the mean contrast on the M2 encoder minus that on the M0 encoder, averaged over the two heads. Retrained heads are new models, so these effects summarize the diagnostic on each head's own logit scale and are not a unique causal decomposition of the original networks. Table {{T:headswap}} reports the mean contrast of each pairing, both effects with their range over seeds, and the number of seeds in which the sign followed the head. Heads retrained under M0 learned contrasts close to zero, so the sign criterion is fragile. {{N:headswap60}}

In Table {{T:headswap}}, contrasts and effects are means over five seeds, and brackets give the range over seeds.

**TABLE {{T:headswap}}. Head swap on fine-tuned encoders.**

{{TABLE:headswap}}

In Fig. S3, the panels show the decision contrast, the layer-3 intervention and the two common readouts. The figure file is `figures/figS3_finetune.png`.

**Fig. S3.** Fine-tuned diagnostics per seed.

## S6. Joint bootstrap and tests of alternative explanations

**Joint bootstrap.** For the two primary families, each of {{N:B19}} replicates resampled training patients with replacement and refitted M0 and M2. Early stopping used the validation loss on all validation lesions for M0 and on the verified validation lesions for M2, the same filter that defines each training set. Each replicate then Platt-calibrated M0 on the full validation set and M2 on the verified validation lesions, resampled test patients and recomputed Δ, the contrasts on propensity-restricted test lesions and, for tabular features, the plug-in set of Proposition 2. Calibrated contrasts serve only the plug-in analyses and the diagnostics; every separation label uses raw contrasts. Replicate *b* resampled patients with generator seed 50,000 + *b* and trained both learners with seed *b*. Optimizer randomness thus varies independently across replicates, and the bootstrap distribution mixes patient resampling with training randomness. These {{N:B19}} replicates alone describe the randomized one-seed training procedure and serve as a check. Point estimates average the three original fits with seeds 0 to 2. They target the same expectation over seeds with less variance but do not have the sampling distribution of the one-seed statistic. Script `vr39_seed_variance.py` therefore refitted each of the {{N:B_primary}} replicates per family with two further seeds, *b* + 100,000 and *b* + 200,000, on the same resampled patients. Script `vr43_three_seed_primary.py` then bootstraps the three-seed average, which is the statistic of the point estimate. These three-seed replicates give the primary intervals and labels of Table 1. A reversal is quantile-separated when one of the two contrasts has its 0.42 percent resampling quantile above zero and the other its 99.58 percent quantile below zero. These are the Bonferroni levels for six two-sided comparisons, used here only as quantile levels. Table {{T:seed39}} splits the variance of the primary contrasts and compares the 0.42 to 99.58 percent quantile intervals and labels of the one-seed and three-seed statistics on the same replicates. Table {{T:joint19}} gives 95 percent and 0.42 to 99.58 percent resampling quantile intervals for raw contrasts, and 95 percent intervals for calibrated ones. {{N:platt}} For one fit, a Platt transform with positive slope rescales the logit and adds a constant, so it keeps the sign of that fit's Δ. A seed average of calibrated contrasts weights each seed by its own slope and can differ in sign from the raw seed average, so every seed-averaged label uses raw contrasts.

Table {{T:main43}} adds the two secondary concepts to the comparisons of Table 1. Their point estimates also have opposite signs, but their 95 percent intervals of Δ_M0 contain zero.

In Table {{T:main43}}, the primary rows show 0.42 and 99.58 percent quantiles of the 5,000 three-seed replicates, and the secondary rows and the gap show 2.5 and 97.5 percent quantiles. The secondary rows lie outside the six-comparison family and carry no separation label. "Unresolved" marks a label of the full replicate set that was reproduced in fewer than 95 percent of Monte Carlo resamples of the replicates. The same-sign count is the number of replicates with Δ_M0·Δ_M2 > 0. It is descriptive, not a test.

**TABLE {{T:main43}}. Learned contrasts of the frozen-feature learners for all five concepts, validation set fixed.**

{{TABLE:main43}}

**Output scale.** Every learned contrast of the two frozen-feature families uses the logit of the predicted probability after clipping to [10⁻⁷, 1 − 10⁻⁷], so logits are capped at ±16.12. The linear-probe and fine-tuned families use pre-sigmoid logits (Table {{T:settings}}). Script `vr50_logit_clip.py` refitted M0 and M2 with seeds 0 to 2, which reproduced the original point estimates, and compared this measure with the direct pre-sigmoid output (Table {{T:clip50}}). The cap bound mainly for M0 with image features, whose direct logits reached about −51; with tabular features it bound for 0.08 percent of test lesions. With image features it raised the lowest logits, more often in the lower tertile of the three primary concepts, which shrank every contrast toward zero without changing its sign. Script `vr51_direct_indeterminate.py` then refitted the primary three-seed bootstrap on the same 5,000 replicates: the same patient resamples and seeds as Table 1, which it reproduced to within 1.4 × 10⁻⁵ over every contrast that it refitted. With direct logits, every quantile-separation label was unchanged and reproduced in every Monte Carlo resample where it was positive (Table {{T:vr51}}). The intervals of Δ_M0 widened, for color variegation with image features to [0.15, 3.43] against [0.26, 2.33]. Those of color variegation and size with image features stayed above zero. The plug-in *q̂* of Proposition 2 is a Platt transform of the same clipped logits. The dose learners train on about 36 percent recorded positives, like M2, whose outputs never reached the cap; their lesion-level outputs were not stored, so this was not checked directly.

In Table {{T:clip50}}, values average the refits with seeds 0 to 2 on the test population.

**TABLE {{T:clip50}}. Learned contrasts with the clipped and the direct output logit.**

{{TABLE:clip50}}

In Table {{T:vr51}}, intervals come from the 5,000 three-seed replicates of Table 1, refitted. As in Table {{T:main43}}, they are 0.42 to 99.58 percent quantile intervals for the primary concepts and 95 percent quantile intervals for asymmetry and border irregularity, which lie outside the six-comparison family; the direct version is computed for image features only, where the cap binds, and reproduction is over 2,000 resamples of the replicates. Section S7 describes the rows without indeterminate biopsies.

**TABLE {{T:vr51}}. Primary bootstrap with direct logits and with M2 trained without indeterminate biopsies.**

{{TABLE:vr51}}

**Populations and intervals.** Every analysis conditions on unsupervised preprocessing fitted once on the whole cohort: the z-scores and median imputation of Table {{T:manifest}} and the tertile cut points. No label enters them. The principal components used by the image gradient-boosting model are fitted once on original training patients. In each bootstrap replicate *q̂* is refitted. For tabular features σ̂ is the fixed out-of-fold estimate; image-feature bounds use no σ̂. Results therefore describe this cohort-level protocol, not a pipeline that refits preprocessing on training patients only. Table {{T:targets}} lists, for each quantity, the population, the randomness that its interval resamples or averages, what is held fixed, and how the interval should be read. Throughout the supplement, a bracketed 95 percent interval of a refitted or resampled quantity is a resampling quantile interval of the stated statistic, not a confidence interval with established coverage; the bootstrap intervals of τ̂ are intervals for the mean paired effect over replicates, and test-patient intervals condition on the fitted learners.

**TABLE {{T:targets}}. Populations, sources of randomness and meaning of the intervals.**

| Quantity | Target | Population | Resampled or averaged | Held fixed | Meaning of the interval |
| --- | --- | --- | --- | --- | --- |
| Δ_M0, Δ_M2, Table 1 and Table {{T:main43}} | quantiles of *T*^⋆, the seed-averaged refitted contrast under pooled cluster resampling of patients within the observed splits; point estimate Δ_{m,k} on the realized split | ISIC-2024 test population, 209 patients | training and test patients with replacement within each split, 624 and 209 per replicate, pooled over malignant status and site, so the number of malignant patients and the site mix vary; three seeds | validation set; patient split; preprocessing and cut points | sign stability of refitted contrasts, conditional on the observed splits and validation set; not a confidence interval for a population contrast |
| Δ_M0, Δ_M2, Fig. S2 | contrast of the fitted learners | test population | test patients | fitted learners | conditional on the fitted learners |
| Gap and lesion-level slope, Fig. 2(b) | calibrated learner gap against the gap predicted from log ĝ | test population | training and test patients; one seed | validation set | diagnostic of Proposition 1, not a test of it |
| τ_j, dose experiment | τ_j(η₁, η₀) = E_ω[Δ_j(η₁, ω) − Δ_j(η₀, ω)] | test population | ω: inclusion uniforms, recorded-positive draw, validation draw and seed, 20 replicates | cohort, patient split, test population, expected number of recorded negatives | effect of the implemented rule on this pipeline; no patient sampling |
| τ_pool(*v*), shared-validation size-matched control | mean paired effect of biopsied against random training negatives, for validation source *v* | test population | recorded-positive training draw, training negatives of each arm, validation draw and seed, 20 replicates | cohort, patient split, test population, training size and class composition, validation source *v* | effect of the training-negative source, with every attribute in which the pools differ, on this pipeline for that validation source; no patient sampling |
| Clipped plug-in endpoint ψ̂_L^ε, its tipping floor (Table 2) and joint counts (Table {{T:full30}}) | ψ_L^ε of the stratum formula over the empirical test distribution, one nuisance specification; a joint count is the number of replicates *b* with ψ̂_{L,b}^ε(*s*) > 0 and Δ̂_{M2,b} < 0 at a common floor *s* | test population | training, validation and test patients, each within its split; one seed per replicate | estimator of *q*; σ̂ for tabular features | sampling variability of the plug-in for one nuisance specification; not a confidence bound |
| Contrasts and plug-in floors among lesions of at least 2.5 mm, Table 1 (last column) and Tables {{T:endpoints63}} and {{T:refit61}} | one-seed contrast, and clipped plug-in endpoint under the restricted source law *P*_≥ and evaluation law *E*_≥ | ISIC-2024 test lesions of at least 2.5 mm | training, validation and test patients; one seed; both learners refitted | preprocessing; cut points | stability of signs and plug-in floors in the restricted population; not comparable with the full release as a one-factor change |
| RR_Y and verified-only log OR, Section S7 | marginal tertile risk ratio and log odds ratio | whole cohort | patient clusters, not stratified by site | tertile cut points; standardization weights *w*_h | resampling stability of the marginal sign under an assumed floor |
| Labels with validation resampled, Table 1 and Tables {{T:full30}}, {{T:mc47}} and {{T:endpoints63}} | one-seed contrast; shares the expected target of the three-seed statistic only on average over seeds, with a different distribution | test population | training, validation and test patients; one seed | preprocessing; cut points | labels under a protocol that also resamples validation, with one seed and 1,000 replicates; the one-seed check with validation fixed has 5,000, so a change of label cannot be attributed to validation alone |

**Weight of patients.** Every contrast weights lesions equally, so patients with many lesions in a tertile count more. {{N:patient54}} Script `vr54_scope_checks.py` recomputed the primary point estimates from the stored test logits of the original fits with every patient weighted equally: a patient with lesions in a tertile contributes the mean logit of those lesions. It also left out one patient at a time. Table {{T:patient54}} shows that no primary point estimate changed sign under either check. The patient-weighted contrast is a different estimand and is reported as a sensitivity analysis.

In Table {{T:patient54}}, values average the original fits with seeds 0 to 2 on the test population.

**TABLE {{T:patient54}}. Lesion-weighted and patient-weighted primary contrasts.**

{{TABLE:patient54}}

In Table {{T:seed39}}, each of the {{N:B_primary}} joint replicates per family has three seeds, and labels follow the primary rule on these replicates.

**TABLE {{T:seed39}}. Seed and patient-resampling variability of the primary contrasts.**

{{TABLE:seed39}}

In Table {{T:joint19}}, the {{N:B19}} replicates per family target the randomized one-seed training procedure, the primary three-seed intervals are in Table 1, and sign separation is judged on the raw contrasts.

**TABLE {{T:joint19}}. One-seed joint bootstrap intervals for the frozen-feature families.**

{{TABLE:joint19}}

**Validation resampled, three estimates of *q*.** Early stopping and Platt calibration use the validation set, and M2 is calibrated on its verified lesions only. Script `vr30_q_bootstrap.py` repeated the analysis in {{N:B30s}} replicates per family that resampled training, validation and test patients independently within each split. In every replicate we computed the clipped plug-in endpoint ψ̂_L^ε for three estimates of *q*, with *p̄* for tabular features and with min{*q̂*/*s*, 1} for image features (`vr59_image_bounds.py`, Section S7). Two are the perceptron M0 with Platt or with isotonic calibration. The third is gradient boosting of *Y* on the tabular features, or on the first 64 principal components of the image features, with Platt calibration. In the image rows this third estimate is a reduced specification of the nuisance for the full-input target. With *Z* the 64 components, it targets *q*_Z = P(*Y* = 1 | *Z*), which equals *q* only if P(*Y* = 1 | *X̃*) is a function of *Z*. Otherwise it carries the error of the lost information, so these rows do not isolate the model or the calibration. Table {{T:full30}} compares the separation labels. For each estimate, it also reports the plug-in tipping floor on the seed-averaged curve and the bootstrap stability threshold. The last columns give this floor on the test subsets restricted by the common tabular σ̂ (the Overlap paragraph below) and the number of replicates in which ψ̂_L^ε(*s*) > 0 and Δ_M2 < 0 held together. The bootstrap stability threshold is the smallest floor at which ψ̂_L^ε(*s*) > 0 in at least 95 percent of replicates. Here *s* denotes a grid floor, and *s*_b^⋆ is the first grid floor with ψ̂_{L,b}^ε(*s*) > 0 in replicate *b*, set above one if there is none. Because ψ̂_{L,b}^ε increases in *s*, the threshold is the smallest grid floor *s* at which at least 950 of the 1,000 replicates have ψ̂_{L,b}^ε(*s*) > 0, all evaluated at the same *s*. Equivalently, it is the 950th order statistic of the *s*_b^⋆; no interpolation is used. The threshold describes sampling variability for one specification of *q*. It is not a confidence bound for ψ or for the identified set, and it does not account for the choice among estimates of *q*. Its Monte Carlo range is the 2.5th to 97.5th percentile of the same statistic over 500 resamples of the stored replicates.

In Table {{T:full30}}, training, validation and test patients are resampled for three estimates of *q*. In the point-floor columns, "none" means that the lower endpoint of the seed-averaged curve was not positive at any floor up to one. In the threshold column, it means that no floor gave a positive lower endpoint in 95 percent of replicates, although some replicates can still have one; the joint event of the last column is narrower, so it fails too. "Unresolved" marks a label reproduced in fewer than 95 percent of Monte Carlo resamples (Table {{T:mc47}}). The image rows with gradient boosting use *q̂* fitted on 64 principal components, a reduced specification of the nuisance for the full-input target.

**TABLE {{T:full30}}. Sign separation and plug-in tipping floor with all three splits resampled.**

{{TABLE:full30}}

**Monte Carlo resolution with all splits resampled.** With 1,000 replicates, each 0.42 percent tail holds about four replicates. Script `vr47_counts_audit.py` therefore resampled the stored replicates 2,000 times (Table {{T:mc47}}). Against the one-seed check with validation fixed, only the label of color variegation with image features changed, from quantile-separated to separated only at the 2.5 and 97.5 percent quantiles. Its lower 0.42 percent endpoint of Δ_M0 was −0.01, and the new label was reproduced in 57 percent of resamples, so the change is unresolved. Each other label was reproduced in at least 98 percent. {{N:blocks67}}

In Table {{T:mc47}}, labels use one seed per replicate and 1,000 replicates per family, and reproduction is over 2,000 resamples of the stored replicates.

**TABLE {{T:mc47}}. Monte Carlo resolution of the labels with all three splits resampled.**

{{TABLE:mc47}}

**Endpoints that decide the labels.** With opposite point signs and a positive M0 contrast, a comparison is separated when the 0.42 percent quantile of Δ_M0 is above zero and the 99.58 percent quantile of Δ_M2 is below zero. Table {{T:endpoints63}} gives both endpoints in the full release and among the lesions with an estimated maximum diameter of at least 2.5 mm (the export-rule paragraph below). {{N:endpoints63}}

In Table {{T:endpoints63}}, both analyses resample training, validation and test patients in 1,000 replicates with one seed. The reproduced share comes from 2,000 resamples of the stored replicates (`vr47_counts_audit.py` and `vr61_export_rule.py`). The endpoints are collected by `vr63_stored_checks.py` without any refit.

**TABLE {{T:endpoints63}}. Endpoints that decide sign separation with all three splits resampled, full release and lesions of at least 2.5 mm.**

{{TABLE:endpoints63}}

**Subsampling.** Resampling patients with replacement and refitting networks with early stopping may not behave as the percentile bootstrap assumes. Script `vr36_subsample.py` drew half of the training patients and half of the test patients without replacement in 300 replicates per family, and refitted M0 and M2. It then formed descriptive percentile intervals of the m-out-of-n form (Politis et al., 1999), [Δ̂ − Q_{1−a/2}, Δ̂ − Q_{a/2}] for a = 0.05. Here Δ̂ is the point estimate of Table 1, Δ̂*_m the estimate from a half-sample, and Q_a the a-quantile of √(m/n)(Δ̂*_m − Δ̂) with m/n = 1/2. The rescaling assumes that the learned contrast converges at the root-n rate, which fitted networks with early stopping need not satisfy. It also omits the finite-sampling factor: for a sample mean, half-sampling without replacement has conditional variance (1 − m/n)S²/m, so the rescaled spread is half of S²/n even at the root-n rate. These intervals therefore carry no nominal coverage; Table 1 remains the primary descriptive comparison. With 300 half-samples, a 0.42 percent tail would hold about one of them, so we report 2.5 and 97.5 percent quantiles and sign frequencies and attach no separation label. A learner trained on half of the patients may also target a different contrast. {{N:half36}} Table {{T:sub36}} reports the results.

In Table {{T:sub36}}, both learners are refitted on each half-sample of training patients and evaluated on a half-sample of test patients. Intervals are the descriptive rescaled half-sampling intervals defined above, with linearly interpolated quantiles over 300 half-samples per family.

**TABLE {{T:sub36}}. Primary comparisons under half-sampling of patients, descriptive intervals.**

{{TABLE:sub36}}

**Monte Carlo error.** The separation endpoints are the 0.42 and 99.58 percentiles of the replicates, so they rest on few replicates in each tail. For the primary three-seed bootstrap, script `vr43_three_seed_primary.py` resampled the {{N:B_primary}} stored three-seed replicates per family 2,000 times and recomputed these endpoints and the label in each resample. It reports the Monte Carlo standard error of each endpoint and the share of resamples that reproduce the label of Table 1. A label is called resolved at the Monte Carlo resolution when this share is at least 0.95. Table {{T:mc43}} gives the results. {{N:mean54}} For the one-seed check, script `vr29_bootstrap_audit.py` applied the same procedure to the {{N:B19}} stored one-seed replicates. {{N:mc29}}

In Table {{T:mc43}}, the audit covers the replicates of Table 1 with 2,000 resamples of the stored replicates.

**TABLE {{T:mc43}}. Monte Carlo audit of the primary three-seed bootstrap.**

{{TABLE:mc43}}

**Center of the refitted contrasts.** {{N:center60}}

In Table {{T:center60}}, values come from the 5,000 three-seed replicates of Table 1. All intervals are at the 0.42 and 99.58 percent quantiles, also for asymmetry and border irregularity, which lie outside the six-comparison family.

**TABLE {{T:center60}}. Center of the refitted contrasts, reflected intervals and the learner gap.**

{{TABLE:center60}}

**Summary of the tests of alternative explanations.** Table {{T:alt}} collects the tests of alternative explanations for the learner reversal; the paragraphs below report each in full.

In Table {{T:alt}}, size-matched intervals are 2.5 and 97.5 percentiles over 20 replicates, and each arm drew its own validation set. Shared-validation rows give bootstrap intervals of the mean paired effect over 20 replicates for each validation source. Dose rows use paired-replicate bootstrap intervals and 320 expected recorded negatives unless they state another number. Their ratios are descriptive. Predicted-shift rows use 10 replicates per arm. Their calibration slope is the least-squares slope of the observed on the predicted shift across the five concepts, not a Platt slope. Lesion-level rows use 200 one-seed joint resamples, or 100 for the errors-in-variables diagnostic. Overlap rows are point estimates of the original fits, and the PAD-UFES-20 row uses 200 joint resamples.

**TABLE {{T:alt}}. Tests of alternative explanations for the learner reversal.**

{{TABLE:alt}}

**Size-matched control.** Every training lesion with a recorded positive label is verified, so M0 and M2 differ in the size of the training set and in the source of the recorded negatives. In each of 20 replicates we drew 178 of the 222 recorded-positive training lesions (*Y* = 1) and 320 recorded negatives. These are 80 percent of the 222 recorded-positive and 400 biopsied recorded-negative training lesions of M2, so every arm is close to the class composition of M2: recorded positives are 35.7 percent of both, to one decimal. The negatives came from one of three pools: all 241,263 recorded-negative training lesions, the 12,271 manually tagged without linked histopathology, or the 400 biopsied ones, which include indeterminate histopathology. The recorded-positive lesions were shared by the three arms within a replicate, and each arm drew its validation lesions from its own pool by the same rule: 74 recorded positives and 111 recorded negatives, 80 percent of the verified validation lesions. The arms therefore differ in the validation data used for early stopping as well as in the training negatives. Two uniform draws of 320 from the 400 biopsied recorded negatives share 256 lesions in expectation, so the replicates of the biopsied arm describe variability given that pool. Training used the same code, batch rule and early stopping as M2. Table {{T:size_matched}} reports the mean learned contrast on the test population, the 2.5 and 97.5 percentiles over replicates and the number of positive replicates.

In Table {{T:size_matched}}, the learner of each arm was refitted in each of 20 replicates, brackets give the 2.5 and 97.5 percentiles over the replicates, and patients were not resampled.

**TABLE {{T:size_matched}}. Size-matched control, 20 replicates per arm.**

{{TABLE:size_matched}}

**Size-matched control with a shared validation set.** This version was designed after inspection. In each of 20 replicates, script `vr55_checks.py` drew 178 recorded-positive training lesions, one validation set and one optimizer seed, and shared them across arms. The validation set held 74 recorded positives and 111 recorded negatives. The negatives were drawn either at random from all recorded-negative validation lesions or from the 139 biopsied ones, giving two validation sources. Each arm then drew its 320 training negatives from its own pool, as above. Within a replicate and validation source, the arms differ only in the source of their training negatives. Table {{T:matched55}} reports the mean raw contrast on the test population, the paired effect of biopsied against random training negatives and the replicates in which the contrast was positive with random and negative with biopsied training negatives. Its interval is a percentile bootstrap of the mean over the 20 replicates, 10,000 resamples, conditional on the cohort, patient split and test population.

In Table {{T:matched55}}, the validation source is shared by the three arms of a replicate. With random training negatives, biopsied validation negatives lowered the mean contrast of color variegation and size in both families, but it stayed positive in every replicate. {{N:matched56}}

**TABLE {{T:matched55}}. Size-matched control with a shared validation set, 20 replicates.**

{{TABLE:matched55}}

**Attributes of the negative pools.** The manipulated factor of both size-matched controls is the pool from which recorded negatives are drawn. The records of a pool bring their own sites, lighting, diameters and concepts, after the selection into the release. Table {{T:pools65}} describes the three training pools. {{N:pools65}} The paired effect τ_pool(*v*) covers all of these differences together. An arm matched on site and lighting would estimate another effect, at a fixed composition. We did not run one.

In Table {{T:pools65}}, entries are recorded-negative lesions of the training split, with percentages of the pool. Training negatives are drawn uniformly from a pool, so the percentages are the expected composition of a draw.

**TABLE {{T:pools65}}. Attributes of the training pools of recorded negatives in the size-matched controls.**

{{TABLE:pools65}}

**Quantitative prediction for the arms.** Relative to the random arm, the tagged and biopsied arms select recorded negatives with *r*₀(*x̃*) proportional to the probability that a recorded negative with input *x̃* belongs to the arm's pool. Proposition 1 then predicts the shift in Δ from the random arm as minus the stratum contrast of log ĝ_arm. Here ĝ_arm(*x̃*) is that probability, estimated with the same perceptron and input as the learner, from one seed and without Platt calibration. Script `vr21_dose_calibrated.py` reran the arms with 10 replicates and calibrated learners for this comparison and computed both shifts. Table {{T:arms21}} compares observed and predicted shifts for all five concepts. Its 20 combinations are 2 arms, 2 families and 5 concepts, on calibrated logits, so they are a diagnostic of direction rather than 20 repeated interventions. The predicted and observed shifts had the same sign in {{N:arms63}} combinations.

{{N:sources66}}

In Table {{T:source67}}, effects are the paired means over 20 replicates of Table {{T:matched55}} and of the tagged arm of the same control, on the raw logit. The offset uses the single-seed ĝ_arm. Both predictions are the same for the two validation sources, because they describe the training law. Errors use unrounded values, and bold marks the smaller one. No two errors are equal.

**TABLE {{T:source67}}. Effect of the source of training negatives with a shared validation set, and the two predictions.**

{{TABLE:source67}}

In Table {{T:arms21}}, observed shifts are means over the 10 replicates, with the validation set drawn per arm. The first offset column uses the single-seed ĝ_arm and enters the absolute errors. The next column is the sensitivity with a calibrated ĝ_arm. Errors use unrounded values, and bold marks the smaller one.

**TABLE {{T:arms21}}. Observed and predicted shift of the learned contrast from the random arm, calibrated learners.**

{{TABLE:arms21}}

**Controlled selection dose.** Script `vr46_dose_fixed_val.py` gives the primary version. For each of the three primary concepts and both frozen-feature families, 20 replicates drew 178 recorded-positive training lesions and a replicate-specific validation set. The validation set held 74 recorded positives, 80 percent of those in the validation split, and uniformly drawn recorded negatives: 111 with 320 expected training negatives, 347 with 1,000 and 1,041 with 3,000. Both draws were shared by all doses of the replicate and were not selected by η. Each recorded-negative training lesion *i* received one uniform variable *u*_i per replicate. It entered training at dose η when *u*_i < ρ_η,i = min{1, κ_η exp(η*z*_k,i)}, for η ∈ {−1, −0.5, 0, 0.5, 1}, with κ_η set so that 320 are expected. These common random numbers couple the draws at different doses. Realized counts per fit ranged from 282 to 360 at 320 expected, from 933 to 1,068 at 1,000 and from 2,911 to 3,120 at 3,000. The optimizer seed was also shared, so a replicate fixes ω of Section III-B and the five fits are paired potential outcomes. Color variegation was repeated with 1,000 and 3,000 expected recorded negatives. These configurations also change the number of validation negatives and, at 3,000, the batch size, so they do not vary training size alone. Early stopping used the cross-entropy on the replicate-specific validation set, with patience 5 and at most 30 epochs, and the batch rule of Section S5 gave batches of 64 lesions with 320 and 1,000 expected negatives and of 154 to 164 with 3,000. The outcome is the raw logit contrast. Platt calibration on this validation set, sampled by class and shared by all doses, would not follow the training distribution selected at each dose in Proposition 1. At η = 1, and at no other dose, its fitted slope was negative in 29 of 200 fits, which reverses the sign of a calibrated contrast. We report calibrated contrasts for completeness only. The prediction for the tabular learner is minus the stratum contrast of log ρ_η(*z*_k) on the test population, including the cap, which is the exact Bayes-optimal shift of the training distribution. For the image learner the prediction is the first-order input-aware form of Section S1. The mean contrast of the selected concept decreased at each step between the five doses in all six combinations, and single replicates did so in 50 to 90 percent of cases. For the image learner, each replicate fits one ridge regression, with penalty 10, of *z*_k on the image features. Its data are the recorded-negative training lesions of training patients resampled with replacement from the whole training split, before any selection by η, subsampled to at most 60,000 lesions. This draw enters no learner, and the same ridge serves all five doses of the replicate. The predicted slope of a replicate is minus the stratum contrast of the ridge prediction on the test population. For the tabular learner it is the least-squares slope over η of the exact shift. The predicted slope of Tables {{T:dose46}} and {{T:spill46}}, the denominator of the ratio of observed to predicted slope and the slope of the dashed line in Fig. 2(a) are its mean over the 20 replicates. The observed slope is the least-squares slope of the raw contrast over the five doses, averaged over the replicates, and the ratio bootstrap resamples the replicates. The dashed line passes through the mean observed contrast at η = 0. The estimate τ̂_k(1, −1) is the mean over replicates of the paired difference Δ_k(1, ω) − Δ_k(−1, ω), with a percentile bootstrap over the 20 replicates, 10,000 resamples; ratio intervals use 2,000. These intervals are conditional on the realized cohort, patient split and test population and summarize the paired pipeline randomness across replicates, including the validation-set draw used for early stopping. Table {{T:dose46}} reports all cells, and Table {{T:spill46}} compares observed and predicted slopes for all five concepts.

In Table {{T:dose46}}, the replicate-specific validation set is shared across doses, and replicates are paired. The rule fixes the expected number of recorded negatives, 320, 1,000 or 3,000; with 320 the realized counts were 282 to 360, so training sets held 460 to 538 lesions against 622 for M2, and τ includes this variation. Slopes and τ̂(1, −1) are for the raw logit contrast of the selected concept. Ranges are 2.5 and 97.5 percentiles over replicates, and bracketed intervals are bootstrap intervals over the 20 replicates. The prediction is the Bayes-optimal training-distribution shift, exact for tabular features and to first order for image features. Raw finite-network logits need not equal the Bayes-optimal log-odds of the selected training distribution, so the observed-over-predicted ratio is descriptive. It does not test the magnitude predicted by Proposition 1. It is also conditional on the validation design: one set per replicate, shared by all doses, with uniformly drawn recorded negatives. The dose design did not vary the validation source. {{N:dose46_note}}

**TABLE {{T:dose46}}. Selection dose on training lesions only.**

{{TABLE:dose46}}

In Table {{T:spill46}}, entries are observed / predicted slopes of raw logit contrasts with 320 expected recorded negatives and the validation set shared across doses within each replicate.

**TABLE {{T:spill46}}. Dose slopes of all five concepts under the training-only dose.**

{{TABLE:spill46}}

**Effects from the neutral rule.** The effect τ(1, −1) compares two rules that both favor one end of the concept. Script `vr60_stored_checks.py` also computed, from the same paired replicates, the effects of η = 0.5 and η = 1 against η = 0, which draws recorded negatives uniformly (Table {{T:dose60}}).

In Table {{T:dose60}}, contrasts are raw, intervals are bootstrap intervals of the mean over the 20 paired replicates, and "positive to negative" counts replicates with Δ_k(0, ω) > 0 > Δ_k(η, ω).

**TABLE {{T:dose60}}. Effects of the selection dose against the neutral rule η = 0.**

{{TABLE:dose60}}

**Joint training-and-validation dose.** Script `vr32_dose_nuisance.py` ran a second design in which validation negatives were drawn under the same rule as training negatives, without common random numbers. Each learner was Platt-calibrated on its own validation lesions. The dose then acts on training, early stopping and calibration together. This design estimates the effect of a joint selection rule for development data, not the training-selection effect, and its agreement in magnitude with Proposition 1 is only diagnostic. Its calibrated contrast crossed zero in the same six combinations, and script `vr44_dose_estimand.py` gives its paired effects. Table {{T:dose32}} reports it. {{N:joint44}} Script `vr26_dose_poisson.py` ran the same joint design with 10 replicates and the ridge prediction only, with the same pattern.

In Table {{T:dose32}}, contrasts are calibrated, there are 20 replicates, and ranges are 2.5 and 97.5 percentiles over replicates. For image features, both predictions are first-order forms, with the mean of *z*_k given the image features estimated by ridge regression or by a perceptron regression.

**TABLE {{T:dose32}}. Joint training-and-validation dose.**

{{TABLE:dose32}}

**Sampling without replacement.** Script `vr21_dose_calibrated.py` ran a joint design with exactly 320 recorded negatives drawn without replacement by the Gumbel top-*k* construction, for η up to 3. Its inclusion probabilities are not proportional to *w* (Section S1). Script `vr26_dose_poisson.py` computed Table {{T:gumbel26}}, which compares the nominal and actual expected number of upper-tertile lesions, checked by 300 Monte Carlo draws, and the predicted change in the contrast. For size, a few lesions with extreme area would have nominal probabilities above one, so the composition of the sample differs from the nominal one at η = 0.5. The predicted contrast changes by less than one percent in every case, because it averages the log inclusion probability of this design over the test population. Table {{T:dose21}} gives the results of this design, which also drew validation lesions by the same rule and agrees with Table {{T:dose32}}. Table {{T:ess21}} gives the effective sample size of its selection weights, which fell steeply for η > 1.

**TABLE {{T:gumbel26}}. Inclusion probabilities under sampling without replacement, recorded-negative training pool of 241,263 lesions, 320 draws.**

{{TABLE:gumbel26}}

In Table {{T:dose21}}, ranges are 2.5 and 97.5 percentiles over 10 replicates. The crossing is the dose at which the mean calibrated contrast changes sign, by linear interpolation between the tested doses. Its prediction is the mean contrast at η = 0 divided by minus the predicted slope.

**TABLE {{T:dose21}}. Selection dose under sampling without replacement.**

{{TABLE:dose21}}

In Table {{T:ess21}}, the effective sample size is Kish's (Kish, 1965), as a share of the 241,263 recorded-negative training lesions. Shares are the selection weight falling in the lower and upper tertiles.

**TABLE {{T:ess21}}. Support of the selection dose for color variegation.**

{{TABLE:ess21}}

**Strength of the designed dose.** Script `vr54_scope_checks.py` computed, on the recorded-negative training pool with 320 expected draws, the ratio of the mean inclusion probability between the upper and the lower outer tertile of the selected concept. Table {{T:dose54}} compares it with the release-level verification ratio *B*_V among recorded negatives. *B*_V lies between the ratios at η = 0.5 and η = 1 for color variegation and lesion-skin contrast, and between η = 0, where the ratio is one, and η = 0.5 for size. For η > 0 the cap min{1, ·} can only lower the ratio relative to the uncapped weights exp(η*z*), because the factor by which it shrinks a lesion's weight does not increase with *z*. Size is strongly right-skewed, so its uncapped ratio is very large, and the cap, which binds for under 0.1 percent of the pool, reduces it to the values shown. At η = 1, 213 of the 320 expected recorded negatives for size enter with probability one, so this dose concentrates on the right tail of size. This compares one aggregate of each rule. The designed rule depends on one concept, whereas verification in the release also varies with other features, so the two rules select different lesions within a tertile. The contrast was not measured at a dose whose ratio equals *B*_V.

In Table {{T:dose54}}, inclusion ratios use the Poisson design of the primary dose; the uncapped ratio uses exp(η*z*) on the same pool; *B*_V is the share of biopsied lesions among recorded negatives of the upper over the lower tertile.

**TABLE {{T:dose54}}. Tertile inclusion ratio of the designed dose against the release-level verification ratio.**

{{TABLE:dose54}}

**Offset and count benchmark as predictions of the dose effects.** The rule of the dose is known, so its two predictions can be compared on the same pairs of doses. The offset prediction is minus the change in the stratum contrast of log ρ_η on the test population, exact with the cap for tabular features and of first order without the cap for image features. The count prediction is minus the change in the log ratio of Table {{T:dose54}}. Script `vr63_stored_checks.py` compares both with the paired effects on the raw logit for the steps from −1 to 0, 0 to 0.5 and 0 to 1 (Table {{T:dosepairs63}}). {{N:dosepairs63}} This comparison was added after inspection and is descriptive. Errors also reflect approximation, early stopping and the scale of the fitted logits, so they do not test Proposition 1 and cannot be assigned to one cause.

**No estimate with the cap for image features.** A direct estimate of *r*₀(*x̃*) = E[ρ_η(*z*_k) | *x̃*, *Y* = 0] would include the cap and the terms of higher order. Script `vr71_offset_cap_check.py` checked one such estimator on the tabular input, where *r*₀ = ρ_η(*z*_k) is known. {{N:capcheck71}} The contrast is a difference of mean logs and is sensitive to small fitted probabilities. We did not examine the cause further. The estimator thus failed where the cap binds, the case it was meant for, even with the concept among its inputs. We therefore report no estimate with the cap for image features. Every statement about the image-feature offset of a dose concerns the first-order prediction. This check was added after inspection.

In Table {{T:dosepairs63}}, the 20 paired replicates of Table {{T:dose46}} with 320 expected recorded negatives are used. Intervals are bootstrap intervals of the mean effect. The error is the absolute difference between a prediction and the mean observed effect. The two predictions average over different lesions. With tabular features, the offset is minus the change in the contrast of mean log ρ_η between the outer tertiles of the test lesions: the Bayes shift of the fixed rule under the source law, evaluated on the test lesions. With image features, it is the first-order prediction: minus the dose step times the contrast of the ridge estimate of E[*z*_k | *x̃*, *Y* = 0] over the same test lesions, without the cap and without the terms of higher order in η. The count benchmark uses the mean of ρ_η in the outer tertiles of the recorded-negative training pool and no input.

**TABLE {{T:dosepairs63}}. Observed effects of the designed dose against the offset and the count benchmark.**

{{TABLE:dosepairs63}}

**Order of averaging and choice of lesions.** Script `vr64_stored_checks.py` computed both orders of averaging from the known rule on both groups of lesions (Table {{T:aggregation64}}). {{N:aggregation64}}

In Table {{T:aggregation64}}, entries are minus the change of the stated contrast between two doses, from ρ_η with the cap and 320 expected draws. No learner is involved. The first column equals the tabular offset of Table {{T:dosepairs63}}, and the last equals its count benchmark.

**TABLE {{T:aggregation64}}. Predictions from the known rule by order of averaging and group of lesions.**

{{TABLE:aggregation64}}

**Sign of the designed contrast.** Table {{T:dosepairs63}} compares shifts. A reversal concerns the sign of a contrast. Script `vr69_stored_checks.py` therefore added each predicted shift to the observed mean contrast at η = 0 and compared the sign of the sum with that of the observed mean contrast at the other dose of the pair (Table {{T:dosesign69}}). {{N:dosesign69}} The intervals and the counts of fits come from `vr70_stored_checks.py`. The anchor is an observed mean and the cells share their fits, so the 18 cells are dependent. This is a within-cohort diagnostic, added after inspection, and not a test of either prediction. With image features, the offset is the first-order prediction: it ignores the cap, drops the terms beyond first order in η and carries the error of the ridge fit (Section S1).

In Table {{T:dosesign69}}, mean contrasts are raw logit contrasts of the selected concept over the 20 paired replicates with 320 expected negatives, and each prediction adds a shift of Table {{T:dosepairs63}} to the mean contrast at η = 0. Intervals are 2.5 and 97.5 percent quantiles of the mean over 10,000 resamples of the 20 replicates. With image features, the offset column is the first-order prediction, not the exact Bayes shift.

**TABLE {{T:dosesign69}}. Sign of the mean contrast at a designed dose, predicted from the contrast at the neutral dose.**

{{TABLE:dosesign69}}

**Proposition 1 at the lesion level.** Script `vr22_pointwise_bridge.py` ran 200 joint bootstrap replicates for each frozen-feature family. Each replicate resampled training patients and trained M0, M2 and a propensity model ĝ with the same perceptron and input. Each model was Platt-calibrated on validation lesions from its own population: all validation lesions for M0, verified ones for M2, and recorded negatives for ĝ, with *S* as the label. Each raw probability was first clipped to [10⁻⁷, 1 − 10⁻⁷] before the logit. Log ĝ is the log of the calibrated probability, so it is finite at every test lesion even where *g* may be zero, and its agreement with the observed gap on the full test population is a plug-in diagnostic under this rule. After resampling test patients, the lesion-level gap between the calibrated logits of M0 and M2 was regressed on log ĝ. Proposition 1 gives slope one for the gap of the unclipped Bayes logits on log *g*. It fixes no slope for the gap of two separately Platt-calibrated logits. With Platt slopes *a*₀ and *a*₂ and raw logits ℓ₀ and ℓ₂, that gap is *a*₂ log *g* + (*a*₀ − *a*₂)ℓ₀ plus a constant even where ℓ₀ − ℓ₂ = log *g*. The slopes below are association diagnostics. The concept-level observed gap was compared with the stratum contrast of log ĝ. Table {{T:pointwise22}} reports medians and 95 percent percentile intervals over replicates.

In Table {{T:pointwise22}}, each replicate resamples training and test patients and refits M0, M2 and ĝ with one seed; the validation set is fixed.

**TABLE {{T:pointwise22}}. Observed and predicted learner gap Δ_M0 − Δ_M2, calibrated learners, 200 joint resamples.**

{{TABLE:pointwise22}}

{{N:samefits64}}

**A count benchmark for the sign.** Script `vr60_stored_checks.py` asks whether the input-specific Ĝ_k carries information beyond a count. In each of the same 200 replicates it computes the log ratio of verification shares among recorded negatives between the upper and lower tertiles, on the resampled training lesions. Both quantities are compared with the observed calibrated gap on the resampled test patients. They are different objects: the count benchmark is the marginal log *B*_V, and Ĝ_k averages log ĝ over the evaluation population. {{N:sign60}}

**TABLE {{T:sign60}}. Sign and magnitude of the gap from the predicted offset and from counts, 200 joint resamples.**

{{TABLE:sign60}}

**Output scale of the observed gap.** The errors of Table {{T:sign60}} are on calibrated logits. Script `vr71_stored_checks.py` repeated the comparison on the raw logits of the same fits. Raw contrasts are stored for the first 50 of the 200 joint resamples of each family, the ones that `vr55_checks.py` ran again with the same seeds. The raw logit is the logit of the clipped probability before Platt scaling. M0 and M2 are calibrated separately, each on its own validation lesions. With Platt slopes *a*₀ and *a*₂, the calibrated gap of a concept is *a*₂ times the raw gap plus (*a*₀ − *a*₂) times the raw M0 contrast, so it is not a rescaled raw gap. {{N:gapscale71}} With image features, the order of the two predictions thus turned with the output scale. Proposition 1 concerns unclipped Bayes-optimal logits, and neither scale is that object. With image features the raw logits of the fitted networks are too extreme, as their Platt slopes show, and clipping can also move a raw gap. Separate Platt scaling does not preserve a difference of logits. The errors of 0.21 and 0.55 with image features therefore describe the calibrated pipeline and are not evidence about the identity. This comparison was added after inspection.

In Table {{T:gapscale71}}, gaps are medians over the 50 resamples, and errors are mean absolute differences between a prediction and the gap of the same resample. Ĝ_k and log *B*_V are the same on both scales.

**TABLE {{T:gapscale71}}. Observed M0–M2 gap on the raw and on the calibrated logit, with the errors of the two predictions, 50 joint resamples.**

{{TABLE:gapscale71}}

{{N:family68}}

In Table {{T:family68}}, every entry is the fitted tabular pipeline minus the fitted image pipeline. The offset is the exact Bayes shift of the rule for tabular features in the dose rows, its first-order approximation for image features, and the estimate from ĝ or ĝ_arm in the other rows. The rows aggregate errors in two ways. Dose and source rows compare the prediction with the mean effect over the 20 paired replicates, and the summary rows average these errors over the cells. They ask how well the mean effect is predicted. Gap rows compare prediction and gap within each of the 200 joint resamples and average the errors over the resamples. They ask how well a single refit is predicted. The observed differences of dose and source rows are means with percentile bootstrap intervals over the paired replicates. Those of the gap rows are medians with 2.5 and 97.5 percent quantiles over the resamples. These intervals describe the observed difference, not the error of a prediction. In the source rows, the offsets come from one fit of ĝ_arm, so neither the intervals nor the errors reflect the uncertainty of that fit. Dose rows use the replicates of Table {{T:dosepairs63}}, gap rows the resamples of Table {{T:sign60}} on calibrated logits, and source rows the replicates of Table {{T:source67}} on raw logits, with *v* the source of the validation negatives. The last column counts single replicates or resamples in which the offset was closer. Bold marks the smaller error before rounding.

**TABLE {{T:family68}}. Difference between the tabular and the image pipeline, observed and predicted.**

{{TABLE:family68}}

**Same-replicate prediction of the M2 sign.** This check was added after inspection. Script `vr55_checks.py` ran the first 50 of the 200 joint resamples per family again with the same seeds. {{N:bridge55}} In each replicate it predicted the calibrated M2 contrast as the calibrated M0 contrast minus the stratum contrast Ĝ_k of log ĝ, both from that replicate, and compared the signs. Table {{T:bridge55}} reports medians and 95 percent percentile intervals over replicates. The predicted and observed contrasts share the training patients, validation set and test resample, so the agreement is a within-cohort check, not an independent test. {{N:bridge56}} {{N:bridge70}}

In Table {{T:bridge55}}, each of the 50 replicates per family resamples training and test patients and refits M0, M2 and ĝ with one seed; the validation set is fixed. The count benchmark uses log *B*_V among the recorded negatives of the resampled training patients of the same replicate.

**TABLE {{T:bridge55}}. Calibrated M2 contrast predicted within the same replicate.**

{{TABLE:bridge55}}

**Split-sample errors-in-variables diagnostic.** The regressor log ĝ is estimated. Under classical measurement error, a least-squares slope can be attenuated toward zero. Script `vr27_bridge_eiv.py` ran 100 joint replicates per family in which two propensity models, ĝ_A and ĝ_B, were fitted on disjoint halves of the resampled training patients. The slope of the calibrated gap on log ĝ_A was instrumented by log ĝ_B, averaged over both orders. The two halves split the unique patients of the resampled training set, so no patient enters both. The instrumented slope is consistent only if the estimation errors of the two halves are independent of each other, of the true log *g* and of the residual of the gap. Both halves share the validation set used for early stopping. M0, M2 and ĝ also use the same resampled patients, and biopsied recorded negatives enter both ĝ and M2, which can make their errors dependent in an unknown direction. The correlation of log ĝ_A and log ĝ_B estimates the reliability of a single estimate. Table {{T:eiv27}} reports the results. The instrumented point estimates exceed one. The lesion-level regression is an association diagnostic rather than a test that the slope equals one.

In Table {{T:eiv27}}, the slope is that of the learner gap on log ĝ. Each of 100 replicates per family resamples training and test patients and refits every model with one seed.

**TABLE {{T:eiv27}}. Split-sample errors-in-variables diagnostic for the lesion-level slope.**

{{TABLE:eiv27}}

Models of the same class can also share systematic error. The instrumented slope is therefore a sensitivity diagnostic, not a correction that recovers the true slope. Script `vr33_bridge_alt.py` repeated the lesion-level analysis in 100 joint replicates per family, with a second model class for ĝ and on test lesions at or above the 1st-percentile cutoff of σ̂. The second class is gradient boosting of *S* among recorded negatives, with its probability clipped and calibrated in the same way. Table {{T:bridge33}} reports the results. The restricted rows change the evaluation population, so they are a sensitivity analysis to it. A threshold on σ̂ does not ensure *g* > 0, because σ = *q* + (1 − *q*)*g* can be large where *g* is zero. Section S2 gives the slope that the same trained learners attain in a semi-synthetic design where the population identity holds exactly.

In Table {{T:bridge33}}, the concept calibration slope is the least-squares slope of the observed gap on Ĝ_k across the five concepts within a replicate, and sign agreement is the share of replicates in which Ĝ_k has the sign of the observed gap. The gap is calibrated, slopes are shown on all test lesions and on those at or above the cutoff, and each of 100 replicates per family resamples training and test patients and refits every model with one seed.

**TABLE {{T:bridge33}}. Lesion-level slope of the learner gap for two model classes of ĝ.**

{{TABLE:bridge33}}

{{N:g57}}

**Verification pattern.** Among recorded negatives, verification was regressed, in a logistic model, on each concept split into its deviation from the patient's mean and the patient's mean, with age, sex, anatomical site, acquisition site and skin tone. Standard errors are clustered by patient. Table {{T:within}} reports the coefficients per standard deviation, to three decimals. The between-patient coefficients of asymmetry and border irregularity nearly coincide. The two measurements are highly correlated (Spearman 0.94).

**TABLE {{T:within}}. Within-patient and between-patient dependence of verification on appearance among recorded negatives.**

{{TABLE:within}}

**Tagging and linkage.** Every lesion with linked histopathology carries a manual tag. For any stratum, therefore, P(*S* = 1 | *Y* = 0, *t*) = P(*F* = 1 | *Y* = 0, *t*)·P(*S* = 1 | *F* = 1, *Y* = 0, *t*). The ratio *B*_V is therefore the product of a tag ratio and a link ratio. Table {{T:stage60}} reports both from whole-cohort counts, with 2,000 patient-cluster resamples (`vr60_stored_checks.py`). For color variegation and size both ratios exceed one. For lesion-skin contrast, asymmetry and border irregularity, the link ratio lies on the other side of one from *B*_V, so the departure of *B*_V from one comes from the tag ratio. The factorization describes the release. It depends on how tags and reports were recorded and on which lesions were released, so it does not attribute either step to a clinical decision. Among malignant lesions *A* factors in the same way into a tag ratio and a link ratio, and neither is observed. Using the link ratio of Table {{T:stage60}} for *A* would assume that malignant lesions are tagged equally often in both tertiles and linked in the ratio seen among recorded negatives.

In Table {{T:stage60}}, intervals are 2.5 and 97.5 percent quantiles over 2,000 patient-cluster resamples of the whole cohort, without any learner.

**TABLE {{T:stage60}}. Factorization of the verification ratio among recorded negatives.**

{{TABLE:stage60}}

**The recorded label by layer.** The same two steps act on the association of the recorded label with a concept. Every recorded positive is tagged and linked. Restricting to *Z* = 1, with *Z* either *F* or *S*, therefore keeps all recorded positives and a part of the recorded negatives, and log OR_{Y|Z=1} = log OR_Y − log[P(*Z* = 1 | *Y* = 0, *t* = 1)/P(*Z* = 1 | *Y* = 0, *t* = 0)] exactly. The subtracted terms are the logs of the tag ratio and of *B*_V in Table {{T:stage60}}. Table {{T:layers69}} reports the three log odds ratios from whole-cohort counts (`vr69_stored_checks.py`, added after inspection). {{N:layers69}} The table describes the recorded label in the release and is not a statement about disease. It also differs from Table {{T:overlap}}, which evaluates fitted learners on the tagged test lesions.

In Table {{T:layers69}}, counts are whole-cohort counts in the outer tertiles. Intervals are 2.5 and 97.5 percent quantiles over the 2,000 patient-cluster resamples of Table {{T:marginal35}}, shared by the three layers, so the last column equals the verified-only log odds ratio of that table.

**TABLE {{T:layers69}}. Log odds ratio of the recorded label between the outer tertiles, by layer of the release.**

{{TABLE:layers69}}

**Export rule.** Section S1 describes the release stage. Crops were exported for automatically detected lesions larger than 2.5 mm and for manually tagged lesions of any size (Kurtansky et al., 2024). {{N:export61}}

In Table {{T:export61}}, entries are whole-cohort counts, and intervals are 2.5 and 97.5 percent quantiles over 2,000 patient-cluster resamples without any learner. Cut points are those of the whole cohort. The threshold is the smallest floor, on a grid of step 0.05, at which RR_Y·*s*_T > 1 and a negative verified-only log odds ratio held together in 95 percent of resamples.

**TABLE {{T:export61}}. Verification ratios and marginal analysis among lesions of at least 2.5 mm.**

{{TABLE:export61}}

{{N:refit61}}

In Table {{T:refit61}}, refitted intervals are 2.5 and 97.5 percent quantiles over one-seed replicates that resample training, validation and test patients and refit M0, M2 and ĝ. The column with original learners uses no refit. It gives their contrasts first on all test lesions and then on test lesions of at least 2.5 mm.

**TABLE {{T:refit61}}. Learned contrasts among lesions of at least 2.5 mm.**

{{TABLE:refit61}}

The training data of M2 are thin in this population. {{N:support63}} {{N:lower64}} An equal share of recorded positives in the two outer tertiles is a marginal property of the training data. It does not determine the difference in mean logit on the test lesions, and it does not show that a correlated feature drives the M2 contrast. {{N:protocols65}} Opposite-sign point estimates thus remained in this post-inspection analysis after both learners were refitted. It does not show which lesions produce the reversal in the full release.

In Table {{T:support63}}, entries are verified training lesions, with the number of patients in parentheses. Cut points are those of the whole cohort. Middle-tertile lesions are not shown.

**TABLE {{T:support63}}. Training lesions of M2 in the outer tertiles, full release and lesions of at least 2.5 mm.**

{{TABLE:support63}}

{{N:floor61}}

**Acquisition sites.** Table {{T:sites}} reports, per acquisition site, the adjusted log odds ratio of verification among recorded negatives between the upper and lower tertiles. It comes from a logistic model with age, sex, anatomical site and skin tone. Rare verification makes it close to a log risk ratio conditional on the same covariates, not to the crude log *B*_V of Table {{T:marginal35}}, because the covariate mix can differ between the tertiles. Table {{T:sites}} covers sites with at least ten biopsied recorded negatives in the two outer tertiles. Site 3 had 15 biopsied recorded negatives, all in the upper tertile, so its contrast is not estimable. Site 7 had 7 biopsied recorded negatives and falls below the threshold. Sites are numbered alphabetically by name in Tables {{T:sites}} and {{T:loso}}. Values are given to three decimals. Color variegation and lesion-skin contrast give similar values at Sites 4 and 5. The two measurements are correlated (Spearman 0.65), and the fits use different lesions, for example 230 and 221 biopsied recorded negatives at Site 5. Table {{T:sitehet}} pools the estimable sites with a DerSimonian-Laird random-effects model (DerSimonian & Laird, 1986). τ²_site is the DerSimonian-Laird between-site variance. Table {{T:loso}} retrains M0 and M2, three seeds each, after removing one site's patients from training, validation and test. Both color variegation contrasts kept their signs for every left-out site in both families. Lesion-skin contrast with image features did not: its M0 contrast was −0.08 without Site 2 or Site 6.

**TABLE {{T:sites}}. Adjusted log odds ratio of verification among recorded negatives by acquisition site, with standard errors.**

{{TABLE:sites}}

In Table {{T:sitehet}}, the pooled value has a normal-approximation interval with the DerSimonian-Laird variance, without resampling or any learner.

**TABLE {{T:sitehet}}. Heterogeneity of the adjusted log odds ratio of verification across acquisition sites.**

{{TABLE:sitehet}}

**TABLE {{T:loso}}. Learned contrasts with one acquisition site left out, mean over seeds 0 to 2.**

{{TABLE:loso}}

**Capture lighting.** Each released capture was taken under cross-polarized or white light (`tbp_tile_type`), a field that no learner uses. {{N:light63}} Lighting is the main technical source of variation in color measurements (Kurtansky et al., 2024), and here it is concentrated by site. {{N:light66}} Table {{T:light55}} reports the color variegation contrasts of the original fits, averaged over seeds 0 to 2, within lighting subsets of the test population. Intervals and the share of resamples with opposite M0 and M2 signs come from 2,000 resamples of test patients within each subset, conditional on the fitted learners. This analysis was added after inspection.

In Table {{T:light55}}, learners are fixed and test patients are resampled 2,000 times.

**TABLE {{T:light55}}. Color variegation contrasts by capture lighting, original fits.**

{{TABLE:light55}}

**Overlap.** The common verification propensity σ̂ is a gradient-boosting model on the tabular features, used as one common restriction variable for both families and estimated without using the test fold. The cutoffs are the 1st, 5th and 10th percentiles of σ̂ among verified lesions of the original training set. σ̂ and the cutoffs are held fixed in every replicate, and each replicate restricts its resampled test lesions to those with σ̂ at or above a cutoff. The intervals therefore condition on this restriction and do not reflect variation in it. σ = P(*S* = 1 | *x̃*) pools both recorded labels. Proposition 1 needs both classes, 0 < *q* < 1 and *g* > 0, and a cutoff on σ̂ does not check that. These are therefore sensitivity analyses to the evaluation population. The restriction changes the evaluation law only. The risk functions *q*, σ and *p* stay those of the full release, and the fits are unchanged. For the image-feature target the cutoff is a function of the tabular features, so the risk given the image features among the retained lesions can differ from the risk under the full release. The restricted analyses do not estimate that risk. They average the source-law risk over the retained test lesions. The restriction to lesions of at least 2.5 mm with refitting (Table {{T:refit61}}) is different: it changes the source law, the fits and the evaluation lesions together. {{N:counts60}} Table {{T:support19}} reports the contrasts. Table {{T:overlap}} reports all test lesions, those at or above the 1st-percentile cutoff and the manually tagged ones for the original fits.

In Table {{T:support19}}, intervals come from the one-seed joint bootstrap with {{N:B19}} replicates per family, with σ̂ and the cutoffs fixed from the original training set.

**TABLE {{T:support19}}. Learned contrasts in a verification-propensity-restricted test population, joint intervals.**

{{TABLE:support19}}

In Table {{T:overlap}}, the cutoff is the 1st percentile of σ̂ among verified training lesions, which 68 percent of test lesions reach. Intervals are patient bootstrap intervals conditional on the fitted models. The tagged rows keep the learners fixed and change only the evaluation law, to *F* = 1. Because *S* = 1 implies *F* = 1, no untagged lesion is verified. *F* is not a learner input, so this alone does not show at which inputs *g* is zero, and restricting the evaluation to tagged lesions does not ensure the class support of Proposition 1.

**TABLE {{T:overlap}}. Learned contrasts on all test lesions, on those above the verification-propensity cutoff and on manually tagged ones.**

{{TABLE:overlap}}

**Other estimates of σ.** The retained lesions depend on the estimate of σ. Proposition 2 defines σ on each learner's input, so the perceptron trained on that input is the theory-matched definition. The tabular gradient-boosting estimate is a common restriction for both families and the only one with joint intervals. Script `vr37_overlap_sigma.py` repeated the overlap analysis with two further estimates: perceptrons trained on the tabular or on the image features, Platt-calibrated on validation data and averaged over seeds 0 to 2. It also reran the common estimate under the same procedure, with the original fits of M0 and M2 averaged over seeds 0 to 2 and 2,000 bootstrap resamples of test patients. These intervals condition on the fitted learners and are narrower than the joint intervals of Table {{T:support19}}. Table {{T:sigma37}} reports the share of test lesions retained and the share that changed membership relative to the common estimate. {{N:sigma63}}

In Table {{T:sigma37}}, learners are fixed and test patients are resampled 2,000 times.

**TABLE {{T:sigma37}}. Verification-propensity-restricted analysis under three estimates of σ, test-patient bootstrap conditional on the fitted learners.**

{{TABLE:sigma37}}

**Composition of the retained test lesions.** Restricting the test population to σ̂ ≥ *c* changes the joint distribution of the concepts within each tertile, so Δ can change even when the prediction function does not. Within each tertile, script `vr40_support_composition.py` reweights the retained lesions by the inverse of their estimated probability of being retained given the five standardized concepts. That probability comes from a logistic model fitted on the lesions of the tertile in the full test population, and the weights are truncated at their 99th percentile. The reweighted contrast compares retained lesions with the concept composition of the full population. Intervals come from 300 test-patient bootstrap resamples, refitting the weighting model, conditional on the fitted learners. Table {{T:comp40}} reports color variegation. The reweighting did not restore the full-population M0 contrast in any setting, and M2 stayed negative. {{N:comp65}} Residual imbalance remained after the reweighting (Table {{T:balance54}}). This weighting model does not balance unmeasured appearance, patient or site variables. The analysis changes the evaluation population and does not isolate extrapolation by M2.

In Table {{T:comp40}}, reweighting targets the full-population concept composition within each tertile, and original fits are averaged over seeds 0 to 2. Learners are fixed; 300 resamples of test patients refit only the weighting model.

**TABLE {{T:comp40}}. Contrasts of color variegation among the retained test lesions, unweighted and reweighted.**

{{TABLE:comp40}}

**Marginal and conditional contrasts.** The tertile contrast is marginal over the other concepts. The same script also balanced the two tertiles of each primary concept on the other four concepts by inverse probability weighting on the full test population. Its target is a different estimand, the contrast with the other concepts held at a common distribution. Table {{T:partial40}} is a sensitivity analysis to this weighting. The balance diagnostics of Table {{T:balance54}} show large residual imbalance and few effective lesions, so the differences from the marginal contrast cannot be attributed to concept correlation alone. The primary estimand stays the marginal tertile contrast of Section III-B, which is not the effect of one concept with the others held fixed.

In Table {{T:partial40}}, original fits are averaged over seeds 0 to 2. Learners are fixed; 300 resamples of test patients refit only the weighting model.

**TABLE {{T:partial40}}. Marginal tertile contrasts and a weighting sensitivity analysis toward balance on the other concepts.**

{{TABLE:partial40}}

**Balance achieved by the weights.** Script `vr54_scope_checks.py` recomputed the weights of Tables {{T:comp40}} and {{T:partial40}} and measured balance on the five standardized concepts. For the contrasts among retained lesions, the reference is the full tertile, and the largest absolute standardized mean difference is taken over the five concepts. For color variegation the weights reached a largest difference of at most 0.11 in six of the nine settings. In the other three, all with a σ̂ on the tabular features at the 5th or 10th percentile, differences of 0.35 to 0.90 remained, and the effective sample size of the lower tertile fell to 288 to 1,624 lesions. In two of them, both at the 10th percentile, weighting increased the largest difference, from 0.35 to 0.70 with the common σ̂ and from 0.51 to 0.90 with the tabular perceptron. The reweighted values of those settings are therefore sensitivity values only. The contrast balanced on the other four concepts left largest differences between the tertiles of 0.24 for color variegation and 1.45 for size, with about 230 to 250 effective lesions in the lower tertile, so those balanced values are not interpretable as balanced contrasts.

In Table {{T:balance54}}, differences are in units of the standard deviation of the reference distribution, and the effective sample size is Kish's.

**TABLE {{T:balance54}}. Balance of the reweighted contrasts among retained lesions and of the balanced contrasts.**

{{TABLE:balance54}}

**PAD-UFES-20.** The release holds 2,298 images of 1,641 lesions from 1,373 patients, and each learner was trained and evaluated on images. Basal cell carcinoma, squamous cell carcinoma and melanoma form the malignant class, and actinic keratosis, nevus and seborrheic keratosis the non-malignant one. Placing actinic keratosis, a premalignant lesion, in the second class is a choice made for this analysis. The association analysis of Fig. S4 uses eleven features: six symptoms, an age tertile and four image measures. The learner analysis evaluates ten features, because age and body region enter the clinical learner as inputs and the age tertile is not evaluated separately. Patients were split 60/20/20 with a fixed seed. M0 was trained on all 1,402 training images with the recorded diagnosis, and M2 on the 814 biopsied training images. Both used L2-regularized logistic regression on frozen image features or on clinical features, namely age, body region and six symptoms, and were evaluated on the same 463 test images. Intervals and probabilities come from 200 joint bootstrap resamples of training and test patients, with refitting. Table {{T:pad}} reports each feature. Every image has equal weight, so a lesion with several images contributes several. Categories classify point estimates, except that a feature with |Δ_M0| of at most 0.1 is labeled unresolved. This applies to image lesion-skin contrast, whose point estimates have opposite signs with both intervals containing zero. For image asymmetry and border irregularity, the M2 interval contains zero and opposite signs occurred in 19 and 39 percent of resamples, so their attenuation is not a stable conclusion.

In Table {{T:pad}}, both learners are refitted in each of 200 joint resamples of training and test patients.

**TABLE {{T:pad}}. Learned contrasts on PAD-UFES-20.**

{{TABLE:pad}}

**Features of the PAD-UFES-20 association analysis.** Script `vr6_pad_boundary.py` uses images as units, each with equal weight. Six symptoms are binary as recorded, with unknown values excluded feature by feature. Age is split at its tertiles. The four image measures come from `vl0_embed.py` on each image resized to 224 × 224. A lesion mask is the connected component at the image center of the region darker than an Otsu threshold on smoothed L\*, after morphological opening and hole filling. Color variegation is measured by √(var *a*\* + var *b*\*) inside the mask, lesion-skin contrast is the mean L\* outside minus inside, asymmetry is one minus the overlap of the mask with its mirror image about the principal axis, and border irregularity is perimeter²/(4π·area). Each is split at its tertiles, and the outer tertiles are compared. {{N:proxy54}} *D*_rec is the recorded diagnosis: histopathology when biopsied and clinical diagnosis otherwise. It takes the place of *D* here. Every recorded malignancy was biopsied, so *A* = 1, δ = log *B*, and Lemma 1 holds exactly with observed quantities. Table {{T:pad6}} reports the eleven points of Fig. S4. If some clinically diagnosed lesions were malignant, *A* for latent disease could differ from one in either direction.

In Fig. S4, the PAD-UFES-20 features are placed at *A* = 1 for *D*_rec. Each ISIC-2024 path computes θ and δ exactly from whole-cohort counts for π₀¹ = 0.5 and *A* from 0.5 to 2. Every point satisfies θ − δ = log OR_{D|S}, so each path has slope one, keeps the verified-only sign and crosses θ = 0 at *A* = RR_Y. Open circles mark *A* = 1, which moves by less than 0.01 for π₀¹ from 0.25 to 1. The paths are sensitivity paths, not confidence intervals. The figure file is `figures/figS4_lemma1_plane.png`.

**Fig. S4.** ISIC-2024 and PAD-UFES-20 in the plane of Lemma 1.

In Table {{T:pad6}}, images are counted in the two outer strata of each feature, or in the two answers of a symptom; intervals come from 2,000 patient-cluster resamples; the region is read from the unrounded point estimates; and the last column is the share of resamples in which the verified-only and full associations have opposite signs. Because *A* = 1, δ = log *B*.

**TABLE {{T:pad6}}. The eleven PAD-UFES-20 features in the plane of Lemma 1.**

{{TABLE:pad6}}

**Slope version of the gap.** A simpler check compares the slope of the learned logit gap on each concept, adjusted for covariates, with the logistic slope of the indicator *N* of a biopsied recorded negative. This descriptive approximation is not needed for Proposition 1. With ν = P(*N* = 1 | *x̃*) = (1 − *q*)*g*, logit ν − log *g* = log(1 − *q*) − log(1 − ν), which is small only where both *q* and ν are small, and logistic slopes are projections onto the fitted model class. {{N:quant12}} Correlations over five fixed concepts are descriptive and are not inference over a population of concepts.

## S7. Plug-in estimates of the bounds for the disease target

**Proposition 2 on ISIC-2024.** The disease analyses use *Y* = *D*·*S* under the measurement assumption of Section III-A. The nuisance *q* was the Platt-calibrated M0 on the learner's input. For tabular features, σ was an out-of-fold gradient-boosting model on the same input, and the upper bound on disease risk is *p̄*. For image features, we use min{*q̂*/*s*, 1}, which needs no estimate of σ (Section S1). Isotonic estimates *q̂* are first bounded to [*q*_min, 1 − *q*_min], with *q*_min = 10⁻⁶. This happens before division by the floor and is part of the estimator. For every estimator, *q̂* and the upper bound are then clipped to [10⁻⁷, 1 − 10⁻⁷] before the logit, so the reported endpoints are ψ̂_L^ε and ψ̂_U^ε for the clipped target ψ_k^ε of Section S1. All sets in this section use the stratum formula, except the estimated-weight column of Table {{T:sharp42}}. Because *q* and σ are estimated, these are plug-in estimates of the endpoints and not the population set of Proposition 2. An estimated lower endpoint need not lie below the target (Section S1). Table {{T:psi}} reports them at three floors with the plug-in tipping floor, the smallest floor on a grid of step 0.01 at which ψ̂_L^ε > 0 on the seed-averaged curve. It is written *ŝ*∗, and *s*∗ is kept for the oracle floor of Section S1. Table {{T:full30}} gives the bootstrap stability thresholds for three estimates of *q*.

In Table {{T:psi}}, estimated endpoints are averaged over seeds 0 to 2 of the Platt-calibrated perceptron. They are close to Δ̂_q ± |log *s*_min|, as the expansion of Section S1 implies when *q̂*/*s*_min is small.

**TABLE {{T:psi}}. Clipped plug-in endpoints for the disease target on the learner's scale.**

{{TABLE:psi}}

**Without a floor.** From *Y* = *D*·*S* alone, *q* ≤ *p* ≤ *q* + 1 − σ (Section S1). Script `vr69_stored_checks.py` computed the plug-in set of this bound for the three primary concepts and the three estimates of *q* of the original fits, after inspection (Table {{T:nofloor69}}). For tabular features, σ̂ is the out-of-fold gradient-boosting estimate used above. For image features, it is a Platt-calibrated perceptron for *S* on the image input, averaged over three seeds (`vr40_support_composition.py`). It is not out-of-fold, but the endpoints use test lesions only. The upper bound on risk is min{1, *q̂* + 1 − σ̂}, then clipped to [ε, 1 − ε]. {{N:nofloor69}} These are plug-in sets of the fitted specifications, with the limits stated in Section S1. They do not show that the oracle set of the source law contains zero. Where verification is frequent, the second branch alone can exclude zero, as in the example of Section S1.

**What the observed law implies for a floor.** From *p* ≤ *q* + 1 − σ, *s* = *q*/*p* ≥ *q*/(*q* + 1 − σ) wherever *q* > 0. This lower bound is sharp and needs only *Y* = *D*·*S*. A pointwise floor *s*_min therefore follows from the observed law only if the bound is at least *s*_min almost everywhere on {*q* > 0} under the evaluation law. On a fixed test sample, this condition concerns the oracle values at the test inputs. Where *q* = 0 and σ < 1, the observed law allows disease among the unverified lesions, with *s* = 0, so no positive floor follows from it. Where *q* = 0 and σ = 1, the risk is zero and a floor is vacuous. No observed law refutes a floor, because *p* = *q* satisfies each. Script `vr72_stored_checks.py` computed the fitted value *q̂*/min{1, *q̂* + 1 − σ̂} of the bound at the test lesions, with the nuisances of Table {{T:nofloor69}}, after inspection. {{N:recfloor72}} These shares describe the fitted functions. Separately fitted *q̂* and σ̂ can violate *q* ≤ σ, and the cap at one only keeps the value a probability. How close the fitted value lies to the oracle bound depends on the error of both nuisances, which this check does not assess. The diagnostic verifies none of the floors examined in Table 2 and Table {{T:full30}}. A floor remains an assumption about lesions whose disease status the release does not record.

In Table {{T:nofloor69}}, endpoints are averaged over seeds 0 to 2 and use the stratum formula with the bound min{1, *q̂* + 1 − σ̂} in place of *p̄*, clipped to [10⁻⁷, 1 − 10⁻⁷]. The estimate σ̂ is the out-of-fold gradient-boosting fit for tabular features and the Platt-calibrated perceptron for image features. The capped set replaces the upper bound by max{*q̂*, min{*q̂* + 1 − σ̂, 0.99}} and comes from `vr71_stored_checks.py`. The last two columns come from `vr70_stored_checks.py`. The upper clip is reached where the bound is at least 1 − 10⁻⁷. In the three image rows with gradient boosting, *q̂* was fitted on 64 principal components and σ̂ on the full image input. These rows are a descriptive check with two levels of information, and their last column does not measure a violation of *q* ≤ σ.

**TABLE {{T:nofloor69}}. Clipped plug-in endpoints without a floor on malignant verification.**

{{TABLE:nofloor69}}

**Estimated-weight approximation for the image-feature target.** Script `vr42_sharp_weighted.py` refitted M0 with seeds 0 to 2 and Platt calibration; `vr59_image_bounds.py` computed the image rows with the bound without σ and the same resamples. P(*t* | *x̃*) was estimated by gradient boosting on the tabular features or on 64 principal components of the image features, cross-fitted over five folds of test patients. On the seed-averaged curve, the scripts then computed the stratum formula and an estimated-weight version. This version keeps the stratum averages over the outer-tertile test lesions but gives each lesion the endpoint selected by the sign of its estimated weight. Stability thresholds use 1,000 test-patient resamples conditional on the fitted learners and weights, so they are not comparable to the refitted stability thresholds of Table {{T:full30}}. Table {{T:sharp42}} reports the results. The agreement column is the share of outer-tertile test lesions whose estimated weight has the sign of their observed stratum. Because the stratum is not a function of the image input, the sign of *a*_k need not match a lesion's observed stratum. This share measures how well the input predicts the stratum; it is not the accuracy of the weight sign. The estimated-weight result is exploratory. Write â for the estimated weight of a lesion, and let *L*_w equal logit *q̂* where â > 0 and the logit of the upper risk bound elsewhere. The last column of Table {{T:sharp42}} is the mean of *L*_w over upper-tertile test lesions minus its mean over lower-tertile ones. The stratum formula instead takes logit *q̂* in the whole upper tertile and the upper bound in the whole lower one. Each lesion whose weight sign departs from its stratum raises the value, so the last column is never below the stratum formula. With *Z* the 64 components, which are a function of *X̃*, the estimated weight targets *a*_k^Z(*Z*) = E_E[*a*_k(*X̃*) | *Z*]. It equals the full-input weight if and only if *a*_k(*X̃*) = E_E[*a*_k(*X̃*) | *Z*] almost surely. P_E(*t* | *X̃*) = P_E(*t* | *Z*) is sufficient for this but not necessary, because *a*_k is a normalized difference of two stratum probabilities. The condition can fail in the population even with perfectly estimated weights. Let *X̃* = (*Z*, *Z*′), with *Z* constant and *Z*′ fixing the stratum, recorded-label risks of 0.10 and 0.20 in the lower and upper tertile, and no second branch. The proxy weight is zero everywhere, so every lesion receives the upper bound, and the estimated-weight value is logit(0.20/*s*_min) − logit(0.10/*s*_min). At *s*_min = 0.5 this is 0.98, whereas the sharp lower endpoint is logit 0.20 − logit 0.20 = 0. At *s*_min = 1 the bounds coincide and both values equal logit 0.20 − logit 0.10 ≈ 0.81. The last column is therefore not a lower bound for the full-input target. Its lower tipping floors do not show that the sharp set of that target is narrower.

In Table {{T:sharp42}}, M0 is Platt-calibrated, and stability thresholds resample test patients only, with the learners and weights fixed, unlike the refitted thresholds of Table 2. Both columns average over the outer-tertile test lesions of each observed stratum. They differ in the endpoint given to a lesion: by its observed stratum in the first, and by the sign of its estimated weight in the second. The stratum formula is computed on the test sample. In the image rows, the last column uses PCA-based proxy weights from gradient boosting on 64 principal components of the image features, and in the tabular rows weights estimated from the tabular features. It approximates the full-input weights only under the condition stated above, and its finite-sample validity is not established. It does not narrow the bounds of the test-sample target or of the full-input population target.

**TABLE {{T:sharp42}}. Plug-in tipping floor from the stratum formula and an estimated-weight approximation.**

{{TABLE:sharp42}}

**Inputs, branches and clipping.** {{N:sigma59}}

{{N:image59}}

At a point floor, some lower-tertile lesions can have *q̂* ≥ *s*. For them the floor-only bound min{*q̂*/*s*, 1} equals one, and for image features the lower endpoint would be −∞ without clipping. For tabular features the second branch *q̂* + 1 − σ̂ can keep the two-branch bound below one, and the endpoint is then finite without clipping as well. Clipping caps a logit at log((1 − 10⁻⁷)/10⁻⁷), about 16.1. Table {{T:clip59}} counts the lesions with *q̂* ≥ *s*, then those among them whose final bound before clipping is at least 1 − ε, so that the upper clip binds. It also gives the part of the lesions with *q̂* ≥ *s* in the lower-stratum mean of the logit of the final bound. The floors of Table 2 are therefore floors for the clipped target.

In Table {{T:clip59}}, tabular rows come from the refit of `vr55_checks.py`, with the final two-branch bound recomputed by `vr60_stored_checks.py`, and image rows from the original fits of `vr59_image_bounds.py`, both with seeds 0 to 2. The final bound before clipping is min{*q̂*/*s*, *q̂* + 1 − σ̂} for tabular and min{*q̂*/*s*, 1} for image features.

**TABLE {{T:clip59}}. Lower-tertile lesions with *q̂* ≥ *s* at the point floor, and lesions whose final bound reaches the upper clip.**

{{TABLE:clip59}}

**Calibration and nuisance choices.** Script `vr25_psi_sensitivity.py` recomputed *ŝ*∗ on the original tabular fits with estimates built on the perceptron M0, and `vr59_image_bounds.py` did so for the image fits. Four vary the calibration: none, Platt (Platt, 2000), isotonic (Zadrozny & Elkan, 2002) or beta calibration (Kull et al., 2017). A fifth uses Platt calibration with both logits winsorized at the 1st and 99th percentiles. For tabular features, replacing σ̂ by a perceptron on the same input, raised to *q̂* where smaller, gave the Platt floors for all three concepts. On the logit scale a Platt slope multiplies the concept contrast, so the calibration step moves *ŝ*∗. Table {{T:psisens25}} reports the results, and Table {{T:full30}} gives gradient boosting under the bootstrap. Beta calibration and winsorizing left the Platt value almost unchanged. Isotonic calibration moved it by about 0.1. The uncalibrated image learner, whose Platt slope was about 0.45, lowered it to 0.17 for color variegation, 0.18 for size and 0.33 for lesion-skin contrast.

**Fit of the estimates of *q*.** Table {{T:qdiag30}} reports the test log-loss and Brier score of each estimate of *q* for the original fits, averaged over seeds 0 to 2. It also shows calibration by bins of predicted risk: the number of lesions and the expected and observed numbers of malignant lesions in each bin. Most test lesions fall below a predicted risk of 0.002, where the bins hold few malignant lesions, so these diagnostics cannot tell the estimates apart where ψ̂_L^ε is decided. Event counts by tertile in Table {{T:tail38}} are diagnostics, not tests: they ignore patient clustering and nuisance uncertainty. For the tabular input, *t* is a function of *x̃*, so a correct *q* matches the expected count of each tertile in the population. For image features *t* can carry information on *Y* beyond *x̃*, so even a correct *q* need not match it.

In Table {{T:qdiag30}}, original fits are averaged over seeds 0 to 2.

**TABLE {{T:qdiag30}}. Fit of the estimates of *q* on the test population.**

{{TABLE:qdiag30}}

**Why the estimates differ.** Table {{T:tail38}} works within the outer tertiles of color variegation on the test population. It compares the observed number of malignant lesions, the expected number under each estimate of *q*, the mean of *q* and the mean of logit *q*. Calibration fits the predictions to the recorded labels of the validation set, and the table checks event totals on the test population. Neither compares an estimate with the unknown function *q*. The contrast Δ_q averages logit *q* within each stratum, and the logit is steep and concave near zero. Estimates with nearly the same expected events can therefore differ widely in mean logit when most lesions have a very small estimated risk, and this shifts the plug-in endpoints. Agreement between predicted and observed event totals thus does not establish agreement in mean logit, least of all in the low-risk tail.

In Table {{T:tail38}}, tabular rows come from `vr38_logit_tail.py` and image rows from the fits of `vr59_image_bounds.py`, averaged over seeds 0 to 2.

**TABLE {{T:tail38}}. Events and logit-scale mean of *q* in the outer tertiles of color variegation.**

{{TABLE:tail38}}

**The rare-event tail.** Script `vr55_checks.py` splits each outer tertile of color variegation at *q̂* = 5 × 10⁻⁴ (Table {{T:tail55}}). For the perceptron estimates, most lower-tertile lesions lie below this value. They hold few expected events but most of the stratum mean of logit *q̂*, and Δ̂_q is decided there. Event counts cannot check *q̂* in this region. {{N:tail56}} The share of isotonic estimates at the lower bound counts values within a relative 10⁻⁴ of 10⁻⁶, because estimates are stored in single precision.

In Table {{T:tail55}}, tabular rows come from `vr55_checks.py` and image rows from `vr59_image_bounds.py`. The last column is the mean of 1/*q̂* in each seed, with *q̂* clipped below at 10⁻⁷, averaged over seeds 0 to 2; it is not the inverse of the seed-averaged *q̂*.

**TABLE {{T:tail55}}. Lesions with *q̂* below 5 × 10⁻⁴ in the outer tertiles of color variegation.**

{{TABLE:tail55}}

In Table {{T:psisens25}}, all rows use the perceptron M0 and the seed-averaged curve.

**TABLE {{T:psisens25}}. Plug-in tipping floor under calibration and nuisance choices.**

{{TABLE:psisens25}}

**Two floors.** A single floor on the lower stratum must hold even where verification is rarest. Let the floor be *s*_low for test lesions whose σ̂ lies below the 1st or 5th percentile threshold of Section S6 and *s*_high elsewhere. Table {{T:twofloor25}} gives, on a grid of step 0.05, the smallest *s*_low at which ψ̂_L^ε > 0 for each *s*_high. A strong floor outside the low-propensity region lets a weaker one suffice inside it. The groups come from the common tabular σ̂ for both families, which here only defines two groups of test lesions and enters no bound for image features. The assumption is pointwise on the test inputs, *s*(*x̃*_i) ≥ *s*_low or *s*_high according to the group of lesion *i*; no test input occurs twice, so it is consistent. For the image-feature target, the group is not a function of the image input under a population law, so this is not a floor on P(*S* = 1 | *D* = 1, *x̃*, group) in that law. This analysis uses the Platt-calibrated M0 only and is exploratory; the dependence on the estimator of *q* shown in Table {{T:full30}} applies to it as well.

In Table {{T:twofloor25}}, the floor elsewhere is given, and M0 is Platt-calibrated.

**TABLE {{T:twofloor25}}. Smallest floor in the low-propensity region that keeps ψ̂_L^ε positive.**

{{TABLE:twofloor25}}

**Marginal risk ratio.** By the marginal identity of Section S1, the disease risk ratio between the outer tertiles is above one exactly when *A* < RR_Y. A floor *s*_T on the average malignant verification in the lower tertile alone implies *A* ≤ 1/*s*_T. This analysis was specified after color variegation had emerged as the central case and is a post-inspection sensitivity analysis. Script `vr35_marginal_rr.py` computes RR_Y directly from counts, with no learner, on the test population and on the whole cohort, with 2,000 patient-cluster bootstrap replicates. At the point estimate, lower-tertile floors above 1/RR_Y imply RR_D > 1; below them its sign depends on *A*. Table {{T:marginal35}} gives this floor, and its next column replaces RR_Y by its 5th percentile over resamples. It also gives the log odds ratio of the recorded label between the tertiles among verified lesions, the verified-only association of Lemma 1. The 95 percent joint resampling threshold is the smallest floor at which two plug-in events held together in at least 95 percent of the same patient-cluster resamples: RR_Y·*s*_T > 1, and a negative verified-only log odds ratio. This joint event is the marginal association reversal, conditional on that floor. The next column gives the same threshold on the scale of *A*. Both are thresholds of a resampling procedure, not lower confidence bounds for malignant verification, and nothing controls error for the post-inspection choice of concept and analysis. The last column is *B*_V = *g*₁/*g*₀, the verification ratio among recorded negatives. It is a reference value for a scenario, not an estimate of *A*. *B*_V describes recorded negatives, and *A* describes malignant lesions. Reading *A* against *B*_V needs an assumption that links the two groups on a stated scale, such as *A* = *B*_V on the ratio scale. The data do not support or refute it, because malignant and benign lesions may reach biopsy through different routes. The whole cohort is used because the estimand needs no fitted learner; the test population, on which the learner analyses are evaluated, is reported alongside. RR_D is a different estimand from ψ on a different scale and population, so it is neither an estimator nor a check of ψ and does not validate Proposition 2. The site-standardized rows of Table {{T:site41}} describe the observed mixture of sites under a common within-site floor; they are mixture estimands and do not show a reversal in each site.

{{N:marginal67}}

**Indeterminate histopathology.** The release records 114 biopsied lesions as Indeterminate, and its binary target counts them as not malignant (Table {{T:ind49}}). Script `vr49_indeterminate.py` repeats the whole-cohort count analysis under three codings. The first is the binary rule of the release, used throughout. The second treats indeterminate lesions as unverified for disease, so the verified set holds only Malignant and Benign histopathology. The third counts them as malignant. Table {{T:ind49b}} reports the results with 2,000 patient-cluster resamples. Every coding kept RR above one and the verified-only log odds ratio below zero for the three primary concepts, and the thresholds changed by at most 0.10. The learners are trained on the released label, and this table recomputes only the count analyses. Of the 400 biopsied recorded negatives that train M2, 70 are indeterminate. Recoding them changes the counts, for example *B*_V for color variegation from 4.96 to 6.03. Script `vr51_direct_indeterminate.py` therefore retrained M2 without the indeterminate lesions in training and early stopping, on the 5,000 three-seed replicates of Table 1. Every quantile-separation label was unchanged (Table {{T:vr51}}), with color variegation for tabular features still unresolved. Per replicate, the three-seed M2 contrast changed sign only for size with tabular features, in 3 of 5,000 replicates; with tabular features the M2 contrasts moved further from zero, for example color variegation from −0.95 to −1.19 in the original fits, while image features barely moved. Counting the indeterminate lesions as malignant and retraining both learners kept the sign of every point estimate of the original fits (Table {{T:vr51p}}).

In Table {{T:vr51p}}, entries are tertile contrasts of the original fits averaged over seeds 0 to 2 on the test population.

**TABLE {{T:vr51p}}. Learned contrasts under three codings of indeterminate histopathology.**

{{TABLE:vr51p}}

In Proposition 2, excluding indeterminate lesions from verification changes only σ, which enters the second branch of *p̄*; that branch enters only the tabular bounds, where it was almost never active under the release coding. Counting them as malignant would also change *q*. The endpoints and floors of Table 2 and the counts of Table {{T:full30}} were not recomputed under either coding.

In Table {{T:ind49}}, counts are lesions with a linked histopathology diagnosis, by patient split and by outer tertile over the whole cohort.

**TABLE {{T:ind49}}. Histopathology diagnoses of biopsied lesions.**

{{TABLE:ind49}}

In Table {{T:ind49b}}, values come from whole-cohort counts with patient-cluster bootstrap intervals, and the threshold lies on a grid of step 0.05.

**TABLE {{T:ind49b}}. Marginal analysis under three codings of indeterminate histopathology.**

{{TABLE:ind49b}}

**Marginal risk ratio and the learner-scale target.** RR_D is a ratio of mean risks between the outer tertiles, whereas ψ contrasts mean logits of *p*(*x̃*) on the test population. For the tabular input, *t* is a function of *x̃*, so E[*p*(*X̃*) | *t*] = P(*D* = 1 | *t*) under the same law, and the ratio of these means is RR_D on that population. If *p* is taken from the source law P and the expectation from the evaluation law E, the identity holds if *p*_P = *p*_E on the support of E, or if their means agree within each tertile. For image features it holds if P(*D* = 1 | *x̃*, *t*) = P(*D* = 1 | *x̃*), or if the two agree on average within each tertile. If the input carries no information, for example, the ratio of mean *p*(*x̃*) is one while RR_D can be three. Even when the mean risks agree, a contrast of mean logits and a log ratio of mean risks can differ in sign. The marginal analysis also uses the whole cohort, whereas Table 2 uses the test population.

**Sites and the scale of the scenario.** Script `vr41_marginal_site.py` repeats the marginal analysis by acquisition site, standardized across sites and with one site left out at a time. The standardized risk ratio is Σ_h *w*_h P(*Y* = 1 | *t* = 1, site *h*) / Σ_h *w*_h P(*Y* = 1 | *t* = 0, site *h*), with one reference distribution *w*_h, the share of outer-tertile lesions in site *h*, used for both tertiles. Suppose the lower-tertile floor π₀¹(*h*) ≥ *s*_T holds in every site *h*. Then the standardized disease risk ratio is at least *s*_T times the standardized RR_Y. Each site's upper-tertile disease risk is at least its recorded risk, its lower-tertile disease risk is at most its recorded risk divided by *s*_T, and the common weights carry both inequalities to the sums. The same one-sided argument applies with site-specific verification. The result describes the observed mixture of sites and does not by itself identify the corresponding result at a new site. The verified-only association is pooled with the Mantel-Haenszel odds ratio (Mantel & Haenszel, 1959), so the two sides use different weights. Table {{T:site47}} therefore also standardizes the verified-only side with the same weights *w*_h, as a risk ratio among verified lesions. It uses the six sites with verified lesions in both outer tertiles. Site 3 has none in the lower tertile and is excluded from both sides. In a resample where another site loses verified lesions in one tertile, that site is dropped from both sides. Script `vr47_counts_audit.py` computes this version. The threshold in Table {{T:site47}} is thus for an adaptive procedure whose site set can change between resamples. If a resample that drops a site counts as undetermined, so that the six-site mixture stays fixed, color variegation never reaches 95 percent, and size reaches it only at the margin. {{N:site67}} Table {{T:site41}} reports the results for color variegation and size. For color variegation, the 95 percent joint resampling threshold was 0.65 with crude pooled whole-cohort counts and 0.62 with site standardization and Mantel-Haenszel pooling. The association also differed across sites. For color variegation, the two sites with the most malignant lesions would need floors near 0.8 on their own.

The script also compares two scenarios that carry the appearance dependence of verification among recorded negatives over to malignant lesions. On the ratio scale, *A* = *B*_V is impossible once π₀¹ > 1/*B*_V. On the logit scale, a common gradient γ = log *B*_V gives *A*(π₀¹, γ) = expit(logit π₀¹ + γ)/π₀¹, which falls below the largest *A* of Table {{T:marginal35}} once π₀¹ exceeds the value marked in Fig. S5. Neither link is identified, and clinicians may use information that differs between malignant and benign lesions. Both are scenarios, not evidence on the value of *A*.

In Fig. S5, the horizontal axis is lower-tertile malignant verification π₀¹ and the vertical axis its logit gradient γ. *A*_95 is the largest *A* on the grid that meets the 95 percent joint resampling threshold of Table {{T:marginal35}}. Each curve shows the pairs (π₀¹, γ) for which *A*(π₀¹, γ) = *A*_95, for color variegation and size. To the right of and below each curve, the logit-scale scenario gives *A* < *A*_95, so the rule is met under that scenario. At the point estimates a positive disease sign needs only *A* < RR_Y, a weaker condition that the figure does not draw. As γ grows the curve approaches π₀¹ = 1/*A*_95, which is 1/1.55 = 0.645 for color variegation and 1/1.60 = 0.625 for size. The floor column of Table {{T:marginal35}} lies on a grid of step 0.05 and shows 0.65 for both. Points mark γ = log *B*_V. The figure file is `figures/figS5_logit_benchmark.png`.

**Fig. S5.** Pairs of lower-tertile malignant verification and logit gradient for which the logit-scale scenario gives *A* = *A*_95, the largest *A* that meets the 95 percent joint resampling threshold of the marginal analysis.

In Table {{T:site47}}, weights are shares of outer-tertile lesions renormalized over the six sites, and thresholds use 2,000 patient-cluster resamples on a grid of step 0.01. The adaptive mixture drops, within a resample, a site without verified lesions in a tertile. The fixed mixture keeps all six sites and counts such a resample as undetermined. Both assume the floor in every site. The Monte Carlo share resamples the 2,000 stored resample indicators 2,000 times.

**TABLE {{T:site47}}. Site standardization with common weights on both sides.**

{{TABLE:site47}}

In Table {{T:site41}}, floors are point values; Site 3 has no malignant lesion in the lower tertile, so its RR_Y and floor are not defined; the 95 percent joint resampling threshold without a site uses 500 patient-cluster resamples and the standardized row 2,000.

**TABLE {{T:site41}}. Marginal analysis by acquisition site.**

{{TABLE:site41}}

In Table {{T:marginal35}}, values come from counts with patient-cluster bootstrap intervals, and floors refer to the average malignant verification in the lower tertile. The joint resampling threshold and the largest *A* are thresholds of the resampling procedure, not confidence bounds. The threshold lies on a grid of step 0.05 and the largest *A* on a grid of step 0.01, so they are not exact reciprocals. *B*_V is the verification ratio among recorded negatives, a reference value for scenarios that link the two groups.

**TABLE {{T:marginal35}}. Marginal risk ratio of the recorded label between the outer tertiles.**

{{TABLE:marginal35}}

## S8. Reproducibility

Table {{T:repro}} maps each computed result to the script that produces it. The analysis lock, which fixed primary and secondary outcomes before the tests of alternative explanations, is in `analysis_lock.md`. It is dated 25 September 2026 and is part of the first public commit of the repository, 5e4612f of 27 September 2026; its later sections log each post-inspection change with its date.

**Environment.** The results were produced with Python 3.13.9, PyTorch 2.10.0 with CUDA 12.8, torchvision 0.25.0, scikit-learn 1.7.2, NumPy 2.3.5, SciPy 1.18.0, pandas 2.3.3, scikit-image 0.25.2, h5py 3.15.1, Pillow 12.0.0, Matplotlib 3.10.6 and SymPy 1.14.0 on one NVIDIA A100 GPU, in single precision for training; image features were extracted in half precision. `requirements.txt` lists the minimum versions, and `requirements-lock.txt` pins the versions above for the refit path. Building the text from the stored results needs only NumPy. The principal components for gradient boosting on image features are computed with one BLAS thread in `vr59_image_bounds.py`, because their values depend on the number of threads.

**Two ways to reproduce the set without a floor.** The first rebuilds Table {{T:nofloor69}} from `vr69_stored_checks.json`, `vr70_stored_checks.json` and `vr71_stored_checks.json` with `build_supplementary.py` and needs no data. The second recomputes these files from the per-lesion estimates, which are not distributed. It needs the ISIC-2024 data and, from `Code/`, in this order: `python3 vl1_identification.py` for the out-of-fold σ̂ on tabular features (`Result/vl_nuisance.npz`, field `sigma`); `python3 vr40_support_composition.py` for σ̂ on each learner's input (`Result/vr40_sigma.npz`, field `mlp_img`); `python3 vr55_checks.py table2 --family tabular --start -3 --end 0` for *q̂* of the original tabular fits (`Result/vr55/qhat_tabular_s0.npz` to `s2.npz`); `python3 vr59_image_bounds.py prep` and `python3 vr59_image_bounds.py boot --start -3 --end 0` for the image fits (`Result/vr59/qhat_image_s0.npz` to `s2.npz`); then `python3 vr69_stored_checks.py`, `python3 vr70_stored_checks.py`, `python3 vr71_stored_checks.py` and `python3 vr72_stored_checks.py`. The two σ̂ arrays hold one value per lesion in the row order of the cohort table. Each *q̂* file holds the row indices `te` of the test lesions and the three estimates `mlp_platt`, `mlp_iso` and `gbm_platt` in that order, for seed 0, 1 or 2. The scripts check that `te` equals the frozen test split, index σ̂ by `te`, and average the endpoints over the three seeds. Seeds are fixed in every script.

**Rebuilding the main results.** The driver `Code/run_vr_pipeline.sh` and the other `Code/run_*.sh` scripts record the order and arguments of the long training and bootstrap runs. The other scripts are listed in Table {{T:repro}}. A minimal chain for Table 1 and Table {{T:dose46}} is as follows. `vl0_embed.py --datasets isic2024` computes the image features from the ISIC-2024 archive with ResNet-50 weights IMAGENET1K_V2, pinned in the script and recorded in the output file. It needs only the ISIC-2024 archive; `--datasets padufes` adds the PAD-UFES-20 features of Section IV-D. {{N:embed52}} {{N:clean54}} `vl1_identification.py` fits the nuisances, and `vl_common.py` freezes the patient split. `vr19_primary_bootstrap.py --family tabular --start -3 --end 0` fits the three original models (seeds 0 to 2) that give the point estimates, and `--start 0 --end 5000` the one-seed replicates; the same for `image`, then `vr19_primary_bootstrap.py --summarize`. Running this chain from the data regenerates every replicate; building the text from the stored JSON needs only the last step below. `vr39_seed_variance.py` adds two seeds per replicate, and `vr43_three_seed_primary.py` gives the intervals of Table 1 and its labels with validation fixed. The labels with all splits resampled need two further runs. For the full release, `vr30_q_bootstrap.py --family tabular --start -3 --end 1000`, the same for `image`, then `--summarize`, and then `vr47_counts_audit.py`. For lesions of at least 2.5 mm, `vr61_export_rule.py counts`, `vr61_export_rule.py fixed`, `supervise_vr61.sh`, then `vr61_export_rule.py summarize`. After both, `vr63_stored_checks.py` collects the endpoints of Table {{T:endpoints63}}. From the stored outputs, `paper/build_paper.py` alone rebuilds every column of Table 1. `vr46_dose_fixed_val.py --family tabular --cells color_variegation:320 size:320 lesion_skin_contrast:320 color_variegation:1000 color_variegation:3000`, the same for `image`, then `--summarize`, give every row of Table {{T:dose46}}; the cells with 1,000 and 3,000 expected recorded negatives give the rows with more recorded negatives. `paper/build_paper.py` and `paper/build_supplementary.py` rebuild the text. Embeddings, nuisance arrays and checkpoints are not distributed because of their size, but these scripts regenerate them from the public data. Three checks have different scopes. The point estimates were reproduced from the data on the reported environment. The Monte Carlo audit of the primary bootstrap (Table {{T:mc43}}) is conditional on the stored replicates, and one label, color variegation with tabular features, is unresolved there. Monte Carlo resamples index stored replicates by number, not by file order. The bootstrap replicates were not rerun on other hardware, where refits can differ slightly. Tabular rows of Table 2 come from the stored output of one run of `vr30_q_bootstrap.py`, and image rows from one run of `vr59_image_bounds.py`. In both, Δ̂_q is the seed-averaged curve of ψ̂_L^ε at a floor of one. `paper/build_paper.py` reads the stored JSON, so Tables 1 and 2 are rebuilt without any refit. The image-feature gradient boosting uses 64 principal components, fitted on every fourth original training lesion with a randomized solver. With fixed seeds, the solver gave identical components in repeated runs with the same number of linear-algebra threads, but components that differed by up to 0.014 between one thread and the default. The boosting step gave identical output with 1, 8 and 16 threads. `vr59_image_bounds.py` therefore computes the components on one thread. `vr56_stored_checks.py`, `vr60_stored_checks.py`, `vr63_stored_checks.py`, `vr64_stored_checks.py`, `vr65_stored_checks.py`, `vr67_stored_checks.py` and `vr68_family_contrast.py` recompute, from stored outputs and cohort counts, the checks that need no refit.

**Role and time of specification.** The role of an analysis and the time at which it was specified are different things. The lock itself followed a first inspection of the primary comparison, so nothing here is preregistered. In Table 1, the six comparisons, their learners, concepts and cut points are primary and were fixed by the lock. The three-seed statistic, the Monte Carlo rule for the labels and the last two columns were added later. The size-matched control with validation drawn per arm (Table {{T:size_matched}}) was added after the lock, on the same day, as a test of an alternative explanation. The control with shared validation (Table {{T:matched55}}), the dose experiment (Table {{T:dose46}}), their comparisons with the two predictions (Tables {{T:source67}}, {{T:dosepairs63}}, {{T:dosesign69}}, {{T:family68}} and {{T:gapscale71}}), the method check of Section S6 for an offset estimate with the cap, the restriction by diameter, the layer analysis of Table {{T:layers69}}, the disease analyses of Table 2 and Table {{T:nofloor69}} and the fitted lower bound on malignant verification (Section S7) came later. In the controls and the dose experiment, the analyst set the rule, so the effects are identified by design whatever the date of the analysis. The decision to run them and the choice of summaries remain post-inspection.

In Table {{T:repro}}, scripts are in `Code/` and outputs in `Result/` of the repository.

**TABLE {{T:repro}}. Where each result comes from.**

| Result | Script | Output |
| --- | --- | --- |
| Table {{T:theory}}: Lemma 1 and 2 checks; slope identity | `vr1_reversal_theory.py` | `vr1_reversal_theory.json` |
| Table {{T:alt}}, a summary of the tables it cites | `paper/build_supplementary.py`, no refit | outputs of those tables |
| Table {{T:symbolic}} | `vr10_symbolic.py` | `vr10_symbolic.json` |
| Unit tests | `test_reversal_theory.py` | 30 tests |
| Table {{T:psisim}} | `vr23_psi_sim.py` | `vr23_psi_sim.json` |
| Table {{T:psistress}} | `vr28_psi_stress.py` | `vr28_psi_stress.json` |
| Fig. S1 | `vr2_phase_diagram.py` | `vr2_phase_diagram.json` |
| Fig. S2; Table {{T:definitions}} | `vr9_closing.py` | `vr9_closing.json`; `closing_heads.npz`, not distributed |
| Table 1 point estimates (original fits, seeds 0 to 2); one-seed check in Tables {{T:joint19}} and {{T:support19}}; tabular bounds in Table {{T:psi}} | `vr19_primary_bootstrap.py` | `vr19_primary_bootstrap.json`, `vr19/` |
| Tabular point tipping floor in Table {{T:psi}} | `vr24_full_bootstrap.py` | `vr24_full_bootstrap.json` |
| Observed shifts and first offset column of Table {{T:arms21}}; Tables {{T:dose21}} and {{T:ess21}} | `vr21_dose_calibrated.py` | `vr21_dose_calibrated.json` |
| Count benchmark, calibrated ĝ and errors of Tables {{T:source67}} and {{T:arms21}} and Section IV-C | `vr66_source_counts.py`; refits the pool propensity only | `vr66_source_counts.json`, `vr66/` |
| Table {{T:gumbel26}} | `vr26_dose_poisson.py` | `vr26_dose_poisson.json` |
| Paired effects of the joint training-and-validation dose, Section S6 | `vr44_dose_estimand.py` | `vr44_dose_estimand.json` |
| Table {{T:eiv27}} | `vr27_bridge_eiv.py` | `vr27_bridge_eiv.json` |
| Table 2, tabular rows, with Δ̂_q from the per-fit curves in `vr30/`; tabular rows of Tables {{T:full30}} and {{T:qdiag30}} | `vr30_q_bootstrap.py` | `vr30_q_bootstrap.json`, `vr30/` |
| Table 2, image rows; every image-feature bound in Tables {{T:full30}}, {{T:psi}}, {{T:sharp42}}, {{T:clip59}}, {{T:qdiag30}}, {{T:tail38}}, {{T:tail55}}, {{T:psisens25}} and {{T:twofloor25}} | `vr59_image_bounds.py` (parts `prep`, `boot`, `point`, then `summarize`) with `vr59_summary.py`, driven by `supervise_vr59.sh` | `vr59_image_bounds.json`, `vr59_image_points.json`, `vr59/`; per-lesion *q̂* of the original fits not distributed |
| Tables {{T:center60}}, {{T:dose60}}, {{T:sign60}} and {{T:stage60}}; same-seed comparison of Table {{T:headswap}}; containment counts of Table {{T:semi34}}; final two-branch bound of Table {{T:clip59}} | `vr60_stored_checks.py`, no refit | `vr60_stored_checks.json` |
| Tables {{T:export61}} and {{T:refit61}}; last column of Table 1; results of Sections III-F, IV-D, IV-E and S7 for lesions of at least 2.5 mm, with every disease bound in that population | `vr61_export_rule.py` (parts `counts`, `fixed`, `boot`, then `summarize`), driven by `supervise_vr61.sh` | `vr61_export_rule.json`, `vr61/` |
| Table {{T:scale62}} | `vr62_output_scale.py`, no refit | `vr62_output_scale.json` |
| Tables {{T:endpoints63}}, {{T:support63}} and {{T:dosepairs63}}; counts at exactly 2.5 mm; parts of the reflected interval | `vr63_stored_checks.py`, no refit | `vr63_stored_checks.json` |
| Table {{T:aggregation64}}; cells of Table {{T:dosepairs63}} with the offset closer and errors without one cell; raw and calibrated gap of the same fits; composition of the lower tertiles; counts at 2.50 and 2.51 mm | `vr64_stored_checks.py`, no refit | `vr64_stored_checks.json` |
| Table {{T:pools65}}; *J*_t of the designed dose; changes between the three protocols around 2.5 mm; below-cut shares of the training pools | `vr65_stored_checks.py`, no refit | `vr65_stored_checks.json` |
| Containment counts on the clipped scale, Section IV-E; one-seed quantiles in blocks of 1,000 replicates, Section IV-A | `vr67_stored_checks.py`, no refit | `vr67_stored_checks.json` |
| Tables {{T:dosesign69}}, {{T:layers69}} and {{T:nofloor69}}; set without a floor in Section IV-E | `vr69_stored_checks.py`, no refit | `vr69_stored_checks.json`; the set without a floor reads the per-lesion *q̂* and σ̂ of the original fits, not distributed |
| Table {{T:gapscale71}}; capped set of Table {{T:nofloor69}} | `vr71_stored_checks.py`, no refit | `vr71_stored_checks.json`; the capped set reads the same per-lesion arrays as `vr70_stored_checks.py` |
| Method check of an offset estimate with the cap (Section S6) | `vr71_offset_cap_check.py`, tabular input, no learner | `vr71_offset_cap_check.json` |
| Fitted lower bound on malignant verification and fitted risks above 0.99 (Section S7); prevalence under the two readings (Section S1) | `vr72_stored_checks.py`, no refit | `vr72_stored_checks.json`; reads the same per-lesion arrays as `vr70_stored_checks.py` |
| Count-benchmark columns of Table {{T:bridge55}}; intervals and counts of fits in Table {{T:dosesign69}}; last two columns of Table {{T:nofloor69}} | `vr70_stored_checks.py`, no refit | `vr70_stored_checks.json`; the columns of Table {{T:nofloor69}} read the same per-lesion arrays |
| Table {{T:family68}}, the difference between the two pipelines in Section IV-C, and the dose effects on calibrated logits | `vr22_pointwise_bridge.py`, `vr46_dose_fixed_val.py` and `vr55_checks.py` fit the replicates; `vr68_family_contrast.py --replicates` collects them in one file, and `vr68_family_contrast.py` reads that file | `vr68_family_replicates.csv` (1,600 lines, one per replicate, comparison, scale and concept, no lesion-level data); `vr68_family_contrast.json` |
| Table {{T:sub36}} | `vr36_subsample.py` | `vr36_subsample.json`, `vr36/` |
| Fig. 2(a); dose results of Section IV-B; Tables {{T:dose46}} and {{T:spill46}} | `vr46_dose_fixed_val.py` | `vr46_dose_fixed_val.json`, `vr46/` |
| Table {{T:dose32}} and the five-concept slopes of the joint training-and-validation dose | `vr32_dose_nuisance.py` | `vr32_dose_nuisance.json` |
| Table {{T:bridge33}} | `vr33_bridge_alt.py` | `vr33_bridge_alt.json` |
| Table {{T:semibridge34}}; simulated draws of Table {{T:semi34}} | `vr34_semisynth.py` (argument `mlp` or `gbm`) | `vr34_semisynth.json`, `vr34_semisynth_gbm.json` |
| Table {{T:semi34}}; unclipped ψ and oracle sets | `vr53_semisynth_target.py` | `vr53_semisynth_target.json` |
| Table {{T:sigma37}} | `vr37_overlap_sigma.py` | `vr37_overlap_sigma.json` |
| Tabular rows of Table {{T:tail38}} | `vr38_logit_tail.py` | `vr38_logit_tail.json` |
| Two further seeds per replicate for the three-seed bootstrap; Table {{T:seed39}} | `vr39_seed_variance.py` | `vr39/`, `vr39_seed_variance.json` |
| Table {{T:local34}} | `vr34_semisynth.py` (argument `local`) | `vr34_semisynth_local.json` |
| Tables {{T:comp40}} and {{T:partial40}} | `vr40_support_composition.py` | `vr40_support_composition.json`; `vr40_sigma.npz`, not distributed |
| Table {{T:site41}}, Fig. S5 | `vr41_marginal_site.py` | `vr41_marginal_site.json` |
| Table {{T:theory42}}; tabular rows of Table {{T:sharp42}} | `vr42_sharp_weighted.py` | `vr42_sharp_weighted.json` |
| Table 1 intervals and labels (primary three-seed bootstrap, from `vr19/` and `vr39/`); Tables {{T:main43}} and {{T:mc43}} | `vr43_three_seed_primary.py` | `vr43_three_seed_primary.json` |
| Table {{T:marginal35}} | `vr35_marginal_rr.py` | `vr35_marginal_rr.json` |
| Monte Carlo audit of the one-seed check, Section S6 | `vr29_bootstrap_audit.py` | `vr29_bootstrap_audit.json` |
| Tabular rows of Tables {{T:psisens25}} and {{T:twofloor25}} | `vr25_psi_sensitivity.py` | `vr25_psi_sensitivity.json` |
| Fig. 2(b); Table {{T:pointwise22}} | `vr22_pointwise_bridge.py` | `vr22_pointwise_bridge.json` |
| Tables {{T:within}}, {{T:sites}} and {{T:overlap}} | `vr16_mechanism.py` | `vr16_mechanism.json` |
| Tables {{T:sitehet}} and {{T:loso}}; PAD-UFES-20 counts | `vr20_audit.py` | `vr20_audit.json` |
| Tables {{T:size_matched}} and {{T:pad}} | `vr12_claim_validation.py` | `vr12_claim_validation.json` |
| Slope version of the gap | `vr12_claim_validation.py --parts b` | `vr12_quantitative.json` |
| Fine-tuned and linear-probe models | `vr4_finetune.py` | `vr4_finetune.json`; `finetune/*.npz` and checkpoints, not distributed |
| Table {{T:repr}}; Fig. S3 | `vr5_representation.py` | `vr5_representation.json` |
| Verified-lesion target of the common readout, Section S5 | `vr58_readout_ratio.py` (CPU only, no argument), after `vr5_representation.py` | `vr58_readout_ratio.json` |
| Table {{T:headswap}} | `vr13_headswap.py` | `vr13_headswap.json` |
| Fig. S4; PAD-UFES-20 associations | `vr6_pad_boundary.py`; ISIC-2024 paths from `vr47_counts_audit.py` | `vr6_pad_boundary.json`, `vr47_counts_audit.json` |
| Tables {{T:mc47}} and {{T:site47}}; labels of Table 1 with all splits resampled; sharp marginal interval | `vr47_counts_audit.py` | `vr47_counts_audit.json` |
| Table {{T:clip50}} | `vr50_logit_clip.py` | `vr50_logit_clip.json` |
| Tables {{T:vr51}} and {{T:vr51p}} | `vr51_direct_indeterminate.py`, driven by `supervise_vr51.sh` | `vr51_direct_indeterminate.json`, `vr51/` |
| Branches, input-matched σ̂ and isotonic bounds for tabular features, Section S7 | `vr48_nuisance_audit.py` (no argument) | `vr48_nuisance_audit.json` |
| Tables {{T:patient54}}, {{T:dose54}} and {{T:balance54}}; fixed-mixture columns of Table {{T:site47}}; second branch and tabular point floors under alternative σ̂ in Section S7 | `vr54_scope_checks.py` (parts `dose`, `patient`, `balance`, `site`, `branch`) | `vr54_scope_checks.json` |
| Table {{T:pad6}} | `vr6_pad_boundary.py` | `vr6_pad_boundary.json` |
| Tables {{T:matched55}}, {{T:bridge55}} and {{T:light55}}; tabular rows of Tables {{T:clip59}} and {{T:tail55}}; isotonic share in Section S7 | `vr55_checks.py` (parts `matched`, `bridge`, `table2`, then `summarize`), driven by `supervise_vr55.sh` | `vr55_checks.json`, `vr55/` |
| Simple sign rules and reversal counts of Table {{T:bridge55}} (field `bridge`; misses and smallest absolute contrasts under `bridge.total`); validation-source difference of Table {{T:matched55}} (field `matched`) | `vr56_stored_checks.py`, from stored outputs only | `vr56_stored_checks.json` |
| Clip of ĝ on the original split, Section S6 | `vr57_g_support.py` (CPU only, no argument) | `vr57_g_support.json` |
| Tables {{T:ind49}} and {{T:ind49b}} | `vr49_indeterminate.py` | `vr49_indeterminate.json` |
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
