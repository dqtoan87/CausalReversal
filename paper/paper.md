# Causal Analysis of Learning Reversal under Selective Verification in Skin Cancer Classification

**Quang Toan Dao**¹·² (dqtoan@ioit.ac.vn), **Viet Anh Nguyen**¹ (anhnv@ioit.ac.vn)

¹ Institute of Information Technology, Vietnam Academy of Science and Technology, Ha Noi, Viet Nam

² Graduate University of Science and Technology, Vietnam Academy of Science and Technology, Ha Noi, Viet Nam

## Abstract

With selective histopathologic verification, unverified lesions can enter training as recorded negatives. Less studied is whether restricting training to verified lesions reverses learned associations with lesion characteristics (concepts). We compared perceptrons trained on all and on verified ISIC-2024 lesions by concept contrast, the mean uncalibrated logit in the upper minus the lower tertile. For Bayes-optimal learners with common class support, the first contrast minus the second equals the tertile contrast of the log verification probability among recorded negatives, a case-control offset. The primary comparisons were fixed after a first inspection, most other analyses later. On 78,625 test lesions from 209 patients, all six primary comparisons had opposite-sign point estimates. With image features, color variegation (+1.64 versus −0.66) and size (+1.56 versus −0.32) kept separated signs under refitting with validation fixed. With validation resampled, size still did; color variegation was unresolved. Opposite point signs remained after refitting on lesions of at least 2.5 mm. With fixed learners, restricting test lesions by estimated verification probability could remove them for color variegation. Designed changes of training selection held pools, split and test set fixed. At matched size, class balance and validation, biopsied instead of random training negatives reversed color variegation and size in all 20 replicates. Favoring high values of one concept reversed its contrast in every replicate for five of six settings. Across such doses, the offset had a smaller absolute error than log inclusion ratios for the mean raw-logit effect in eight of nine image-feature and four of nine tabular cells. It had no consistent advantage when the source changed. Estimated bounds on the disease contrast, under an assumed floor on malignant verification, were sensitive to floor, population and risk estimator. Changing the training rule reversed some contrasts, but the records did not establish a learner-scale reversal relative to latent disease.

**Keywords:** causal inference, selection bias, selective labels, case-control sampling, partial identification, verification bias, skin lesion classification

## I. Introduction

In skin cancer imaging, labels are often verified selectively. A lesion receives a histopathologic diagnosis only if a clinician decided to biopsy it. In ISIC-2024, only 1,068 of 401,059 lesions have linked histopathology. Lesions never linked to a pathology report and not marked as biopsied were recorded as benign [1]. Image classifiers can match dermatologists on biopsy-verified test images [2]. In cohorts such as ISIC-2024, however, the labels reflect disease and clinical work-up together. A developer can train on all lesions, with unverified ones as recorded negatives, or on verified lesions only.

Selection is usually treated as a problem of estimation or evaluation. Verification bias corrupts sensitivity and specificity [3], and selective labels complicate the evaluation of algorithms [4]. Labeling untested patients as negative biases what a model learns and its performance across groups [5], [6]. Less studied is the sign of a concept contrast: whether a classifier scores lesions with uneven color higher or lower than lesions with even color. A feature can accompany disease and also prompt the decision to biopsy. Training only on lesions with linked histopathology then conditions on a consequence of that decision [7], [8], and the learned sign can change while disease does not.

We ask two questions. First, do learners trained on all and on verified lesions learn opposite concept contrasts, and can a controlled change in training selection reverse such a contrast? Second, when the sign differs, which learner is reversed relative to latent disease, and under which assumption can that be identified?

We make three contributions. *First*, we audit a learned contrast through an observable offset. The identity behind it belongs to the known family of case-control offsets [9], [10]. Under verified-only selection, it shifts the Bayes-optimal logit by minus the log verification propensity among recorded negatives. The stratum contrast of that log propensity is the all-lesion contrast minus the verified-only one. It can be estimated from verification records without fitting the verified-only learner. It also gives a predicted shift for a designed training rule. *Second*, on ISIC-2024 we separate an observed reversal from reversals produced by design. The observed one compares two training regimes that differ in several respects, and we report how far it holds under refitting, restricted populations and other definitions. The designed ones change only the source or the inclusion rule of training negatives, so their effects are identified conditional on the cohort's training pools, patient split and test set. *Third*, we derive what the verification process leaves identified about disease for the same contrast, input and population, given a floor on the verification of malignant lesions. We use this set as a post-inspection sensitivity analysis. It does not establish the sign of the disease contrast. It shows how a conclusion about that sign depends on the floor, the population and the estimated risk.

Each output is read under its own condition: an identity for Bayes-optimal learners, compared descriptively with trained ones; a design; or an explicit floor on malignant verification. We do not estimate the effect of intervening on a concept, nor the effect of a clinical biopsy policy.

## II. Related Work

**Selection bias and its direction.** Epidemiology writes selection bias as a factor on the odds ratio, built from the selection probabilities of the exposure-by-outcome table [11], [12], and bounds it [13]. The direction of collider bias between binary variables is known in closed form [14]. Reversal by selection has been analyzed for the obesity paradox [15] and in modern cohorts [16]. Our Lemma 1 restates these results with verification ratios.

**Case-control offsets.** Case-control sampling on the outcome alone leaves the slopes of a correct logistic model unchanged [9]. Local case-control sampling also selects on covariates and corrects the fit by a known offset [10]. Under misspecification, case-control sampling can even reverse a fitted coefficient [10, Sec. 2.2, Example 1]. The algebra and the possibility of reversal are thus known. What differs here is the use. The offset is set by the verification process of a released cohort, not chosen by the analyst. We read its stratum contrast as a statement about the outputs of two learners on one evaluation population, and test it against designed training rules.

**Selective labels and missing outcomes.** When outcomes are observed only after a human decision, learning and evaluation depend on that decision [4], [17]. Expert consistency [18], domain constraints [19] and corrections for undertesting [5], [6] have been used to learn under such selection. Writing *Y* = *D*·*S* also makes every unverified malignancy an unlabeled positive [20], [21], with feature-dependent labeling [22]. Related strands treat verification bias [3], [23], [24], recovery from selection and missing data [25], [26], [27], [28], and shortcuts and acquisition effects in medical imaging [29], [30], [31], [32]. These works target performance, correction or recovery. We target the sign of a specified contrast of the learner's output.

**Partial identification.** When a parameter is not point identified, one can report the set compatible with the data and stated assumptions [33], [34], as for misclassified outcomes [35]. Under selective labels, such sets exist for fairness [36] and for predictive performance [37]. We do not propose a new bounding framework. Proposition 2 applies a standard argument, choosing each pointwise bound by the sign of its weight, to a learner-matched logit contrast of latent disease.

These strands leave open what verification predicts for an output contrast of a trained classifier, and what the same records then say about disease on the same input and population. We follow one contrast through both questions.

## III. Method

### A. Causal model

*Variables.* *D* is the malignancy class of a lesion under the binary rule of the data set, observed or not, and *X* its appearance. Disease shapes appearance, *D* → *X*. *U* is patient-level risk and surveillance, *G*_site the acquisition site and *W* clinical information outside the image. *F* = 1 when the release records a manual tag and *S* = 1 when it records linked histopathology. In the release, *S* = 1 implies *F* = 1. The recorded label is *Y* = *D*·*S*. Lesions with *Y* = 0 are recorded negatives. Those with both *Y* = 0 and *S* = 1 are biopsied recorded negatives. We assume that a linked report records the class at the imaging visit. Concepts are deterministic readings of the one capture that the release keeps per lesion.

*Graph.* Fig. 1(a) is an assumed graph for lesions in the release. Dashed boxes mark latent nodes. Disease can reach verification through *W* and through appearance, so it can be missing not at random among unverified lesions, whose recorded label is still zero. The arrow from *G*_site to *D* stands for differences in case mix. The released capture depends on *F* and *S*, because the release used both to choose it. The graph describes how the data arose. The identities below hold for any graph consistent with *Y* = *D*·*S*.

*Release.* Inclusion in the release, *K* = 1, is omitted from Fig. 1(a). Crops were exported for automatically detected lesions larger than 2.5 mm and for manually tagged lesions of any size [1]. The tag and size therefore both cause *K*. Conditioning on *K* = 1 can open a path between them, and through the tag to *S*, even if they were unrelated before release. Every probability below is conditional on *K* = 1, and we read every verification ratio as a property of the release. Supplementary Section S1 describes this stage.

*Laws and regimes.* Functions of the input are conditional probabilities under the law *P* of the released cohort. An evaluation law *E* supplies stratum weights and averages; for the learner analyses it is the empirical test distribution. A learner sees an input *X̃*, either tabular measurements or image features. A training regime is a filter *R* on lesions drawn from *P*. M0 applies no filter, and M2 keeps verified lesions (*R* = *S*).

**Fig. 1.** Assumed causal graph of selective verification conditional on inclusion in the release, *K* = 1 (a), and the regions of Lemma 1 (b). Section III-A describes the selection into the release.

### B. Targets

Split concept *k* at its cohort tertiles into lower (*t* = 0) and upper (*t* = 1) strata. For a fitted model *f*, let Γ_{E,k}(*f*) be the mean uncalibrated logit of *f* among upper-stratum lesions minus that among lower-stratum lesions, with equal weight per lesion and fixed cut points. The **learned contrast** of learner *m* is Δ_{m,k} = E_ξ[Γ_{E,k}(*f̂*_m)], where ξ is the optimizer seed and the training, validation and test data are fixed. Three seeds estimate the mean. The logit is computed from the predicted probability clipped to [10⁻⁷, 1 − 10⁻⁷]. We average logits because the offset of Section III-C adds on that scale. The contrast is marginal: it includes differences in correlated concepts between the strata. Δ^Bayes_{m,k} is the same contrast of the unclipped Bayes-optimal logit of the training distribution of learner *m*. We drop *k* when the concept is clear.

Write *p*(*x̃*) = P(*D* = 1 | *x̃*). The **disease target** on the same scale and evaluation distribution is

ψ_k = E[logit *p*(*X̃*) | *t* = 1] − E[logit *p*(*X̃*) | *t* = 0],

assuming both stratum means are finite. The data analysis targets the **clipped disease target** ψ_k^ε, the same contrast with *p* replaced by clip_ε(*p*) = min{1 − ε, max{ε, *p*}} and ε = 10⁻⁷. The two targets can differ in sign when some risks lie below ε (Supplementary Section S1). Because *p* depends on the input, the tabular and image-feature targets are different functionals of the same latent disease.

A **learner reversal** means Δ_{M0,k}·Δ_{M2,k} < 0. It is observable. But M0 and M2 differ in training size, class balance and validation data, so it is not by itself the effect of a selection rule. A **learner-scale disease-relative reversal** means Δ_{M2,k}·ψ_k < 0. In the data analysis it is read on the clipped scale, as Δ_{M2,k}·ψ_k^ε < 0. A **marginal association reversal** means that the disease log odds ratio between the strata, θ_k = log OR_D, and its verified-only counterpart log OR_{D|S} have opposite signs.

**Training-selection effect.** Let η index a rule, set by the analyst, for including recorded negatives in training at a fixed expected training size. Let ω collect the random numbers of the design: the draws of training and validation lesions and the seed. The contrast of one fit is a potential outcome Δ_j(η, ω), and the effect of the rule on concept *j* is τ_j(η₁, η₀) = E_ω[Δ_j(η₁, ω) − Δ_j(η₀, ω)]. Each rule is implemented with ω held fixed, so τ_j is identified by design, conditional on the cohort, patient split and evaluation population. It needs no assumption about clinical verification. The same definition applies when the rule sets the pool of released recorded negatives from which training negatives are drawn, random or biopsied, at matched size and class composition. That effect covers every attribute in which the pools differ, and it depends on the source *v* of the validation negatives. We write it τ_pool(*v*), an average over the random draws and seeds at a fixed *v*.

### C. The training-selection offset

**Proposition 1 (training-selection offset).** Write *r*_y(*x̃*) = P(*R* = 1 | *Y* = *y*, *x̃*) for the probability that a lesion with recorded label *y* and learner input *x̃* enters training. Then, for every *x̃* with 0 < P(*Y* = 1 | *x̃*) < 1 and *r*₀(*x̃*), *r*₁(*x̃*) > 0,

logit P(*Y* = 1 | *x̃*, *R* = 1) = logit P(*Y* = 1 | *x̃*) + log *r*₁(*x̃*) − log *r*₀(*x̃*).

This is Bayes' rule on the learner's own input (Supplementary Section S1). It uses no disease label.

*Training on verified lesions.* With *R* = *S*, every recorded positive is verified, so *r*₁ = 1, and *r*₀(*x̃*) = *g*(*x̃*) = P(*S* = 1 | *x̃*, *Y* = 0) is the verification propensity among recorded negatives of the released cohort. The Bayes-optimal logit of M2 is therefore that of M0 plus the shift −log *g*, and

Δ^Bayes_{M0,k} − Δ^Bayes_{M2,k} = E[log *g*(*X̃*) | *t* = 1] − E[log *g*(*X̃*) | *t* = 0].

Write *G*_k for the right-hand side. The Bayes-optimal learners reverse exactly when Δ^Bayes_{M0,k}(Δ^Bayes_{M0,k} − *G*_k) < 0.

*Support.* Let *q*(*x̃*) = P(*Y* = 1 | *x̃*). The contrast identity needs the evaluation law to lie where 0 < *q* < 1 and *g* > 0, the common class support, and logit *q* and log *g* to be integrable within each stratum. Where *g* = 0, every verified lesion is a recorded positive and the identity does not apply. At the fixed test inputs *g* is an oracle quantity, and Section IV-C uses an estimate ĝ.

*A controlled selection dose.* Let each recorded-negative training lesion enter independently with probability ρ_η = min{1, κ_η exp(η*z*_k)}. Here *z*_k is its standardized concept and κ_η fixes the expected number of selected negatives. Recorded positives are drawn uniformly. If *z*_k is part of the learner's input, *r*₀(*x̃*) = ρ_η(*z*_k) exactly, cap included. The Bayes contrast of concept *j* then moves by minus the change in the stratum contrast of log ρ_η(*z*_k). For image features, *r*₀(*x̃*) averages ρ_η(*z*_k) over recorded negatives with input *x̃*. We approximate it to first order in η by a ridge estimate of the mean of *z*_k given *x̃*, which ignores the cap (Supplementary Section S1).

*Count benchmark.* A cruder prediction uses no learner input: the log ratio of the mean inclusion probability between the strata, in place of the stratum contrast of the log probability. For verified-only selection it is log *B*_V, with *B*_V = *g*₁/*g*₀ and *g*_t = P(*S* = 1 | *Y* = 0, *t*). For one inclusion probability ρ and one set of lesions, the log ratio of means minus the contrast of mean logs is *J*₁ − *J*₀, with *J*_t = log E[ρ | *t*] − E[log ρ | *t*] ≥ 0. This difference can have either sign. The two predictions can also use different probabilities and lesions. The count uses recorded negatives and ignores the input; the offset uses test lesions and conditions on it (Supplementary Section S1).

These statements are exact for Bayes-optimal learners. A trained network adds approximation, optimization, early stopping and clipping. For a trained pipeline, the offset gives a predicted direction and a benchmark for the magnitude, and guarantees neither.

### D. Classical identities for the disease association

**Lemma 1 (verification selection factor).** For the strata of concept *k*, let π_t^d = P(*S* = 1 | *D* = *d*, *t*), *A* = π₁¹/π₀¹, *B* = π₁⁰/π₀⁰ and δ = log *B* − log *A*. Then log OR_{D|S} = θ − δ. For θ > 0, verification amplifies the association if δ < 0, attenuates it if 0 < δ < θ, and reverses it if δ > θ. For θ < 0 the regions mirror, and if θ = 0 verification alone creates an association equal to −δ.

Fig. 1(b) shows these regions. The lemma is the classical selection bias factor [11], [12] with verification ratios. *B* conditions on latent *D* and is not observable. The observable *B*_V differs from it by a factor close to one when disease is rare. With RR_D = P(*D* = 1 | *t* = 1)/P(*D* = 1 | *t* = 0) and RR_Y the same ratio for *Y*, RR_Y = RR_D·*A* exactly. Supplementary Section S1 gives the proofs and Lemma 2, a coefficient version for logistic learners.

### E. Identification of the disease target

Let σ(*x̃*) = P(*S* = 1 | *x̃*) and *s*(*x̃*) = P(*S* = 1 | *D* = 1, *x̃*), the probability that a malignant lesion with input *x̃* has linked histopathology in the release. Because *S* = 1 implies *F* = 1, *s* is the probability of a tag times that of a link given a tag. Assume the pointwise floor *s*(*x̃*) ≥ *s*_min for every *x̃*, with *s*_min ∈ (0, 1]. This is stronger than a floor on the share of malignant lesions that are verified. Write *a*_k(*x̃*) = P_E(*t* = 1 | *x̃*)/P_E(*t* = 1) − P_E(*t* = 0 | *x̃*)/P_E(*t* = 0), so that ψ_k = E_E[*a*_k(*X̃*) logit *p*(*X̃*)].

**Proposition 2 (identified set for the disease target).** Let *p̄*(*x̃*) = min{*q*(*x̃*)/*s*_min, *q*(*x̃*) + 1 − σ(*x̃*)}. Let *L*(*x̃*) = logit *q*(*x̃*) where *a*_k(*x̃*) ≥ 0 and *L*(*x̃*) = logit *p̄*(*x̃*) where *a*_k(*x̃*) < 0, and let *H* swap the two endpoints. Assume that *q* and *p̄* lie in (0, 1) and that their logits are integrable within each outer tertile. Then ψ_k lies in [ψ_L, ψ_U], with ψ_L = E[*a*_k(*X̃*)·*L*(*X̃*)] and ψ_U = E[*a*_k(*X̃*)·*H*(*X̃*)] under *E*. Given the true *q*, σ and *a*_k on the support of *E*, this interval is sharp relative to the nonparametric model of the observed data that satisfies *Y* = *D*·*S* and the floor. For a population law *E* that is absolutely continuous with respect to *P*, the observed law fixes *q* and σ, and the interval is the identified set. On a fixed test sample, *q* and σ at the test inputs are oracle values. The sign of ψ_k is identified as positive when ψ_L > 0 and as negative when ψ_U < 0.

**Corollary (stratum formula).** When *t* is a function of *x̃*, ψ_L = E[logit *q* | *t* = 1] − E[logit *p̄* | *t* = 0] and ψ_U = E[logit *p̄* | *t* = 1] − E[logit *q* | *t* = 0]. For any other input these stratum formulas are valid outer bounds.

*Proof sketch.* Pointwise, *p* = *q*/*s* lies between *q* and *p̄*, and both endpoints are attained. The extremes combine the endpoints by the sign of *a*_k (Supplementary Section S1).

*Tipping floor.* The population tipping floor is *s*∗ = inf{*s*_min : ψ_L > 0}. Without a floor, *p* ≤ *q* + 1 − σ still holds. Fewer than 0.3 percent of lesions are verified, so this bound is close to one for most inputs, and the floor is what makes the set informative. Write Δ_q for the difference in mean logit *q* between the outer tertiles. With the stratum formula, where *q*/*s* is the active branch and small in the lower stratum, ψ_L(*s*) ≈ Δ_q + log *s*, so *s*∗ lies close to exp(−Δ_q). Supplementary Section S1 gives the exact remainder. For a floor above *s*∗, ψ_k > 0, so a learner with Δ_{M2,k} < 0 is reversed relative to ψ_k. A positive sign needs the floor only where *a*_k < 0, and with the stratum formula only in the lower stratum.

*Plug-in.* On ISIC-2024 we replace *q* by M0 on the learner's own input, calibrated on the validation set. For tabular features, σ̂ is an out-of-fold gradient-boosting estimate on the same input, held fixed in the bootstrap, and the upper bound is *p̄*. For image features we use the outer bound *p* ≤ min{*q*/*s*_min, 1}, which needs no estimate of σ. The estimated bounds are passed through clip_ε before the logit. The resulting ψ̂_L^ε is a plug-in lower bound for ψ_k^ε, not for ψ_k. With tabular features it estimates the clipped counterpart of ψ_L, and with image features the lower end of a wider outer interval. Three signs must be kept apart. The sign of ψ_k^ε is fixed by the source law, the input and the evaluation population. The sign of its lower bound under the true *q* and σ also depends on the assumed floor. The sign of ψ̂_L^ε depends on the estimates of *q* and σ as well. Three floors also differ. The pointwise floor *s*_min is the assumption. The **plug-in tipping floor** is the smallest floor on a grid of step 0.01 at which ψ̂_L^ε is positive. The **bootstrap stability threshold** is the smallest floor at which it is positive in at least 95 percent of bootstrap replicates. The last two describe a plug-in procedure under one nuisance specification, one source law and one evaluation population. They are not floors identified from the data.

### F. Data and learners

**ISIC-2024** contains 401,059 lesion crops, one per lesion, from 1,042 patients of sites that prioritized patients with a prior biopsy or skin cancer [1]. A lesion has linked histopathology when a report of a biopsy within three months of imaging is linked to it. Lesions with reports outside this window, or marked as biopsied without a report, were excluded. The release records 22,058 manually tagged lesions. Of these, 1,068 have linked histopathology: 393 malignant, 561 benign and 114 indeterminate. The binary target counts indeterminate lesions as not malignant, and we keep this rule. Training M2 without them kept every separation label, and counting them as malignant kept every point sign (Supplementary Section S7). All 4,563 lesions with an estimated maximum diameter below 2.5 mm are tagged. They include 204 of the linked and 101 of the malignant lesions. No diameter is missing. The smallest untagged lesions measure exactly 2.50 mm, so we cut at 2.5 mm or more (Supplementary Section S6).

**PAD-UFES-20** contains 2,298 smartphone images of 1,641 lesions from 1,373 patients [38]. Every image recorded as malignant was biopsied, and other lesions can carry a clinical diagnosis. There we analyze the recorded diagnosis *D*_rec, not latent disease (class mapping in Supplementary Section S6).

**Concepts.** The total-body photography system measures color variegation, size (area), lesion-skin contrast, asymmetry and border irregularity. Color variation, asymmetry and border belong to the ABCD rule of dermoscopy [39]. The analysis lock made the first three concepts primary.

**Split and regimes.** Patients were split 60/20/20 into training, validation and test, stratified by whether a patient had a malignant label. The splits hold 624, 209 and 209 patients with 222, 92 and 79 recorded positives. The test population holds 78,625 lesions. M2 is trained on the 622 verified training lesions, which include all 222 recorded positives. Early stopping and calibration use all validation lesions for M0 and verified ones for M2.

**Learners.** The two primary families are perceptrons with two hidden layers on frozen features: 47 tabular features, or ResNet-50 features with ImageNet weights [40]. The tabular features are 29 measurements of the photography system, which include the five concepts, and 18 covariate columns. No identifier, tag, biopsy or diagnosis field enters the input. Standardization and the tertile cut points use the whole cohort without labels and stay fixed throughout. A linear probe and a fine-tuned ResNet-50 are secondary. M0 and M2 share every setting except their lesions. Supplementary Section S5 lists all settings and inputs.

### G. Analyses and inference

**Primary inference.** The primary family is the three primary concepts in the two frozen-feature families, six comparisons. In each of 5,000 replicates per family, we resample training and test patients with replacement, refit M0 and M2 with three seeds and average the seeds, as in the point estimate. The validation set, preprocessing and cut points stay fixed. We report quantiles of the refitted contrast. They describe how stable the sign is under this resampling, conditional on the observed splits, and are not confidence intervals for new patients. A learner reversal is **quantile-separated** when the 0.42 and 99.58 percent quantiles of the refitted Δ_M0 and Δ_M2 lie on opposite sides of zero. These are the Bonferroni levels for six two-sided comparisons, used as nominal quantile levels. The endpoints lie far in the tails [41], so we resample the stored replicates 2,000 times and call a label **resolved** when at least 95 percent of these Monte Carlo resamples reproduce it. Resolution concerns Monte Carlo error, not coverage. Two further analyses also resample validation patients, in 1,000 one-seed replicates: one on the full release and one on lesions of at least 2.5 mm.

**Status of the analyses.** An analysis lock, dated 25 September 2026, fixed the outcomes after the primary comparison had first been inspected and before the tests of alternative explanations. It is a structured post-inspection plan, not a preregistration. It fixed the six comparisons, the learner families, the concept definitions and the size-matched control with validation drawn per arm. The three-seed statistic, the Monte Carlo rule and every other analysis came later. These include the dose experiment, the shared-validation control, the restriction by diameter, the disease analyses and the choice of color variegation as their worked example.

**Checks.** Symbolic and unit tests verify the algebra and the code, and simulations examine Lemma 1, Proposition 2 and the plug-in sets (Supplementary Sections S2 and S3).

## IV. Results

### A. Learner reversal on ISIC-2024

Table 1 reports the six primary comparisons. All had opposite-sign point estimates. With validation fixed, two had a resolved separation label: color variegation and size, both with image features. In three others the interval of Δ_M0 reached zero. Color variegation with tabular features was unresolved, because only 72 percent of Monte Carlo resamples reproduced its label (Supplementary Table S27). The gap Δ_M0 − Δ_M2 was more stable than the two signs. For all five concepts in both families, its 0.42 to 99.58 percent interval excluded zero, and it kept the sign of its point estimate in at least 4,992 of 5,000 refits (Supplementary Table S28). The secondary concepts also had opposite point signs, but their intervals of Δ_M0 contained zero. For border irregularity with image features, only 1,659 of 5,000 refits had opposite signs (Supplementary Tables S16 and S28).

In Table 1, contrasts are uncalibrated logit contrasts on the ISIC-2024 test population. Brackets give 0.42 and 99.58 percent quantiles for the contrasts and 2.5 and 97.5 percent quantiles for the gap, from 5,000 three-seed resamples of training and test patients. The last three columns give the separation label at 0.42 and 99.58 percent under three protocols. The last two use 1,000 one-seed resamples of all three splits, and the last one also changes the population. "Unresolved" marks a label that fewer than 95 percent of Monte Carlo resamples reproduced.

**TABLE 1. Learned contrasts and sign separation for the six primary comparisons.**

| Concept | Features | Δ_M0 [0.42, 99.58%] | Δ_M2 [0.42, 99.58%] | Δ_M0 − Δ_M2 [2.5, 97.5%] | Separated, validation fixed | Separated, all splits resampled | Separated, all splits, lesions ≥ 2.5 mm |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Color variegation | tabular | +1.02 [0.01, 1.88] | −0.95 [−1.50, −0.51] | +1.97 [1.23, 2.57] | unresolved | no | unresolved |
| Size | tabular | +0.65 [−0.25, 1.38] | −0.46 [−0.79, −0.07] | +1.12 [0.37, 1.55] | no | no | no |
| Lesion-skin contrast | tabular | +0.52 [−0.76, 1.60] | −1.50 [−2.17, −0.92] | +2.02 [1.09, 2.68] | no | no | yes |
| Color variegation | image | +1.64 [0.26, 2.33] | −0.66 [−1.24, −0.42] | +2.30 [1.36, 2.81] | yes | unresolved | yes |
| Size | image | +1.56 [0.55, 2.10] | −0.32 [−0.72, −0.16] | +1.89 [1.17, 2.35] | yes | yes | yes |
| Lesion-skin contrast | image | +1.01 [−0.63, 1.93] | −1.07 [−1.88, −0.73] | +2.09 [1.00, 2.78] | no | no | yes |

*Validation resampled.* Size with image features kept its label when validation patients were also resampled, with a lower endpoint of Δ_M0 of +0.34. For color variegation that endpoint was −0.01, and the label was unresolved, reproduced in only 57 percent of Monte Carlo resamples.

*Center of the refits.* With image features, the refitted M0 contrasts were centered below the point estimates, with means of +1.32 for color variegation and +1.34 for size. Intervals reflected about the point estimate separated the signs of color variegation in both families and of lesion-skin contrast with image features. For size with image features, the reflected M2 interval was [−0.49, +0.07]. Still, all 5,000 refits gave size a positive M0 and a negative M2 contrast (Supplementary Section S6).

*Definition and scale.* Color variegation kept opposite point signs under all seven definitions of the contrast in all four learner families. For size with image features, the M2 contrast was already close to zero as a pooled slope (−0.02), and the within-patient slopes were both positive (+0.66 and +0.01). With the median in place of the mean logit, all ten combinations of concept and family kept opposite signs. With the mean predicted probability, the six primary ones did, but the secondary concepts had positive contrasts under both learners. Weighting patients equally, or leaving out any one patient, kept the sign of every primary point estimate (Supplementary Sections S4 to S6).

### B. Designed training selection can reverse learned contrasts

*Source of the training negatives.* A size-matched control gave every arm the class composition of M2, with 178 recorded positives and 320 recorded negatives. Within each of 20 replicates, the arms shared the recorded positives, the validation set and the seed, so they differed only in the source of their training negatives. Replacing random by biopsied training negatives changed the contrasts of color variegation and size from positive to negative in 20 of 20 replicates. This held in both families and with random or biopsied validation negatives. The mean paired effects τ̂_pool(*v*) ranged from −1.97 to −0.68. The version fixed by the analysis lock, in which each arm drew its own validation set, gave the same signs in 20 of 20 replicates (Supplementary Tables S30 and S31). The replicates describe variability given fixed pools (Section V). For lesion-skin contrast, the biopsied arm was also negative in every replicate, but the random arm was positive in only 12 to 20 of 20, depending on the setting.

A third arm drew manually tagged negatives without linked histopathology. Its color contrast was also negative in 20 of 20 replicates in every setting. Size was less consistent: with the shared validation set, its contrast stayed positive in 0 to 5 of 20 replicates across the four settings. The manipulated factor is the source of the negatives. Site, lighting, diameter and appearance change with it. For example, 1.0 percent of all training recorded negatives are below 2.5 mm, against 19.4 percent of the tagged and 15.0 percent of the biopsied ones (Supplementary Table S32). The effect is thus not that of any one attribute.

*Inclusion rule.* The second design changed the rule ρ_η of Section III-C (Fig. 2(a)). In each of 20 replicates, five doses shared one validation set, one draw of recorded positives, one seed and one uniform variable per recorded negative. Contrasts between doses are therefore paired potential outcomes. The rule fixes 320 recorded negatives in expectation. Intervals are bootstrap intervals over the paired replicates and do not reflect patient sampling.

At the neutral rule η = 0, the mean contrast of every selected concept was positive. Moving to η = 1 had a mean effect of −2.64 to −1.41 with tabular and −1.67 to −0.88 with image features, and every upper 95 percent endpoint was at most −0.78. In five of the six settings the contrast went from positive to negative in 20 of 20 replicates. For lesion-skin contrast with image features, it did so in all 16 replicates that were positive at η = 0. Between η = −1 and η = 1, every setting changed sign in 20 of 20 replicates (Supplementary Tables S34 and S36). A rule also moved concepts it did not select on. Selecting on color variegation moved the size contrast about as much as selecting on size did. A reversed contrast therefore does not show that selection acted on its concept.

*Strength of the rule.* The ratio of mean inclusion probability between the upper and lower tertiles puts these rules beside *B*_V among training recorded negatives. For color variegation, *B*_V was 4.77, between the ratios of 3.07 at η = 0.5 and 11.56 at η = 1. For size, *B*_V was 3.37, below the ratio of 5.54 at η = 0.5. There the mean contrast was still positive, although 4 of 20 replicates with tabular and 10 of 20 with image features had turned negative. Among the tested doses, selecting on size alone reversed the mean contrast only at η = 1, where the ratio was 334, far above the observed one. No dose matched *B*_V. Reversal also depends on the training set. With 3,000 expected recorded negatives, color variegation with image features changed sign between the extreme doses in only 8 of 20 replicates. That setting also used more validation negatives and larger batches (Supplementary Tables S34, S36 and S41).

In Fig. 2(a), points are mean raw logit contrasts of color variegation over 20 paired replicates with 320 expected recorded negatives, and bands show 2.5 to 97.5 percentile ranges across fits. Each dashed line passes through the observed mean at η = 0 with the predicted slope of Section III-C. In Fig. 2(b), points are medians of calibrated gaps over 200 one-seed joint resamples with 95 percent quantile intervals, against the identity line.

**Fig. 2.** Controlled selection dose (a) and observed against predicted learner gap (b).

### C. The offset as a benchmark for observed and designed gaps

*Observed gap.* For the M0–M2 comparison, the predicted gap Ĝ_k is *G*_k with ĝ in place of *g*, where ĝ is a calibrated model of *S* among recorded negatives. We compare it with the gap between the Platt-calibrated learners on the test population (Fig. 2(b)). With a perceptron for ĝ, Ĝ_k and the count benchmark log *B*_V each had the observed sign in at least 199 of 200 joint resamples for every concept and family, so the offset adds no sign information here. With gradient boosting for ĝ, all five concepts reached 97.5 percent agreement in each family over 100 resamples. The mean absolute error over the five concepts was 0.21 for Ĝ_k and 0.55 for the count benchmark with image features, and 0.51 and 0.44 with tabular ones (Supplementary Tables S45 and S48). With image features, calibration alone roughly halved the raw gaps of Table 1, from +2.30 to +1.17 for color variegation in the same fits. Lesion by lesion, the calibrated gap rose with log ĝ with slopes of 0.89 [0.67, 1.09] and 0.86 [0.66, 1.08] (Supplementary Table S44). These are within-cohort diagnostics of correlated concepts and do not test the identity.

*Designed dose.* The dose experiment separates the two predictions, because its rule is known and can vary strongly within a tertile. We compared both with the mean raw-logit effect of the same pair of doses (Supplementary Table S42). For size from η = 0 to η = 1, the effect was −1.41 with tabular and −0.88 with image features. The offset predicted −1.38 and −0.71, and the count benchmark −5.81 for both. For this strongest size dose, the order of averaging explains most of the difference between the two predictions computed from the known rule. Changing it moved the prediction by 4.70 on the test lesions and 4.51 on the training pool, whereas changing the lesions moved it by 0.08 or 0.27 (Supplementary Table S43). Nearly all of it arises in the upper tertile, where 213 of the 320 expected training negatives have inclusion probability one under the rule and dominate the mean. The image prediction is a further approximation: it replaces *z*_k by its estimated mean given the input and ignores the cap. The advantage is not uniform. Over three concepts and three pairs of doses, the offset had the smaller absolute error in 12 of 18 cells. Without size from 0 to 1, its mean absolute error was 0.29 against 0.25 for the count benchmark with tabular features, and 0.29 against 0.72 with image features.

*Changed source.* For the biopsied and the tagged arm of Section IV-B, we compared both predictions with the mean shift from the random arm on calibrated logits, over 10 replicates with validation drawn per arm. Here the offset uses the estimated probability that a recorded negative belongs to the pool, and the count benchmark uses the pool's share of the training recorded negatives in each tertile (Supplementary Table S33). Over the three primary concepts, both had the observed sign in 12 of 12 cells. The mean absolute error was 0.65 for the offset and 0.53 for the count benchmark with tabular features, and 0.26 and 0.32 with image features. Each was closer in three of six cells per family. On the raw-logit effects of the shared-validation control with random validation negatives, the count benchmark was closer in nine of 12. The offset thus had no consistent advantage here. Both comparisons of designed effects were added after inspection. They are empirical diagnostics, because trained networks need not attain the Bayes shift.

*Where the dependence enters.* Because *S* = 1 implies *F* = 1, *B*_V is the ratio of tag rates between the tertiles times the ratio of link rates among tagged lesions. The two ratios were 3.28 and 1.51 for color variegation, 2.04 and 1.77 for size, and 5.83 and 0.85 for lesion-skin contrast, where the interval of the link ratio contained one (Supplementary Table S50). Much of the dependence on appearance thus enters with the tag, in line with the tagged arm of Section IV-B. Both ratios describe recording, linkage and release. They cannot be assigned to the decision to biopsy.

### D. Restricted populations

*Verification propensity.* M2 learns from verified lesions but is evaluated on all test lesions. We therefore refitted the learners and kept test lesions whose σ̂, estimated on tabular features for both families, reached the 1st, 5th or 10th percentile among verified training lesions. Every M2 contrast stayed below zero, with its 95 percent interval. Size with image features kept 95 percent intervals on opposite sides of zero at every threshold. The M0 contrast of color variegation fell, and its interval reached zero at every threshold in both families. With the original learners held fixed and σ̂ fitted on each learner's own input, that contrast was negative at the 5th and 10th percentiles, like that of M2. It was −0.40 and −0.68 with tabular features, on 28 and 19 percent of test lesions, and −0.29 and −0.82 with image features, on 42 and 22 percent. In these four configurations, reweighting toward the concept composition of the full test population did not restore a positive sign, although imbalance remained for the tabular input. With σ̂ fitted on the other input, the raw contrast stayed positive (Supplementary Tables S58, S60, S61 and S63). The sign of the M0 contrast of color variegation thus depended on the threshold, the model of σ̂ and its input. A high σ̂ does not ensure that both classes are present, and these results do not show that M2 extrapolates elsewhere.

*Estimated diameter.* Below 2.5 mm, the release holds only tagged lesions. After inspection, we restricted the data to the 396,496 lesions with an estimated maximum diameter of at least 2.5 mm, in two steps. All five concepts kept opposite-sign point estimates in both families after each step. First, we restricted only the test lesions and kept the original learners. This moved the six primary M0 contrasts by at most 0.08 and the M2 contrasts by at most 0.05. Second, we also restricted training and validation and refitted both learners, with cut points and settings unchanged. On the same test lesions, the M0 contrasts rose by 0.45 to 1.65, and the M2 contrasts moved by at most 0.22 (unrounded differences). With image features, the refitted contrasts were +2.61 and −0.61 for color variegation and +2.05 and −0.42 for size. With all three splits resampled, four of six primary comparisons met the resolved quantile-separation criterion in the restricted cohort, against one in the full release (Table 1, Supplementary Tables S25 and S52).

The second step changes training and validation together, and the support for M2 is thin there. Of its lower-tertile training lesions in the full release, 93 of 118 for color variegation and 116 of 142 for size are below 2.5 mm. It trained on 506 verified lesions, with only 14 recorded negatives and 11 positives left in the lower tertile of color variegation, and 17 and 9 for size (Supplementary Table S53). The result does not show which lesions produced the reversal in the full release.

*Sites.* Leaving out one acquisition site at a time and retraining kept the signs of both color variegation contrasts in both families. White light is concentrated at one site, where few patients were imaged under cross-polarized light. This limits a separate reading of lighting and site (Supplementary Section S6).

### E. A descriptive example of attenuation on PAD-UFES-20

On PAD-UFES-20 every recorded malignancy was biopsied, so *A* = 1 for *D*_rec and Lemma 1 reduces to log OR_{D|S} = θ − log *B*. At the point estimates, verification attenuated ten of eleven association features, amplified one with δ close to zero, and reversed none. A learner trained on biopsied images had a smaller contrast than one trained on all images for all six symptoms and for image color variegation, +2.06 [1.47, 2.84] against +0.70 [0.22, 1.23]. The example shows recorded data in the attenuating region of Lemma 1. The cohorts differ in modality, population and workflow, so it validates neither the mechanism on ISIC-2024 nor any statement about latent disease (Supplementary Section S6, Fig. S4).

### F. Learner-scale disease target: an assumption-indexed sensitivity analysis

We report the clipped plug-in endpoint ψ̂_L^ε of Section III-E for color variegation, the worked example. With the Platt-calibrated M0 [42] as the estimate of *q*, it became positive at a floor of 0.38 for the tabular-input target and 0.49 for the image-feature target (Table 2). With training, validation and test patients resampled, the stability threshold of this plug-in was 0.82 for both, each under its own bound. The records offer no benchmark for a floor on the probability that a malignant lesion with a given input is both tagged and linked. For size, the point floors were 0.54 and 0.50, and only the image-feature target had a stability threshold, 0.76. On the propensity-restricted lesions of Section IV-D, the point floor for color variegation rose to 0.71 or more with image features. With tabular features it was 0.72 at the 1st percentile, and no floor up to one sufficed at the 5th and 10th (Supplementary Table S23).

In Table 2, each row concerns the plug-in lower bound ψ̂_L^ε of its own configuration, for the clipped target ψ_k^ε of that input. It uses the three original fits and 1,000 one-seed replicates that resample all three splits. Tabular rows use *p̄* with σ̂, and image rows use min{*q̂*/*s*, 1}. Δ̂_q is the difference in mean clipped logit *q̂* between the outer tertiles. The Monte Carlo range of the stability threshold comes from 500 resamples of the replicates, and "none" means that more than 2.5 percent of them gave no threshold up to one. The joint count is the number of replicates with ψ̂_L^ε > 0 at a floor of 0.8 and Δ̂_M2 < 0. It is a resampling frequency, not a probability that a disease-relative reversal holds.

**TABLE 2. Clipped plug-in tipping floor for color variegation under three estimates of *q*.**

| Features | Estimate of *q* | Δ̂_q | exp(−Δ̂_q) | Plug-in point tipping floor | Stability threshold [Monte Carlo range] | Joint count at 0.8 | Test log-loss |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |
| tabular | perceptron, Platt | 0.98 | 0.377 | 0.38 | 0.82 [0.80, 0.85] | 940 of 1,000 | 0.0058 |
| tabular | perceptron, isotonic, clipped at 10⁻⁶ | 1.29 | 0.274 | 0.28 | 0.80 [0.76, 0.82] | 956 of 1,000 | 0.0060 |
| tabular | gradient boosting, Platt | 0.30 | 0.739 | 0.75 | 0.97 [0.96, 0.97] | 174 of 1,000 | 0.0074 |
| image | perceptron, Platt | 0.73 | 0.481 | 0.49 | 0.82 [0.81, 0.86] | 931 of 1,000 | 0.0071 |
| image | perceptron, isotonic | 0.56 | 0.571 | 0.58 | 0.85 [0.84, 0.87] | 881 of 1,000 | 0.0071 |
| image | gradient boosting, Platt | 0.15 | 0.860 | 0.87 | 1.00 [1.00, none] | 14 of 1,000 | 0.0075 |

The plug-in point tipping floor moved with the estimator of *q*. Isotonic calibration [43] gave 0.28 and 0.58, and gradient boosting [44] 0.75 and 0.87. Section III-E explains why: this floor lies close to exp(−Δ̂_q), and the means of logit *q̂* behind Δ̂_q are decided where the data hold few events. The stability threshold also reflects the spread across resamples. With tabular features and Platt calibration, 82 percent of lower-tertile lesions had *q̂* < 5 × 10⁻⁴. They held 2.2 of the 26.9 expected events but contributed −8.28 of the stratum mean logit of −9.41 (Supplementary Table S71). Calibration approximately matches a sum of *q*. It does not fix a mean of logit *q*, which is steep near zero. Better calibration alone therefore cannot settle the sign of the bound. Theory privileges no estimator, so their range is a specification sensitivity.

The floor also belongs to one population. Write *P*_≥ for *P* conditional on an estimated diameter of at least 2.5 mm. A floor under *P*_≥ bounds the verification of other malignant lesions than a floor under *P*. We refitted and calibrated *q̂* in the restricted sample, restricted the test lesions in the same way and used the bound min{*q̂*/*s*, 1} for both families. The point floor and stability threshold were 0.10 and 0.25 for the tabular-input target and 0.41 and 0.58 for the image-feature one. These values are lower than those of Table 2, but not because of the bound, which left the tabular point floor of the full release at 0.38 and can only raise the stability threshold. The source law, the evaluation lesions and the fitted risk all change together, so the difference has no single cause (Supplementary Section S6).

In semi-synthetic designs on the ISIC-2024 inputs, we evaluated point plug-in sets with both branches of *p̄* at the true floor. The plug-in endpoints were clipped, and the targets and oracle sets were not. No set excluded zero on the side opposite to a target near +0.6 or −0.3. Yet 10 of 96 sets excluded zero when the target was near zero, and 11 of 96 did so with the negative target, although every oracle set contained zero in both cases. The sets contained the target in 81, 86 and 72 of 96 cases for the positive, near-zero and negative target. With the same draws, *q̂*, floor, weights and clipping, the bound of the image rows, which omits σ̂, gives wider sets. It could thus only lower these exclusion counts. The designs do not test the stability thresholds or joint counts of Table 2. In a separate simulation with an overstated floor, even the oracle set excluded zero on the wrong side in 20 percent of adversarial settings (Supplementary Section S2). The records thus do not establish a learner-scale disease-relative reversal.

### G. Separate post-inspection marginal sensitivity analysis

The marginal disease association is a ratio of mean risks between the outer tertiles. It needs no learner, and we analyze it on crude whole-cohort counts. Because RR_Y = RR_D·*A*, a floor *s*_T on the average verification of malignant lesions in the lower tertile gives RR_D ≥ *s*_T·RR_Y. For color variegation RR_Y was 1.97, and the verified-only log odds ratio was −0.93 [−1.26, −0.57]. At the point estimates, a floor above 0.51 thus implies a marginal association reversal. The smallest floor at which both signs held together in 95 percent of patient resamples was 0.65. It was the same for size, and neither is a confidence bound.

This result depends on the population as well. Of the 118 recorded positives in the lower tertile of color variegation, 95 are below 2.5 mm. Among lesions of at least 2.5 mm, RR_Y rests on the remaining 23 and was 9.85 [6.27, 16.95], so the point floor was about 0.10. For size, the interval of the verified-only log odds ratio contained zero there. This floor on an average rate is unrelated to the pointwise learner-scale floor of 0.10 in Section IV-F. The pooled result also depends on how acquisition sites are combined. With the mixture of six sites held fixed, no floor gave both signs for color variegation in more than 1,728 of 2,000 resamples. For size, a floor of 0.72 gave them in 1,900, exactly 95 percent (Supplementary Table S77).

## V. Discussion

**What the evidence supports.** At matched size, class composition and validation, biopsied training negatives reversed color variegation and size, and an inclusion rule moved each selected contrast in the predicted direction. These effects are identified conditional on the cohort's training pools, patient split and test set. Because tagged negatives without linked histopathology also reversed color variegation, that reversal cannot be assigned to histopathology alone. The offset is the exact shift for Bayes-optimal learners on their own input. It is not a uniformly better predictor for trained networks. A ratio of selection rates had the observed sign as often. In magnitude, the offset was far closer at the strongest size dose. Over the other eight dose cells of each family, it was closer on average only with image features. It had no consistent advantage when the source changed.

**How far the observed reversal holds.** The M0–M2 comparison is not randomized. With image features, size stayed separated when validation was resampled, whereas color variegation became unresolved. On propensity-restricted test lesions, the M0 interval of color variegation reached zero after refitting, and its point estimate turned negative under some estimates of σ. Size with image features kept its signs there, but its M2 contrast was near zero as a slope, and its M2 interval reached zero after reflection. Refitting on lesions of at least 2.5 mm left opposite-sign point estimates for all five concepts, on thin support in the lower tertiles. By design, biopsied negatives reversed size, but selection on size alone did so on average only at an extreme dose.

**What the evidence does not support.** We do not claim that verification always reverses learned relationships, that clinical verification caused the M0–M2 reversal, or that a reversed contrast identifies the concept on which selection acted. The designed rules act on training selection and select other lesions than clinicians do. We also do not claim a disease-relative reversal on the learner scale. That would need a floor on malignant verification that this cohort cannot check, and the plug-in sign rests on recorded-label risk where events are few. Nor do we locate the reversal in the representation: head-swap diagnostics on the fine-tuned networks were inconclusive (Supplementary Section S5).

**Threats to validity.** All probabilities refer to the released cohort, whose patients, lesions and captures were selected by tags, size and links to pathology [1]. The concepts are photographic measurements, and color depends on lighting, which was concentrated by site. The disease analyses assume that linked histopathology records the class at the imaging visit. The primary labels describe sign stability under resampling within one split with 209 test patients, not coverage for new patients or sites. In the control for the source of negatives, every biopsied arm draws 320 of the same 400 lesions, from 284 patients, and two draws share 256 in expectation. Its counts of 20 in 20 thus describe stability under redraws from fixed pools, not under a new sample of patients. The plan was written after a first inspection, and several analyses were added later. The learner evidence comes from one cohort.

**Implications.** Concept-level readings of a classifier trained on biopsied lesions should not be read as statements about disease. Data sets should report how each lesion was tagged, verified and released, and keep the recorded negatives with an indicator of linked histopathology, which the offset needs. Recording the clinical reasons for biopsy could support point identification of disease risk, given exchangeability, positivity and correct measurement.

## VI. Conclusion

On ISIC-2024, perceptrons trained on all and on verified lesions gave opposite-sign point estimates for all five concepts on the logit scale. For the two secondary concepts this holds for the point estimates only, because their refitted M0 intervals contained zero in the full release. Size with image features was the most stable. Its signs stayed separated when validation was resampled, after refitting on lesions of at least 2.5 mm, and, by 95 percent intervals, on propensity-restricted test lesions. Yet its M2 contrast was close to zero as a pooled and as a within-patient slope, and its reflected interval, [−0.49, +0.07], included zero.

Within this cohort, changing only the source or the inclusion rule of training negatives reversed some learned contrasts by design. For the concept selected in the dose experiment, the training-selection offset gave the direction of every mean effect. In magnitude, it was closer than a ratio of inclusion rates in most image-feature dose comparisons, but not consistently with tabular features or when the source changed.

The released records did not establish a learner-scale reversal relative to latent disease. The estimated bounds on the clipped disease contrast were sensitive to the assumed floor, the population and the estimate of recorded-label risk where events are few. Reading a learned contrast as a disease contrast needs an explicit assumption on malignant verification.

## Statements

**Data availability.** Both data sets are public. ISIC-2024 is distributed through the ISIC Archive [1] and PAD-UFES-20 through Mendeley Data [38]. No new patient data were collected.

**Code availability.** The scripts that produce every number, table and figure are available at https://github.com/dqtoan87/CausalReversal, with the symbolic checks, the unit tests and the analysis lock. The version reported here is release v1.38-submission, https://github.com/dqtoan87/CausalReversal/tree/v1.38-submission. Supplementary Section S8 maps each result to its script.

**Ethics.** This is a secondary analysis of two de-identified public data sets released under the approvals documented by their providers. No further approval was required.

**Author contributions.** Quang Toan Dao designed the study, derived the theory, implemented the pipeline, ran the analyses and drafted the manuscript. Viet Anh Nguyen supervised the study and revised the manuscript.

**Funding.** This work received no specific grant from any funding agency.

**Conflicts of interest.** The authors declare no competing interests.

## References

[1] Kurtansky, N. R., D'Alessandro, B. M., Gillis, M. C., Betz-Stablein, B., Cerminara, S. E., Garcia, R., … & Rotemberg, V. (2024). The SLICE-3D dataset: 400,000 skin lesion image crops extracted from 3D TBP for skin cancer detection. *Scientific Data*, *11*(1), 884.

[2] Esteva, A., Kuprel, B., Novoa, R. A., Ko, J., Swetter, S. M., Blau, H. M., & Thrun, S. (2017). Dermatologist-level classification of skin cancer with deep neural networks. *Nature*, *542*(7639), 115–118.

[3] Begg, C. B., & Greenes, R. A. (1983). Assessment of diagnostic tests when disease verification is subject to selection bias. *Biometrics*, *39*(1), 207–215.

[4] Lakkaraju, H., Kleinberg, J., Leskovec, J., Ludwig, J., & Mullainathan, S. (2017). The selective labels problem: Evaluating algorithmic predictions in the presence of unobservables. In *Proceedings of the 23rd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 275–284).

[5] Chang, T., Sjoding, M. W., & Wiens, J. (2022). Disparate censorship & undertesting: A source of label bias in clinical machine learning. In *Proceedings of the 7th Machine Learning for Healthcare Conference*, PMLR 182 (pp. 343–390).

[6] Chang, T., & Wiens, J. (2024). From biased selective labels to pseudo-labels: An expectation-maximization framework for learning from biased decisions. In *Proceedings of the 41st International Conference on Machine Learning*, PMLR 235 (pp. 6286–6324).

[7] Berkson, J. (1946). Limitations of the application of fourfold table analysis to hospital data. *Biometrics Bulletin*, *2*(3), 47–53.

[8] Hernán, M. A., Hernández-Díaz, S., & Robins, J. M. (2004). A structural approach to selection bias. *Epidemiology*, *15*(5), 615–625.

[9] Prentice, R. L., & Pyke, R. (1979). Logistic disease incidence models and case-control studies. *Biometrika*, *66*(3), 403–411.

[10] Fithian, W., & Hastie, T. (2014). Local case-control sampling: Efficient subsampling in imbalanced data sets. *The Annals of Statistics*, *42*(5), 1693–1724.

[11] Kleinbaum, D. G., Kupper, L. L., & Morgenstern, H. (1982). *Epidemiologic Research: Principles and Quantitative Methods*. Lifetime Learning Publications.

[12] Greenland, S. (1996). Basic methods for sensitivity analysis of biases. *International Journal of Epidemiology*, *25*(6), 1107–1116.

[13] Smith, L. H., & VanderWeele, T. J. (2019). Bounding bias due to selection. *Epidemiology*, *30*(4), 509–516. https://doi.org/10.1097/EDE.0000000000001032

[14] Nguyen, T. Q., Dafoe, A., & Ogburn, E. L. (2019). The magnitude and direction of collider bias for binary variables. *Epidemiologic Methods*, *8*(1), 20170013.

[15] Banack, H. R., & Kaufman, J. S. (2014). The obesity paradox: Understanding the effect of obesity on mortality among individuals with cardiovascular disease. *Preventive Medicine*, *62*, 96–102.

[16] Griffith, G. J., Morris, T. T., Tudball, M. J., Herbert, A., Mancano, G., Pike, L., … & Hemani, G. (2020). Collider bias undermines our understanding of COVID-19 disease risk and severity. *Nature Communications*, *11*(1), 5749.

[17] Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J., & Mullainathan, S. (2018). Human decisions and machine predictions. *The Quarterly Journal of Economics*, *133*(1), 237–293.

[18] De-Arteaga, M., Dubrawski, A., & Chouldechova, A. (2018). Learning under selective labels in the presence of expert consistency. Presented at the Workshop on Fairness, Accountability, and Transparency in Machine Learning (FAT/ML). *arXiv preprint* arXiv:1807.00905.

[19] Balachandar, S., Garg, N., & Pierson, E. (2024). Domain constraints improve risk prediction when outcome data is missing. In *The Twelfth International Conference on Learning Representations (ICLR 2024)*.

[20] Elkan, C., & Noto, K. (2008). Learning classifiers from only positive and unlabeled data. In *Proceedings of the 14th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 213–220).

[21] Bekker, J., & Davis, J. (2020). Learning from positive and unlabeled data: A survey. *Machine Learning*, *109*(4), 719–760.

[22] Bekker, J., Robberechts, P., & Davis, J. (2019). Beyond the selected completely at random assumption for learning from positive and unlabeled data. In *Machine Learning and Knowledge Discovery in Databases: ECML PKDD 2019*, LNCS 11907 (pp. 71–85). Springer.

[23] Alonzo, T. A., & Pepe, M. S. (2005). Assessing accuracy of a continuous screening test in the presence of verification bias. *Journal of the Royal Statistical Society: Series C*, *54*(1), 173–190.

[24] Kosinski, A. S., & Barnhart, H. X. (2003). Accounting for nonignorable verification bias in assessment of diagnostic tests. *Biometrics*, *59*(1), 163–171. https://doi.org/10.1111/1541-0420.00019

[25] Bareinboim, E., & Pearl, J. (2012). Controlling selection bias in causal inference. In *Proceedings of the 15th International Conference on Artificial Intelligence and Statistics* (pp. 100–108).

[26] Mohan, K., & Pearl, J. (2021). Graphical models for processing missing data. *Journal of the American Statistical Association*, *116*(534), 1023–1037.

[27] Zadrozny, B. (2004). Learning and evaluating classifiers under sample selection bias. In *Proceedings of the 21st International Conference on Machine Learning* (p. 114).

[28] Heckman, J. J. (1979). Sample selection bias as a specification error. *Econometrica*, *47*(1), 153–161.

[29] Winkler, J. K., Fink, C., Toberer, F., Enk, A., Deinlein, T., Hofmann-Wellenhof, R., … & Haenssle, H. A. (2019). Association between surgical skin markings in dermoscopic images and diagnostic performance of a deep learning convolutional neural network for melanoma recognition. *JAMA Dermatology*, *155*(10), 1135–1141.

[30] Oakden-Rayner, L., Dunnmon, J., Carneiro, G., & Ré, C. (2020). Hidden stratification causes clinically meaningful failures in machine learning for medical imaging. In *Proceedings of the ACM Conference on Health, Inference, and Learning* (pp. 151–159).

[31] Geirhos, R., Jacobsen, J.-H., Michaelis, C., Zemel, R., Brendel, W., Bethge, M., & Wichmann, F. A. (2020). Shortcut learning in deep neural networks. *Nature Machine Intelligence*, *2*(11), 665–673.

[32] Castro, D. C., Walker, I., & Glocker, B. (2020). Causality matters in medical imaging. *Nature Communications*, *11*(1), 3673.

[33] Manski, C. F. (2003). *Partial Identification of Probability Distributions*. Springer.

[34] Tamer, E. (2010). Partial identification in econometrics. *Annual Review of Economics*, *2*, 167–195.

[35] Molinari, F. (2008). Partial identification of probability distributions with misclassified data. *Journal of Econometrics*, *144*(1), 81–117. https://doi.org/10.1016/j.jeconom.2007.12.003

[36] Coston, A., Rambachan, A., & Chouldechova, A. (2021). Characterizing fairness over the set of good models under selective labels. In *Proceedings of the 38th International Conference on Machine Learning*, PMLR 139 (pp. 2144–2155).

[37] Rambachan, A., Coston, A., & Kennedy, E. H. (2026). Robust design and evaluation of predictive algorithms under unobserved confounding. *The Review of Economics and Statistics*, 1–40. https://doi.org/10.1162/rest.a.1815

[38] Pacheco, A. G. C., Lima, G. R., Salomão, A. S., Krohling, B., Biral, I. P., de Angelo, G. G., … & de Barros, L. F. S. (2020). PAD-UFES-20: A skin lesion dataset composed of patient data and clinical images collected from smartphones. *Data in Brief*, *32*, 106221.

[39] Nachbar, F., Stolz, W., Merkle, T., Cognetta, A. B., Vogt, T., Landthaler, M., … & Plewig, G. (1994). The ABCD rule of dermatoscopy: High prospective value in the diagnosis of doubtful melanocytic skin lesions. *Journal of the American Academy of Dermatology*, *30*(4), 551–559.

[40] He, K., Zhang, X., Ren, S., & Sun, J. (2016). Deep residual learning for image recognition. In *Proceedings of the IEEE Conference on Computer Vision and Pattern Recognition* (pp. 770–778).

[41] Efron, B., & Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*. Chapman & Hall.

[42] Platt, J. C. (1999). Probabilistic outputs for support vector machines and comparisons to regularized likelihood methods. In A. J. Smola, P. Bartlett, B. Schölkopf, & D. Schuurmans (Eds.), *Advances in Large Margin Classifiers* (pp. 61–74). MIT Press.

[43] Zadrozny, B., & Elkan, C. (2002). Transforming classifier scores into accurate multiclass probability estimates. In *Proceedings of the 8th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 694–699).

[44] Friedman, J. H. (2001). Greedy function approximation: A gradient boosting machine. *The Annals of Statistics*, *29*(5), 1189–1232.

