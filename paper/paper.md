# Causal Analysis of Learning Reversal under Selective Verification in Skin Cancer Classification

**Quang Toan Dao**¹·² (dqtoan@ioit.ac.vn), **Viet Anh Nguyen**¹ (anhnv@ioit.ac.vn)

¹ Institute of Information Technology, Vietnam Academy of Science and Technology, Ha Noi, Viet Nam

² Graduate University of Science and Technology, Vietnam Academy of Science and Technology, Ha Noi, Viet Nam

## Abstract

Under selective histopathologic verification, unverified lesions are recorded as negatives. We ask whether training only on verified lesions reverses learned associations with lesion characteristics (concepts). We compared perceptrons trained on all and on verified ISIC-2024 lesions by the tertile contrast in mean uncalibrated logit. For Bayes-optimal learners with common class support, the two contrasts differ by the tertile contrast of a case-control offset, the log verification probability among recorded negatives given the input. Primary comparisons were fixed after first inspection, most analyses later. On the released test lesions, all six primary comparisons had opposite point signs. With image features, color variegation (+1.64 versus −0.66) and size (+1.56 versus −0.32) kept separated signs under resampling of training and test patients. With validation also resampled, only size did; color was unresolved. In all 20 redraws from fixed pools, biopsied instead of random training negatives reversed both contrasts at matched size, class composition and validation. With 320 expected negatives, the strongest designed rule reversed the selected contrast in every replicate for five of six settings. For uncalibrated mean dose effects, the offset was closer than a log inclusion ratio in eight of nine image-feature but four of nine tabular cells, and not consistently under a changed source. If Bayes-optimal learners reverse, the records alone allow both signs of the disease contrast. Without a floor on malignant verification, the plug-in sets included zero; with one, their sign depended on the floor, population and risk estimator. No learner-scale reversal relative to latent disease was established.

**Keywords:** causal inference, selection bias, selective labels, case-control sampling, partial identification, verification bias, skin lesion classification

## I. Introduction

In skin cancer imaging, labels are often verified selectively. A lesion receives a histopathologic diagnosis only if it was biopsied. The ISIC-2024 release does not record that decision. It records a manual tag and, for tagged lesions, a link to a pathology report. Only 1,068 of 401,059 lesions have linked histopathology. Lesions never linked to a pathology report and not marked as biopsied were recorded as benign [1]. Image classifiers can match dermatologists on biopsy-verified test images [2]. In cohorts such as ISIC-2024, however, the labels reflect disease and clinical work-up together. A developer can train on all lesions, with unverified ones as recorded negatives, or on verified lesions only.

Selection is usually treated as a problem of estimation or evaluation. Verification bias corrupts sensitivity and specificity [3], and selective labels complicate the evaluation of algorithms [4]. Labeling untested patients as negative biases what a model learns and its performance across groups [5], [6]. Less studied is the sign of a concept contrast: whether a classifier scores lesions with uneven color higher or lower than lesions with even color. A feature can accompany disease and also prompt the decision to biopsy. Training only on lesions with linked histopathology then conditions on a consequence of that decision [7], [8], and the learned sign can change while disease does not.

We ask two questions. First, do learners trained on all and on verified lesions learn opposite concept contrasts, and can a controlled change in training selection reverse such a contrast? Second, under which assumptions can the contrast of the verified-only learner be shown to have the opposite sign to the corresponding contrast of latent disease?

We make three contributions. *First*, we audit a learned contrast through an observable offset from the known family of case-control offsets [9], [10]. Verified-only selection shifts the Bayes-optimal logit by minus the log verification propensity among recorded negatives. For such learners, the stratum contrast of that log propensity is the all-lesion contrast minus the verified-only one. It needs a model of verification among recorded negatives in place of the verified-only fit, and the same identity gives the shift under a designed training rule. For trained networks it is a benchmark, which we compare with a cruder ratio of counts for the size of a shift and the sign of the resulting contrast. *Second*, on ISIC-2024 we separate an observed reversal from reversals produced by design. The observed one compares two training regimes that differ in several respects, and we report how far it holds under refitting, restricted populations and other definitions. The designed ones change only the source or the inclusion rule of training negatives, so their effects are identified conditional on the cohort's training pools, patient split and test set. *Third*, we derive what the verification process leaves identified about disease for the same contrast, input and population, from the records alone and under an assumed floor on the verification of malignant lesions. If the Bayes-optimal learners reverse, the records alone are compatible with both signs of the disease contrast. A floor signs it only when the bound it implies excludes zero. The post-inspection sensitivity analysis does not establish that sign. It shows how a conclusion about it depends on the floor, the population and the estimated risk. We do not estimate the effect of intervening on a concept, nor that of a clinical biopsy policy.

## II. Related Work

**Selection bias and its direction.** Epidemiology writes selection bias as a factor on the odds ratio, built from the selection probabilities of the exposure-by-outcome table [11], [12], and bounds it [13]. The direction of collider bias between binary variables is known in closed form [14]. Reversal by selection has been analyzed for the obesity paradox [15] and in modern cohorts [16]. Our Lemma 1 restates these results with verification ratios.

**Case-control offsets.** Case-control sampling on the outcome alone leaves the slopes of a correct logistic model unchanged [9]. Local case-control sampling also selects on covariates and corrects the fit by a known offset [10]. Under misspecification, case-control sampling can even reverse a fitted coefficient [10, Sec. 2.2, Example 1]. The algebra and the possibility of reversal are thus known. What differs here is the use. The offset is set by the verification process of a released cohort, not chosen by the analyst. We read its stratum contrast as a statement about the outputs of two learners on one evaluation population, and compare it with the effects of designed training rules.

**Selective labels and missing outcomes.** When outcomes are observed only after a human decision, learning and evaluation depend on that decision [4], [17]. Expert consistency [18], domain constraints [19] and corrections for undertesting [5], [6] have been used to learn under such selection. Recording unverified lesions as negative also makes every unverified malignancy an unlabeled positive [20], [21], with feature-dependent labeling [22]. Related strands treat verification bias [3], [23], [24], recovery from selection and missing data [25], [26], [27], [28], and shortcuts and acquisition effects in medical imaging [29], [30], [31], [32]. These works target performance, correction or recovery. We target the sign of a specified contrast of the learner's output.

**Partial identification.** When a parameter is not point identified, one can report the set compatible with the data and stated assumptions [33], [34], as for misclassified outcomes [35]. Under selective labels, such sets exist for fairness [36] and for predictive performance [37]. We do not propose a new bounding framework. Proposition 2 applies a standard argument, choosing each pointwise bound by the sign of its weight, to a learner-matched logit contrast of latent disease.

These strands leave open what verification predicts for an output contrast of a trained classifier, and what the same records then say about disease on the same input and population. We follow one contrast through both questions.

## III. Method

### A. Causal model

*Variables.* *D* is the latent reference class of a lesion under the binary rule of the data set, observed or not, and *X* its appearance. Latent disease below always means *D*. Disease shapes appearance, *D* → *X*. *U* is patient-level risk and surveillance, *G*_site the acquisition site and *W* clinical information outside the image. *F* = 1 when the release records a manual tag and *S* = 1 when it records linked histopathology. The biopsy decision, the retrieval of its report and its link to a lesion are separate steps that the release does not record. In the release, *S* = 1 implies *F* = 1. The recorded label is *Y* = *D*·*S*, so a linked report is assumed to record *D*. Reading *D* as malignancy at the imaging visit needs a further assumption, that the report describes the lesion at that visit. Lesions with *Y* = 0 are recorded negatives. Those with both *Y* = 0 and *S* = 1 are called biopsied recorded negatives, a shorthand for a linked report. Concepts are deterministic readings of the one capture that the release keeps per lesion.

*Graph.* Fig. 1(a) shows the assumed verification pathways. Dashed boxes mark latent nodes, and the dashed arrow marks the reading of a concept *C* from the released capture. Appearance *X* is recorded only through that capture. Disease can reach verification through *W* and through appearance, so it can be missing not at random among unverified lesions, whose recorded label is still zero. The arrow from *G*_site to *D* stands for differences in case mix. The released capture depends on *F* and *S*, because the release used both to choose it. Without a report, the choice depended on which of the patient's captures carried manual tags [1]. The identities below do not rest on this graph. They hold for any graph consistent with *Y* = *D*·*S*.

*Release.* Let *K* = 1 mark inclusion in the release. Crops were exported for automatically detected lesions larger than 2.5 mm and for manually tagged lesions of any size [1]. The tag and size therefore both cause *K*. Conditioning on *K* = 1 can open a path between them, and through the tag to *S*, even if they were unrelated before release. Every probability below is conditional on *K* = 1, and we read every verification ratio as a property of the release. Supplementary Section S1 describes this stage.

*Laws and regimes.* Functions of the input are conditional probabilities under the law *P* of the released cohort. An evaluation law *E* supplies stratum weights and averages; for the learner analyses it is the empirical test distribution. A learner sees an input *X̃*, either tabular measurements or image features. A training regime is a filter *R* on lesions drawn from *P*. M0 applies no filter, and M2 keeps verified lesions (*R* = *S*).

**Fig. 1.** Assumed verification pathways (a) and the regions of Lemma 1 (b). Panel (a) omits release selection. Arrows into *S* lead to the record of linked histopathology, not to the biopsy decision. All analyses condition on inclusion in the release, *K* = 1 (Section III-A).

### B. Targets

Split concept *k* at its cohort tertiles into lower (*t* = 0) and upper (*t* = 1) strata. For a fitted model *f*, let Γ_{E,k}(*f*) be the mean uncalibrated logit of *f* among upper-stratum lesions minus that among lower-stratum lesions, with equal weight per lesion and fixed cut points. The **learned contrast** of learner *m* is Δ_{m,k} = E_ξ[Γ_{E,k}(*f̂*_m)], where ξ is the optimizer seed and the training, validation and test data are fixed. Three seeds estimate the mean. For the two primary families, the uncalibrated or *raw* logit is the logit of the predicted probability clipped to [10⁻⁷, 1 − 10⁻⁷], before calibration. The direct pre-sigmoid logit enters only a check (Supplementary Section S6). We average logits because the offset of Section III-C adds on that scale. Clipping, calibration and the learner class change the observed magnitudes, so each comparison below names its scale. The contrast is marginal: it includes differences in correlated concepts between the strata. Δ^Bayes_{m,k} is the same contrast of the unclipped Bayes-optimal logit of the training distribution of learner *m*. We drop *k* when the concept is clear.

Write *p*(*x̃*) = P(*D* = 1 | *x̃*). The **disease target** on the same scale and evaluation distribution is

ψ_k = E[logit *p*(*X̃*) | *t* = 1] − E[logit *p*(*X̃*) | *t* = 0],

assuming both stratum means are finite. The data analysis targets the **clipped disease target** ψ_k^ε, the same contrast with *p* replaced by clip_ε(*p*) = min{1 − ε, max{ε, *p*}} and ε = 10⁻⁷. The two targets can differ in sign when some risks lie below ε (Supplementary Section S1). Because *p* depends on the input, the tabular and image-feature targets are different functionals of the same latent disease.

A **learner reversal** means Δ_{M0,k}·Δ_{M2,k} < 0. It is observable. But M0 and M2 differ in training size, class composition and validation data, so it is not by itself the effect of a selection rule. A **learner-scale disease-relative reversal** means Δ_{M2,k}·ψ_k < 0. In the data analysis it is read on the clipped scale, as Δ_{M2,k}·ψ_k^ε < 0. A **marginal association reversal** means that the disease log odds ratio between the strata, θ_k = log OR_D, and its verified-only counterpart log OR_{D|S} have opposite signs.

**Training-selection effect.** Let η index a rule, set by the analyst, for including recorded negatives in training at a fixed expected training size. Let ω collect the random numbers of the design: the draws of training and validation lesions and the seed. The contrast of one fit is a potential outcome Δ_j(η, ω), and the effect of the rule on concept *j* is τ_j(η₁, η₀) = E_ω[Δ_j(η₁, ω) − Δ_j(η₀, ω)]. Each rule is implemented with ω held fixed, so τ_j is identified by design, conditional on the cohort, patient split and evaluation population. It needs no assumption about clinical verification. Two other summaries are the mean contrast under a rule, E_ω[Δ_j(η, ω)], and the paired sign-change frequency P_ω{Δ_j(η₀, ω) > 0, Δ_j(η₁, ω) < 0}, which depends on what the two fits of a replicate share. A negative τ_j implies neither a negative mean contrast nor a change of sign. The same definition applies when the rule sets the pool of released recorded negatives from which training negatives are drawn, random or biopsied, at matched size and class composition. That effect covers every attribute in which the pools differ, and it depends on the source *v* of the validation negatives. We write it τ_pool(*v*), an average over the random draws and seeds at a fixed *v*.

### C. The training-selection offset

**Proposition 1 (training-selection offset).** Write *r*_y(*x̃*) = P(*R* = 1 | *Y* = *y*, *x̃*) for the probability that a lesion with recorded label *y* and learner input *x̃* enters training. Then, for every *x̃* with 0 < P(*Y* = 1 | *x̃*) < 1 and *r*₀(*x̃*), *r*₁(*x̃*) > 0,

logit P(*Y* = 1 | *x̃*, *R* = 1) = logit P(*Y* = 1 | *x̃*) + log *r*₁(*x̃*) − log *r*₀(*x̃*).

This is Bayes' rule on the learner's own input (Supplementary Section S1). It uses no disease label.

*Training on verified lesions.* With *R* = *S*, every recorded positive is verified, so *r*₁ = 1, and *r*₀(*x̃*) = *g*(*x̃*) = P(*S* = 1 | *x̃*, *Y* = 0) is the verification propensity among recorded negatives of the released cohort. The Bayes-optimal logit of M2 is therefore that of M0 plus the shift −log *g*, and

Δ^Bayes_{M0,k} − Δ^Bayes_{M2,k} = E[log *g*(*X̃*) | *t* = 1] − E[log *g*(*X̃*) | *t* = 0].

Write *G*_k for the right-hand side. The Bayes-optimal learners reverse exactly when Δ^Bayes_{M0,k}(Δ^Bayes_{M0,k} − *G*_k) < 0.

*Support.* Let *q*(*x̃*) = P(*Y* = 1 | *x̃*). The contrast identity needs the evaluation law to lie where 0 < *q* < 1 and *g* > 0, the common class support, and logit *q* and log *g* to be integrable within each stratum. Where *g* = 0, every verified lesion is a recorded positive and the identity does not apply. At the fixed test inputs *g* is an oracle quantity, and Section IV-C uses an estimate ĝ.

*Two stages.* Every recorded positive is tagged and linked, so *g* = *g*_tag·*g*_link, the tag propensity among recorded negatives times the link propensity among tagged ones. *G*_k is then the sum of the stratum contrasts of log *g*_tag and log *g*_link. For Bayes-optimal learners, these are the gaps from M0 to a learner trained on all tagged lesions and from that learner to M2 (Supplementary Section S1). No such learner was trained here.

*A controlled selection dose.* Let each recorded-negative training lesion enter independently with probability ρ_η = min{1, κ_η exp(η*z*_k)}. Here *z*_k is its standardized concept and κ_η fixes the expected number of selected negatives. We use η ∈ {−1, −0.5, 0, 0.5, 1}, with 320 expected negatives unless stated. Recorded positives are drawn uniformly. If *z*_k is part of the learner's input, *r*₀(*x̃*) = ρ_η(*z*_k) exactly, cap included. The Bayes contrast of concept *j* then moves by minus the change in the contrast of log ρ_η(*z*_k) between the strata of concept *j*. For image features, *r*₀(*x̃*) averages ρ_η(*z*_k) over recorded negatives with input *x̃*. We predict its log by η times a ridge estimate of the mean of *z*_k given *x̃*. This first-order prediction ignores the cap, drops the higher-order terms in η and carries the error of the ridge fit (Supplementary Section S1).

*Count benchmark.* A cruder prediction uses no learner input: the log ratio of the mean inclusion probability between the strata, in place of the stratum contrast of the log probability. For verified-only selection it is log *B*_V, with *B*_V = *g*₁/*g*₀ and *g*_t = P(*S* = 1 | *Y* = 0, *t*). Taking the log after instead of before the mean can move the prediction in either direction. The count uses recorded negatives and ignores the input, so it is the same for both feature families. The offset uses test lesions and conditions on the input (Supplementary Section S1).

*Exact and approximate predictions.* Proposition 1 and the gap *G*_k are exact for Bayes-optimal learners on the unclipped logit, under the support condition and with selection probabilities conditional on the learner's own input. The tabular dose prediction is exact in this sense. The image-feature one is approximate for the three reasons above, and the cap matters most for size at η = 1. A trained network adds approximation, optimization, early stopping and clipping. For a trained pipeline, the offset therefore gives a predicted direction and a benchmark for the magnitude, and guarantees neither.

### D. Classical identities for the disease association

**Lemma 1 (verification selection factor).** For the strata of concept *k*, let π_t^d = P(*S* = 1 | *D* = *d*, *t*), *A* = π₁¹/π₀¹, *B* = π₁⁰/π₀⁰ and δ = log *B* − log *A*. Then log OR_{D|S} = θ − δ. For θ > 0, verification amplifies the association if δ < 0, attenuates it if 0 < δ < θ, and reverses it if δ > θ. For θ < 0 the regions mirror, and if θ = 0 verification alone creates an association equal to −δ.

Fig. 1(b) shows these regions. The lemma is the classical selection bias factor [11], [12] with verification ratios. *B* conditions on latent *D* and is not observable. The observable *B*_V differs from it by a factor close to one when disease is rare. With RR_D = P(*D* = 1 | *t* = 1)/P(*D* = 1 | *t* = 0) and RR_Y the same ratio for *Y*, RR_Y = RR_D·*A* exactly. Supplementary Section S1 gives the proofs and Lemma 2, a coefficient version for logistic learners. Symbolic checks, unit tests and simulations examine the algebra, Lemma 1, Proposition 2 and the plug-in sets (Supplementary Sections S2 and S3).

### E. Identification of the disease target

Let σ(*x̃*) = P(*S* = 1 | *x̃*) and *s*(*x̃*) = P(*S* = 1 | *D* = 1, *x̃*), the probability that a malignant lesion with input *x̃* has linked histopathology in the release. Because *S* = 1 implies *F* = 1, *s* is the probability of a tag times that of a link given a tag. Assume the pointwise floor *s*(*x̃*) ≥ *s*_min for every *x̃*, with *s*_min ∈ (0, 1]. This is stronger than a floor on the share of malignant lesions that are verified. Write *a*_k(*x̃*) = P_E(*t* = 1 | *x̃*)/P_E(*t* = 1) − P_E(*t* = 0 | *x̃*)/P_E(*t* = 0), so that ψ_k = E_E[*a*_k(*X̃*) logit *p*(*X̃*)].

**Proposition 2 (identified set for the disease target).** Let *p̄*(*x̃*) = min{*q*(*x̃*)/*s*_min, *q*(*x̃*) + 1 − σ(*x̃*)}. Let *L*(*x̃*) = logit *q*(*x̃*) where *a*_k(*x̃*) ≥ 0 and *L*(*x̃*) = logit *p̄*(*x̃*) where *a*_k(*x̃*) < 0, and let *H* swap the two endpoints. Assume that *q* and *p̄* lie in (0, 1) and that their logits are integrable within each outer tertile. Then ψ_k lies in [ψ_L, ψ_U], with ψ_L = E[*a*_k(*X̃*)·*L*(*X̃*)] and ψ_U = E[*a*_k(*X̃*)·*H*(*X̃*)] under *E*. Given the true *q*, σ and *a*_k on the support of *E*, this interval is sharp relative to the nonparametric model of the observed data that satisfies *Y* = *D*·*S* and the floor. For a population law *E* that is absolutely continuous with respect to *P*, the observed law fixes *q* and σ, and the interval is the identified set. On a fixed test sample, *q* and σ at the test inputs are oracle values. The sign of ψ_k is identified as positive when ψ_L > 0 and as negative when ψ_U < 0.

**Corollary (stratum formula).** When *t* is a function of *x̃*, ψ_L = E[logit *q* | *t* = 1] − E[logit *p̄* | *t* = 0] and ψ_U = E[logit *p̄* | *t* = 1] − E[logit *q* | *t* = 0]. For any other input these stratum formulas are valid outer bounds.

*Proof sketch.* Pointwise, *p* = *q*/*s* lies between *q* and *p̄*, and both endpoints are attained. The extremes combine the endpoints by the sign of *a*_k (Supplementary Section S1).

*Without a floor.* From *Y* = *D*·*S* alone, *q* ≤ *p* ≤ *q* + 1 − σ, because any share of the unverified lesions with a given input can be malignant. Where verification is frequent, this set can already exclude zero, so a floor is not necessary for a sign. Nor does a floor suffice by itself. It signs ψ_k only when the endpoint at that floor excludes zero: if *q* is constant, even *s*_min = 1 gives ψ_k = 0 (Supplementary Section S1).

**Corollary (two compatible readings).** On the common class support of Proposition 1, *p* = *q* and *p* = *q*/σ are both compatible with the observed law. The first holds when every malignant lesion is verified, the second when verification is independent of disease given the input. With finite logits, ψ_k = Δ^Bayes_{M0,k} under the first and ψ_k = Δ^Bayes_{M2,k} under the second, on the same input and evaluation law. If the Bayes-optimal learners reverse, the records alone therefore allow both signs of ψ_k. A floor excludes the second reading where σ(*x̃*) < *s*_min. The premise concerns Bayes-optimal learners, and the trained networks of Table 1 do not establish it.

*One direction.* The first reading satisfies every floor, so ψ_U ≥ Δ_q for every *s*_min, where Δ_q is the difference in mean logit *q* between the outer tertiles. When Δ_q > 0, a floor can establish a positive ψ_k but never a negative one.

*Tipping floor.* The oracle tipping floor is *s*∗ = inf{*s*_min : ψ_L > 0}. With the stratum formula, where *q*/*s*_min is the active branch and small in the lower stratum, ψ_L ≈ Δ_q + log *s*_min, so *s*∗ lies close to exp(−Δ_q). Supplementary Section S1 gives the exact remainder. If the floor assumption holds with *s*_min above *s*∗, then ψ_k > 0, and a learner with Δ_{M2,k} < 0 on the same input and evaluation population is reversed relative to ψ_k. The sharp endpoint needs the floor only at inputs with *a*_k(*x̃*) < 0, and the stratum formula at inputs that occur in the lower stratum.

*Plug-in.* On ISIC-2024 we replace *q* by M0 on the learner's own input, Platt-calibrated [38] on the validation set. Two other estimates show the dependence on the estimator: M0 with isotonic calibration [39], and a Platt-calibrated gradient-boosting model [40] of *Y*. For tabular features, σ̂ is an out-of-fold gradient-boosting estimate on the same input, and the upper bound on risk is *p̄*. For image features we use the outer bound *p* ≤ min{*q*/*s*_min, 1}, which needs no estimate of σ. Both risk bounds pass through clip_ε before the logit, with ε = 10⁻⁷ throughout. The result ψ̂_L^ε estimates the lower endpoint of the set of Proposition 2 with tabular features, and that of a wider outer set with image features. Under the stated assumptions and the true *q* and σ, this endpoint lies at or below ψ_k^ε. Its estimate need not (Supplementary Section S1 gives an example).

Three signs must be kept apart. The sign of ψ_k^ε is fixed by the source law, the input and the evaluation population. That of the oracle endpoint also depends on the assumed floor, and that of ψ̂_L^ε on the estimates of *q* and σ as well. Four floors also differ. The pointwise floor *s*_min is the assumption, and *s*∗ is its oracle tipping value. The **plug-in tipping floor** *ŝ*∗ is the smallest floor on a grid of step 0.01 at which ψ̂_L^ε is positive. For the original fits we call it the point floor. The **bootstrap stability threshold** *ŝ*₉₅ is the smallest floor at which ψ̂_L^ε is positive in at least 95 percent of bootstrap replicates. The last two describe a plug-in procedure. They are not floors identified from the data, and they do not bound *s*∗.

### F. Data and learners

**ISIC-2024** contains 401,059 lesion crops, one per lesion, from 1,042 patients of sites that prioritized patients with a prior biopsy or skin cancer [1]. A lesion has linked histopathology when a report of a biopsy within three months of imaging is linked to it. Lesions with reports outside this window, or marked as biopsied without a report, were excluded. The release records 22,058 manually tagged lesions. Of these, 1,068 have linked histopathology: 393 malignant, 561 benign and 114 indeterminate. The binary target counts indeterminate lesions as not malignant, and we keep this rule. Training M2 without them kept every separation label, and counting them as malignant kept every point sign (Supplementary Section S7). All 4,563 lesions with an estimated maximum diameter below 2.5 mm are tagged. They include 204 of the linked and 101 of the malignant lesions.

**PAD-UFES-20** contains 2,298 smartphone images of 1,641 lesions from 1,373 patients [41]. Every image recorded as malignant was biopsied, and other lesions can carry a clinical diagnosis. There we analyze the recorded diagnosis *D*_rec, not latent disease (class mapping in Supplementary Section S6).

**Concepts.** The total-body photography system measures color variegation, size (area), lesion-skin contrast, asymmetry and border irregularity. Color variegation, asymmetry and border irregularity correspond to criteria of the ABCD rule of dermoscopy [42]. The analysis lock made the first three concepts primary.

**Split and regimes.** Patients were split 60/20/20 into training, validation and test, stratified by whether a patient had a malignant label. The splits hold 624, 209 and 209 patients with 222, 92 and 79 recorded positives. The test population holds 78,625 lesions. M2 is trained on the 622 verified training lesions, which include all 222 recorded positives. Early stopping and calibration use all validation lesions for M0 and verified ones for M2.

**Learners.** The two primary families are perceptrons with two hidden layers on frozen features: 47 tabular features, or ResNet-50 features with ImageNet weights [43]. The tabular features are 29 measurements of the photography system, which include the five concepts, and 18 covariate columns. No identifier, tag, biopsy or diagnosis field enters the input. Standardization and the tertile cut points use the whole cohort without labels and stay fixed throughout. A linear probe and a fine-tuned ResNet-50 are secondary. M0 and M2 share every setting except their lesions. Supplementary Section S5 lists all settings and inputs.

### G. Analyses and resampling

**Primary refit-stability analysis.** The primary family is the three primary concepts in the two frozen-feature families, six comparisons. In each of 5,000 replicates per family, we resample training and test patients with replacement, refit M0 and M2 with three seeds and average the seeds, as in the point estimate. The validation set, preprocessing and cut points stay fixed. We report quantiles of the refitted contrast. They describe how stable the sign is under this resampling, conditional on the observed splits, and are not confidence intervals for new patients. A learner reversal is **quantile-separated** when the 0.42 and 99.58 percent quantiles of the refitted Δ_M0 and Δ_M2 lie on opposite sides of zero. These levels equal the Bonferroni levels for six two-sided comparisons, but we use them descriptively. No test is performed and no error rate is controlled. The endpoints lie far in the tails [44], so we resample the stored replicates 2,000 times and call a label **resolved** when at least 95 percent of these resamples reproduce it. Resolution concerns Monte Carlo error, not coverage. Two further analyses resample all three splits in 1,000 one-seed replicates, one on the full release and one on lesions of at least 2.5 mm. We compare the first with one-seed refits that keep validation fixed.

**Status of the analyses.** An analysis lock, dated 25 September 2026, fixed the outcomes after the primary comparison had first been inspected and before the tests of alternative explanations. It is a structured post-inspection plan, not a preregistration. It fixed the six comparisons, the learner families and the concept definitions. The size-matched control with validation drawn per arm was added after it, on the same day. The three-seed statistic, the Monte Carlo rule, the shared-validation control, the dose experiment, the comparison of the two pipelines, the restriction by diameter, the disease analyses and the choice of color variegation as their worked example came later (Supplementary Section S8).

## IV. Results

### A. Learner reversal on ISIC-2024

Table 1 reports the six primary comparisons. All had opposite-sign point estimates, and the two contrasts had opposite signs in 4,185 to 5,000 of the 5,000 refits. With validation fixed, two were quantile-separated with a resolved label: color variegation and size, both with image features. In three others the interval of Δ_M0 reached zero. Color variegation with tabular features was unresolved, because only 72 percent of Monte Carlo resamples reproduced its label (Supplementary Table S27). The gap Δ_M0 − Δ_M2 was more stable than the two signs. For all five concepts in both families, its 0.42 to 99.58 percent interval excluded zero, and it kept the sign of its point estimate in at least 4,992 of 5,000 refits (Supplementary Table S28). A stable gap is not a stable reversal. For border irregularity with image features, the gap interval excluded zero, yet only 1,659 of 5,000 refits had opposite signs. The secondary concepts also had opposite point signs, but their intervals of Δ_M0 contained zero (Supplementary Table S16).

In Table 1, contrasts are raw logit contrasts on the test population. Point estimates average three seeds on the fixed data. Brackets give 0.42 and 99.58 percent quantiles over 5,000 three-seed refits on resampled training and test patients, and the next column counts the refits with opposite signs of Δ_M0 and Δ_M2. Both describe refits within the observed splits, not a test resample with the learners held fixed (Supplementary Table S63). The last three columns give the separation label under three protocols. The last two use 1,000 one-seed resamples of all three splits, and the last one also changes the population. "Unresolved" marks a label that fewer than 95 percent of Monte Carlo resamples reproduced.

**TABLE 1. Learned contrasts and sign separation for the six primary comparisons.**

| Concept, features | Δ_M0 [0.42, 99.58%] | Δ_M2 [0.42, 99.58%] | Δ_M0 − Δ_M2 [0.42, 99.58%] | Refits with opposite signs, of 5,000 | Separated, validation fixed | Separated, all splits resampled | Separated, all splits, lesions ≥ 2.5 mm |
| --- | --- | --- | --- | ---: | --- | --- | --- |
| Color variegation, tabular | +1.02 [0.01, 1.88] | −0.95 [−1.50, −0.51] | +1.97 [1.03, 2.80] | 4,981 | yes, unresolved | no | no, unresolved |
| Size, tabular | +0.65 [−0.25, 1.38] | −0.46 [−0.79, −0.07] | +1.12 [0.17, 1.76] | 4,818 | no | no | no |
| Lesion-skin contrast, tabular | +0.52 [−0.76, 1.60] | −1.50 [−2.17, −0.92] | +2.02 [0.82, 2.93] | 4,185 | no | no | yes |
| Color variegation, image | +1.64 [0.26, 2.33] | −0.66 [−1.24, −0.42] | +2.30 [1.10, 3.06] | 4,997 | yes | no, unresolved | yes |
| Size, image | +1.56 [0.55, 2.10] | −0.32 [−0.72, −0.16] | +1.89 [0.99, 2.52] | 5,000 | yes | yes | yes |
| Lesion-skin contrast, image | +1.01 [−0.63, 1.93] | −1.07 [−1.88, −0.73] | +2.09 [0.69, 3.13] | 4,519 | no | no | yes |

*Validation resampled.* For color variegation with image features, the 0.42 percent quantile of Δ_M0 was +0.10 in one-seed refits with validation fixed (5,000 replicates) and −0.01 with all three splits resampled (1,000 replicates). In blocks of 1,000 validation-fixed replicates, it ranged from +0.01 to +0.23, so the tail is too coarse to assign the change to validation. Size with image features kept its label (+0.38 and +0.34; Supplementary Tables S22 and S24).

*Center of the refits.* With image features, the refitted M0 contrasts were centered below the point estimates, with means of +1.32 for color variegation and +1.34 for size, so the labels are sensitive to how the interval is built. Intervals reflected about the point estimate did not separate size with image features (reflected M2 interval [−0.49, +0.07]), although all 5,000 refits gave it a positive M0 and a negative M2 contrast (Supplementary Table S28).

*Definition and scale.* Color variegation kept opposite point signs under all seven definitions of the contrast in all four learner families. For size with image features, the M2 contrast was already close to zero as a pooled slope (−0.02), and the within-patient slopes were both positive (+0.66 and +0.01). With the median logit, all ten combinations of concept and family kept opposite signs. With the mean predicted probability, only the six primary ones did. Weighting patients equally, or leaving out any one patient, kept the sign of every primary point estimate (Supplementary Sections S4 to S6).

### B. Designed training selection can reverse learned contrasts

*Source of the training negatives.* A size-matched control gave every arm the class composition of M2, with 178 recorded positives and 320 recorded negatives. Within each of 20 replicates, the arms shared the recorded positives, the validation set and the seed, so they differed only in the source of their training negatives, drawn separately from each pool. Replacing random by biopsied training negatives changed the contrasts of color variegation and size from positive to negative in 20 of 20 replicates, the paired sign-change frequency of Section III-B. This held in both families and with random or biopsied validation negatives. The mean paired effects τ̂_pool(*v*) ranged from −1.97 to −0.68. A version in which each arm drew its own validation set gave the same signs in 20 of 20 replicates (Supplementary Tables S30 and S31). For lesion-skin contrast, the biopsied arm was also negative in every replicate, but the random arm was positive in only 12 to 20 of 20, depending on the setting.

A third arm drew manually tagged negatives without linked histopathology. Its color contrast was also negative in 20 of 20 replicates in every setting, and its size contrast in at least 15 of 20 with the shared validation set. The manipulated factor is the source of the negatives. Site, lighting, diameter and appearance change with it, so the effect is not that of any one attribute (Supplementary Table S32).

*Inclusion rule.* The second design changed the rule ρ_η of Section III-C (Fig. 2(a)). In each of 20 replicates, five doses shared one validation set, one draw of recorded positives, one seed and one uniform variable per recorded negative, so contrasts between doses are paired. The rule fixes the 320 recorded negatives only in expectation. Realized counts ranged from 282 to 360, and the effect of a rule includes that variation. Intervals are bootstrap intervals over the paired replicates and do not reflect patient sampling.

At the neutral rule η = 0, the mean contrast of every selected concept was positive. Moving to η = 1, with 320 expected negatives in both, had a mean effect of −2.64 to −1.41 with tabular and −1.67 to −0.88 with image features, and every upper 95 percent endpoint was at most −0.78. In five of the six settings the paired contrast went from positive to negative in 20 of 20 replicates. For lesion-skin contrast with image features it did so in 16 of 20. In the other four it was already negative at η = 0. Between η = −1 and η = 1, every setting changed sign in 20 of 20 replicates (Supplementary Tables S35 and S37). A rule also moved concepts it did not select on. Selecting on color variegation moved the size contrast about as much as selecting on size did (Supplementary Table S36). A reversed contrast therefore does not show that selection acted on its concept.

*Strength of the rule.* The ratio of mean inclusion probability between the upper and lower tertiles puts these rules beside *B*_V among training recorded negatives. For color variegation, *B*_V was 4.77, between the ratios of 3.07 at η = 0.5 and 11.56 at η = 1. For size, *B*_V was 3.37, below the ratio of 5.54 at η = 0.5, where the mean contrast was still positive. Selecting on size alone reversed the mean contrast only at η = 1, where the ratio was 334. No dose was matched to *B*_V, a marginal ratio, and verification in the release also varies with other features, so these comparisons concern the tested rules only. With 3,000 expected recorded negatives, color variegation with image features changed sign between the extreme doses in only 8 of 20 replicates, in a setting that also used more validation negatives and larger batches (Supplementary Tables S35, S37 and S42).

### C. The offset as a benchmark for observed and designed gaps

*Observed gap.* For the M0–M2 comparison, the predicted gap Ĝ_k is *G*_k with ĝ in place of *g*, where ĝ is a Platt-calibrated perceptron for *S* among recorded negatives. We compare it with the gap between the Platt-calibrated learners on the test population (Fig. 2(b)). Ĝ_k and the count benchmark log *B*_V each had the observed sign in at least 199 of 200 joint resamples for every concept and family, so the offset adds no sign information here. The mean absolute error over the five concepts was 0.21 for Ĝ_k and 0.55 for the count benchmark with image features, and 0.51 and 0.44 with tabular ones (Supplementary Tables S46 and S47). These errors refer to calibrated logits and this ĝ. A gradient-boosting ĝ was compared by regression slopes only (Supplementary Table S51). With image features, calibration alone roughly halved the raw gaps of Table 1, from +2.30 to +1.17 for color variegation. Within 50 joint resamples per family, the sign of Δ̂_M0 − Ĝ_k matched that of the calibrated M2 contrast in 482 of 500 pairs of concept and replicate and missed 18 reversals. With log *B*_V in place of Ĝ_k, it matched in 496 and missed four. Neither predicted a reversal that did not occur. These within-cohort diagnostics of correlated concepts do not test the identity (Supplementary Table S49).

In Fig. 2(a), points are mean raw logit contrasts of color variegation over 20 paired replicates with 320 expected recorded negatives, and bands show 2.5 to 97.5 percentile ranges across fits. Each dashed line passes through the observed mean at η = 0 with the predicted slope of Section III-C. In Fig. 2(b), points are medians of calibrated gaps over 200 one-seed joint resamples with 95 percent quantile intervals, against the identity line.

**Fig. 2.** Controlled selection dose (a) and observed against predicted learner gap (b).

*Designed dose.* The dose experiment separates the two predictions, because its rule is known. The outcome is the mean paired effect on the raw logit, for three concepts and three pairs of doses in each family (Supplementary Table S43). Both predictions had the direction of all 18 mean effects. The offset had the smaller absolute error in eight of nine cells with image features and in four of nine with tabular ones. On calibrated logits it did so in nine and five, a scale that is unreliable for size at η = 1, where the Platt slope was negative in 29 of 40 fits (Supplementary Section S6). Much of the offset's average advantage came from one cell, size from η = 0 to η = 1. There, 213 of the 320 expected training negatives have inclusion probability one, and the image-feature offset ignores the cap (Supplementary Tables S42 and S44). Without this cell, the mean absolute error on the raw logit was 0.29 for the offset and 0.25 for the count benchmark with tabular features, and 0.29 and 0.72 with image features.

*Sign of the designed contrast.* Added to the observed mean contrast at η = 0, each prediction gave the sign of the mean contrast at the other dose in 16 of the 18 cells. In three cells, all at η = 0.5, the 95 percent interval of that mean contained zero and 10 of the 20 fits were negative, so its sign was not settled. Each prediction missed once there. In the other 15 cells each gave the sign in 14. The offset missed size at η = 1 with image features (+0.08 predicted, −0.09 observed, 20 of 20 fits negative), and the count benchmark size at η = 0.5 with tabular features (−0.65 predicted, +0.21 observed, four of 20 negative). The cells share fits and the anchor is an observed mean, so this diagnostic is within-cohort (Supplementary Table S45).

*Changed source.* For the biopsied and the tagged arm of Section IV-B, the offset uses the estimated probability that a recorded negative belongs to the pool, and the count benchmark the pool's share of the training recorded negatives in each tertile. Both had the observed sign of the raw-logit effect in every cell. The offset had no consistent advantage in magnitude. Its mean absolute error was 0.67 and 0.90 with tabular features, against 0.32 and 0.30 for the count benchmark, and 0.26 and 0.22 with image features, against 0.21 and 0.25 (Supplementary Tables S33 and S34).

*Difference between the two pipelines.* The count benchmark predicts equal effects in the two feature families, whereas the offset can predict a difference. In all nine dose cells, the mean effect was smaller in magnitude in the image pipeline, as the offsets predicted. Their difference was closer than no difference in seven cells on the raw logit and in five on calibrated logits, but not clearly for the calibrated M0–M2 gap and not when the source changed. The pipelines also differ in hidden width and output scale, so these comparisons are descriptive (Supplementary Table S48).

*Factors of the verification ratio.* *B*_V is the count version of the two stages of Section III-C: the ratio of tag rates between the tertiles times the ratio of link rates among tagged lesions. In the whole cohort, the two factors were 3.28 and 1.51 for color variegation, 2.04 and 1.77 for size, and 5.83 and 0.85 for lesion-skin contrast, so the tag ratio was the larger one (Supplementary Table S53). The same steps act on the recorded label. Its log odds ratio between the outer tertiles of color variegation was +0.68 among all lesions, −0.51 among tagged lesions and −0.93 among lesions with linked histopathology. The values were +0.68, −0.03 and −0.60 for size, whose interval among tagged lesions contained zero, and +0.30, −1.47 and −1.30 for lesion-skin contrast (Supplementary Table S54). These are ratios and associations of the released cohort, not causal effects.

### D. Restricted populations

*Verification propensity.* M2 learns from verified lesions but is evaluated on all test lesions. We therefore kept only test lesions whose σ̂ reached the 1st, 5th or 10th percentile among verified training lesions. This changes the evaluation population and does not check the class support of Proposition 1. First, the learners were refitted with σ̂ estimated on tabular features for both families and held fixed with its cutoffs. The 95 percent intervals of the primary M2 contrasts stayed below zero. Size with image features kept intervals on opposite sides of zero at every cutoff, whereas the M0 interval of color variegation reached zero at every cutoff in both families. The M0 point estimate was negative, like that of M2, in five of the six cells of lesion-skin contrast and for color variegation with tabular features at the 5th and 10th percentiles (Supplementary Table S62). Second, with the original learners held fixed and σ̂ fitted on each learner's own input, the M0 contrast of color variegation was negative at the 5th and 10th percentiles, like that of M2 (−0.82 to −0.29, with 19 to 42 percent of the test lesions). Reweighting toward the concept composition of the full test population did not restore a positive sign, and with σ̂ fitted on the other input the contrast stayed positive (Supplementary Tables S62, S64, S65 and S67). Its sign thus depended on the cutoff, the model of σ̂ and its input.

*Tagged lesions.* On the manually tagged test lesions alone (6 percent), the tabular M0 contrasts of color variegation and lesion-skin contrast were negative, like those of M2. The fixed learners had opposite signs in 10.5 and 0 percent of test resamples with tabular features, against 100 and 50.3 percent with image features (Supplementary Table S63).

*Estimated diameter.* Below 2.5 mm, the release holds only tagged lesions. After inspection, we therefore restricted the data to the 396,496 lesions with an estimated maximum diameter of at least 2.5 mm, in two steps. All five concepts kept opposite-sign point estimates in both families after each step. Restricting only the test lesions, with the original learners, moved the six primary M0 contrasts by at most 0.08 and the M2 contrasts by at most 0.05. Restricting training and validation as well and refitting, with cut points and settings unchanged, raised the M0 contrasts by 0.45 to 1.65 and moved the M2 contrasts by at most 0.22 on the same test lesions (unrounded differences). With all three splits resampled, four of six primary comparisons met the resolved quantile-separation criterion in the restricted cohort, against one in the full release (Table 1, Supplementary Tables S25 and S56).

The second step changes training and validation together, so it does not show which lesions produced the full-release reversal. It left M2 506 verified lesions, with only 14 recorded negatives in the lower tertile of color variegation and 17 in that of size (Supplementary Table S57).

*Sites.* Leaving out one acquisition site at a time and retraining kept the signs of both color variegation contrasts in both families. For lesion-skin contrast with image features, the M0 contrast was −0.08 without Site 2 or Site 6 (Supplementary Table S60).

### E. A descriptive example of attenuation on PAD-UFES-20

On PAD-UFES-20 every recorded malignancy was biopsied, so *A* = 1 for *D*_rec and Lemma 1 reduces to log OR_{D|S} = θ − log *B*. At the point estimates, verification attenuated ten of eleven association features, amplified one with δ close to zero, and reversed none. A learner trained on all images had a larger contrast than one trained on biopsied images for all six symptoms and for image color variegation, +2.06 [1.47, 2.84] against +0.70 [0.22, 1.23]. The cohorts differ in modality, population and workflow, so this example validates neither the mechanism on ISIC-2024 nor any statement about latent disease (Supplementary Section S6, Fig. S4).

### F. Learner-scale disease target: an assumption-indexed sensitivity analysis

We report the estimated lower endpoint ψ̂_L^ε of Section III-E for color variegation, the worked example, with the Platt-calibrated M0 [38] as the estimate of *q*. Without a floor, the plug-in set was [−18.1, 16.9] for the tabular-input target and [−15.5, 15.3] for the image-feature one. The bound *q̂* + 1 − σ̂ was at least 0.99 for 98.6 and 98.7 percent of lower-tertile test lesions, with σ̂ fitted on each input. All 18 fitted specifications gave a set that included zero (Supplementary Table S71). This is a plug-in result. It does not show that the oracle set contains zero. With a floor, the plug-in tipping floor *ŝ*∗ was 0.38 for the tabular-input target and 0.49 for the image-feature target (Table 2). For both inputs, the stability threshold *ŝ*₉₅ was 0.82, with all three splits resampled. No simulation evaluated this threshold, and it guarantees nothing about the endpoint under the true *q* and σ. The records offer no benchmark for a floor on the probability that a malignant lesion with a given input is both tagged and linked. On the propensity-restricted lesions of Section IV-D, the point floor for color variegation rose to 0.71 or more with image features, and no floor up to one sufficed with tabular features at the 5th and 10th percentiles (Supplementary Table S23).

In Table 2, each row estimates a lower endpoint for the clipped target ψ_k^ε of its input, under an assumed floor on malignant verification. Tabular rows use the set of Proposition 2, with σ̂ held fixed, and image rows the outer set. Isotonic *q̂* is bounded below at *q*_min = 10⁻⁶ before it is divided by the floor, a bound of the estimator that is separate from ε. With 10⁻⁷ or 10⁻⁵, the tabular point floor was 0.20 or 0.40. With image features, gradient boosting used 64 principal components (PCA-64). Δ̂_q is the difference in mean clipped logit *q̂* between the outer tertiles. *ŝ*∗ comes from the three original fits, and *ŝ*₉₅ from 1,000 one-seed replicates that resample all three splits, with its Monte Carlo range ("none": no such floor up to one; Supplementary Section S6). The next column counts these replicates with ψ̂_L^ε > 0 and Δ̂_M2 < 0 together at a fixed floor of 0.8. It is not a probability that a disease-relative reversal holds.

The point floor moved with the estimate of *q*, for the same target. On the same fit and input, isotonic [39] in place of Platt calibration moved it from 0.38 to 0.28 with tabular and from 0.49 to 0.58 with image features. Gradient boosting [40] gave 0.75 and 0.87. With image features it changes the model, the calibration and the input information together, and it estimates *q* only if the risk depends on the image features through the 64 components. The floor lies close to exp(−Δ̂_q), and the means of logit *q̂* behind Δ̂_q are decided where the data hold few events (Supplementary Table S76). Calibration approximately matches a sum of *q*, not a mean of logit *q*, which is steep near zero, so better calibration alone cannot settle the sign of the endpoint. Δ̂_q was positive in every row. Because *p* = *q* satisfies every floor (Section III-E), these estimates could support a positive disease contrast, with which M0 would agree and M2 disagree, but never a negative one.

**TABLE 2. Plug-in tipping floors of the estimated lower endpoint for color variegation, under three estimates of *q*.**

| Features | Estimate of *q* | Δ̂_q | exp(−Δ̂_q) | Plug-in tipping floor *ŝ*∗ | Stability threshold *ŝ*₉₅ [Monte Carlo range] | Refits with ψ̂_L^ε > 0 and Δ̂_M2 < 0 at floor 0.8 | Test log-loss |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |
| tabular | perceptron, Platt | 0.98 | 0.377 | 0.38 | 0.82 [0.80, 0.85] | 940 of 1,000 | 0.0058 |
| tabular | perceptron, isotonic, *q̂* ≥ 10⁻⁶ | 1.29 | 0.274 | 0.28 | 0.80 [0.76, 0.82] | 956 of 1,000 | 0.0060 |
| tabular | gradient boosting, Platt | 0.30 | 0.739 | 0.75 | 0.97 [0.96, 0.97] | 174 of 1,000 | 0.0074 |
| image | perceptron, Platt | 0.73 | 0.481 | 0.49 | 0.82 [0.81, 0.86] | 931 of 1,000 | 0.0071 |
| image | perceptron, isotonic, *q̂* ≥ 10⁻⁶ | 0.56 | 0.571 | 0.58 | 0.85 [0.84, 0.87] | 881 of 1,000 | 0.0071 |
| image | gradient boosting, Platt, PCA-64 | 0.15 | 0.860 | 0.87 | 1.00 [1.00, none] | 14 of 1,000 | 0.0075 |

The floor also belongs to one population. Among lesions of at least 2.5 mm, with *q̂* refitted and the bound min{*q̂*/*s*_min, 1} for both inputs, *ŝ*∗ and *ŝ*₉₅ were 0.10 and 0.25 for the tabular-input target and 0.41 and 0.58 for the image-feature one, lower than in Table 2. The changed bound does not explain this (Supplementary Section S6). The source law, the evaluation lesions and the fitted risk change together, so no one of them explains the difference.

In semi-synthetic designs on the ISIC-2024 inputs, two-branch plug-in sets at the true floor contained the clipped target in 82, 86 and 71 of 96 cases for targets near +0.6, zero and −0.3. For the last two, 10 and 11 of 96 sets excluded zero although every oracle set contained it. These rates are not coverage of a confidence procedure, and the designs do not test the thresholds or counts of Table 2. With an overstated floor, even the oracle set excluded zero on the wrong side in 20 percent of the adversarial cases of a separate simulation (Supplementary Section S2).

*Marginal association.* A separate sensitivity analysis uses cohort counts, without a learner. Because RR_Y = RR_D·*A* and *A* ≤ 1/π₀¹, RR_D > 1 whenever the verified share π₀¹ of the malignant lesions of the lower tertile exceeds 1/RR_Y. For color variegation, 1/RR_Y was about 0.509 in the whole cohort and 0.101 among lesions of at least 2.5 mm. The log odds ratio among verified lesions was negative in both, −0.93 [−1.26, −0.57] and −0.79 [−1.47, −0.11]. A share above these values thus means a marginal association reversal at the point estimates. Under patient-cluster resampling, both signs held together in 95 percent of resamples from a share of 0.65 and 0.20, values that carry no coverage. The share is an average, a weaker condition than the pointwise floor, and the sign of RR_D − 1 fixes neither the sign of ψ_k nor which learner disagrees with disease. The analysis also depended on how acquisition sites were combined (Supplementary Section S7).

## V. Discussion

**What the evidence supports.** At matched size, class composition and validation, biopsied training negatives reversed color variegation and size. At a fixed expected number of negatives, an inclusion rule moved each selected contrast in the predicted direction. Because tagged negatives without linked histopathology also reversed color variegation, that reversal cannot be assigned to histopathology alone. The offset is the exact shift for Bayes-optimal learners on their own input. For trained networks, the count benchmark gave the direction of each shift as often. It gave the sign of a contrast at least as often: in 16 of 18 designed cells for both, and in 496 against 482 of 500 cases for the observed M2 contrast. Any gain from the offset was therefore in magnitude, and it depended on the design, the input and the output scale. The approximate offset also predicted the smaller dose effects of the image pipeline, clearly so on the raw logit only and not when the source changed.

**How far the observed reversal holds.** The M0–M2 comparison is not randomized. Size with image features is the firmest case. Its signs separated in all three percentile analyses of Table 1 and on the propensity-restricted test subsets with σ̂ held fixed. Yet its M2 contrast was near zero as a slope, and its reflected M2 interval included zero. Color variegation depends on the resampling protocol and on the test lesions (Sections IV-A and IV-D). By design, biopsied negatives reversed size, but selection on size alone did so on average only at an extreme dose.

**What the evidence does not support.** We do not claim that verification always reverses learned relationships, that clinical verification caused the M0–M2 reversal, or that a reversed contrast identifies the concept on which selection acted. We also do not claim a disease-relative reversal on the learner scale. A floor above the oracle tipping floor *s*∗ would give a positive disease contrast. This cohort cannot check a floor, and the values of Table 2 are plug-in estimates that need not bound *s*∗. Nor do we locate the reversal in the representation: head-swap diagnostics on the fine-tuned networks were inconclusive (Supplementary Section S5).

**Threats to validity.** All probabilities refer to the released cohort, whose patients, lesions and captures were selected by tags, size and links to pathology [1]. Most analyses beyond the six comparisons were added after a first inspection (Section III-G). The disease analyses assume that linked histopathology records the class at the imaging visit and count the 114 indeterminate results as non-malignant. The thresholds of Table 2 were not evaluated under another coding. The concepts are photographic measurements, and color depends on lighting. White light was concentrated at one site (Supplementary Section S6). The primary labels describe sign stability under resampling within one split with 209 test patients, not coverage for new patients or sites. In the control for the source of negatives, every biopsied arm draws 320 of the same 400 lesions, from 284 patients, so its counts of 20 in 20 describe stability under redraws from fixed pools, not under a new sample of patients. The evidence on learner reversal comes from one cohort.

**Implications.** Concept-level readings of a classifier trained on biopsied lesions should not be read as statements about disease. Nor should those of one trained on all lesions. For Bayes-optimal learners, the first equals the disease contrast if verification is independent of disease given the input, and the second if every malignant lesion is verified (Section III-E). The records can check neither assumption. Data sets should report how each lesion was tagged, verified and released, and keep the recorded negatives with an indicator of linked histopathology, which the offset needs. Recording the clinical reasons for biopsy could support point identification of disease risk, given exchangeability, positivity and correct measurement.

## VI. Conclusion

On the released ISIC-2024 test lesions, perceptrons trained on all and on verified lesions gave opposite-sign point estimates for all five concepts on the logit scale, in both frozen-feature families. With validation fixed, two of the six primary comparisons were quantile-separated with a resolved label, color variegation and size with image features. The gap between the two contrasts was more stable than their signs: its interval excluded zero for all five concepts, also where most refits gave both learners the same sign. The result depends on the evaluation lesions. On the tagged test lesions alone, the tabular learners no longer had opposite signs for color variegation and lesion-skin contrast.

Within this cohort, changing only the source or the inclusion rule of training negatives reversed some learned contrasts by design. For the selected concept, the training-selection offset and the count benchmark both gave the direction of every mean dose effect. For the sign of a contrast, the count benchmark did at least as well. In magnitude, the offset was the closer one with image features, for the calibrated M0–M2 gap with a perceptron model of verification and for the raw-logit dose effects. It had no consistent advantage with tabular features or when the source changed.

The released records did not establish a learner-scale reversal relative to latent disease, the reference class of the data set's binary rule. If the Bayes-optimal learners reverse, the records alone allow both signs of the disease contrast. Across the fitted specifications, the plug-in sets without a floor on malignant verification included zero. Under an assumed floor, which the records cannot check, the plug-in lower endpoint was sensitive to the floor, the population and the estimate of recorded-label risk where events are few. It therefore remains open which learner agrees with disease.

## Statements

**Data availability.** Both data sets are public. ISIC-2024 is distributed through the ISIC Archive [1] and PAD-UFES-20 through Mendeley Data [41]. No new patient data were collected.

**Code availability.** The scripts that produce every number, table and figure are available at https://github.com/dqtoan87/CausalReversal, with the symbolic checks, the unit tests and the analysis lock. The version reported here is release v1.44-submission, https://github.com/dqtoan87/CausalReversal/tree/v1.44-submission. Supplementary Section S8 maps each result to its script.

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

[22] Bekker, J., Robberechts, P., & Davis, J. (2020). Beyond the selected completely at random assumption for learning from positive and unlabeled data. In *Machine Learning and Knowledge Discovery in Databases: ECML PKDD 2019*, LNCS 11907 (pp. 71–85). Springer.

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

[38] Platt, J. C. (2000). Probabilities for SV machines. In A. J. Smola, P. Bartlett, B. Schölkopf, & D. Schuurmans (Eds.), *Advances in Large-Margin Classifiers* (pp. 61–74). MIT Press.

[39] Zadrozny, B., & Elkan, C. (2002). Transforming classifier scores into accurate multiclass probability estimates. In *Proceedings of the 8th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 694–699).

[40] Friedman, J. H. (2001). Greedy function approximation: A gradient boosting machine. *The Annals of Statistics*, *29*(5), 1189–1232.

[41] Pacheco, A. G. C., Lima, G. R., Salomão, A. S., Krohling, B., Biral, I. P., de Angelo, G. G., … & de Barros, L. F. S. (2020). PAD-UFES-20: A skin lesion dataset composed of patient data and clinical images collected from smartphones. *Data in Brief*, *32*, 106221.

[42] Nachbar, F., Stolz, W., Merkle, T., Cognetta, A. B., Vogt, T., Landthaler, M., … & Plewig, G. (1994). The ABCD rule of dermatoscopy: High prospective value in the diagnosis of doubtful melanocytic skin lesions. *Journal of the American Academy of Dermatology*, *30*(4), 551–559.

[43] He, K., Zhang, X., Ren, S., & Sun, J. (2016). Deep residual learning for image recognition. In *Proceedings of the IEEE Conference on Computer Vision and Pattern Recognition* (pp. 770–778).

[44] Efron, B., & Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*. Chapman & Hall.

