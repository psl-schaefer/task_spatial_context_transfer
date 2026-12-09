# 03 — Literature review: negative controls and metric calibration

## How to read this document

**Verification level matters here, so it is stated for every source.**

- The papers were read on 2026-12-09 through a web-fetch tool that returns a model-written extract
  of each page, not the raw text. Bibliographic data, DOIs and the general content were checked
  against the primary page, but **formulas and short quotations must be re-checked against the PDF
  before they are quoted in a manuscript.**
- "Full text" means main text and Methods were visible; "abstract only" means exactly that.
- Three items were verified directly by us from local files or the GitHub API and are marked **[local]**.
- Statements labelled *Assessment* are our interpretation, not something the source says.
- Nothing here establishes that an idea is new. "We did not find" means only that.

## 1. Identifier check

| Identifier we were given | What it resolves to | Status |
|---|---|---|
| 10.1038/s41587-026-03307-w | Miller et al., "Deep learning perturbation models can outperform baselines on calibrated metrics" | as expected |
| 10.1038/s41587-025-02777-8 | Systema | as expected |
| arXiv:2606.08493 | Cellina ("Querying Counterfactuals on Tissue Graphs with Supervised Disentanglement") | as expected |
| PMC12822716 | SpatialProp (bioRxiv preprint) | as expected |
| zitniklab CONCERT page | CONCERT project page | as expected, but its title and author list differ from the PMC preprint (below) |
| 10.1101/2025.04.06.647437 | **Steamboat** (Liang, Tang, Wang, Ma) | **not Nicol et al.** — see the note below **[local]** |
| 10.1038/s41592-023-02144-y | scPerturb | as expected |

**Citation error in our repository [local].** `src/metrics/pearson_delta/config.vsh.yaml` cites
`10.1101/2025.04.06.647437` for the split-control Pearson delta. Our own
`docs/task_specification/references.bib` assigns that DOI to Steamboat, and gives
`10.64898/2026.05.07.723486` for Nicol, Shivakumar and Irizarry. The metric config should cite the latter.

## 2. Sources

### 2.1 Miller et al. 2026 — calibrated metrics (closest precedent for two-anchor calibration)

- **Reference.** Miller HE, Mejia GM, Leblanc FJA, Swain B, Wang B, Camillo LPdL. *Deep learning
  perturbation models can outperform baselines on calibrated metrics.* Nature Biotechnology, Brief
  Communication, published 1 Oct 2026. DOI 10.1038/s41587-026-03307-w. Full text and Methods read;
  Extended Data legends only partly.
- **Problem.** Whether standard metrics (MSE, Pearson delta) can separate informative from
  uninformative predictors at all.
- **Negative control.** The "mean baseline": mean of per-perturbation means over training perturbations.
- **Positive control.** First a *technical duplicate* (cells of a perturbation split at random, one
  part predicts the other); then replaced by an *interpolated duplicate* that blends the technical
  duplicate with the mean baseline gene by gene, weighted by differential-expression evidence.
- **Calibration.** Dynamic Range Fraction, `DRF = [m(positive) − m(negative)] / [m(truth) − m(negative) + ε]`.
  It rates the *metric* (how much of its range separates the two controls), not the models.
  Models are reported as raw values and paired differences from the mean baseline with bootstrap
  intervals.
- **Relevant finding.** In one large dataset the plain technical duplicate scored *worse* than the
  mean baseline on MSE for most perturbations; the authors attribute this to weak effects and the
  lower power of a half sample.
- **Pearson delta.** Undefined when the predictor equals the reference mean; they substitute another
  negative control for that metric.
- **Worse-than-baseline models.** Not formalised; negative DRF is not discussed.
- **Limitations stated.** Unseen-context tasks not evaluated; DRF is not tied to one pair of controls.
- *Assessment.* The nearest published analogue of our `no_change` / `technical_duplicate` bracket,
  in dissociated perturbation data. Their experience is a warning that a half-split duplicate can be
  a weak ceiling when the true effect is small. Our two CI queries do not show this
  (`technical_duplicate` is far better than `no_change` in both), but full-data queries with weak
  context effects could.

### 2.2 Mejia et al. 2025 — origin of the technical duplicate

- **Reference.** Mejia GM, …, Camillo LPdL. *Diversity by Design: Addressing Mode Collapse Improves
  scRNA-seq Perturbation Modeling on Well-Calibrated Metrics.* arXiv:2506.22641v1 (27 Jun 2025). arXiv HTML read.
- **Controls.** Control mean and all-perturbed mean as negative baselines; technical duplicate as upper bound.
- **Calibration.** No rescaling. A weighted R²-type score is constructed so that constant mean
  predictions score at or below 0, so that a positive score indicates learning.
- *Assessment.* Same philosophy as keeping `no_change` at 0: the zero has a meaning.

### 2.3 Systema

- **Reference.** Viñas Torné R, …, Brbić M. Nature Biotechnology 44, 1050–1059 (2026), online 25 Aug 2025.
  DOI 10.1038/s41587-025-02777-8. Full text read.
- **Problem.** Deltas measured against controls are dominated by "systematic variation" shared by all perturbations.
- **Baselines.** Perturbed mean; matching mean. No positive control.
- **Fix.** Measure deltas against the centroid of training perturbations; add a centroid-accuracy score.
- **Limitation stated.** Pearson delta is undefined when a centroid coincides with the reference and unstable for weak shifts.
- *Assessment.* The spatial analogue of "systematic variation" is the context shift shared by all
  cell types. Our `ct_mean_shift` method *is* that shared shift, and it is the best CPU method on
  the astrocyte query — worth keeping in mind when interpreting Pearson delta.

### 2.4 Nicol, Shivakumar, Irizarry 2026 — shared-reference inflation of Pearson delta

- **Reference.** *Spurious correlation inflates performance in single-cell perturbation prediction.*
  bioRxiv, 12 May 2026. DOI 10.64898/2026.05.07.723486 (PMC13192888). Full text read via Europe PMC.
- **Argument.** Using the same estimated control mean in the observed and the predicted delta
  induces positive correlation. **Fix:** independent control halves for the two deltas.
- **Null baseline.** One control half used as the prediction: high under the shared metric, near
  zero under the split metric.
- **Not covered.** No positive control or noise ceiling.
- *Assessment.* Directly implemented by our `pearson_delta` (disjoint source halves S1 and S2).

### 2.5 Ahlmann-Eltze, Huber, Anders 2025

- **Reference.** *Deep-learning-based gene perturbation effect prediction does not yet outperform
  simple linear baselines.* Nature Methods 22, 1657–1661 (2025). DOI 10.1038/s41592-025-02772-6. Full text read.
- **Baselines.** "No change" (predict control expression), "additive", "mean", a ridge linear model.
- **Metrics.** L2 distance on the top 1,000 expressed genes; Pearson delta; interaction recovery.
- **Normalisation.** Error ratio to the mean baseline, single perturbations only. No positive control.
- **Worse-than-baseline models.** Reported as a finding of the paper.
- *Assessment.* Establishes "no change" as a standard comparator, reported as a comparator rather
  than as the bottom of a scale.

### 2.6 Kernfeld et al. 2025

- **Reference.** Kernfeld E, Yang Y, Weinstock JS, Battle A, Cahan P. *A comparison of computational
  methods for expression forecasting.* Genome Biology 26, 388 (2025). DOI 10.1186/s13059-025-03840-y.
- **Baselines.** Training mean and median.
- **Normalisation.** Percent change over the mean baseline, capped at ±100%, signed so that positive
  means improvement. Negative values are shown.
- *Assessment.* A precedent for signed, baseline-relative reporting with a symmetric cap.

### 2.7 Cellina — the same setting as our task

- **Reference.** Moeed A, Schrod S, Rohbeck M, Bonder MJ, Lutsik P, Stegle O, Dimitrov D.
  arXiv:2606.08493 (v1 7 Jun 2026; v4 5 Nov 2026). v4 HTML read almost completely.
- **Setting.** Leave-one-cell-type-out transfer from a source to a target domain, scored against an
  observed target *population*, not the same cells.
- **Baselines.** Mean shift, scGen, CPA, CONCERT, MintFlow, SpatialProp, an ablation.
- **Not found in the paper.** An identity / no-change baseline; a noise ceiling or replicate split.
- **Random control.** In a Perturb-FISH experiment, neighbours are replaced by random profiles:
  Pearson drops sharply while the energy distance barely moves.
- **Trivial baseline wins.** Mean shift has the best energy distance in that experiment; SpatialProp
  is worse than mean shift on several metrics.
- *Assessment.* Two points matter for us. (i) The closest published setting reports raw metrics
  without either of our two anchors, so our bracket is an addition rather than a replication.
  (ii) Their random-neighbour control shows that energy distance can be insensitive to a
  manipulation that Pearson detects — consistent with our pilot in `06_RESULTS_AND_FINDINGS.md` §7.

### 2.8 SpatialProp

- **Reference.** Sun ED, Buendia A, Brunet A, Zou J. bioRxiv, 2 Dec 2025. DOI 10.64898/2025.11.30.691355.
  Main text read via Europe PMC; supplement not seen.
- **Baselines.** Global training mean; k-hop neighbourhood mean.
- **Control logic.** A *directional* negative control: forward minus reverse correlation over curated
  sender–receiver interactions.
- **Not found.** No-change control, permutation control, ceiling.

### 2.9 CONCERT

- **Reference.** bioRxiv DOI 10.1101/2025.11.08.686890. The project page and the PMC preprint (v2,
  PMC12642540) differ in title, author list, datasets and metrics; treat them as two versions.
- **Project page.** Reports that a control predicting no change has a lower RMSE than six of seven
  published models in cross-slide prediction, with CONCERT below it. A target-mean baseline is also
  reported. No ceiling.
- *Assessment.* An independent example of published methods scoring below a no-change control,
  presented as a result and not rescaled away.

### 2.10 OpenProblems

- **Documentation** (openproblems.bio/documentation: add-a-control, glossary, task structure). A
  positive control "uses the solution directly to produce a near-perfect score"; a negative control
  "produces a random or trivially simple output"; new methods should outperform negative controls
  and underperform positive controls; a score outside the control range "indicates a problem with
  either the method or the metric". The docs give no scaling formula and do not mention clipping.
- **Code [local].** See `02_CALIBRATION_INVESTIGATION.md`: min–max over the control pool, unclipped
  per metric, clipped to [0, 1] in the leaderboard mean; QC thresholds `pct_outside <= 0.1`,
  per-method `worst_score < -1`, `best_score > 2`.
- **Related upstream issue [local].** [openproblems-bio/openproblems#956](https://github.com/openproblems-bio/openproblems/issues/956)
  (open): the control pool has no positive/negative polarity, so a negative control can silently
  define the top of a scale.
- **Related paper.** Zappia L, …, Theis FJ. Nature Methods 22, 834–844 (2025),
  DOI 10.1038/s41592-025-02624-3: scales metrics between baseline scores "similar to" Open Problems
  and explicitly allows values above 1 and below 0 as informative.
- **Not seen.** Luecken et al., Nature Biotechnology 43, 1035–1040 (2025) is paywalled; its scaling text was not read.

### 2.11 Skill scores (forecast verification)

- **Reference.** Murphy AH (1988). *Skill Scores Based on the Mean Square Error and Their
  Relationships to the Correlation Coefficient.* Monthly Weather Review 116(12), 2417–2424.
  DOI 10.1175/1520-0493(1988)116<2417:SSBOTM>2.0.CO;2. **Bibliographic data verified via Crossref;
  the paper's content was not accessible** (publisher returned an error).
- **Generic definition.** `SS = (score_forecast − score_reference) / (score_perfect − score_reference)`:
  1 is perfect, 0 is no better than the reference, negative is worse than the reference. Verified on
  the WWRP/WCRP forecast-verification site, not in Murphy's paper itself.
- *Assessment.* Our control-anchored score is this formula with `reference = no_change` and
  `perfect = technical_duplicate`. In that field a negative skill score is an ordinary, meaningful
  result, not an error.

### 2.12 Seen only as abstracts

scPerturb (Peidli et al., Nature Methods 21, 531–540, 2024) — bibliographic data verified, E-distance
details not; PertEval-scFM (Wenteler et al., PMLR 267, 2025); Csendes et al. (BMC Genomics 26:393, 2025);
PerturBench (Wu et al., arXiv:2408.10609); Vollenweider & Bühlmann, "Signal, Bounds, and Baselines"
(bioRxiv 10.64898/2026.04.20.719650); Schäfer, …, Saez-Rodriguez, "Towards Principled Evaluation of
Single-Cell Perturbation Prediction Models" (bioRxiv 10.64898/2026.07.23.740433). The last one is
by Philipp's group and names "score transformation" as a component of an evaluation protocol;
**ask Philipp what it already covers before claiming anything as new.**

## 3. Comparison

| Source | Negative control | Positive control / ceiling | Calibration | Models worse than the baseline |
|---|---|---|---|---|
| Miller 2026 | mean of training perturbations | interpolated duplicate | DRF for metrics; differences from baseline for models | not formalised |
| Mejia 2025 | control mean, perturbed mean | technical duplicate | R²-type score with baselines ≤ 0 | positive = learning |
| Systema | perturbed mean, matching mean | none | change of reference | reported raw |
| Nicol 2026 | held-out control half | none | split-control estimator | null goes to about 0 |
| Ahlmann-Eltze 2025 | no change, mean, additive | none | ratio to mean | reported as a finding |
| Kernfeld 2025 | training mean / median | simulation with known network | % change, capped ±100% | negative values shown |
| Cellina | mean shift; random-neighbour diagnostic | none | none | shown raw |
| SpatialProp | mean baselines; reverse direction | none | forward − reverse | n/a |
| CONCERT (page) | no change; target mean | none | none | stated as a finding |
| OpenProblems code | worst control in the pool | best control in the pool | min–max; clipped only in the leaderboard mean | flagged by QC (when QC works) |
| Zappia 2025 | baseline methods | baseline methods | min–max, unclipped | negative is meaningful |
| Skill score | reference forecast | perfect score | (S − S_ref)/(S_perf − S_ref) | negative = worse than reference |
| **This task** | `no_change` | `technical_duplicate` (split half) | same as skill score | under investigation |

## 4. What is established

1. Zero-information baselines (no change, mean) are standard, and published methods falling below
   them is repeatedly reported as a legitimate result.
2. Two-anchor calibration with a duplicate-type ceiling exists for dissociated perturbation data.
3. Signed, unclipped baseline-relative scores have precedent in benchmarking and are the norm in
   forecast verification.
4. Pearson delta is sensitive to the shared reference and to shared shifts, and is undefined for a
   predictor equal to the reference. Every paper that meets this case patches it by convention, as we do (`0.0`).

## 5. What we did not find (stated cautiously)

- A source that combines a no-change anchor and a split-half noise ceiling into one scaled score
  for *unpaired spatial* context transfer. The closest setting (Cellina) reports raw metrics.
- Gene-permuted or wrong-cell-type predictions used as *scaling anchors*. The nearest uses are
  diagnostics (Cellina's random-neighbour control, SpatialProp's reverse direction).
- An analysis of how the choice of negative reference changes aggregated rankings in a benchmark
  that clips at the floor.
- A population-level spatial benchmark that tests whether its metrics can detect misplacement of
  predictions across neighbourhoods.

These are candidate gaps, not novelty claims. Philipp's broader SCOPE study and the Schäfer et al.
preprint may already contain related, unpublished or unread analyses.

## 6. Not verified or not accessed

- Content of Murphy 1988.
- scPerturb's E-distance definition and E-test.
- Luecken et al. 2025 scaling text; whether the OpenProblems *website* clips displayed scores.
- Miller et al. Extended Data Fig. 8 rescaling formula and the value of ε.
- SpatialProp supplement; CONCERT v2 metric formulas.
- Full texts of the sources in §2.12. Search snippets attributed a duplicate-to-uninformative
  rescaling and a permutation test to two of them; treat that as unverified.
