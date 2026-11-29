# Inspection study plan

1. Preserve the previous tolerance-interval manuscript and its PDF in `previous_obsolete/`. Keep its other code and outputs unchanged.
2. Define a limited-failure-population model and a simulation that compares simple customer inspection rules with a fixed allocation. State what is known, what is learned, and how imperfect inspections are represented.
3. Implement a reproducible R study, including shared learning across regions, paired policy comparisons, scenario settings, and output tables.
4. Test the posterior updates, allocation rules, observation model, and reproducibility. Run the study and report Monte Carlo uncertainty.
5. Draft the new manuscript from the generated results and compile it. Position it against existing partial-pooling and inspection-planning work.

## Initial scope

This is a simulated decision-support study, not an engine life assessment. Identical randomly occurring defect probabilities are assumed across customers; customer operating environments affect the Weibull distribution of crack onset. Inspection observes cracks imperfectly. The baseline uses independent one-time cohorts at a common age, so updating is regional and sequential but there is no repeated inspection of the same part.

The rules allocate a fixed capacity, with an explicit minimum per customer subject to availability. Model-based rules prioritize the expected number of true crack detections per inspection: estimated crack probability multiplied by the assumed customer sensitivity. Tied scores are balanced across tied customers. Information gained from inspection outcomes is reported separately as a model-based diagnostic; it does not determine the allocation. All assumptions and parameters are illustrative; no value-of-information optimization, failure consequence, physical crack growth, or safety decision is claimed.

## Study

The study uses four customers, 15 rounds, and 500 paired replicates per scenario. Baseline susceptibility is 0.02, sensitivity is 0.95, and the initial-inspection false-positive rate is 0.01. It compares equal allocation with fully pooled, independent, and hierarchical models. The fully pooled model uses one common scale with the same marginal prior as each customer scale in the independent and hierarchical models. Equal allocation uses the hierarchical model for estimation and information gain. With equal sensitivity and age, tied scores make the fully pooled allocation identical to equal allocation. An additional equal-allocation independent model isolates estimation differences on identical observations.

In each main scenario, the true customer crack-onset probabilities conditional on susceptibility are drawn from a beta distribution. Its mean and variance match the onset probabilities at age 3000 from a grid-normalized reference Weibull-scale distribution with center 2500, 3500, or 5000 and log-scale standard deviation 0.15, 0.30, or 0.45. Sampled probabilities are converted into Weibull scales for generating onset times. The analysis still uses the Weibull-scale models, not beta models. The parameter output records beta shapes and the probability that a beta draw maps outside the finite analysis scale grid.

The study also includes a shared-risk same-customer scenario, cases with true sensitivity 0.90 or susceptibility 0.03 while the analysis assumes the baseline values, and small-customer cases at all three fleet centers. In the small-customer cases, customer 1 has 12 available components per round and no history; the other customers have 60 available per round and 60 historical inspections each. The small customer either has a beta-sampled risk or an unusual Weibull scale of half the fleet center. Historical inspections initialize all models but do not count toward study detections or capacity. The historical data, study cohorts, and potential inspection results are shared across policies within each replicate.

The primary analysis fixes the assumed regional log-scale standard deviation at 0.45. Additional analyses use the beta calibration's reference standard deviation; matching that reference does not make the beta-generated data exactly distributed according to the Weibull prior. `summary.tsv` and `paired_contrasts.tsv` contain both assumptions, post-round-5 and final MSE, round-averaged pre-inspection MSE, detections, and information gain. Reported equal-allocation comparisons use the same observations for all models; adaptive policy comparisons do not.

The information metric sums round-by-round realized Kullback--Leibler
divergences between posterior and pre-inspection joint parameter distributions. It is not the expected value of information for an operational decision, and values from models with different joint parameter spaces should not be compared.

## Reproduce

From the repository root, run `Rscript test_inspection_study.R` and then
`Rscript run_inspection_study.R`. The latter writes the complete replicate results, policy summaries, paired contrasts with Monte Carlo standard errors, and LaTeX tables to `inspection_results/`. An alternate output directory and replicate count can be supplied as positional arguments. Use `latexmk -pdf paper.tex` to compile the manuscript; the generated tables must be present first.

The study is a simulation of crack onset at a common inspection age, not a simulation of Weibull time-to-failure or a real experiment. Only the regional scale is estimated: the susceptibility fraction, Weibull shape, inspection performance, and regional prior dispersion are fixed in the analysis. The lower-sensitivity and higher-susceptibility scenarios intentionally violate two of these analysis assumptions. False indications are initial-inspection outcomes; follow-up inspection, release, and associated capacity are not modeled.
