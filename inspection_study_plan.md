# Inspection study plan

1. Preserve the previous tolerance-interval manuscript and its PDF in `previous_obsolete/`. Keep its other code and outputs unchanged.
2. Define a limited-failure-population model and a simulation that compares simple customer inspection rules with a fixed allocation. State what is known, what is learned, and how imperfect inspections are represented.
3. Implement a reproducible R study, including shared learning across regions, paired policy comparisons, scenario settings, and output tables.
4. Test the posterior updates, allocation rules, observation model, and reproducibility. Run the study and report Monte Carlo uncertainty.
5. Draft the new manuscript from the generated results and compile it. Position it against existing partial-pooling and inspection-planning work.

## Initial scope

This is a simulated decision-support study, not an engine life assessment. Identical randomly occurring defect probabilities are assumed across customers; customer operating environments affect the Weibull distribution of crack onset. Inspection observes cracks imperfectly. The baseline uses independent one-time cohorts at a common age, so updating is regional and sequential but there is no repeated inspection of the same part.

The rules allocate a fixed capacity, with an explicit minimum per customer. Risk-based rules prioritize the highest estimated crack probability without customer-specific weights. Information gained from inspection outcomes is reported separately as a model-based diagnostic; it does not determine the allocation. All assumptions and parameters are illustrative; no value-of-information optimization, failure consequence, physical crack growth, or safety decision is claimed.

## Completed first study

The study uses four customers, 15 rounds, 400 paired replicates per scenario, and four scenarios. It compares equal allocation, independently estimated customer risk, and hierarchical risk. In the primary scenario the hierarchical rule detects more cracks overall and allocates fewer inspections to the lowest-risk customer than equal allocation, but has lower model-based information gain. The hierarchical and independent rules have nearly identical detection counts.

The information metric sums round-by-round realized Kullback--Leibler
divergences between posterior and pre-inspection joint parameter distributions. It is not the expected value of information for an operational decision, and values from models with different joint parameter spaces should not be compared.

## Reproduce

From the repository root, run `Rscript test_inspection_study.R` and then
`Rscript run_inspection_study.R`. The latter writes the complete replicate results, policy summaries, paired contrasts with Monte Carlo standard errors, and LaTeX table to `inspection_results/`. An alternate output directory and replicate count can be supplied as positional arguments. Use `latexmk -pdf paper.tex` to compile the manuscript; the generated table must be present first.

The study is a simulation of crack onset at a common inspection age, not a simulation of Weibull time-to-failure or a real experiment. Only the regional scale is estimated: the susceptibility fraction, Weibull shape, inspection performance, and regional prior dispersion are fixed in the analysis. The lower-detection and lower-defect scenarios intentionally violate two of these analysis assumptions.
