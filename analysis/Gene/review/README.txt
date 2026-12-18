INDEPENDENT CRITICAL REVIEW
7 November 2026

These read-only review scripts do not alter the main manuscript or frozen results.
Use a new output directory for review diagnostics. From the reproducibility directory:

python review/independent_checks.py --analysis-dir . --output-dir /path/to/review_checks
python review/additional_diagnostics.py --analysis-dir . --output-dir /path/to/review_checks

The independent checks contain explicit assertions for all selections, contingencies,
observed statistics, empirical probabilities, BH families and GO denominators.
The diagnostics export RNA threshold sensitivity, modality counts and a chromosome
background comparison. The reported RNA and chromosome sensitivity tables can be
regenerated with sensitivity_analyses.py in the parent directory.

The additional GTEx source check used the user's original public GTEx worksheet.
That mixed source workbook is excluded from this release. Its verification summary
is retained in validation/expression_source_check.json.
