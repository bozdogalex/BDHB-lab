# Assignment · Compare molecular assays on a common cohort

The prediction is made at baseline, using data available on day 0. Its target is a fictional binary response recorded on day 56. Complete the two student skeletons using the [bundled synthetic data](data/README.md).

## Exercise 1 · What information exists at baseline?

1. Implement `align_to_baseline`. Use the sample registry to join on `sample_id` and filter to `baseline` before using `patient_id`. Keep the original features. Assay CSVs are shuffled and include different rows. The presence of a day-14 assay leaves the same patient's day-0 assay unavailable.
2. Implement `build_availability`. Keep all 120 patients. Set one Boolean flag per assay and a separate eligibility flag for patients with both baseline RNA and baseline protein.
3. Implement `summarize_sites`. Report registered counts, baseline availability counts for all four assays and the number and fraction of complete cases by site. Use the site totals before assay filtering as denominators.

Explain why P002 is excluded and what could happen to the model's apparent performance if you substituted a later assay. Compare the change in representation at two sites after restricting the model to both assays. Describe one population for which the reported test score gives you less information.

## Exercise 2 · Does early fusion improve the comparison?

1. Implement `fit_model` and `positive_scores`. Fit `StandardScaler` followed by `LogisticRegression(max_iter=1000)` in one pipeline. Use the continuous class-1 score in the order of the test rows.
2. Implement `compare_models`. Fit one new model for each predictor list in `MODELS`. Keep the training and test patients identical across the RNA-only, protein-only, and combined models. The combined predictor list concatenates the two assays at the patient level. Site, identifiers, split, and labels stay outside the predictor list. The supplied evaluator uses ROC AUC and balanced accuracy with a fixed 0.5 threshold.
3. Inspect the `exercise02` comparison in **BDHB Integrative Genomics**. Record the parent run ID, the sample sizes, and the two scores per candidate. Check the same patient appears once per candidate in `predictions.csv`. Pick one patient whose scores lead to different class calls across methods and explain what can be inferred from that difference on these data.

Explain why comparing models on different test patients would answer a different question. Discuss one reason the combined model's observed performance on complete cases could differ when evaluated at another site.

## Optional follow-on · Where does the latest measurement enter?

Run `demo03_update_twin.py`. Use the predicted values from visits 1 and 2 to show where the first correction changes the next forecast. Then copy the data folder to a separate working directory and change the visit-2 observation from 11 to 16. Run the demo with `--data` pointed at your copy. Verify that the visit-2 forecasts are identical and that the update affects visit 3. Explain why a forecast made after ingesting the visit-2 measurement would yield an invalid error estimate for that visit.

## Submission

Submit both completed scripts and a short Markdown report with the site coverage table, model comparison, MLflow parent run ID and your interpretations. Include commands needed to reproduce the results. Keep generated predictions and the MLflow store local.

| Criterion | Points |
|---|---:|
| Baseline alignment by valid sample and visit keys | 2 |
| Availability and site coverage, including common-cohort selection | 2 |
| Interpretation of missingness and the wrong-visit example | 1 |
| Training-only preprocessing and valid scores for all three models | 2 |
| Fair comparison on identical held-out patients and supporting MLflow record | 2 |
| Interpretation of the comparison and its limits | 1 |
