# Fictional cohort and longitudinal marker

All rows are simulated. The example uses 120 fictional patients at three sites, each with a registered baseline sample at day 0. Some also have day-14 samples. The endpoint is a fictional day-56 binary response. The exercise concerns prediction at baseline. The data support no clinical decision or estimate of treatment effect.

| File | Keys and meaning |
|---|---|
| `patients.csv` | `patient_id` identifies one of 120 patients. `site` is a recruitment site, with 40 patients per site. |
| `samples.csv` | `sample_id` identifies a registered sample from one patient and one visit. A registry entry does not guarantee that each assay was measured for that sample. |
| `splits.csv` | The fixed assignment of each patient to training or test. Before selecting complete cases, each site contributes 28 train and 12 test patients. |
| `outcomes.csv` | One `response` (0 or 1) per patient at the fixed `endpoint_day` of 56. |
| `genotype.csv` | Four genotype dosages coded 0, 1, or 2. |
| `rna.csv` | Eight simulated expression features, in arbitrary units. |
| `protein.csv` | Six simulated protein abundance features, in arbitrary units. |
| `metabolite.csv` | Four simulated metabolite abundance features, in arbitrary units. |
| `model_cohort.csv` | Prepared day-0 RNA and protein features for 93 patients with both assays. Labels and sites are in the separate source tables. |
| `reference_scores.csv` | Frozen scores for the same 27 held-out patients for the lecture's three candidate models. Exercise 2 fits its own models. |
| `twin_visits.csv` | One standalone scalar marker series with equally spaced visits. The same transition and fixed gain are used throughout. |

**Alignment.** Every assay starts with `sample_id`, and rows are shuffled. Use the registry to associate a sample with a patient and visit. The fold assignment is keyed on the patient, so measurements from one person cannot enter both sides of the comparison. Available rows have finite measurements. Missing assays are represented by absent rows. In particular P002 has one protein record, at day 14. It can't supply baseline protein.

**Simulation design.** Seed 128 controls simulated values and the fixed split. Separate latent RNA and protein signals contribute to the fictional endpoint and to subsets of their respective measured features, with independent noise and site shifts. Genotype and metabolite demonstrate separate modalities and availability patterns. Follow-up data include a simulated change related to the response. Substituting those values for baseline values would therefore introduce outcome-related information after the prediction time. Missing baseline assays are more frequent for some sites. Both the choice of features and the comparison results reflect this designed signal and missingness.

**Model cohort.** The prepared table joins RNA and protein records from the same baseline sample in the registry and keeps patients with both assays. Each candidate uses exactly that cohort and the same patient partition, with 66 train and 27 test patients. The three reference candidates use default L2-regularized logistic regression (`max_iter=1000`) with standardization fit on training patients, using scikit-learn 1.5.2. Test metrics use continuous scores for ROC AUC and the fixed 0.5 threshold for balanced accuracy. The raw synthetic tables can be rebuilt with `python tools/build_dataset.py --out regenerated`. The prepared cohort and lecture scores are bundled separately.

**Toy updates.** `twin_visits.csv` is a separate teaching series with visits every seven days. It begins at marker 10. Before each new measurement is revealed, the model uses 0.8 times its current state to forecast it. The updating version then adds 0.6 times the prediction error to the forecast to obtain its new state. The frozen version propagates its own forecast to the next visit without observation updates. Track the absolute forecast errors at visits 1–4. This illustrates one-step data assimilation on a single fictional series.
