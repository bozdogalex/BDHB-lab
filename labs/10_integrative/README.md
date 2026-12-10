# Integrative Genomics and Digital Twins

**Big Data in Health & Bioinformatics · Master's practical**

[Lecture slides (PowerPoint)](../../docs/presentations/10_integrative.pptx) · [Assignment and rubric](assignment.md)

Build a valid baseline cohort from four molecular assays, then compare three models on the same held-out patients. A short final demo shows what changes when a model receives a new measurement after each forecast.

Run the following commands in this folder. In the BDHB repository, the lab folder is `labs/10_integrative/`. Use the course Codespace or a local Python 3.11+ environment with the dependencies in `requirements.txt`. The inputs are bundled and the scripts can run offline.

```bash
python demo01_audit_assays.py
python demo02_compare_models.py
python ex01_audit_assays.py --check-input
python ex02_compare_models.py --check-input
python demo03_update_twin.py
```

In a new local environment, install dependencies with `python -m pip install -r requirements.txt`.

| File | In the lab |
|---|---|
| `demo01_audit_assays.py` | Trace P002 from day 0 to day 14 and decide whether this patient has both assays at the prediction time. |
| `ex01_audit_assays.py` | Audit baseline availability for all four assays and see how a common RNA/protein cohort changes site representation. |
| `demo02_compare_models.py` | Evaluate and track the lecture's frozen reference scores on the same 27 patients. |
| `ex02_compare_models.py` | Fit fresh RNA-only, protein-only and combined models using the supplied baseline cohort. This exercise runs independently of Exercise 1. |
| `demo03_update_twin.py` | Score successive forecasts, then update the model's state after each measurement. |

Use the [assignment and rubric](assignment.md) for the assessed tasks. The [data dictionary](data/README.md) explains the cohort design, keys, features, time points, and reference scores.

After completing the TODOs, run:

```bash
python ex01_audit_assays.py
python ex02_compare_models.py
```

The audit writes `outputs/integrative/ex01/availability.csv` and `site_coverage.csv`. The model comparison writes `outputs/integrative/ex02/metrics.csv` and `predictions.csv`. Demo outputs have their own directories under `outputs/integrative/`. Use `--out` to choose another directory.

## Compare the runs in MLflow

Demo 2 and Exercise 2 create runs in **BDHB Integrative Genomics**. By default they write to `./mlruns` in the directory where you run the scripts. Use `--tracking-dir` to select an existing local run store. The printed run ID identifies the comparison.

Open the UI from the same directory:

```bash
mlflow ui --backend-store-uri ./mlruns --host 0.0.0.0 --port 5000
```

In Codespaces, open port **5000** from the **Ports** tab and keep it private. When running locally, open [localhost:5000](http://localhost:5000). Expand the `exercise02` parent run to compare `rna_only`, `protein_only`, and `combined`. Each child records its predictor list, ROC AUC, and balanced accuracy. The parent contains the fixed split manifest and the two CSV tables. Keep generated outputs and the MLflow store local.
