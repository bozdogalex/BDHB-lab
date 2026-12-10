"""Shared input validation, cohort assembly, and model evaluation."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score, roc_auc_score

DATA = Path(__file__).resolve().parent / "data"
ASSAYS = {"genotype": 4, "rna": 8, "protein": 6, "metabolite": 4}
RNA = [f"rna_{i:02d}" for i in range(1, ASSAYS["rna"] + 1)]
PROTEIN = [f"protein_{i:02d}" for i in range(1, ASSAYS["protein"] + 1)]
MODELS = {"rna_only": RNA, "protein_only": PROTEIN, "combined": RNA + PROTEIN}


@dataclass(frozen=True)
class Inputs:
    patients: pd.DataFrame
    samples: pd.DataFrame
    assays: dict[str, pd.DataFrame]


def read_table(root, name, columns, key):
    table = pd.read_csv(Path(root) / f"{name}.csv", keep_default_na=False)
    if table.empty or list(table.columns) != columns or table.duplicated(key).any():
        raise ValueError(f"{name}: expected nonempty table with columns {columns} and unique {key}")
    if table.eq("").any().any():
        raise ValueError(f"{name}: empty fields")
    return table


def load_inputs(root=DATA):
    patients = read_table(root, "patients", ["patient_id", "site"], ["patient_id"])
    splits = read_table(root, "splits", ["patient_id", "split"], ["patient_id"])
    if set(splits.patient_id) != set(patients.patient_id) or set(splits.split) != {"train", "test"}:
        raise ValueError("The fixed split must cover each patient exactly once.")
    patients = patients.merge(splits, on="patient_id", validate="one_to_one")
    samples = read_table(root, "samples", ["sample_id", "patient_id", "visit", "collection_day"], ["sample_id"])
    if set(samples.patient_id) != set(patients.patient_id):
        raise ValueError("The sample registry must cover the patient cohort.")
    if samples.duplicated(["patient_id", "visit"]).any():
        raise ValueError("Expected at most one sample per patient and visit.")
    visit_days = {"baseline": 0, "followup": 14}
    if not samples.visit.isin(visit_days).all() or not samples.visit.map(visit_days).eq(samples.collection_day).all():
        raise ValueError("Sample visit labels and collection days disagree.")
    if set(samples.loc[samples.visit.eq("baseline"), "patient_id"]) != set(patients.patient_id):
        raise ValueError("Expected a scheduled day-0 sample in the registry for each patient.")
    assays = {}
    for name, count in ASSAYS.items():
        features = [f"{name}_{index:02d}" for index in range(1, count + 1)]
        assay = read_table(root, name, ["sample_id", *features], ["sample_id"])
        if not set(assay.sample_id) <= set(samples.sample_id):
            raise ValueError(f"{name}: assay rows include unknown samples.")
        values = assay[features].to_numpy(dtype=float)
        if not np.isfinite(values).all():
            raise ValueError(f"{name}: expected finite numeric measurements within available rows.")
        if name == "genotype" and not np.isin(values, [0, 1, 2]).all():
            raise ValueError("Genotype entries must be dosages 0, 1, or 2.")
        assays[name] = assay
    return Inputs(patients, samples, assays)


def load_model_cohort(root=DATA):
    """Load the supplied day-0 RNA/protein intersection and attach patient labels."""
    data = load_inputs(root)
    aligned = read_table(root, "model_cohort", ["patient_id", *RNA, *PROTEIN], ["patient_id"])
    outcomes = read_table(root, "outcomes", ["patient_id", "endpoint_day", "response"], ["patient_id"])
    if set(outcomes.patient_id) != set(data.patients.patient_id):
        raise ValueError("Expected one recorded endpoint for each patient.")
    if not outcomes.endpoint_day.eq(56).all() or not outcomes.response.isin([0, 1]).all():
        raise ValueError("Expected a binary day-56 endpoint.")
    if not set(aligned.patient_id) <= set(data.patients.patient_id):
        raise ValueError("The model cohort contains a patient outside the study.")
    if not np.isfinite(aligned[RNA + PROTEIN].to_numpy(dtype=float)).all():
        raise ValueError("The model cohort requires both assays for every row.")
    cohort = aligned.merge(data.patients, on="patient_id", validate="one_to_one").merge(
        outcomes[["patient_id", "response"]], on="patient_id", validate="one_to_one"
    )
    if set(cohort.split) != {"train", "test"} or cohort.groupby("split").response.nunique().ne(2).any():
        raise ValueError("Both splits must contain both endpoint classes in the common cohort.")
    return cohort.sort_values("patient_id").reset_index(drop=True)


def evaluate(test, scores, method):
    if set(test.split) != {"test"} or test.patient_id.duplicated().any():
        raise ValueError("Expected unique test patients.")
    scores = np.asarray(scores)
    if scores.shape != (len(test),) or not np.isfinite(scores).all() or ((scores < 0) | (scores > 1)).any():
        raise ValueError("Expected one finite score between 0 and 1 for each test patient.")
    prediction = (scores >= 0.5).astype(int)
    result = test[["patient_id", "site", "response"]].assign(
        method=method, score=scores, predicted=prediction
    )
    metrics = {
        "method": method,
        "test_patients": len(result),
        "positive_patients": int(result.response.sum()),
        "roc_auc": roc_auc_score(result.response, result.score),
        "balanced_accuracy": balanced_accuracy_score(result.response, result.predicted),
    }
    return result, metrics


def write_results(results, out):
    out.mkdir(parents=True, exist_ok=True)
    predictions, metrics = zip(*results)
    predictions = pd.concat(predictions, ignore_index=True)
    metrics = pd.DataFrame(metrics)
    predictions.to_csv(out / "predictions.csv", index=False)
    metrics.to_csv(out / "metrics.csv", index=False)
    print(metrics.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    return predictions, metrics
