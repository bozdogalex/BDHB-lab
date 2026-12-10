"""Evaluate the lecture's frozen predictions on the same held-out patients."""
import argparse
from pathlib import Path

from integrative import DATA, MODELS, evaluate, load_model_cohort, read_table, write_results
from tracking import log_comparison


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=Path("outputs/integrative/demo02"))
    parser.add_argument("--tracking-dir", type=Path, default=Path("mlruns"))
    args = parser.parse_args()
    cohort = load_model_cohort(args.data)
    train = cohort.loc[cohort.split.eq("train")]
    test = cohort.loc[cohort.split.eq("test")]
    scores = read_table(args.data, "reference_scores", ["patient_id", *MODELS], ["patient_id"])
    if set(scores.patient_id) != set(test.patient_id):
        raise ValueError("Reference predictions must cover exactly the common held-out cohort.")
    test = test.merge(scores, on="patient_id", validate="one_to_one")
    results = [evaluate(test, test[method], method) for method in MODELS]
    _, metrics = write_results(results, args.out)
    log_comparison(metrics, train, test, args.out, args.tracking_dir, "demo02_frozen_scores")


if __name__ == "__main__":
    main()
