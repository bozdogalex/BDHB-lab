"""Student skeleton for RNA-only, protein-only, and early-fusion classifiers."""
import argparse
from pathlib import Path

from integrative import DATA, MODELS, evaluate, load_model_cohort, write_results


def fit_model(features, outcome):
    """Return a fitted train-only scaling and logistic-regression pipeline."""
    # TODO 1: assemble StandardScaler and LogisticRegression(max_iter=1000)
    # in the same pipeline and fit them on the supplied training rows.
    raise NotImplementedError("TODO 1: fit the model on the training patients")


def positive_scores(model, features):
    """Return one continuous score for class 1 per held-out patient."""
    # TODO 2: return positive-class predict_proba scores in input row order.
    # Thresholding is the responsibility of the evaluation helper.
    raise NotImplementedError("TODO 2: score the reserved patients")


def compare_models(train, test):
    """Return an evaluate() result for each of the three assay configurations."""
    # TODO 3: for each method and column list in MODELS, fit a fresh model
    # on train[columns] with train.response. Score test[columns] and call
    # evaluate(test, scores, method). Use identical patients for every method.
    # Link identifiers, site, split, and test outcomes stay out of scoring.
    raise NotImplementedError("TODO 3: compare the three methods on the same patients")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=Path("outputs/integrative/ex02"))
    parser.add_argument("--tracking-dir", type=Path, default=Path("mlruns"))
    parser.add_argument("--check-input", action="store_true")
    args = parser.parse_args()
    cohort = load_model_cohort(args.data)
    train = cohort.loc[cohort.split.eq("train")]
    test = cohort.loc[cohort.split.eq("test")]
    if args.check_input:
        print(f"Common day-0 cohort: {len(train)} training, {len(test)} held-out patients")
        for method, columns in MODELS.items():
            print(f"{method}: {len(columns)} predictors")
        return
    from tracking import log_comparison

    _, metrics = write_results(compare_models(train, test), args.out)
    log_comparison(metrics, train, test, args.out, args.tracking_dir, "exercise02")


if __name__ == "__main__":
    main()
