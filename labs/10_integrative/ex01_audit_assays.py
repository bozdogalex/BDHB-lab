"""Student skeleton for a baseline availability audit across assays and sites."""
import argparse
from pathlib import Path

from integrative import DATA, load_inputs


def align_to_baseline(assay, samples):
    """Return one row per patient with an observed day-0 record for this assay."""
    # TODO 1: use the registry to join on sample_id, select baseline records,
    # and keep patient_id, sample_id, and the original assay columns.
    # One patient may have a follow-up record and no baseline assay.
    raise NotImplementedError("TODO 1: align the assay with the day-0 sample")


def build_availability(patients, aligned):
    """Keep every registered patient and add Boolean availability flags."""
    # TODO 2: keep patient_id, site, split, and one Boolean {assay}_present
    # column for each assay in the aligned dict. Also create rna_protein,
    # which is true for patients with both baseline RNA and baseline protein.
    raise NotImplementedError("TODO 2: build a patient-level availability table")


def summarize_sites(availability):
    """Return one row per site with cohort size and assay availability counts."""
    # TODO 3: report site, patients, genotype_present, rna_present,
    # protein_present, metabolite_present, rna_protein, and rna_protein_fraction.
    # The fraction denominator is everyone in that site before assay filtering.
    raise NotImplementedError("TODO 3: quantify the change in cohort coverage by site")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=Path("outputs/integrative/ex01"))
    parser.add_argument("--check-input", action="store_true")
    args = parser.parse_args()
    data = load_inputs(args.data)
    if args.check_input:
        print(f"{len(data.patients)} patients, {len(data.samples)} samples, {data.patients.site.nunique()} sites.")
        for layer, assay in data.assays.items():
            print(f"{layer}: {len(assay)} assay records before visit filtering")
        return
    aligned = {name: align_to_baseline(table, data.samples) for name, table in data.assays.items()}
    availability = build_availability(data.patients, aligned)
    summary = summarize_sites(availability)
    args.out.mkdir(parents=True, exist_ok=True)
    availability.to_csv(args.out / "availability.csv", index=False)
    summary.to_csv(args.out / "site_coverage.csv", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
