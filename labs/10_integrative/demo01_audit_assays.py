"""Trace assay records through the sample registry for one fictional patient."""
import argparse
from pathlib import Path

from integrative import DATA, load_inputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--patient", default="P002")
    args = parser.parse_args()
    data = load_inputs(args.data)
    samples = data.samples.loc[data.samples.patient_id.eq(args.patient)].sort_values("collection_day")
    if samples.empty:
        parser.error(f"unknown patient {args.patient}")
    site = data.patients.set_index("patient_id").at[args.patient, "site"]
    display = samples[["sample_id", "visit", "collection_day"]].copy()
    for name, table in data.assays.items():
        display[name] = display.sample_id.isin(table.sample_id)
    print(f"{args.patient} at {site}: assay availability by sample")
    print(display.to_string(index=False))
    day_zero = display.loc[display.visit.eq("baseline")].iloc[0]
    same_day = bool(day_zero.rna and day_zero.protein)
    print(f"Eligible for the common RNA/protein cohort at day 0? {'yes' if same_day else 'no'}")
    print("A day-14 assay belongs to the follow-up visit.")


if __name__ == "__main__":
    main()
