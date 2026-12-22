"""Reproduce the descriptive comparison in the README from Table 8."""
import csv
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parent
metrics = ("haddock", "distance_A", "predicted_dG_kcal_mol")


def changes(rows):
    pairs = {}
    for row in rows:
        key = row["group"], row["form"]
        if key in pairs:
            raise ValueError(f"Duplicate row for {key}")
        pairs[key] = row
    groups = sorted({key[0] for key in pairs})
    if set(pairs) != {(g, f) for g in groups for f in ("WT", "variant")}:
        raise ValueError("Each orientation needs one WT and one variant")
    for g in groups:
        wt, variant = pairs[g, "WT"], pairs[g, "variant"]
        yield [g] + [Decimal(variant[m]) - Decimal(wt[m]) for m in metrics]


if __name__ == "__main__":
    with (ROOT / "models.csv").open(newline="") as source:
        results = list(changes(csv.DictReader(source)))
    with (ROOT / "changes.csv").open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["group"] + ["delta_" + m for m in metrics])
        writer.writerows(results)
    for group, score, gap, energy in results:
        print(f"| {group} | {score:+.1f} | {gap:+.3f} | {energy:+.1f} |")
