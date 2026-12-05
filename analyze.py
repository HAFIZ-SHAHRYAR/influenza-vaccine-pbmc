"""Summarize paired changes in processed bulk PBMC expression."""
import argparse
import csv
import gzip
import math
import re
from pathlib import Path
from statistics import median

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

DAYS = range(11)
GENES = ("ISG15", "MX1", "IFIT1", "OAS1", "IFI44L")


def load_donor(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        header = next(rows, [])
        labels = [re.fullmatch(r"(?:study[ _-]*)?(?:day|d)?[ _-]*(\d+)",
                               label.strip(), re.IGNORECASE) for label in header[1:]]
        if len(header) != 12 or not all(labels):
            raise ValueError(f"{path}: expected a gene column and 11 labeled study days")
        days = [int(label[1]) for label in labels]
        if sorted(days) != list(DAYS):
            raise ValueError(f"{path}: expected days 0 through 10 exactly once")
        found = {}
        for row in rows:
            if not row or row[0].strip() not in GENES:
                continue
            gene = row[0].strip()
            if gene in found or len(row) != 12:
                raise ValueError(f"{path}: ambiguous or incomplete row for {gene}")
            values = [float(value) for value in row[1:]]
            if any(not math.isfinite(value) or value < 0 for value in values):
                raise ValueError(f"{path}: expected finite, nonnegative RPM for {gene}")
            found[gene] = dict(zip(days, values))
    missing = set(GENES) - found.keys()
    if missing:
        raise ValueError(f"{path}: missing panel genes: {', '.join(sorted(missing))}")
    return found


def demo_data():
    """Deterministic artificial trajectories for a smoke test."""
    return {
        f"demo-{index + 1}": {
            gene: {day: 2 + offset + index + (index + 1) / (1 + (day - 2) ** 2)
                   for day in DAYS}
            for offset, gene in enumerate(GENES)
        }
        for index in range(5)
    }


def write_table(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def summarize(donors, output, demo):
    output.mkdir(parents=True, exist_ok=True)
    changes = {
        donor: {gene: [math.log2(values[day] + 1) - math.log2(values[0] + 1)
                       for day in DAYS]
                for gene, values in panel.items()}
        for donor, panel in donors.items()
    }
    write_table(
        output / "donor_changes.csv",
        ["donor", "gene", "day", "delta_log2_rpm_plus_1"],
        ((donor, gene, day, panel[gene][day])
         for donor, panel in changes.items() for gene in GENES for day in DAYS),
    )
    write_table(
        output / "day1_summary.csv",
        ["gene", "n_donors", "median_delta", "min_delta", "max_delta"],
        ((gene, len(values), median(values), min(values), max(values))
         for gene in GENES
         for values in [[panel[gene][1] for panel in changes.values()]]),
    )
    fig, axes = plt.subplots(len(GENES), 1, sharex=True, figsize=(7, 9),
                             layout="constrained")
    for gene, axis in zip(GENES, axes):
        tracks = [panel[gene] for panel in changes.values()]
        axis.axhline(0, color="0.6", linewidth=0.8)
        axis.axvline(1, color="0.7", linewidth=0.8, linestyle=":")
        for track in tracks:
            axis.plot(DAYS, track, color="#93acc2", linewidth=1)
        axis.plot(DAYS, [median(day) for day in zip(*tracks)],
                  color="#164970", linewidth=2, marker=".", label="Donor median")
        axis.set_title(gene, loc="left")
    axes[0].legend(frameon=False, loc="upper right")
    axes[-1].set(xticks=list(DAYS), xlabel="Study day (day 0 is pre-vaccination)")
    fig.supylabel("Change from baseline in log₂(RPM + 1)")
    fig.suptitle("Synthetic demonstration" if demo else "PBMC expression after vaccination")
    fig.savefig(output / "donor_trajectories.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--donor-files", nargs=5, type=Path, metavar="TSV")
    source.add_argument("--demo", action="store_true")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.demo:
        donors = demo_data()
    else:
        if len({path.resolve() for path in args.donor_files}) != 5:
            parser.error("Pass five distinct donor files")
        try:
            donors = {f"donor-{index + 1}": load_donor(path)
                      for index, path in enumerate(args.donor_files)}
        except (OSError, ValueError) as error:
            parser.error(str(error))
    if args.out.exists() and (not args.out.is_dir() or any(args.out.iterdir())):
        parser.error("Choose a new or empty output directory")
    summarize(donors, args.out, args.demo)


if __name__ == "__main__":
    main()
