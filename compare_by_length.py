import csv
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GROUPS = ("AD_only", "Control")
MIN_PER_GROUP = 10


def summarize(path):
    by_length = {}
    with open(path, encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            group = row["detection_pattern"]
            if group not in GROUPS:
                continue
            length = int(row["length_aa"])
            if length not in by_length:
                by_length[length] = {}
            if group not in by_length[length]:
                by_length[length][group] = {"percent": [], "run": []}
            values = by_length[length][group]
            values["percent"].append(float(row["hydrophobic_percent"]))
            values["run"].append(int(row["max_hydrophobic_run_aa"]))

    rows = []
    for length in sorted(by_length):
        for group in GROUPS:
            values = by_length[length].get(group, {"percent": [], "run": []})
            count = len(values["percent"])
            percent = run = ""
            if count:
                percent = median(values["percent"])
                run = median(values["run"])
            rows.append([length, group, count, percent, run])
    return rows


def save_plot(rows, path):
    counts = {}
    for length, group, count, percent, run in rows:
        counts[length] = counts.get(length, 0) + int(count >= MIN_PER_GROUP)

    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    ticks = []
    for group, label, offset, color, marker in [
        ("AD_only", "AD only", -0.13, "#ab4d18", "^"),
        ("Control", "Control only", 0.13, "#176579", "o"),
    ]:
        positions, percents, runs = [], [], []
        for length, row_group, count, percent, run in rows:
            if row_group == group and counts[length] == len(GROUPS):
                positions.append(length + offset)
                percents.append(percent)
                runs.append(run)
                if group == "AD_only":
                    ticks.append(length)
        axes[0].scatter(positions, percents, label=label, color=color, marker=marker, s=60)
        axes[1].scatter(positions, runs, color=color, marker=marker, s=60)

    axes[0].set_ylabel("Median hydrophobic residues (%)")
    axes[1].set_ylabel("Median longest hydrophobic run (aa)")
    axes[1].set_xlabel("Peptide length (amino acids)")
    axes[1].set_xticks(ticks)
    axes[0].legend(frameon=False)
    for ax in axes:
        ax.set_ylim(bottom=0)
        ax.grid(axis="y", alpha=0.22)
        ax.set_axisbelow(True)
        if not ticks:
            ax.text(0.5, 0.5, "No lengths meet the sample-size threshold",
                    ha="center", transform=ax.transAxes)
    fig.suptitle("CSF peptides compared at the same sequence length", fontsize=16)
    fig.text(0.5, 0.015, f"Each point is a group median. At least {MIN_PER_GROUP} unique peptides per group at each length.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 0.96))
    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent / "results"
    rows = summarize(folder / "peptide_summary.csv")
    with open(folder / "length_matched_summary.csv", "w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["length_aa", "detection_pattern", "n_peptides",
                         "median_hydrophobic_percent", "median_max_hydrophobic_run_aa"])
        writer.writerows(rows)
    save_plot(rows, folder / "length_matched_comparison.png")
    print("저장 완료: results/length_matched_summary.csv, results/length_matched_comparison.png")
