import csv
import random
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from plot_peptides import read_groups


def summarize(peptides):
    percentages = []
    adjacent = 0
    for percent, run in peptides:
        percentages.append(percent)
        if run >= 2:
            adjacent += 1
    return median(percentages), 100 * adjacent / len(peptides)


def main():
    folder = Path(__file__).resolve().parent / "results"
    groups = read_groups(folder / "peptide_summary.csv")
    ad = list(zip(groups["AD_only"]["percent"], groups["AD_only"]["run"]))
    control = list(zip(groups["Control"]["percent"], groups["Control"]["run"]))
    if len(control) < len(ad):
        raise ValueError("AD 서열 수만큼 비복원 추출하려면 대조군 서열 수가 AD 이상이어야 합니다.")
    ad_percent, ad_adjacent = summarize(ad)
    rng = random.Random(42)
    percents = []
    adjacent_rates = []
    with open(folder / "resampling_1000.csv", "w", encoding="utf-8-sig", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["iteration", "n_per_group", "AD_median_percent", "Control_median_percent",
                         "AD_pct_run_ge2", "Control_pct_run_ge2"])
        for iteration in range(1, 1001):
            sample = rng.sample(control, len(ad))
            percent, adjacent = summarize(sample)
            percents.append(percent)
            adjacent_rates.append(adjacent)
            writer.writerow([iteration, len(ad), ad_percent, percent, ad_adjacent, adjacent])

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for ax, values, reference, label in [
        (axes[0], percents, ad_percent, "Median hydrophobic residues (%)"),
        (axes[1], adjacent_rates, ad_adjacent, "Peptides with a run of at least 2 (%)"),
    ]:
        ax.hist(values, bins=20, color="steelblue", label="Control subsets")
        ax.axvline(reference, color="darkorange", linewidth=2, label="Fixed AD group")
        ax.set(xlabel=label, ylabel="Number of draws")
        ax.legend()
    fig.suptitle(f"1,000 draws with {len(ad)} unique peptides per group")
    fig.tight_layout()
    fig.savefig(folder / "resampling_comparison.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
