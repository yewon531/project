import csv
from pathlib import Path
from statistics import median

from scipy.stats import mannwhitneyu
from plot_peptides import read_groups


def main():
    folder = Path(__file__).resolve().parent / "results"
    groups = read_groups(folder / "peptide_summary.csv")
    with open(folder / "group_statistics.csv", "w", encoding="utf-8-sig", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["metric", "n_AD_only", "n_Control", "median_AD_only", "median_Control",
                         "U_AD_only", "p_two_sided"])
        for key, metric in [("percent", "hydrophobic_percent"), ("run", "max_hydrophobic_run_aa")]:
            ad = groups["AD_only"][key]
            control = groups["Control"][key]
            test = mannwhitneyu(ad, control, alternative="two-sided", method="asymptotic")
            writer.writerow([metric, len(ad), len(control), median(ad), median(control),
                             test.statistic, test.pvalue])


if __name__ == "__main__":
    main()
