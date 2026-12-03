import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    folder = Path(__file__).resolve().parent / "results"
    conditions = {}
    with open(folder / "peptide_summary.csv", encoding="utf-8-sig", newline="") as source:
        for row in csv.DictReader(source):
            group = row["detection_pattern"]
            length = int(row["length_aa"])
            count = int(row["hydrophobic_count"])
            if group not in ("AD_only", "Control") or count < 2:
                continue
            groups = conditions.setdefault((length, count), {})
            totals = groups.setdefault(group, [0, 0])
            totals[0] += 1
            if int(row["max_hydrophobic_run_aa"]) >= 2:
                totals[1] += 1

    ad_rates = []
    control_rates = []
    with open(folder / "arrangement_comparison.csv", "w", encoding="utf-8-sig", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["length_aa", "hydrophobic_count", "n_AD_only", "n_Control",
                         "run_ge2_AD", "run_ge2_Control", "pct_AD", "pct_Control"])
        for length, count in sorted(conditions):
            groups = conditions[length, count]
            if len(groups) < 2:
                continue
            ad, ad_hits = groups["AD_only"]
            control, control_hits = groups["Control"]
            ad_pct = 100 * ad_hits / ad
            control_pct = 100 * control_hits / control
            writer.writerow([length, count, ad, control, ad_hits, control_hits, ad_pct, control_pct])
            ad_rates.append(ad_pct)
            control_rates.append(control_pct)

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot([0, 100], [0, 100], "--", color="gray", label="Equal percentages")
    ax.scatter(ad_rates, control_rates, alpha=0.55, color="teal")
    ax.set_aspect("equal")
    ax.set(xlim=(-5, 105), ylim=(-5, 105), xlabel="AD only (%)", ylabel="Control only (%)",
           title="Peptides with a hydrophobic run of at least 2")
    ax.legend()
    fig.text(0.5, 0.02, f"{len(ad_rates)} shared length/count conditions; points may overlap.", ha="center")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(folder / "arrangement_comparison.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
