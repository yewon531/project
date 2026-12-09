import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from openpyxl import load_workbook


def read_frequency_groups(excel_path):
    workbook = load_workbook(excel_path, read_only=True, data_only=True)
    try:
        rows = workbook["검출빈도"].values
        header = next(rows)
        sequence_col = header.index("계산용 서열")
        group_col = header.index("빈도가 높은 군")

        frequency_groups = {}
        for row in rows:
            sequence = row[sequence_col]
            if sequence:
                frequency_groups[sequence] = row[group_col]
        return frequency_groups
    finally:
        workbook.close()


def read_results(csv_path, frequency_groups):
    groups = {
        "AD": {"percent": [], "run": []},
        "Control": {"percent": [], "run": []},
    }
    ties = 0

    with open(csv_path, encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            sequence = row["sequence"]
            group = frequency_groups[sequence]
            if group == "동률":
                ties += 1
                continue
            groups[group]["percent"].append(float(row["hydrophobic_percent"]))
            groups[group]["run"].append(int(row["max_hydrophobic_run_aa"]))

    print("AD에서 더 자주 검출:", len(groups["AD"]["run"]))
    print("대조군에서 더 자주 검출:", len(groups["Control"]["run"]))
    print("동률:", ties)
    return groups


def save_plots(groups, folder):
    folder.mkdir(parents=True, exist_ok=True)
    ad = groups["AD"]
    control = groups["Control"]
    ad_label = f"More frequent in AD (n={len(ad['run'])})"
    control_label = f"More frequent in controls (n={len(control['run'])})"

    # 그림 1. 서열마다 계산한 소수성 비율을 두 군에서 비교한다.
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.boxplot([ad["percent"], control["percent"]])
    ax.set_xticks([1, 2])
    ax.set_xticklabels([ad_label, control_label])
    ax.set_ylabel("Hydrophobic residues (%)")
    ax.set_title("CSF peptide hydrophobicity (Jahn et al., 2011)")
    fig.tight_layout()
    fig.savefig(folder / "hydrophobic_percent_boxplot.png", dpi=200)
    plt.close(fig)

    # 그림 2. 최장 연속 길이를 0, 1, 2, 3 이상으로 나눈다.
    fig, ax = plt.subplots(figsize=(8, 5))
    for group, offset, label, color in [
        (ad, -0.2, ad_label, "darkorange"),
        (control, 0.2, control_label, "steelblue"),
    ]:
        counts = [0, 0, 0, 0]
        for run in group["run"]:
            counts[min(run, 3)] += 1

        positions = []
        percentages = []
        for index in range(4):
            positions.append(index + offset)
            percentages.append(100 * counts[index] / len(group["run"]))
        ax.bar(positions, percentages, width=0.4, label=label, color=color)

    ax.set_xticks([0, 1, 2, 3])
    ax.set_xticklabels(["0", "1", "2", "3+"])
    ax.set_xlabel("Longest consecutive hydrophobic run (amino acids)")
    ax.set_ylabel("Peptides within each group (%)")
    ax.set_title("Hydrophobic run lengths (Jahn et al., 2011)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(folder / "hydrophobic_run_barplot.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    project = Path(__file__).resolve().parent
    results = project / "results"
    frequency_groups = read_frequency_groups(project / "Jahn2011_CSF_input.xlsx")
    groups = read_results(results / "peptide_summary.csv", frequency_groups)
    save_plots(groups, results / "jahn2011")
