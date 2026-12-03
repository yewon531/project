import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read_groups(path):
    groups = {
        "AD_only": {"percent": [], "run": []},
        "Control": {"percent": [], "run": []},
    }
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            group = row["detection_pattern"]
            if group not in groups:
                continue
            groups[group]["percent"].append(float(row["hydrophobic_percent"]))
            groups[group]["run"].append(int(row["max_hydrophobic_run_aa"]))

    for group in groups:
        if not groups[group]["percent"]:
            raise ValueError(f"{group}에 해당하는 서열이 없습니다.")
    return groups


def save_plots(groups, folder):
    folder.mkdir(parents=True, exist_ok=True)
    ad = groups["AD_only"]
    control = groups["Control"]
    ad_label = f"AD only (n={len(ad['percent'])})"
    control_label = f"Control only (n={len(control['percent'])})"

    # 기존 그래프 1. 소수성 비율 상자그림
    fig, ax = plt.subplots(figsize=(7.4, 5))
    ax.boxplot([ad["percent"], control["percent"]])
    ax.set_xticks([1, 2], [ad_label, control_label])
    ax.set_ylabel("Hydrophobic residues (%)")
    ax.set_title("Hydrophobic proportion by detection group")
    fig.tight_layout()
    fig.savefig(folder / "hydrophobic_percent_boxplot.png", dpi=200)
    plt.close(fig)

    # 그래프 2. 최대 연속 소수성 길이별 펩타이드 비율 막대그래프
    # 서열 수가 다르므로 각 집단 안에서 비율(%)로 변환하여 공정하게 비교한다.
    max_run = max(max(ad["run"]), max(control["run"]))
    lengths = list(range(max_run + 1))
    ad_counts = Counter(ad["run"])
    control_counts = Counter(control["run"])
    ad_pct = [100 * ad_counts[i] / len(ad["run"]) for i in lengths]
    control_pct = [100 * control_counts[i] / len(control["run"]) for i in lengths]

    fig, ax = plt.subplots(figsize=(9, 5.5))
    x = np.arange(len(lengths))
    width = 0.36
    bars1 = ax.bar(x - width/2, ad_pct, width, label=ad_label,
                   color="darkorange", edgecolor="white")
    bars2 = ax.bar(x + width/2, control_pct, width, label=control_label,
                   color="steelblue", edgecolor="white")
    ax.set_xticks(x, [str(i) for i in lengths])
    ax.set_xlabel("Longest consecutive hydrophobic run (aa)")
    ax.set_ylabel("Peptides within each group (%)")
    ax.set_title("Distribution of longest hydrophobic runs")
    ax.set_ylim(0, max(ad_pct + control_pct) * 1.19)
    ax.spines[['top','right']].set_visible(False)
    ax.yaxis.grid(True, alpha=0.17)
    ax.set_axisbelow(True)
    ax.legend(frameon=False)
    for bars in (bars1,bars2):
        for b in bars:
            if b.get_height() >= 3:
                ax.annotate(f"{b.get_height():.1f}%", (b.get_x()+b.get_width()/2, b.get_height()),
                            xytext=(0,3), textcoords="offset points", ha="center", fontsize=9)
    fig.tight_layout()
    fig.savefig(folder / "hydrophobic_run_barplot.png", dpi=220)
    plt.close(fig)

    print("AD_only 연속 길이별 개수:", sorted(ad_counts.items()))
    print("Control 연속 길이별 개수:", sorted(control_counts.items()))
    print("그래프 2개 저장 완료:", folder)


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent / "results"
    data_path = folder / "peptide_summary.csv"
    groups = read_groups(data_path)
    output_folder = folder / "ad_vs_control"
    save_plots(groups, output_folder)
