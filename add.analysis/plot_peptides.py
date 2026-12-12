import csv
from pathlib import Path
from collections import Counter
from statistics import median
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

base = Path(__file__).resolve().parent / "results"
input_file = base / "peptide_level" / "peptide_summary.csv"
folder = base / "frequency"
folder.mkdir(parents=True, exist_ok=True)
peptides = {}
samples = {"AD": set(), "Control": set()}
observed = {}

# 1. 펩타이드별 개인 검출 정보 읽기
with open(input_file, encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        seq = row["sequence"]
        group = row["group"]
        sample = row["sample_id"]
        pid = row["peptide_id"]
        samples[group].add(sample)
        observed.setdefault(pid, set()).add((group, sample))
        if seq not in peptides:
            peptides[seq] = {
                "ratio": float(row["hydrophobic_percent"]),
                "run": int(row["max_hydrophobic_run_aa"]),
                "AD": set(), "Control": set()
            }
        if row["detected"] == "1":
            peptides[seq][group].add(sample)

ad_n = len(samples["AD"])
control_n = len(samples["Control"])
if not ad_n or not control_n:
    raise ValueError("비교할 시료가 없습니다.")
for records in observed.values():
    if len(records) != ad_n + control_n:
        raise ValueError("일부 펩타이드의 측정 기록이 누락되었습니다.")

# 2. 고유 서열을 검출 비율에 따라 분류
ad_ratios = []
control_ratios = []
ad_runs = []
control_runs = []
equal_count = 0
neither_count = 0
both_count = 0

with open(folder / "frequency_summary.csv", "w", newline="", encoding="utf-8-sig") as f:
    writer = csv.writer(f)
    writer.writerow(["sequence", "AD_detected", "Control_detected", "AD_frequency",
                     "Control_frequency", "hydrophobic_percent", "max_hydrophobic_run_aa", "group"])
    for seq in peptides:
        p = peptides[seq]
        ad = len(p["AD"])
        control = len(p["Control"])
        ad_freq = ad / ad_n * 100
        control_freq = control / control_n * 100
        if ad > 0 and control > 0:
            both_count += 1
        if ad == 0 and control == 0:
            group = "Neither"
            neither_count += 1
        elif ad * control_n > control * ad_n:
            group = "AD_high"
            ad_ratios.append(p["ratio"])
            ad_runs.append(p["run"])
        elif ad * control_n < control * ad_n:
            group = "Control_high"
            control_ratios.append(p["ratio"])
            control_runs.append(p["run"])
        else:
            group = "Equal"
            equal_count += 1
        writer.writerow([seq, ad, control, ad_freq, control_freq, p["ratio"], p["run"], group])

if not ad_runs or not control_runs:
    raise ValueError("비교할 서열이 없습니다.")

# 3. 소수성 비율 박스플롯
plt.figure(figsize=(8, 6))
plt.boxplot([ad_ratios, control_ratios])
plt.xticks([1, 2], [f"AD higher (n={len(ad_ratios)})", f"Control higher (n={len(control_ratios)})"])
plt.ylabel("Hydrophobic residues (%)")
plt.title("Hydrophobicity by detection frequency")
plt.tight_layout()
plt.savefig(folder / "hydrophobic_percent_boxplot.png", dpi=300)
plt.close()

# 4. 최장 소수성 연속 길이 막대그래프
ad_counts = Counter(ad_runs)
control_counts = Counter(control_runs)
lengths = list(range(max(ad_runs + control_runs) + 1))
ad_percent = []
control_percent = []
for length in lengths:
    ad_percent.append(ad_counts[length] / len(ad_runs) * 100)
    control_percent.append(control_counts[length] / len(control_runs) * 100)

plt.figure(figsize=(9, 5))
plt.bar([x - 0.2 for x in lengths], ad_percent, width=0.4, color="orange",
        label=f"AD higher (n={len(ad_runs)})")
plt.bar([x + 0.2 for x in lengths], control_percent, width=0.4, color="steelblue",
        label=f"Control higher (n={len(control_runs)})")
plt.xticks(lengths)
plt.xlabel("Longest hydrophobic run (aa)")
plt.ylabel("Peptides within group (%)")
plt.title("Hydrophobic runs by detection frequency")
plt.legend()
plt.tight_layout()
plt.savefig(folder / "hydrophobic_run_barplot.png", dpi=300)
plt.close()

# 5. 분석 결과 확인
print("AD 시료:", ad_n, "Control 시료:", control_n)
print("고유 서열:", len(peptides), "공통 검출:", both_count)
print("AD_high:", len(ad_ratios))
print("Control_high:", len(control_ratios))
print("Equal:", equal_count)
print("Neither:", neither_count)
print("소수성 비율 중앙값:", round(median(ad_ratios), 2), round(median(control_ratios), 2))
print("최장 연속 길이 중앙값:", median(ad_runs), median(control_runs))
print("CSV 1개 및 PNG 2개 생성 완료")
