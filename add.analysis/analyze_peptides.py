import csv
import sys
import xlrd
from pathlib import Path
from peptide_metrics import calculate_metrics

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"

def analyze_excel(path):
    wb = xlrd.open_workbook(path)
    sample_sheet = wb.sheet_by_name("Sample information")
    peptide_sheet = wb.sheet_by_name("Peptide information")
    raw_sheet = wb.sheet_by_name("Raw data")
    samples = {}
    peptides = {}

    # 1. 개인 ID와 진단군 연결
    for i in range(1, sample_sheet.nrows):
        sample_id = sample_sheet.cell_value(i, 0)
        group = str(sample_sheet.cell_value(i, 1)).strip().lower()
        if group == "ad":
            samples[sample_id] = "AD"
        elif group == "control":
            samples[sample_id] = "Control"

    # 2. 펩타이드별 소수성 지표 계산
    for i in range(1, peptide_sheet.nrows):
        peptide_id = peptide_sheet.cell_value(i, 0)
        sequence = str(peptide_sheet.cell_value(i, 5)).strip()
        if not sequence:
            continue
        valid = True
        for aa in sequence:
            if aa not in AMINO_ACIDS:
                valid = False
        if valid:
            peptides[peptide_id] = calculate_metrics(sequence)

    # 3. Raw data의 개인 ID 연결
    sample_columns = {}
    for j in range(1, raw_sheet.ncols):
        sample_id = raw_sheet.cell_value(1, j)
        if sample_id in samples:
            sample_columns[j] = sample_id
    if len(sample_columns) != len(samples) or set(sample_columns.values()) != set(samples):
        raise ValueError("시료 ID 연결을 확인하세요.")

    # 4. 펩타이드별 개인 검출 정보 저장
    folder = Path(__file__).resolve().parent / "results" / "peptide_level"
    folder.mkdir(parents=True, exist_ok=True)
    with open(folder / "peptide_summary.csv", "w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.writer(handle)
        writer.writerow(["peptide_id", "sequence", "sample_id", "group", "detected",
                         "length_aa", "hydrophobic_percent", "max_hydrophobic_run_aa"])
        for i in range(2, raw_sheet.nrows):
            peptide_id = raw_sheet.cell_value(i, 0)
            if peptide_id not in peptides:
                continue
            metrics = peptides[peptide_id]
            for j in sample_columns:
                sample_id = sample_columns[j]
                intensity = raw_sheet.cell_value(i, j)
                if not isinstance(intensity, (int, float)):
                    continue
                if intensity > 0:
                    detected = 1
                elif intensity == 0:
                    detected = 0
                else:
                    continue
                writer.writerow([peptide_id, metrics["sequence"], sample_id, samples[sample_id],
                                 detected, metrics["length_aa"], metrics["hydrophobic_percent"],
                                 metrics["max_hydrophobic_run_aa"]])
    print("분석 대상 시료:", len(samples))
    print("유효 펩타이드 ID:", len(peptides))
    print("peptide_summary.csv 생성 완료")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("사용법: python3 analyze_peptides.py 입력파일.xls")
    analyze_excel(sys.argv[1])
