import csv
import sys
from pathlib import Path
from openpyxl import load_workbook
from peptide_metrics import calculate_metrics

GROUPS = ["AD", "MCI", "Control"]

def add_sequence(peptides, sequence, group):
    result = calculate_metrics(sequence)
    key = result["sequence"]
    if key not in peptides:
        peptides[key] = {"result": result, "groups": []}
    detected = peptides[key]["groups"]
    if group not in detected:
        detected.append(group)
    return result

def analyze_excel(path):
    peptides = {}
    excluded_count = 0
    workbook = load_workbook(path, read_only=True)
    try:
        for group in GROUPS:
            if group not in workbook.sheetnames:
                raise ValueError(f"{group} 시트가 없습니다.")
            sheet = workbook[group]
            sheet.reset_dimensions()
            rows = sheet.values
            header = next(rows, ())
            if "Annotated Sequence" not in header:
                raise ValueError(f"{group} 시트에 Annotated Sequence 열이 없습니다.")
            column = header.index("Annotated Sequence")
            shown = 0
            for row in rows:
                if not any(row):
                    continue
                raw = None
                if column < len(row):
                    raw = row[column]
                try:
                    if not isinstance(raw, str):
                        raise ValueError("서열이 비어 있거나 문자열이 아닙니다.")
                    sequence = raw.strip()
                    if "." in sequence:
                        parts = sequence.split(".")
                        if len(parts) != 3:
                            raise ValueError("서열 표기를 확인하세요.")
                        sequence = parts[1]
                    result = add_sequence(peptides, sequence, group)
                except ValueError:
                    excluded_count += 1
                    continue
                if shown < 5:
                    print(group, result["sequence"], result["length_aa"], result["hydrophobic_count"], result["max_hydrophobic_run_aa"])
                    shown += 1
    finally:
        workbook.close()
    return peptides, excluded_count

def save_results(peptides, excluded_count):
    folder = Path(__file__).resolve().parent / "results"
    folder.mkdir(exist_ok=True)
    fields = ["length_aa", "hydrophobic_count", "hydrophilic_count", "hydrophobic_percent", "hydrophilic_percent", "max_hydrophobic_run_aa"]
    with open(folder / "peptide_summary.csv", "w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sequence"] + GROUPS + ["detection_pattern"] + fields)
        for sequence in sorted(peptides):
            result = peptides[sequence]["result"]
            detected = peptides[sequence]["groups"]
            pattern = "+".join(detected)
            if detected == ["AD"]:
                pattern = "AD_only"
            elif len(detected) == 3:
                pattern = "all_three"
            row = [sequence]
            for group in GROUPS:
                row.append(int(group in detected))
            row.append(pattern)
            for field in fields:
                row.append(result[field])
            writer.writerow(row)
    print(f"고유 서열 {len(peptides)}개, 제외 행 {excluded_count}개")
    ad_only_count = 0
    control_only_count = 0
    has_group_info = False
    for peptide in peptides.values():
        groups = peptide["groups"]
        if groups:
            has_group_info = True
        if groups == ["AD"]:
            ad_only_count += 1
        elif groups == ["Control"]:
            control_only_count += 1
    if has_group_info:
        print(f"AD에서만 검출된 서열 {ad_only_count}개")
        print(f"정상군에서만 검출된 서열 {control_only_count}개")
        print(f"두 집단 비교에 사용할 서열 {ad_only_count + control_only_count}개")
    print("results 폴더에 peptide_summary.csv를 저장했습니다.")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("사용법: python3 analyze_peptides.py 입력파일.xlsx")
    path = Path(sys.argv[1])
    if path.suffix.lower() != ".xlsx":
        sys.exit("지원하는 파일 형식: .xlsx")
    peptides, excluded_count = analyze_excel(path)
    save_results(peptides, excluded_count)
