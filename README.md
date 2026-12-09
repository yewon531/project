# 뇌척수액 펩타이드의 소수성 패턴 비교

처음 실행하는 경우 [재현 방법과 결과 확인](#reproduce)을 따라간다.

## 12월 2일 · AD 단독 검출과 정상군 단독 검출 비교

이번 측정에서 AD에서만 검출된 펩타이드와 정상군에서만 검출된 펩타이드는 소수성 비율과 최장 연속 소수성 길이에서 어떤 차이를 보일까?

| 집단 | 고유 서열 수 | 소수성 비율 중앙값 | 최장 연속 길이 중앙값 | 서열 길이 중앙값 |
| --- | ---: | ---: | ---: | ---: |
| AD 단독 | 256 | 15.59% | 1 | 12 |
| 정상군 단독 | 590 | 35.71% | 2 | 14 |

고유 서열 1,650개 중 두 검출 집단에 해당하는 846개를 비교했다. 길이 10~17에서는 같은 길이끼리 비교해도 각 길이에서 정상군의 두 지표 중앙값이 모두 높았다. 길이 8과 9에서는 각각 두 집단의 중앙값이 같았다. 그래프에는 양쪽에 각각 서열이 10개 이상 있는 길이를 표시했다.

[집단 비교 그래프 2개](results/ad_vs_control) · [길이별 비교표](results/length_matched_summary.csv) · [길이별 그래프](results/length_matched_comparison.png)

## 추가 분석과 결과

- **전체 서열 비교** · AD 단독 256개와 정상 대조군 단독 590개의 소수성 비율과 최장 연속 길이에 각각 양측 Mann–Whitney U 검정(점근법)을 적용했다. 관측 단위는 고유 펩타이드이며 참여자의 뇌척수액은 군별로 혼합했다. p값은 서열 수준의 탐색 결과로 해석한다. [검정 결과](results/group_statistics.csv)
- **길이와 소수성 개수를 모두 맞춘 배열 비교** · 두 군 모두에 서열이 있고 소수성 잔기가 2개 이상인 43개 조건을 비교했다. 각 조건 안에서 소수성 잔기가 2개 이상 연속된 서열의 비율은 정상 대조군이 높은 조건 17개, AD가 높은 조건 14개, 동률 12개였다. 조건마다 서열 수가 다르고 한 개뿐인 경우도 있다. 그래프의 한 점은 한 조건이며 대각선 위쪽은 대조군 비율이 높은 조건이다. [조건별 분자·분모와 비율](results/arrangement_comparison.csv) · [그래프](results/arrangement_comparison.png)
- **서열 수를 맞춘 반복 추출** · AD 단독 256개를 고정하고 대조군 590개에서 매회 256개를 비복원 추출했다(1,000회, 시드 42). 1,000회 모두 대조군의 소수성 비율 중앙값과 소수성 잔기가 2개 이상 연속된 서열 비율이 높았다. 같은 서열은 여러 회차에 다시 뽑힐 수 있으며, 이 분석은 대조군 서열 선택에 따른 결과 변동을 보여준다. [회차별 결과](results/resampling_1000.csv) · [그래프](results/resampling_comparison.png)

## 12월 1일 · 이전 분석 (AD 단독과 세 집단 공통 비교)

| 전체 고유 서열 | AD에서만 검출 | AD·MCI·Control 공통 검출 | 나머지 검출 조합 | 제외 행 |
| ---: | ---: | ---: | ---: | ---: |
| 1,650 | 256 | 395 | 999 | 0 |

집단별로 모은 뇌척수액을 측정한 자료이므로 표의 단위는 고유 펩타이드 서열이다. 같은 기본 서열이 여러 집단에서 나오면 한 행에 검출 집단을 모두 기록한다. AD 단독 검출은 이 실험의 혼합 시료에서 관측된 결과를 뜻한다.

| 결과 파일 | 확인할 내용 |
| --- | --- |
| [peptide_summary.csv](results/peptide_summary.csv) | 한 행당 기본 서열 하나. 집단별 검출 여부(1 또는 0), 검출 조합, 길이, 소수성·친수성 개수와 비율, 소수성 잔기의 최대 연속 길이 |
| [amino_acid_counts.csv](results/amino_acid_counts.csv) | 같은 서열의 아미노산 20종별 개수. 요약표와 연결할 때는 두 표의 `sequence` 열을 사용 |

### 두 그룹의 비교 결과

| 지표 | AD 단독 검출 256개 (중앙값) | 세 집단 공통 검출 395개 (중앙값) | 양측 Mann–Whitney U 검정 p값 |
| --- | ---: | ---: | ---: |
| 소수성 비율 | 15.59% | 14.29% | 0.0783 |
| 최대 연속 소수성 길이 | 1개 | 1개 | 0.8300 |

이번 측정에서는 두 지표 모두 유의수준 0.05에서 그룹 간 차이를 확인하기 어려웠다. 각 관측값은 집단별 혼합 시료에서 검출한 고유 서열이므로 이 결과로 환자 개인의 차이를 판단하기는 어렵다.

### 시각화 결과

| 결과 | 읽는 방법 |
| --- | --- |
| [소수성 비율 상자그림](results/hydrophobic_percent_boxplot.png) | 두 그룹의 중앙값과 분포를 비교한다. |
| [소수성 비율과 최대 연속 길이 산점도](results/hydrophobic_run_scatter.png) | 비율이 비슷한 서열에서 연속 길이가 얼마나 달라지는지 본다. |
| [연속 길이별 막대그래프](results/hydrophobic_run_barplot.png) | 최대 연속 길이가 0개, 1개, 2개 등인 서열의 비율을 각 그룹 안에서 비교한다. |
| [비슷한 비율 구간의 막대그래프](results/similar_percent_run_barplot.png) · [요약표](results/similar_percent_run_summary.csv) | 소수성 비율을 10%p씩 나눠 구간별 평균 최대 연속 길이를 비교한다. 빗금은 해당 그룹·구간의 서열이 10개 미만임을 표시한다. |
| [서열 이미지 44장](results/sequence_visualization_png) | 7개 검출 조합별로 원래 아미노산 배열을 볼 수 있다. 한 장에 최대 40개 서열을 표시한다. 주 비교에 사용한 [AD 단독](results/sequence_visualization_png/AD_only)은 7장, [세 집단 공통](results/sequence_visualization_png/all_three)은 10장이다. |

## 계산 방법

프로젝트의 이분류 기준에서 소수성 잔기는 `A C F I L M V` 7종이다. 소수성 비율은 이 잔기들의 개수를 전체 길이로 나눈 백분율이다. 최대 연속 길이는 원래 서열을 왼쪽부터 읽으며 소수성 잔기가 몇 개까지 연이어 나오는지 센 값이다.

| 손검산 서열 | 길이 (aa) | 소수성 비율 | 최대 연속 길이 (aa) |
| --- | ---: | ---: | ---: |
| `LLLLSSSS` | 8 | 50% | 4 |
| `LSLSLSLS` | 8 | 50% | 1 |

<a id="reproduce"></a>

## 처음부터 재현하기

저장소 최상위 폴더의 **Supplemental Table 7** 엑셀 파일을 사용한다. 입력 시트는 `Control`, `MCI`, `AD`이며, 원본 B열의 이름은 `Annotated Sequence`다. 예를 들어 `[A].QLTRVPR.[S]`에서는 가운데 `QLTRVPR`을 분석한다. [논문 및 보충자료](https://pmc.ncbi.nlm.nih.gov/articles/PMC9240109/)

**준비** · Git과 Python 3.12를 사용한다. 아래 명령은 Bash 기준이며 Windows에서도 GitHub Codespaces의 터미널에서 실행할 수 있다. Codespaces로 이 저장소를 열었다면 이미 프로젝트 폴더에 있으므로 첫 두 줄을 건너뛴다.

```bash
git clone https://github.com/yewon531/project.git
cd project
python3.12 -m venv .venv
source .venv/bin/activate
python --version
python -m pip install -r requirements.txt
```

**원본 엑셀에서 다시 계산** · 새로 받은 저장소에는 제출한 결과가 이미 들어 있다. 처음 한 번 아래 명령으로 기존 결과 폴더의 이름을 바꿔 비교용으로 보관한다. 이어서 모든 명령을 같은 터미널에서 실행하면 프로그램이 빈 상태에서 새 `results/`를 만든다.

```bash
mv results results_reference
python3 analyze_peptides.py NIHMS1771217-supplement-Supplemental_Table_7.xlsx
python3 test_peptide_metrics.py
python3 plot_peptides.py
python3 compare_groups.py
python3 compare_by_length.py
python3 compare_arrangement.py
python3 resample_groups.py
```

**재현 확인** · 원본 엑셀을 사용하면 고유 서열 1,650개, 제외 행 0개, AD 단독 256개, 정상 대조군 단독 590개가 출력된다. 손검산 예제 2개가 통과하며, 배열 비교표에는 43개 조건, 반복 추출표에는 1,000회가 기록된다(시드 42). 현재 분석은 CSV 5개와 PNG 5개를 생성한다. 비교용 폴더에는 과거 분석 결과도 들어 있다.

아래 코드는 새로 계산한 CSV 5개를 제출본과 헤더·행 순서·값까지 비교한다. PNG는 환경에 따라 글꼴 렌더링에 차이가 날 수 있다.

```bash
python - <<'PYTHON'
import csv
from pathlib import Path

files = sorted(Path("results").rglob("*.csv"))
assert len(files) == 5, f"생성된 CSV {len(files)}개 (예상 5개)"
for path in files:
    reference = Path("results_reference") / path.relative_to("results")
    with path.open(encoding="utf-8-sig", newline="") as new, reference.open(encoding="utf-8-sig", newline="") as old:
        assert list(csv.reader(new)) == list(csv.reader(old)), f"차이 발견: {path}"
print("CSV 5개 모두 제출본과 일치")
PYTHON
```

| 최종 실행에 사용하는 파일 | 역할 |
| --- | --- |
| [peptide_metrics.py](peptide_metrics.py) | 서열 한 개의 아미노산 조성, 소수성 비율과 최대 연속 길이 계산 |
| [analyze_peptides.py](analyze_peptides.py) | 시트별 미리보기, 기본 서열별 집단 통합, 요약표 저장 및 제외 행 수 출력 |
| [test_peptide_metrics.py](test_peptide_metrics.py) | 소수성 비율이 같은 두 서열의 최대 연속 길이 손검산 |
| [plot_peptides.py](plot_peptides.py) | AD 단독과 정상 대조군 단독의 소수성 비율 상자그림과 연속 길이별 막대그래프 생성 |
| [compare_groups.py](compare_groups.py) | 두 지표의 집단별 중앙값과 양측 Mann–Whitney U 검정 결과 저장 |
| [compare_by_length.py](compare_by_length.py) | 같은 길이의 서열끼리 두 지표의 중앙값 비교 |
| [compare_arrangement.py](compare_arrangement.py) | 길이와 소수성 개수가 같은 조건에서 소수성 잔기가 2개 이상 연속된 서열 비율 비교 |
| [resample_groups.py](resample_groups.py) | 대조군의 서열 수를 AD와 맞춰 1,000회 추출하고 두 지표를 요약 |
| [requirements.txt](requirements.txt) | 실행에 필요한 Python 라이브러리 |

### 다른 파일로 시험하기

다른 `.xlsx` 파일을 쓰려면 첫 분석 명령의 파일 경로만 교체한다. 세 시트 이름과 첫 행의 열 이름은 위와 같아야 한다. 두 군의 단독 서열이 모두 있어야 집단 비교가 가능하며, 비복원 반복 추출에는 정상 대조군 단독 서열이 AD 단독 이상이어야 한다. 서열 수와 중앙값 등 위의 기대 결과는 제공한 엑셀 기준이다.

GitHub의 Code → Codespaces에서 브라우저 환경을 열고 위 설치 및 실행 명령을 사용한다. 기존 결과 CSV가 있는 경우 그래프 코드부터 실행할 수도 있다.

## Jahn 2011년 자료로 추가 분석하기

[연구 원문](https://doi.org/10.1371/journal.pone.0026540)의 표 4와 보충표 S1을 펩타이드 ID로 연결한 [Jahn2011_CSF_input.xlsx](add.analysis/Jahn2011_CSF_input.xlsx)를 사용한다. 엑셀은 저장소에 포함되어 있으며, 아래 명령은 저장소 최상위 폴더에서 실행한다. 입력 파일의 AD, MCI, Control 시트에는 `Annotated Sequence` 열이 필요하며, 검출빈도 시트에는 `계산용 서열`과 `빈도가 높은 군` 열(AD, Control, 동률)이 필요하다.

```bash
cd add.analysis
python3 analyze_peptides.py Jahn2011_CSF_input.xlsx
python3 plot_peptides.py
cd ..
```

57개 서열 모두 양쪽에서 검출됐다. 그래프는 AD군에서 더 자주 검출된 38개와 대조군에서 더 자주 검출된 14개의 소수성 비율과 최장 연속 길이를 비교한다. 빈도가 같은 5개는 그래프에서 제외한다. 요약표는 `add.analysis/results/peptide_summary.csv`, 그래프 두 장은 `add.analysis/results/jahn2011/`에 저장한다.

## 진행 기록

- **11월 23일 · 명세 개정** — FASTA 조성 분석에서 실제 뇌척수액의 집단별 검출 기록을 비교하는 주제로 확장했다. [초기 기획](https://github.com/yewon531/project/blob/a42643c34a2ba36e883521be4ac541529dbed3c9/README.md) · [개정 명세](docs/specification.md)
- **11월 24일 · 1~2단계 완료** — 서열 지표 계산과 엑셀 분석을 구현했다. 원본 보충표로 재실행해 생성한 CSV 3개가 기존 결과 파일과 일치함을 확인했다.
- **11월 27일 · 3단계** — 손검산 테스트 코드 작성 및 두 예제 통과 확인.
- **11월 27일 · 4단계** — 상자그림 및 산점도 생성 코드 추가. FASTA 입력 지원 및 CSV 헤더, 제외 행 번호 오류 수정. 원본 엑셀을 이용한 이번 버전의 재실행은 아직 확인하지 않았다.

- **11월 29일 · 서열 시각화** — 요약표의 검출 조합 열 이름을 `detection_pattern`으로 맞춘 뒤 전체 고유 서열 1,650개의 소수성 잔기와 최장 연속 구간을 이미지 44장으로 확인했다.
- **12월 1일 · 최종 실행 확인** — 저장소의 분석 코드로 원본 엑셀부터 서열 시각화까지 다시 실행했다. 손검산 두 예제가 통과했고, 다시 만든 CSV 4개가 저장소 결과와 바이트 단위로 일치했다. 비교 그래프 4개와 서열 이미지 44개가 생성됐으며, 저장소에 빠져 있던 5개 검출 조합의 이미지 27장을 추가했다.
- **12월 1일 · 결과 파일 정리** — 제외 행 CSV 출력을 제거했다. 유효하지 않은 서열은 건너뛰고 제외 건수는 터미널에 표시한다. 현재 결과 CSV는 서열 요약, 아미노산별 개수, 소수성 비율 구간별 요약의 3개다.

- **12월 2일 · 비교 집단 수정 및 길이별 분석 추가** — 정상군 단독 검출과 비교하고, 같은 길이의 서열끼리 두 지표의 중앙값을 다시 계산했다.

- **12월 3일 · 추가 분석과 출력 정리** — 집단 검정, 배열 비교, 반복 추출을 추가했다. 현재 비교에서 산점도와 10%p 구간별 그래프·요약표 생성을 종료했다. 12월 1일 비교의 결과 파일은 당시 분석 기록으로 보관한다.
