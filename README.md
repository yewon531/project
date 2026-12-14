# 뇌척수액 펩타이드의 소수성 패턴 비교

[본분석 실행](#reproduce) · [개인별 검출 자료 추가분석](#jahn-reproduce) · [최종 분석 명세](docs/specification.md)

## 본분석 · AD 단독 검출과 정상군 단독 검출 비교

이번 측정에서 AD에서만 검출된 펩타이드와 정상군에서만 검출된 펩타이드는 소수성 비율과 최장 연속 소수성 길이에서 어떤 차이를 보일까?

| 집단 | 고유 서열 수 | 소수성 비율 중앙값 | 최장 연속 길이 중앙값 | 서열 길이 중앙값 |
| --- | ---: | ---: | ---: | ---: |
| AD 단독 | 256 | 15.59% | 1 | 12 |
| 정상군 단독 | 590 | 35.71% | 2 | 14 |

고유 서열 1,650개 중 두 검출 집단에 해당하는 846개를 비교했다. 길이 10~17에서는 같은 길이끼리 비교해도 각 길이에서 정상군의 두 지표 중앙값이 모두 높았다. 길이 8과 9에서는 각각 두 집단의 중앙값이 같았다. 그래프에는 양쪽에 각각 서열이 10개 이상 있는 길이를 표시했다.

[집단 비교 그래프 2개](results/ad_vs_control) · [길이별 비교표](results/length_matched_summary.csv) · [길이별 그래프](results/length_matched_comparison.png)

## 본분석의 통계 검정과 조건별 비교

- **전체 서열 비교** · AD 단독 256개와 정상 대조군 단독 590개의 소수성 비율과 최장 연속 길이에 각각 양측 Mann–Whitney U 검정(점근법)을 적용했다. 관측 단위는 고유 펩타이드이며 참여자의 뇌척수액은 군별로 혼합했다. p값은 서열 수준의 탐색 결과로 해석한다. [검정 결과](results/group_statistics.csv)
- **길이와 소수성 개수를 모두 맞춘 배열 비교** · 두 군 모두에 서열이 있고 소수성 잔기가 2개 이상인 43개 조건을 비교했다. 각 조건 안에서 소수성 잔기가 2개 이상 연속된 서열의 비율은 정상 대조군이 높은 조건 17개, AD가 높은 조건 14개, 동률 12개였다. 조건마다 서열 수가 다르고 한 개뿐인 경우도 있다. 그래프의 한 점은 한 조건이며 대각선 위쪽은 대조군 비율이 높은 조건이다. [조건별 분자·분모와 비율](results/arrangement_comparison.csv) · [그래프](results/arrangement_comparison.png)
- **서열 수를 맞춘 반복 추출** · AD 단독 256개를 고정하고 대조군 590개에서 매회 256개를 비복원 추출했다(1,000회, 시드 42). 1,000회 모두 대조군의 소수성 비율 중앙값과 소수성 잔기가 2개 이상 연속된 서열 비율이 높았다. 같은 서열은 여러 회차에 다시 뽑힐 수 있으며, 이 분석은 대조군 서열 선택에 따른 결과 변동을 보여준다. [회차별 결과](results/resampling_1000.csv) · [그래프](results/resampling_comparison.png)

## 최종 시각화 결과

본분석은 AD 단독 검출 서열 256개와 정상 대조군 단독 검출 서열 590개를 비교한다. 그래프의 관측 단위는 고유 펩타이드 서열이며, 각 서열의 계산값은 [서열 요약표](results/peptide_summary.csv)에 있다.

| 본분석 그림 | 읽는 방법 |
| --- | --- |
| [소수성 비율 상자그림](results/ad_vs_control/hydrophobic_percent_boxplot.png) | 각 상자의 가운데 선으로 두 군의 소수성 비율 중앙값을 비교한다. |
| [최장 연속 길이별 막대그래프](results/ad_vs_control/hydrophobic_run_barplot.png) | 소수성 잔기가 연속된 최대 길이별로 각 군에 속한 서열의 비율을 읽는다. |
| [같은 서열 길이에서의 비교](results/length_matched_comparison.png) | 각 길이에서 두 군의 소수성 비율과 최장 연속 길이의 중앙값을 비교한다. |
| [소수성 잔기 배열 비교](results/arrangement_comparison.png) | 한 점은 서열 길이와 소수성 잔기 개수가 같은 조건이다. 대각선 위에서는 두 잔기 이상 연속된 서열의 비율이 대조군에서 더 높다. |
| [1,000회 반복 추출 결과](results/resampling_comparison.png) | 히스토그램은 대조군에서 매회 256개를 뽑아 얻은 값의 분포이고, 세로선은 AD 단독군의 값이다. |

Jahn 최종 추가 분석은 개인별 원본 측정 기록을 이용한다. 265개 고유 서열 중 AD 검출 비율이 높은 167개와 정상 대조군 검출 비율이 높은 63개를 비교하고 동률 35개를 제외한다. [최종 검출 빈도 요약표](add.analysis/results/frequency/frequency_summary.csv) · [추가 분석 재현 방법](#jahn-reproduce).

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

**원본 엑셀에서 다시 계산** · 저장소 최상위 폴더에서 아래 명령을 순서대로 실행한다. 결과는 `results/`에 저장된다.

```bash
python3 analyze_peptides.py NIHMS1771217-supplement-Supplemental_Table_7.xlsx
python3 test_peptide_metrics.py
python3 plot_peptides.py
python3 compare_groups.py
python3 compare_by_length.py
python3 compare_arrangement.py
python3 resample_groups.py
```

**재현 확인** · 원본 엑셀을 사용하면 고유 서열 1,650개, 제외 행 0개, AD 단독 256개, 정상 대조군 단독 590개가 출력된다. 손검산 예제 2개가 통과하며, 배열 비교표에는 43개 조건, 반복 추출표에는 1,000회가 기록된다(시드 42). 현재 분석은 CSV 5개와 PNG 5개를 생성한다.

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

<a id="jahn-reproduce"></a>

## Jahn 2011년 자료로 추가 분석하기 (12월 12일 최종)

본분석의 제한된 참여자 수와 군별 혼합 시료의 한계를 보완하기 위해 Jahn 등(2011)의 [논문](https://doi.org/10.1371/journal.pone.0026540)에서 제공한 [Table S5 원본 XLS](https://doi.org/10.1371/journal.pone.0026540.s008)를 이용한다. 본분석은 AD 16명과 정상 대조군 16명의 혼합 시료를 비교했으며, 추가 분석은 AD 34명과 정상 대조군 17명의 개별 측정 기록을 이용한다. 추적 관찰군, 다른 질환군 및 품질관리 시료는 제외한다.

### 입력과 처리 방법

- Sample information: Sample ID와 Diagnostic subgroup
- Peptide information: Protein ID(펩타이드 식별자)와 Sequence
- Raw data: 펩타이드 ID × 개인 ID의 측정 신호
- 양의 측정 신호는 검출(1), 0은 미검출(0)로 처리한다. 이는 조작적 검출 기준이며 생물학적 부재를 뜻하지 않는다.
- 표준 대문자 아미노산 20종만 포함한 서열을 사용한다. 서열이 없거나 변형 표기 등이 있는 기록은 제외한다.
- 기존 peptide_metrics.py의 계산 함수를 재사용한다. 동일 서열이 여러 ID에서 나타나는 경우 개인별 검출을 합집합으로 통합한 뒤 고유 서열을 한 번씩 비교한다.
- AD 검출 비율 = 검출 인원 / AD 전체 인원 × 100, Control 검출 비율 = 검출 인원 / Control 전체 인원 × 100. 두 집단의 비율을 비교하고 더 높은 집단에 분류한다. 동률과 두 군 모두 미검출된 서열은 비교 그래프에서 제외한다.

### 실행 순서

최상위 폴더에서 requirements.txt를 설치한 뒤 다음 명령을 실행한다. 저장소에 [Table S5 원본 XLS](add.analysis/pone.0026540.s008.xls)가 포함되어 있다. 본분석 환경을 준비했다면 같은 가상환경을 사용한다.

```bash
python3 -m pip install -r requirements.txt
cd add.analysis
python3 analyze_peptides.py pone.0026540.s008.xls
python3 plot_peptides.py
cd ..
```

| 파일 | 역할 | 생성 결과 |
| --- | --- | --- |
| peptide_metrics.py | 기존 소수성 지표 계산 함수 (별도 실행 불필요) | 함수 반환값 |
| analyze_peptides.py | XLS 읽기, 개인 ID·펩타이드 ID 연결, 서열별 지표 계산 | results/peptide_level/peptide_summary.csv |
| plot_peptides.py | 고유 서열별 검출 인원·비율 집계, 집단 분류, 시각화 | results/frequency/frequency_summary.csv 및 PNG 2개 |

두 CSV는 서로 다른 폴더에 저장된다. 아래 경로는 저장소 최상위 폴더 기준이다.

- [개인별 검출 기록](add.analysis/results/peptide_level/peptide_summary.csv) — `add.analysis/results/peptide_level/peptide_summary.csv`에 펩타이드 ID와 시료 ID 조합별로 한 행씩 저장한다. 원본 기준 265 × 51 = 13,515행이다.
- [서열별 검출 비율](add.analysis/results/frequency/frequency_summary.csv) — `add.analysis/results/frequency/frequency_summary.csv`에 고유 서열별로 검출 인원, 군별 검출 비율과 소수성 지표를 저장한다. 총 265행이다.
- [소수성 비율 상자그림](add.analysis/results/frequency/hydrophobic_percent_boxplot.png) · [최장 연속 길이 막대그래프](add.analysis/results/frequency/hydrophobic_run_barplot.png)

두 CSV와 그래프는 저장소에 포함되어 있다. 기존 개인별 검출 기록으로 집계와 시각화만 다시 하려면 저장소 최상위에서 `python3 add.analysis/plot_peptides.py`를 실행한다.

### 최종 결과 (제공된 frequency_summary.csv 기준)

265개 고유 서열 모두 두 군에서 검출되었고 단독 검출 서열은 없다. 동률 35개를 제외한 230개를 비교한다.

| 지표 | AD_high | Control_high |
| --- | ---: | ---: |
| 비교 서열 수 | 167 | 63 |
| 소수성 비율 중앙값 | 27.78% | 23.33% |
| 최장 연속 길이 중앙값 (aa) | 2 | 2 |
| 최장 연속 길이 3 aa인 서열 비율 | 21.56% | 6.35% |

[최종 결과 CSV](add.analysis/results/frequency/frequency_summary.csv)

본분석과 달리 AD에서 더 자주 검출된 서열의 소수성 비율 중앙값이 높았다. 두 연구의 분류 기준이 단독 검출과 상대 검출 빈도로 다르므로 직접적인 재현 검증은 아니다. 검출 빈도의 단순 대소로 나눈 탐색적 분석이며, 검출 비율 차이의 통계적 유의성을 기준으로 선별한 것은 아니다. 동일한 개인의 여러 펩타이드가 관련되어 있을 수 있으므로 서열 단위 차이를 환자 단위 질병 효과로 확증할 수 없다. 대조군 규모와 공개된 후보 서열의 선정 한계도 남는다.

## 진행 기록

- **11월 23일 · 명세 개정** — FASTA 조성 분석에서 실제 뇌척수액의 집단별 검출 기록을 비교하는 주제로 확장했다. [초기 기획](https://github.com/yewon531/project/blob/a42643c34a2ba36e883521be4ac541529dbed3c9/README.md) · [당시 명세](https://github.com/yewon531/project/blob/5939d2e44c0991986400f79a12b3ac877576ed41/docs/specification.md)
- **11월 24일 · 1~2단계 완료** — 서열 지표 계산과 엑셀 분석을 구현했다. 원본 보충표로 재실행해 생성한 CSV 3개가 기존 결과 파일과 일치함을 확인했다.
- **11월 27일 · 3단계** — 손검산 테스트 코드 작성 및 두 예제 통과 확인.
- **11월 27일 · 4단계** — 상자그림 및 산점도 생성 코드 추가. FASTA 입력 지원 및 CSV 헤더, 제외 행 번호 오류 수정. 원본 엑셀을 이용한 당시 버전의 재실행은 이 단계에서 확인하지 못했다.

- **11월 29일 · 서열 시각화** — 요약표의 검출 조합 열 이름을 `detection_pattern`으로 맞춘 뒤 전체 고유 서열 1,650개의 소수성 잔기와 최장 연속 구간을 이미지 44장으로 확인했다.
- **12월 1일 · 최종 실행 확인** — 저장소의 분석 코드로 원본 엑셀부터 서열 시각화까지 다시 실행했다. 손검산 두 예제가 통과했고, 다시 만든 CSV 4개가 저장소 결과와 바이트 단위로 일치했다. 비교 그래프 4개와 서열 이미지 44개가 생성됐으며, 저장소에 빠져 있던 5개 검출 조합의 이미지 27장을 추가했다.
- **12월 1일 · 결과 파일 정리** — 제외 행 CSV 출력을 제거했다. 유효하지 않은 서열은 건너뛰고 제외 건수는 터미널에 표시한다. 당시 결과 CSV는 서열 요약, 아미노산별 개수, 소수성 비율 구간별 요약의 3개다.

- **12월 2일 · 비교 집단 수정 및 길이별 분석 추가** — 정상군 단독 검출과 비교하고, 같은 길이의 서열끼리 두 지표의 중앙값을 다시 계산했다.

- **12월 3일 · 추가 분석과 출력 정리** — 집단 검정, 배열 비교, 반복 추출을 추가했다. 기존 소수성 비율과 최장 연속 길이의 산점도와 10%p 구간별 그래프·요약표 생성을 종료했다. [당시 분석 결과](https://github.com/yewon531/project/tree/0f3396726f5c8c9f60edfcb2dab29d9682224167/results)는 이전 버전에서 확인할 수 있다.

- **12월 12일 · Jahn 개인별 검출 기록 기반 추가 분석 확장** — 원본 Table S5를 직접 읽고 AD 34명과 대조군 17명의 검출 기록을 연결했다. 265개 고유 서열을 검출 비율에 따라 167/63/35개로 분류하고 기존 계산 함수를 재사용했다. 최종 CSV를 확인했다.

- **12월 15일 · 최종 재현 확인** — 본분석 결과 10개와 추가분석의 검출 비율 요약표가 원본에서 다시 계산한 파일과 일치했다. Jahn 원본 XLS와 개인별 검출 기록 CSV를 추가했다. 추가분석 그래프는 실행 결과와 저장된 PNG의 해상도와 서식에 차이가 있다.
