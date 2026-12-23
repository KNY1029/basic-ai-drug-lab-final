# Tryprostatin B – Human LXRα 분자 도킹

기초AI신약실습 (2026) 최종 과제 · 20250786 김나연

토양 미생물 배양 추출물 BHM24-1 의 LC-MS 피크에서 후보 구조를 고르고,
Human LXRα (PDB 3IPS) 에 도킹해 상호작용을 본 과정의 코드와 결과다.
글과 판단은 포스터에 있다. 여기에는 코드, 수치, 그림만 둔다.

| 폴더 | 들어 있는 것 |
|---|---|
| `01_피크선별` | 53개 시료 BPC 피크 검출 코드와 표, BHM24-1 크로마토그램 (그림 1) |
| `02_구조주석` | SIRIUS + CSI:FingerID 주석 결과, 별도 확인 실행 |
| `03_품질게이트` | 피크 품질 8항목 판정표 |
| `04_후보선별` | 구조 후보 목록 |
| `05_표적조사` | 유사체별 단백질 표적 (ChEMBL) |
| `06_유사체근거` | Tryprostatin A 활성 자료, 문헌 목록 |
| `07_도킹` | 수용체·리간드 준비, Vina 입출력, 재도킹 검증 |
| `08_상호작용` | PLIP 복합체와 보고서 (XML·TXT) |
| `09_포스터` | 포스터에 실린 그림과 그것을 그린 스크립트 |

맨 위에 최종 결과물 둘을 둔다.

| 파일 | |
|---|---|
| `TryprostatinB_LXRa_최종포스터.pptx` | 최종 포스터 (90.01 × 120.015 cm) |
| `TryprostatinB_LXRa_Docking_PLIP.ipynb` | 재현용 Colab 노트북 |

## 재현

[![Colab 에서 열기](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/KNY1029/basic-ai-drug-lab-final/blob/main/TryprostatinB_LXRa_Docking_PLIP.ipynb)

맨 위 `TryprostatinB_LXRa_Docking_PLIP.ipynb` 를 Colab 에서 위부터
차례로 실행하면 PDB 내려받기부터 포스터 그림 2·4·5·6·7 까지 다시 만들어진다.
Vina 는 seed 42 · exhaustiveness 32 로 고정했고, 패키지는 버전을 고정했다.

## SIRIUS 를 두 번 돌렸다

| | 입력 | feature 수 | Tryprostatin B CSI |
|---|---|---|---|
| 파이프라인 실행 | `selected_peaks_all53.mgf` — 선별 피크에서 MS1+MS2 를 직접 뽑고 202.077 인공 이온 제거 | 502 | −47.597 |
| 확인 실행 | 원본을 SIRIUS 에 통째로 불러옴 | 13,080 | −43.642 |

MS2 스펙트럼이 다르면 지문이 달라져 CSI 점수도 달라진다. 두 실행 모두
같은 feature (m/z 352.202 · RT 6.60 min) 에서 같은 후보를 같은 차례로 냈다.
후보 선별 과정(502 → 233 → 179 → 35 → 16 → 9)은 파이프라인 실행에서 나왔고,
포스터에 적은 CSI 점수는 확인 실행 값이다. 확인 실행의 표와 화면은
`02_구조주석/전체불러오기_확인/` 에 있다.

## 원자료

질량분석 mzXML 53개는 수업에서 받은 것이라 여기에 두지 않았다.
`01_피크선별` 의 표는 그 53개를 모두 훑은 결과이고, 후보가 된 줄은
`selectedpeaksstrict.csv` 의 `BHM24-1,6,6.6059,352.20197` 이다.

## 주요 수치

| | |
|---|---|
| 발굴 피크 | BHM24-1 · RT 6.6 min · m/z 352.2020 (질량오차 −0.038 ppm) |
| 재도킹 검증 | O90 RMSD 0.852 Å (26 Å 상자) · 0.888 Å (34 Å 상자) |
| 결합 에너지 | Tryprostatin B −10.225 · Tryprostatin A −9.997 · O90 −10.436 kcal/mol |
| PLIP 접촉 | 후보 15건 / 잔기 14개 · 공결정 작용제와 공유 6개 |
| His421 수소결합 | O90 3.66 Å · 후보 2.78 Å · 유사체 없음 |
