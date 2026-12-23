"""후보 선별: 게이트를 통과한 피크의 상위 10개 구조 후보에서 문헌조사 대상을 고른다.

이전 방식과 달라진 점
---------------------
이전에는 피크당 SIRIUS 1위 후보만 보았다. 그래서 1위가 IUPAC 체계명이면
2위에 일반명 천연물이 있어도 그 피크가 통째로 빠졌다.
10주차 수업 지침은 "상위 5개 후보 중에서 이름이 짧은 후보를 고르고,
상위 5개에 적절한 후보가 없고 10위 정도에 있다면 그 후보를 선택"이므로
여기서는 상위 10위까지 모두 본다.

기준의 출처
-----------
- 게이트 8개          : 본 과제에서 정한 피크 품질 기준 (04 폴더 참조)
- 비지질·계면활성제    : 10주차 "9분대 지방산 유도체는 후보 선별에서 배제"
- 이름                : 10주차 "IUPAC 형식의 지나치게 긴 이름이나 이름이 없는 항목은 제외"
- CSI >= -100         : 10주차 "CSI:FingerID 점수가 두 자리 수(0에 가까움)이면 유력"

질량 필터를 쓰지 않는 이유
--------------------------
이전에는 질량 150-850 범위를 적용했으나 두 가지 이유로 뺐다.
1) 출처가 없다. 수업 자료에는 "저분자 화합물은 대체로 분자량 500 이하"라는
   일반적 설명만 있고 이 범위를 지시한 적이 없다.
2) 아무것도 거르지 않는다. 이 기준을 적용하든 안 하든 결과가 35개로 같다.
500으로 조이면 천연물이 대거 빠진다(Verticillin B 713, Chaetoglobosin류 529,
Okaramine류 521-567). 천연물은 500을 넘는 경우가 흔하므로 적절하지 않다.
후보 크기는 표적과 짝지을 때 공결정 리간드 크기와 비교해서 보는 편이 맞다.

이름이 등록번호인 후보
----------------------
이름 모양만으로 버리지 않는다. 등록번호는 실제 화합물 레코드를 가리키므로
InChIKey로 구조를 대조해 일반명을 확인한 뒤 이름을 바꿔 단다.
게이트를 통과한 후보 전체에서 해당하는 것은 2개뿐이었다.
"""
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
GATE = ROOT / "03품질게이트" / "stage3allfeaturesgate.csv"
TOP10 = ROOT / "02시리우스주석" / "structure_identifications_top-10.tsv"

CSI_MIN = -100.0          # 교수님 기준: 두 자리
MAX_RANK = 10             # 10주차 지침: 상위 5개 우선, 10위까지 허용

# 등록번호 또는 회사 코드 형태의 이름
REGISTRY = re.compile(
    r"^(nsc|chembl|zinc|cid|schembl|unii|hmdb|bdbm|mcule|stl|akos|enamine"
    r"|cas|sid|mfcd|ncgc|dtxsid)[\s\-_]?\d",
    re.IGNORECASE,
)
CODELIKE = re.compile(r"^[A-Za-z]{1,6}[\s\-]?\d{2,}[A-Za-z]?$")

# InChIKey 2D(구조 지문)로 대조해 확인한 일반명.
# 이름이 비슷해서가 아니라 구조가 같아서 바꾸는 것이다.
RENAME = {
    # SIRIUS가 'Nsc351976'(NCI DTP 등록번호)로 준 구조.
    # InChIKey2D RYFZBPVMVYTEKZ = PubChem CID 181567 brevianamide F
    # = cyclo(L-Trp-L-Pro), CAS 38136-70-8, ChEBI:64530
    "RYFZBPVMVYTEKZ": ("Brevianamide F", "181567"),
}

# 코드 형태지만 문헌에서 그 이름으로 통용되어 바꿀 이름이 없는 것.
# Sch 52900: C31H30N6O7S4, MW 726.86. 1995년 Gliocladium sp.에서 분리된
# verticillin 계열 ETP, c-fos 발현 억제제. Schering-Plough 코드가 정식 명칭.
KEEP_AS_IS = {"Sch 52900"}


def is_lookup_name(value):
    """문헌 검색이 가능한 이름인가. 10주차 지침을 코드로 옮긴 것."""
    if pd.isna(value):
        return False
    s = str(value).strip()
    if not s or s.lower() in {"null", "none", "nan", "unnamed", "이름 없음"}:
        return False
    if len(s) > 45:
        return False
    if len(s) > 30 and re.search(r"\d+[,\-]\d+", s):
        return False
    if s.count("[") >= 2 or s.count("(") >= 3:
        return False
    return True


def main():
    gate = pd.read_csv(GATE, encoding="utf-8-sig")
    top = pd.read_csv(TOP10, sep="\t")

    gate["비지질"] = ~gate["지질_계면활성제"].astype(bool)
    gate["게이트통과"] = gate["통과게이트수"] >= 8
    passed = gate[gate["게이트통과"] & gate["비지질"]]

    steps = [
        ("전체 feature", len(gate), gate["name"].nunique()),
        ("게이트 8/8 통과", int(gate["게이트통과"].sum()), None),
        ("비지질·비계면활성제", len(passed), None),
    ]

    cand = top[top["mappingFeatureId"].isin(passed["mappingFeatureId"])].copy()
    cand["CSI"] = pd.to_numeric(cand["CSI:FingerIDScore"], errors="coerce")
    cand["이름사용가능"] = cand["name"].apply(is_lookup_name)

    keep = cand[
        cand["이름사용가능"]
        & (cand["CSI"] >= CSI_MIN)
        & (cand["structurePerIdRank"] <= MAX_RANK)
    ].copy()
    keep["시료"] = keep["mappingFeatureId"].str.split("__").str[0]

    # 등록번호·코드 형태의 이름을 구조(InChIKey 2D)로 대조해 일반명으로 바꾼다.
    nm = keep["name"].fillna("").astype(str)
    keep["코드형이름"] = nm.str.match(REGISTRY) | nm.str.match(CODELIKE)
    keep["SIRIUS원래이름"] = keep["name"]
    keep["이름확정"] = "SIRIUS 그대로"
    for key, (proper, cid) in RENAME.items():
        hit = keep["InChIkey2D"] == key
        keep.loc[hit, "name"] = proper
        keep.loc[hit, "pubchemids"] = cid
        keep.loc[hit, "이름확정"] = "InChIKey 대조 후 일반명으로 변경"
    keep.loc[keep["SIRIUS원래이름"].isin(KEEP_AS_IS), "이름확정"] = "문헌 통용 명칭, 그대로 사용"

    steps.append(("상위10 후보 중 이름·CSI 통과",
                  keep["mappingFeatureId"].nunique(), keep["name"].nunique()))

    print("선별 흐름")
    for label, n_feat, n_cmpd in steps:
        extra = "" if n_cmpd is None else f"  고유화합물 {n_cmpd}"
        print(f"  {label:34s} feature {n_feat:4d}{extra}")

    cols = ["name", "시료", "retentionTimeInMinutes", "ionMass", "molecularFormula",
            "adduct", "structurePerIdRank", "CSI", "ConfidenceScoreApproximate",
            "ConfidenceScoreExact", "SIRIUS원래이름", "이름확정", "InChIkey2D",
            "smiles", "pubchemids", "mappingFeatureId"]
    keep[cols].sort_values(["CSI"], ascending=False).to_csv(
        HERE / "선별후보전체.csv", index=False, encoding="utf-8-sig")

    best = (keep.sort_values("CSI", ascending=False)
                .drop_duplicates("name")[cols]
                .reset_index(drop=True))
    best.to_csv(HERE / "선별후보화합물.csv", index=False, encoding="utf-8-sig")

    print(f"\n고유 화합물 {len(best)}개 -> 선별후보화합물.csv")
    print(f"후보 행 {len(keep)}개 -> 선별후보전체.csv")
    flagged = keep[keep["코드형이름"]].drop_duplicates("SIRIUS원래이름")
    if len(flagged):
        print(f"\n이름이 등록번호·코드 형태였던 후보 {len(flagged)}개:")
        for _, r in flagged.iterrows():
            print(f"  {r['SIRIUS원래이름']:>12s} -> {r['name']:<16s} "
                  f"m/z {r['ionMass']:8.3f}  CSI {r['CSI']:7.1f}  [{r['이름확정']}]")

    undecided = flagged[flagged["이름확정"] == "SIRIUS 그대로"]
    if len(undecided):
        print(f"\n!! 아직 확인하지 않은 코드형 이름 {len(undecided)}개 — "
              f"InChIKey로 구조를 대조해 일반명을 찾을 것")


if __name__ == "__main__":
    sys.exit(main())
