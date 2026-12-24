# -*- coding: utf-8 -*-
import sys; sys.path.insert(0, '.')
from pptx import Presentation
from pptx.util import Cm, Pt
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from lib import *
import json as _json

# 참고문헌 서지는 PubMed 에서 받아 둔 것을 그대로 쓴다
_KEEP = ['38334086', '20382159', '12736258', '36003057']
# 포스터에는 본문이 이름으로 인용하는 것과 도킹에 쓴 구조의 출처만 둔다.
# 도구 논문 다섯은 아래 '도구' 줄에 이름과 판이 적혀 있고, 노트북
# 참고문헌 칸에 아홉 건 전부가 링크와 함께 있다.
_REFS = [_r for _r in _json.load(open('참고문헌서지.json', encoding='utf-8'))
         if _r['pmid'] in _KEEP]
assert len(_REFS) == len(_KEEP), '참고문헌 서지에서 남길 것을 못 찾았다'

prs = Presentation('template.pptx')
sl = prs.slides[0]

# 학교 로고 — 원본이 415 x 401 px뿐이다. 15.7 cm로 키워 두었더니 67 ppi로,
# 포스터에서 유일하게 인쇄 해상도가 낮은 요소였다. 150 ppi가 되는 크기로
# 줄이고 본문과 같은 2.4 cm 여백으로 왼쪽 위 모서리에 맞춘다.
LOGO_PPI = 150
for _sh in list(sl.shapes):
    if _sh.__class__.__name__ == 'Picture':
        _pw, _ph = _sh.image.size
        _w, _h = _pw / LOGO_PPI * 2.54, _ph / LOGO_PPI * 2.54
        _sh.left, _sh.top = Cm(2.4), Cm(1.6)      # 왼쪽·위 여백을 본문과 같게
        _sh.width, _sh.height = Cm(_w), Cm(_h)
        print('로고 %dx%d px -> %.2f x %.2f cm (%d ppi)' % (_pw, _ph, _w, _h, LOGO_PPI))
        break
# 양식의 위쪽 가로줄은 16.13 cm 에 있는데, 제목 묶음이 11.7 cm 에서 끝나
# 4.4 cm 가 빈 채로 남는다. 줄의 크기는 그대로 두고 자리만 위로 올려
# 그 공백을 본문 쪽으로 돌린다. 포스터 전체 크기는 건드리지 않는다.
TOPBAR_Y = 12.35
for _sh in list(sl.shapes):
    if _sh.__class__.__name__ != 'Picture' and (_sh.top or 0) / 360000 < 20:
        _sh.top = Cm(TOPBAR_Y)
        print('위쪽 가로줄 16.13 -> %.2f cm' % TOPBAR_Y)
        break

W = 90.01
MARGIN, GAP = 2.4, 1.5
COLW = (W - 2*MARGIN - 2*GAP) / 3
C1 = MARGIN; C2 = C1 + COLW + GAP; C3 = C2 + COLW + GAP
BODY_TOP, BODY_BOT = 21.3, 117.6
S = 1.0          # block 안 글자 기준
# 글자 크기는 아래 다섯 가지만 쓴다. 중요도가 다르면 단을 바꾸고, 자리가
# 모자란다고 0.5 씩 깎지 않는다. 그렇게 깎은 값이 여덟 가지로 늘어나
# 17.5 · 18 처럼 구별도 안 되는 차이가 한 섹션 안에 섞여 있었다.
B, SB = 19.5, 17.5   # 본문 / 작은 본문
AUX = 14             # 곁들이 — 그림 설명 · SMILES · 한 줄 출처
REF = 11             # 참고문헌 · 주소
TB  = 15.5           # 표

# ---------- 제목 ----------
TX = 11.5      # 로고를 줄인 만큼 제목을 왼쪽으로 당긴다
_, f = tb(sl, TX, 0.8, W - TX - 1.4, 7.4)
para(f, '토양 미생물 유래 Tryprostatin B의', size=50, bold=True, color=DARK,
     first=True, space_before=0, space_after=2, line=1.02)
para(f, 'Human LXRα 표적 분자 도킹 분석', size=50, bold=True, color=DARK,
     space_before=0, space_after=0, line=1.02)
_, f = tb(sl, TX, 7.4, W - TX - 1.4, 2.4)
runs(f, [('BHM24-1 질량분석에서 ', False, GREY),
         ('Tryprostatin B 구조 주석', True, NAVY),
         ('  →  유사체 Tryprostatin A의 LXRα 결합 근거로 ', False, GREY),
         ('유사구조 근거 표적 선정', True, NAVY),
         ('  →  Human LXRα (PDB 3IPS) 도킹 · PLIP 분석', False, GREY)],
     size=18, first=True, space_before=0, space_after=0, line=1.15)
_, f = tb(sl, TX, 9.88, W - TX - 1.4, 1.8)
para(f, '덕성여자대학교 약학과 · AI신약학과  |  기초AI신약실습 (2026) 최종 포스터'
        '  |  작성자: 김나연 nahappy@duksung.ac.kr',
     size=15, color=GREY, first=True, space_before=0, space_after=0)

# ---------- KPI 띠 ----------
KY, KH = 13.3, 7.1
# 아랫줄은 칸 너비에 맞춰 두 줄로 나온다. 어디서 끊길지를 맡겨 두면
# 'CSI' 와 '−43.642' 처럼 한 덩어리가 갈라진다. 끊는 자리를 직접 정한다.
kpis = [('후보 물질', 'Tryprostatin B',
         ('BHM24-1 · RT 6.6 min', 'm/z 352.2020 · CSI −43.642')),
        # PDB ID 는 흐름 띠 한 줄과 ③ 표 안(1단 84 cm 지점)에만 있었다.
        # 포스터에서 제일 먼저 보는 자리에 표적과 함께 둔다.
        ('표적 단백질', 'LXRα (PDB 3IPS)',
         ('유사체 Tryprostatin A가 직접 결합', '(SPR Kd 10.2 nM)')),
        ('후보의 결합 에너지', '−10.225 kcal/mol',
         ('공결정 작용제 −10.436', '상자 26 Å')),
        # '포켓에 들어간 정도' 는 주머니를 얼마나 채웠나로 읽힌다. 26/26 이
        # 재는 것은 그게 아니라 작용제가 앉아 있던 자리와 얼마나 겹치는가다.
        ('작용제 자리와 겹친 원자', '26 / 26',
         ('후보의 모든 중원자가', '공결정 리간드에서 4 Å 이내')),
        ('작용제와 공유 잔기', '6개',
         ('Phe257 · Leu260 · Ala261', 'Leu299 · Phe315 · His421'))]
kw = (W - 2*MARGIN - 4*0.55) / 5
for i, (t1, t2, t3) in enumerate(kpis):
    x = MARGIN + i * (kw + 0.55)
    rect(sl, x, KY, kw, KH, fill=LIGHT, line=NAVY, lw=1.75)
    rect(sl, x, KY, kw, 0.5, fill=NAVY)
    _, f = tb(sl, x + 0.45, KY + 1.25, kw - 0.9, KH - 1.9, align=PP_ALIGN.CENTER)
    para(f, t1, size=14, bold=True, color=GREY, first=True, align=PP_ALIGN.CENTER,
         space_before=0, space_after=12)
    para(f, t2, size=22, bold=True, color=NAVY, align=PP_ALIGN.CENTER,
         space_before=0, space_after=12, line=1.05)
    for j, _ln in enumerate(t3 if isinstance(t3, tuple) else (t3,)):
        para(f, _ln, size=13, color=INK, align=PP_ALIGN.CENTER,
             space_before=0, space_after=0, line=1.12)

# =====================  1단  =====================
y = BODY_TOP
y = section(sl, C1, y, COLW, '배경 및 목적', '1.', gap=0)
y = block(sl, C1, y, COLW, [
  ([('후보 선정 논리. ', True, NAVY),
    ('유사체에 실험 자료가 있으면 어느 단백질을 볼지 짐작할 수 있고, 정작 그 '
     '물질 자신은 시험된 적이 없으면 새로 볼 만하다.', False, INK)], B, 1.12, 0, 6),
  ([('후보물질을 찾은 배경. ', True, NAVY),
    ('토양 미생물 배양 추출물 BHM24-1의 LC-MS 피크를 SIRIUS로 주석한 뒤, 그 조건에 '
     '맞는 후보를 골랐다.', False, INK)], B, 1.12, 0, 6),
  ([('후보물질. ', True, NAVY),
    ('Tryprostatin B (C21H25N3O2). 인돌–다이케토피페라진 골격에 프레닐기가 '
     '인돌 C2에 달렸다.', False, INK)], B, 1.12, 0, 6),
  ([('표적 단백질 선정 근거. ', True, NAVY),
    ('구조가 가까운 유사체 Tryprostatin A에 인간 LXRα 직접 결합 실험이 있다 '
     '(SPR Kd 10.2 nM).', False, INK)], B, 1.12, 0, 6),
  ([('예상 생리활성 및 연구 질문. ', True, NAVY),
    ('유사체가 LXRα 작용제로 보고되었으므로, 후보도 같은 자리에 들어가는지와 '
     '작용제가 접촉하는 잔기를 후보도 접촉하는지를 본다.', False, INK)], B, 1.12, 0, 6),
  ([('차별성. ', True, NAVY),
    ('후보 자신에게는 LXRα 자료가 없고 유사체에만 있다.', False, INK)],
   B, 1.12, 0, 6),
])

y = section(sl, C1, y, COLW, '대상 물질 (리간드)', '2.')
y = pic(sl, 'img/p_chrom.png', C1, y, COLW,
        '그림 1. BHM24-1의 BPC와 후보 피크 EIC (질량오차 −0.038 ppm).',
        cap_size=AUX) + 0.6

y = pic(sl, 'img/figB_analog.png', C1, y, COLW,
        '그림 2. 후보(왼쪽)와 실험 근거가 있는 유사체. 음영은 서로 다른 부분이다.',
        cap_size=AUX) + 0.3
y = block(sl, C1, y, COLW, [
  ([('SMILES  ', True, GREY),
    ('CC(=CCC1=C(C2=CC=CC=C2N1)C[C@H]3C(=O)N4CCC[C@H]4C(=O)N3)C', False, INK)],
   AUX, 1.08, 0, 2),
  ([('InChIKey  ', True, GREY),
    ('GLWYBXPXOSKQAW-OALUTQOASA-N', False, INK),
    ('   PubChem CID 9863281', False, GREY)], 13.5, 1.08, 0, 5),
  ([('유사체 Tryprostatin A와 비교. ', True, NAVY),
    ('Tanimoto 0.754 (Morgan r2·2048) · 크기비 0.93 · 둘 다 (3S,8aS).', False, INK)],
   SB, 1.12, 0, 5),
  ('후보 분자 전체(중원자 26개)가 유사체 안에 그대로 들어 있고, 유사체는 거기에 '
   '메톡시 하나만 더 달렸다.', SB, 1.1, 0, 0),
])

y = section(sl, C1, y, COLW, '표적 (수용체) — LXRα (NR1H3)', '3.')
y = table(sl, C1, y, COLW, ['항목', '내용'],
  # PDB ID 는 윗줄과 참고문헌에만 있었다. 표적을 소개하는 표에 없으면
  # 찾는 사람이 표부터 본다. 해상도는 내려받은 3IPS.cif 의
  # _refine.ls_d_res_high 값이다.
  [['유전자 / UniProt', 'NR1H3 / Q13133 (447 잔기)'],
   ['쓴 구조', 'PDB 3IPS 체인 A — X선 2.26 Å, 작용제 O90 공결정'],
   ['종류', '옥시스테롤 리간드 핵수용체'],
   ['작동 방식', 'RXR과 이형이합체 → DR4 요소'],
   ['주요 기능', '콜레스테롤 항상성 조절'],
   ['발현 부위', '간 · 신장 · 장']],
  [8.4, 19.0], fs=TB, hfs=TB, rh=1.45, hh=1.5) + 0.4
y = block(sl, C1, y, COLW, [
  ('LXRα 작용제는 ABCA1을 올려 콜레스테롤 역수송을 촉진하므로 '
   '죽상동맥경화의 표적으로 연구된다 (Savla 2022).', SB, 1.1, 0, 0),
])
y = section(sl, C1, y, COLW, '유사체의 LXRα 실험 근거', '4.')
y = block(sl, C1, y, COLW, [
  ([('유사체 Tryprostatin A — 실험 근거 있음', True, NAVY)], SB, 1.08, 0, 0),
], gap_after=0.22)
y = table(sl, C1, y, COLW, ['측정', '값', '조건'],
  [['결합상수 Kd', '10.2 nM', 'SPR, 전장 인간 LXRα'],
   ['ABCA1 mRNA', '2.05 배', 'HepG2, 25 µM, 24 h'],
   ['CYP7A1 mRNA', '5.01 배', 'HepG2, 25 µM, 24 h']],
  [7.4, 5.6, 14.4], fs=TB, hfs=TB, rh=1.2, hh=1.3) + 0.3
y = block(sl, C1, y, COLW, [
  ('Fang Y 외. J Nat Prod. 2024;87:322-331. PMID 38334086', 14, 1.1, 0, 7),
  ([('후보 Tryprostatin B는 실험 근거가 없다. ', True, NAVY),
    ('원 논문 보충자료의 205종 라이브러리 전체를 대조해도 없었다.', False, INK)],
   SB, 1.12, 0, 4),
  ('그 목록에는 프레닐 자리가 다른 자리이성질체는 있었으나 후보 자신은 없었다.',
   SB, 1.1, 0, 4),
  ('ChEMBL 입체이성질체 4종 LXRα 활성 0건, PubMed 54편 중 LXR 0편이다.',
   SB, 1.1, 0, 0),
], gap_after=0.62)

assert y < BODY_BOT, '1단이 넘쳤다 (%.1f > %.1f)' % (y, BODY_BOT)
print('1단 끝 %.1f cm' % y)

# =====================  2단  =====================
y = BODY_TOP
y = section(sl, C2, y, COLW, '재료 및 방법', '5.', gap=0)
y = block(sl, C2, y, COLW, [
  ([('시료. ', True, NAVY),
    ('북한산 백운대 코스 화강암 지형 옆(채집지점 24)의 토양에서 분리한 미생물 '
     '배양 추출물 BHM24-1.', False, INK)],
   SB, 1.12, 0, 0),
], gap_after=0.45)
y = pic(sl, 'img/p_sample.png', C2, y, COLW,
        '그림 3. (가) 시료를 채집한 지점. (나) 후보 선별 경로 — 각 단계를 지난 물질 수.', cap_size=AUX) + 0.45
y = table(sl, C2, y, COLW, ['단계', '도구 · 설정'],
  # '게이트 8 항목' 은 우리가 센 숫자일 뿐 읽는 사람에게는 아무 말도 아니다.
  [['피크 검출', 'MZmine 4 — BPC·EIC'],
   ['구조 주석', 'SIRIUS 6.5.4 + CSI:FingerID — 상위 10건'],
   ['유사체 조사', 'ChEMBL · PubChem · PubMed — 실험 근거 확인'],
   ['수용체 정리', 'Biopython 1.89 — 체인 A, 물·이온 제거'],
   ['수소 추가', 'Reduce −BUILD (1,829개)'],
   ['변환', 'Meeko 0.8.0 → PDBQT'],
   ['리간드', 'RDKit 2026.09 — ETKDG → MMFF 최적화'],
   ['그리드 상자', '중심 = O90 무게중심 · 크기 26 Å과 34 Å 두 가지'],
   ['도킹', 'Vina 1.2.7 · exhaustiveness 32 · seed 42 · 포즈 10개'],
   ['상호작용', 'PLIP 3.0.2']],
  [7.0, 20.4], fs=TB, hfs=TB, rh=1.16, hh=1.3) + 0.2
y = section(sl, C2, y, COLW, '재도킹 검증', '6.')
y = pic(sl, 'img/p_valid.png', C2, y, COLW,
        '그림 4. 공결정 리간드 O90을 같은 설정으로 다시 도킹한 결과.', cap_size=AUX) + 0.6
y = table(sl, C2, y, COLW, ['검증 항목', '26 Å', '34 Å'],
  [['결정 좌표와 RMSD', '0.852 Å', '0.888 Å'],
   ['기준 중심까지 거리', '0.37 Å', '0.33 Å'],
   ['4 Å 이내 원자', '32/32', '32/32']],
  [13.4, 7.0, 7.0], fs=TB, hfs=TB, rh=1.45, hh=1.5) + 0.4
y = block(sl, C2, y, COLW, [
  ([('두 상자 모두 2 Å 기준을 통과했다.', True, NAVY),
    (' 이 설정으로 결정 포즈를 되찾을 수 있다는 뜻이다.', False, INK)], SB, 1.12, 0, 0),
])

y = section(sl, C2, y, COLW, '도킹 결과', '7.')
y = table(sl, C2, y, COLW, ['리간드 (상자)', 'Vina', '중심거리', '4 Å'],
  [['O90 재도킹 (검증)', '−10.436', '0.37 Å', '32/32'],
   ['Tryprostatin B (후보)', '−10.225', '2.58 Å', '26/26'],
   ['Tryprostatin A (유사체)', '−9.997', '1.42 Å', '28/28']],

  [10.8, 6.0, 5.4, 5.2], fs=TB, hfs=TB, rh=1.35, hh=1.4) + 0.4
y = pic(sl, 'img/p_pose3d.png', C2, y, COLW,
        '그림 5. 후보의 도킹 최상위 포즈. 자주색이 O90과 공유하는 잔기 6개.',
        cap_size=AUX) + 0.2
y = block(sl, C2, y, COLW, [
  ('• 후보의 모든 중원자(26/26)가 공결정 리간드에서 4 Å 이내다. 26 Å 상자 결과이며 '
   '34 Å으로 넓혀도 같은 포즈다 (RMSD 0.110 Å).', SB, 1.1, 0, 0),
], gap_after=1.0)

print('2단 끝 %.1f cm' % y)

# =====================  3단  =====================
y = BODY_TOP
y = section(sl, C3, y, COLW, '상호작용 분석 (PLIP)', '8.', gap=0)
y = pic(sl, 'img/p_2d_interaction.png', C3, y, COLW,
        '그림 6. 후보의 PLIP 접촉 15건(잔기 14개). 색은 상호작용 종류, 진한 테두리는 O90과 공유하는 잔기 6개.',
        cap_size=AUX) + 0.2
y = block(sl, C3, y, COLW, [
  ([('작용 스위치 His421. ', True, NAVY),
    ('수용체를 켜진 모양으로 붙잡는 His–Trp 스위치는 LXRβ 구조에서 보고되었다 '
     '(Williams 외 2003). 서열을 맞추면 LXRα에서 그 자리가 His421–Trp443이다. '
     '공결정 작용제와 후보는 여기에 수소결합을 만들었고, 유사체는 만들지 않았다.',
     False, INK)], SB, 1.12, 0, 6),
], gap_after=0.12)
y = table(sl, C3, y, COLW, ['리간드', 'His421 수소결합', 'D–A 거리'],
  [['O90 공결정 (실측)', '있음', '3.66 Å'],
   ['Tryprostatin B (후보)', '있음', '2.78 Å'],
   ['Tryprostatin A (유사체)', '없음', '—']],
  [11.4, 9.0, 7.0], fs=TB, hfs=TB, rh=1.2, hh=1.3) + 0.3
y = block(sl, C3, y, COLW, [
  ('수소를 Reduce로 붙이지 않으면 세 경우 모두 이 결합이 잡히지 않는다. '
   '도킹 포즈에서 관찰된 기하학적 접촉일 뿐, 스위치를 작동시킨다는 증거는 아니다.',
   SB, 1.1, 0, 0),
], gap_after=0.7)
y = pic(sl, 'img/p_contacts4.png', C3, y, COLW,
        '그림 7. 세 리간드의 접촉 잔기 비교 (최상위 포즈). 검은 테두리는 후보가 '
        '공결정과 공유하는 6개다. 칸의 글자는 상호작용 종류다.',
        cap_size=AUX) + 0.2
y = block(sl, C3, y, COLW, [
  ([('접촉 잔기 수 ', True, NAVY),
    ('O90 8 · 후보 14 · 유사체 11,  ', False, INK),
    ('O90과 공유 ', True, NAVY), ('후보 6 · 유사체 4', False, INK)],
   SB, 1.12, 0, 3),
  # 어떤 종류의 상호작용이 몇 건인지는 그림 7 의 범례에만 있었다.
  # 그림을 못 읽어도 알 수 있게 글로도 적는다.
  ([('상호작용 종류 ', True, NAVY),
    ('후보 15건은 소수성 14 · 수소결합 1. π-스택과 염다리는 없다.', False, INK)],
   SB, 1.12, 0, 5),
  ([('유사체가 양성 대조다. ', True, NAVY),
    ('LXRα 결합이 실험으로 확인된 물질이다. 둘 다 포켓에 들어갔고 점수로는 구분되지 '
     '않는다 (−10.2 대 −10.0).', False, INK)], SB, 1.1, 0, 5),
  # 노트북 22 단계가 포즈를 전부 세어 내놓는 값이다. 1 위 포즈 하나로
  # 결론을 내면 운 좋은 한 포즈일 수 있어서 다 세어 본다.
  ([('겹치는 잔기 수는 최상위 포즈 하나만 본 값이다. ', True, AMBER),
    ('포즈를 다 보면 His421에 3.5 Å 이내로 닿는 것이 후보 4/10 · 유사체 2/10 · '
     'O90 재도킹 3/9이고, O90조차 최상위 포즈에서는 놓친다(4.32 Å).',
     True, AMBER)], SB, 1.08, 0, 0),
])

y = section(sl, C3, y, COLW, '계산 예측의 한계', '9.')
lims = [
 ('물질 미확정', '같은 질량의 다른 구조일 수 있다. 질량분석만으로는 가릴 수 없고 표준품 대조가 필요하다.'),
 ('짝이 되는 단백질이 다르다', '3IPS 결정에는 LXRα 두 분자가 서로 짝지어 있다(동형이합체). 몸 안에서 LXRα는 RXR이라는 다른 단백질과 짝을 이룬다(이형이합체). 주머니 자체는 같지만 주변 환경은 실제와 다르다.'),
 # 수업 자료(13주차)는 복합체를 만들 때 리간드 수소를 빼고 수용체도 Reduce
 # 전 파일을 쓴다. 여기서는 수용체만 Reduce 를 거친 것으로 바꿨다. 그래서
 # 수소 출처가 양쪽이 다르다 — 적어 두는 편이 맞다.
 ('수소 위치는 계산값', '단백질 쪽 수소는 Reduce가, 리간드 쪽 수소는 PLIP의 '
  'openbabel이 붙였다. His421 수소결합은 그 배치에서 성립하는 접촉이다.'),
 ('실험으로 확인한 것은 아니다', 'Vina는 단백질을 굳은 것으로 보고 물을 지운 채 계산한다. 후보를 좁히는 것이 이 방법의 몫이고, 결합 여부는 SPR과 세포 실험으로 확인해야 한다.'),
]
y = block(sl, C3, y, COLW,
  [([('• ' + t + '  ', True, DARK), (d, False, INK)], 15, 1.08, 3, 0) for t, d in lims],
  )

y = section(sl, C3, y, COLW, '결론', '10.')
y = block(sl, C3, y, COLW, [
  ('재도킹 검증(RMSD 0.852 Å)을 통과한 조건에서 후보를 도킹한 결과, 모든 중원자가 '
   '공결정 리간드에서 4 Å 이내인 포즈를 얻었고 접촉 잔기 6개(작용 스위치 His421 포함)를 '
   '공유했다.', SB, 1.14, 0, 6),
  ([('LXRα 결합 여부를 실험으로 확인할 가치가 있는 후보다.', True, NAVY)],
   B, 1.14, 0, 5),
  ([('계산으로 본 것이다. ', True, RED),
    ('실제로 결합하는지, 어떻게 작동하는지는 실험으로 확인해야 한다.',
     True, RED)], SB, 1.1, 0, 0),
], gap_after=0.3)

print('   (참고문헌 앞 %.1f cm)' % y)
# 참고문헌은 ⑩ 바로 뒤에 붙인다. 맨 아래에 고정해 두면 그 사이가
# 구멍으로 남는다. 남는 자리는 단 맨 끝에 모이는 편이 낫다.
y += 1.6
y = block(sl, C3, y, COLW, [
  ('참고문헌 및 도구', AUX, 1.1, 0, 3),
  # 한 줄에 하나씩. 가운뎃점으로 이어 붙이면 어디서 끊기는지 몰라
  # 저자와 저널이 엉켜 보인다. 줄 수는 늘지만 한 건씩 눈에 들어온다.
  # 서지는 PubMed 에서 받아 적어 둔 파일에서 만든다. 손으로 옮겨 적으면
  # 권·호·쪽이 틀려도 모른다. 논문 제목까지 넣는다 — 무엇을 인용했는지
  # 제목 없이는 알 수 없다.
  *[('· %s 외. %s. %s. %s;%s(%s):%s. PMID %s'
     % (_r['au'], _r['title'].rstrip('.'), _r['journal'], _r['year'],
        _r['vol'], _r['issue'], _r['pages'], _r['pmid']), REF, 1.08, 0,
     4 if _i == len(_REFS) - 1 else 2)
    for _i, _r in enumerate(_REFS)],
  ('도구: MZmine · SIRIUS 6.5.4 · RDKit · Meeko 0.8.0 · Vina 1.2.7 · PLIP 3.0.2 · py3Dmol',
   REF, 1.1, 0, 0),
])
print('3단 끝 %.1f cm   (한계 %.1f)' % (y, BODY_BOT))


# ---- 맨 아래 두 줄 ----
# 노트북 주소와 AI 문구는 어느 한 단에 속한 말이 아니라 포스터 전체에
# 붙는 말이다. 단 안에 두면 3단만 길어지고, 그 자리는 그림 6 이 쓰는 편이
# 낫다. 아래 띠에는 두 줄이 들어간다.
#
# 드라이브 사본 주소. Colab 에서 '파일 > 드라이브에 사본 저장' 한 뒤
# 주소창의 colab.research.google.com/drive/... 를 아래에 넣으면 된다.
# 비워 두면 그 줄이 나오지 않는다. 공유는 '링크가 있는 모든 사용자 - 뷰어'.
DRIVE_URL = ''

# 주소 글자에는 진짜 링크를 건다. 인쇄물에서는 소용없지만 PDF 나 화면으로
# 볼 때는 긴 주소를 손으로 옮겨 적지 않아도 된다. (글자, 굵게, 걸 주소)
_NB_URL = ('https://colab.research.google.com/github/KNY1029/'
           'basic-ai-drug-lab-final/blob/main/TryprostatinB_LXRa_Docking_PLIP.ipynb')
_link = [('Colab 노트북 — ', True, None),
         (_NB_URL.replace('https://', ''), False, _NB_URL)]
if DRIVE_URL:
    _link += [('    드라이브 사본 — ', True, None),
              (DRIVE_URL.replace('https://', ''), False, DRIVE_URL)]
else:
    print('   (!) DRIVE_URL 이 비어 있다 — 드라이브 줄은 넣지 않았다')
# 바닥 띠가 118.69 cm 에서 시작한다. 두 줄은 그 위에 들어가야 한다.
_tb = sl.shapes.add_textbox(Cm(MARGIN), Cm(117.05), Cm(W - MARGIN * 2), Cm(0.62))
_tf = _tb.text_frame
_tf.margin_left = _tf.margin_right = _tf.margin_top = _tf.margin_bottom = 0
_pp = _tf.paragraphs[0]
for _t, _b, _u in _link:
    _r = _pp.add_run(); _r.text = _t
    if _u:
        _r.hyperlink.address = _u
    _r.font.size = Pt(11); _r.font.bold = _b
    _r.font.name = '맑은 고딕'
    # 링크를 걸면 파워포인트가 테마의 링크 색으로 덮어쓴다. 포스터 색을
    # 지키려고 글자색을 뒤에 다시 박는다.
    _r.font.color.rgb = NAVY if _b else INK

_tb = sl.shapes.add_textbox(Cm(MARGIN), Cm(117.90), Cm(W - MARGIN * 2), Cm(0.62))
_tf = _tb.text_frame
_tf.margin_left = _tf.margin_right = _tf.margin_top = _tf.margin_bottom = 0
_pp = _tf.paragraphs[0]
for _t, _b, _s in (('AI 활용·검증 — ', True, 10),
                   ('구조 예측 SIRIUS, 정리·코드는 생성형 AI. 숫자는 전부 원본에서 '
                    '다시 계산하고 인용은 원문을 확인했다.', False, 10)):
    _r = _pp.add_run(); _r.text = _t
    _r.font.size = Pt(_s); _r.font.bold = _b
    _r.font.name = '맑은 고딕'
    _r.font.color.rgb = NAVY if _b else INK
print('맨 아래 두 줄 — 노트북 주소 · AI 문구')

prs.save('TryprostatinB_LXRa_최종포스터.pptx')
# 어느 글상자를 어디에 얼마나 크게 그렸는지 적어 둔다.
# 높이맞추기.py 가 이 파일을 보고 실제 글 높이를 재어 돌려준다.
dump_log()
print('저장 완료')
