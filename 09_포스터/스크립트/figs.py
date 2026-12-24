# -*- coding: utf-8 -*-
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import numpy as np, pandas as pd

import io as _bio, numpy as _np
from PIL import Image as _PILI
# 글꼴. 한글 글꼴 하나만 걸면 그 글꼴에 없는 글자가 네모로 나온다 —
# 리눅스의 NanumGothic 에는 'Å' 가 없다. 한글과 Å 이 한 문장에 섞여 있어
# 글꼴을 통째로 바꿀 수도 없다. matplotlib 은 font.family 가 목록일 때만
# 글자 단위로 뒤 글꼴에 넘긴다 (sans-serif 목록 방식은 넘기지 않는다).
_KO = ('Malgun Gothic', 'MalgunGothic', '맑은 고딕', 'NanumGothic', 'NanumBarunGothic')
_names = [f.name for f in fm.fontManager.ttflist]
_fam = [n for n in _KO if n in _names][:1] + ['DejaVu Sans']
plt.rcParams['font.family'] = _fam
plt.rcParams['axes.unicode_minus'] = False

def _ink(ch):
    _f = plt.figure(figsize=(1.4, 1.0), dpi=60); _f.text(.05, .25, ch, fontsize=34)
    _b = _bio.BytesIO(); _f.savefig(_b, format='png'); plt.close(_f)
    return _np.asarray(_PILI.open(_b).convert('L')) < 128

# 목록에 있다고 그려지는 것은 아니다. 어느 글꼴에도 없는 글자는 네모로
# 나오므로, 확인할 글자가 그 네모와 같으면 깨진 것이다.
for _ch in ('Å', 'π'):
    if _np.array_equal(_ink(_ch), _ink('\ue000')):
        raise RuntimeError('%s 가 %s 에서 네모로 나온다' % (_ch, _fam))
print('글꼴:', ' > '.join(_fam))
# 주색 한 계열의 밝기 차이로만 구분한다. 색상을 더 늘리지 않는다.
NAVY, BLUE, GREY, RED = '#1D4E4B', '#99BBB4', '#9aa7b4', '#A44A28'
BIG, MED, SML = 30, 26, 22

# ── 숫자는 전부 표에서 읽는다. 여기에 손으로 적지 않는다 ───────────────
SUM = pd.read_csv('../run3/out/docking_summary.csv', encoding='utf-8-sig')
SUM = SUM.set_index(SUM.columns[0])
BOX = pd.read_csv('../run3/out/box_rmsd.csv', encoding='utf-8-sig')
BOX = BOX.set_index(BOX.columns[0])

def vina(job):   return float(SUM.loc[job, 'Vina (kcal/mol)'])
def cdist(job):  return float(SUM.loc[job, '기준중심거리 (A)'])
def xrmsd(job):  return float(SUM.loc[job, '결정과 RMSD (A)'])
def brmsd(lig):  return float(BOX.loc[lig, '26A-34A 포즈 RMSD (A)'])

J_O90, J_O34 = 'O90 재도킹 26 A (검증)', 'O90 재도킹 34 A (검증)'
J_B, J_A = 'Tryprostatin B 26 A', 'Tryprostatin A 26 A (유사체)'

# ---------- 그림 4: 도킹 점수 ----------
labels = ['O90\n(공결정 작용제)', 'Tryprostatin B\n(후보)', 'Tryprostatin A\n(유사체)']
vals = [vina(J_O90), vina(J_B), vina(J_A)]
fig, ax = plt.subplots(figsize=(10.5, 7.6))
bars = ax.bar(labels, vals, color=[GREY, NAVY, BLUE], width=0.58,
              edgecolor='white', linewidth=2)
for b, v in zip(bars, vals):
    ax.text(b.get_x()+b.get_width()/2, v-0.30, '%.2f' % v, ha='center', va='top',
            fontsize=BIG, fontweight='bold', color='white')
ax.set_ylabel('Vina 결합에너지 (kcal/mol)', fontsize=MED, labelpad=12)
ax.set_ylim(-11.6, 0); ax.tick_params(labelsize=SML)
ax.set_xticklabels(labels, fontsize=SML)
ax.grid(axis='y', alpha=0.28, linewidth=1.2); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.set_title('상자 26 Å · exhaustiveness 32 · 동일 조건', fontsize=SML, color='#555', pad=14)
fig.tight_layout(); fig.savefig('img/p_scores.png', dpi=170); plt.close(fig)

# ---------- 그림 3: 재도킹 검증 ----------
fig, axes = plt.subplots(1, 3, figsize=(21.0, 7.4))
ax = axes[0]
_rd = [xrmsd(J_O90), xrmsd(J_O34)]
b = ax.bar(['상자 26 Å','상자 34 Å'], _rd, color=NAVY, width=0.5,
           edgecolor='white', linewidth=2)
for bb, v in zip(b, _rd):
    ax.text(bb.get_x()+bb.get_width()/2, v+0.06, '%.3f' % v, ha='center',
            fontsize=BIG, fontweight='bold', color=NAVY)
ax.axhline(2.0, color=RED, ls='--', lw=3)
ax.text(0.5, 2.09, '합격 기준 2 Å', color=RED, fontsize=MED, fontweight='bold', ha='center')
ax.set_ylim(0, 2.65); ax.set_ylabel('결정 좌표와 RMSD (Å)', fontsize=MED, labelpad=10)
ax.set_title('재도킹 포즈와 결정 좌표의 차이', fontsize=MED, fontweight='bold', pad=14)
ax.tick_params(labelsize=SML); ax.grid(axis='y', alpha=0.28); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)

ax = axes[1]
names = ['O90\n(재도킹)', 'Tryprostatin B\n(후보)', 'Tryprostatin A\n(유사체)']
d = [cdist(J_O90), cdist(J_B), cdist(J_A)]
b = ax.bar(names, d, color=[GREY, NAVY, BLUE], width=0.46, edgecolor='white', linewidth=2)
for bb, v in zip(b, d):
    ax.text(bb.get_x()+bb.get_width()/2, v+0.07, '%.2f' % v, ha='center',
            fontsize=BIG, fontweight='bold', color='#333')
ax.set_ylim(0, 3.2); ax.set_ylabel('공결정 리간드 중심까지 (Å)', fontsize=MED, labelpad=10)
ax.set_title('최상위 포즈와 결정 리간드 중심의 거리', fontsize=MED, fontweight='bold', pad=14)
ax.tick_params(labelsize=SML); ax.set_xticklabels(names, fontsize=18)
ax.grid(axis='y', alpha=0.28); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)

# 세 번째 칸: 상자 크기를 바꿔도 같은 포즈가 나오는가
ax = axes[2]
nm3 = ['O90\n(재도킹)', 'Tryprostatin B\n(후보)', 'Tryprostatin A\n(유사체)']
r3 = [brmsd('O90_redock'), brmsd('TryprostatinB'), brmsd('TryprostatinA')]
b = ax.bar(nm3, r3, color=[GREY, NAVY, BLUE], width=0.46, edgecolor='white', linewidth=2)
for bb, v in zip(b, r3):
    ax.text(bb.get_x()+bb.get_width()/2, v+0.022, '%.3f' % v, ha='center',
            fontsize=BIG, fontweight='bold', color='#333')
ax.set_ylim(0, 0.95); ax.set_ylabel('26 Å 포즈와 34 Å 포즈의 RMSD (Å)', fontsize=MED, labelpad=10)
ax.set_title('26 Å 상자와 34 Å 상자의 포즈 차이', fontsize=MED, fontweight='bold', pad=14)
ax.tick_params(labelsize=SML); ax.set_xticklabels(nm3, fontsize=18)
ax.grid(axis='y', alpha=0.28); ax.set_axisbelow(True)
for s_ in ('top','right'): ax.spines[s_].set_visible(False)

fig.tight_layout(w_pad=5.5); fig.savefig('img/p_valid.png', dpi=170); plt.close(fig)

# 그림에 적어 넣은 숫자를 따로 남긴다.
import json as _json
_json.dump({'재도킹_RMSD_Å': {'26 A': _rd[0], '34 A': _rd[1]},
            '공결정중심까지_Å': dict(zip(('O90','후보','유사체'), d)),
            '상자간_포즈RMSD_Å': dict(zip(('O90','후보','유사체'), r3))},
           open('img/_fignums_valid.json', 'w', encoding='utf-8'),
           ensure_ascii=False, indent=1)

# ---------- 그림 5: 접촉 잔기 ----------
df = pd.read_csv('../poster/plip_table.csv', encoding='utf-8-sig')
res = df.iloc[:, 0].tolist()
cols = list(df.columns[1:])
M = np.zeros((len(cols), len(res)))
for i, c in enumerate(cols):
    for j, v in enumerate(df[c].fillna('')):
        if str(v).strip(): M[i, j] = 1
# 공유 잔기도 표에서 뽑는다. O90 칸과 후보 칸이 둘 다 찬 줄이다.
_o, _b = cols[0], cols[1]
SHARED = {str(r) for r, vo, vb in zip(res, df[_o].fillna(''), df[_b].fillna(''))
          if str(vo).strip() and str(vb).strip()}
print('표에서 뽑은 공유 잔기 %d개: %s' % (len(SHARED), ', '.join(sorted(SHARED))))
fig, ax = plt.subplots(figsize=(17.0, 5.2))
ax.imshow(M, aspect='auto', cmap='Blues', vmin=0, vmax=1.5)
ax.set_xticks(range(len(res)))
ax.set_xticklabels([r.capitalize() for r in res], rotation=60, ha='right', fontsize=SML)
for t, r in zip(ax.get_xticklabels(), res):
    if r.upper() in SHARED: t.set_color(RED); t.set_fontweight('bold')
ax.set_yticks(range(len(cols)))
ax.set_yticklabels(['O90 결정 (실측)', 'Tryprostatin B 도킹', 'Tryprostatin A 도킹'],
                   fontsize=MED)
ax.set_xticks(np.arange(-.5, len(res), 1), minor=True)
ax.set_yticks(np.arange(-.5, len(cols), 1), minor=True)
ax.grid(which='minor', color='white', linewidth=2.5)
ax.tick_params(which='minor', length=0)
ax.set_title('칠해진 칸 = 접촉 있음   |   빨간 글씨 = 후보가 O90 결정 포즈와 공유하는 6개',
             fontsize=MED, color='#333', pad=16)
fig.tight_layout(); fig.savefig('img/p_contacts.png', dpi=170); plt.close(fig)
print('포스터용 그림 3장 생성')
