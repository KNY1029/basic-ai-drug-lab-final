# -*- coding: utf-8 -*-
"""접촉 잔기 비교 그림 — 세 리간드(공결정 O90 / 후보 / 유사체)를 한 장에.
칸 색이 상호작용 종류를 나타낸다. PLIP 1위 포즈 기준."""
import io
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.font_manager as fm
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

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
plt.rcParams['axes.unicode_minus'] = False

# Okabe-Ito 색맹 안전 팔레트 — 적록색약에서도 네 색이 서로 구분된다
# 색은 그림 5와 같은 규약을 쓴다 (13주차 p.56 의 상호작용 종류별 색).
HYD  = '#F0C2DF'   # 소수성
HB   = '#2FBF3F'   # 수소결합
PI   = '#EE7FC0'   # π-스택
SALT = '#F6A623'   # 염다리
MARK = '#000000'   # 공유 잔기 테두리 — 칸 색 어느 것과도 겹치지 않게 검정
EMPTY = '#F2F5F8'

# PLIP 최상위 포즈 결과 — XML 에서 뽑아 둔 표를 그대로 읽는다
import csv
KEYS = ['O', 'B', 'A', 'I']
DATA = {}
with io.open('plip_contacts.csv', encoding='utf-8-sig') as f:
    for row in csv.DictReader(f):
        cols = [c for c in row if c != '잔기']
        cell = {}
        for k, c in zip(KEYS, cols):
            v = row[c].strip()
            if not v:
                continue
            kinds = {x.strip() for x in v.split(',')}
            if '수소결합' in kinds and '소수성' in kinds:
                cell[k] = 'hb'
            elif '수소결합' in kinds:
                cell[k] = 'b'
            elif 'π-스택' in kinds:
                cell[k] = 'p'
            elif '염다리' in kinds:
                cell[k] = 's'
            else:
                cell[k] = 'h'
        DATA[row['잔기']] = cell

COLOR = {'h': HYD, 'b': HB, 'hb': HYD, 'p': PI, 's': SALT}
# 연분홍 칸 위의 흰 글자는 읽히지 않는다. 칸 색이 밝으면 글자를 어둡게 쓴다.
def ink(hexcol):
    r, g, bl = (int(hexcol[i:i+2], 16) / 255 for i in (1, 3, 5))
    return '#FFFFFF' if (0.299*r + 0.587*g + 0.114*bl) < 0.62 else '#133331'
MARKCH = {'h': 'H', 'b': 'B', 'hb': 'H', 'p': 'P', 's': 'S'}   # 칸에 적는 글자
SECOND = {'hb': HB}          # 소수성 + 수소결합 둘 다인 칸

ROWS = [('O', 'O90 공결정 (실측)'),
        ('B', 'Tryprostatin B  후보'),
        ('A', 'Tryprostatin A  유사체')]
# 세 리간드 중 아무도 닿지 않는 잔기는 칸만 비어 남으므로 뺀다.
RES = [r for r in DATA if any(DATA[r].get(k) for k, _ in ROWS)]
# 표에서 뽑는다. O90 칸과 후보 칸이 둘 다 찬 줄이 공유 잔기다.
SHARED = {r for r in DATA if DATA[r].get('O') and DATA[r].get('B')}
print('표에서 뽑은 공유 잔기 %d개: %s' % (len(SHARED), ', '.join(sorted(SHARED))))

fig, ax = plt.subplots(figsize=(17.0, 4.8))
for i, (key, label) in enumerate(ROWS):
    for j, r in enumerate(RES):
        v = DATA[r].get(key)
        ax.add_patch(Rectangle((j, -i), 1, 1, facecolor=COLOR.get(v, EMPTY),
                               edgecolor='white', linewidth=2.6))
        if v in SECOND:      # 두 종류가 함께 있는 칸은 위아래로 반씩 나눈다
            ax.add_patch(Rectangle((j, -i + 0.5), 1, 0.5, facecolor=SECOND[v],
                                   edgecolor='white', linewidth=2.6))
        # 색만으로 구분하지 않는다. Okabe-Ito는 적록 색각 이상을 위한 팔레트라
        # 청색맹에서는 수소결합(주황)과 π-스택(자주)이 거의 같은 색이 된다
        # (색 거리 2.7). 글자를 같이 넣으면 색각에 상관없이, 흑백으로 복사해도
        # 읽을 수 있다.
        if v:
            ax.text(j + 0.5, -i + (0.25 if v in SECOND else 0.5), MARKCH[v],
                    ha='center', va='center', fontsize=17, fontweight='bold',
                    color=ink(COLOR.get(v, EMPTY)), zorder=4)
            if v in SECOND:
                ax.text(j + 0.5, -i + 0.75, MARKCH['b'], ha='center', va='center',
                        fontsize=13, fontweight='bold', color=ink(SECOND[v]), zorder=4)

# 후보가 공결정과 공유하는 잔기 열 강조
for j, r in enumerate(RES):
    if r in SHARED:
        ax.add_patch(Rectangle((j, -3), 1, 4, fill=False,
                               edgecolor=MARK, linewidth=2.4, zorder=5))

ax.set_xlim(0, len(RES)); ax.set_ylim(-len(ROWS) + 1, 1)
ax.set_xticks([j + 0.5 for j in range(len(RES))])
ax.set_xticklabels([r.capitalize() for r in RES], rotation=60, ha='right', fontsize=20)
for t, r in zip(ax.get_xticklabels(), RES):
    if r in SHARED:
        t.set_color(MARK); t.set_fontweight('bold')
ax.set_yticks([-i + 0.5 for i in range(len(ROWS))])
ax.set_yticklabels([l for _, l in ROWS], fontsize=22)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)

leg = [Line2D([], [], marker='s', ls='', ms=15, mfc=HYD,  mec='none', label='H 소수성'),
       Line2D([], [], marker='s', ls='', ms=15, mfc=HB,   mec='none', label='B 수소결합'),
       Line2D([], [], marker='s', ls='', ms=15, mfc=PI,   mec='none', label='P π-스택'),
       Line2D([], [], marker='s', ls='', ms=15, mfc=SALT, mec='none', label='S 염다리'),
       Line2D([], [], marker='s', ls='', ms=15, mfc='none', mec=MARK, mew=2.2,
              label='후보가 공결정과 공유하는 6개')]
ax.legend(handles=leg, loc='upper center', bbox_to_anchor=(0.5, 1.26),
          ncol=5, frameon=False, fontsize=20, handletextpad=0.5, columnspacing=1.6)

fig.tight_layout()
import json as _json
# 열쇠를 lab.split()[0] 로 잡으면 'Tryprostatin B' 와 'Tryprostatin A' 가
# 똑같이 'Tryprostatin' 이 되어 하나가 덮인다. 칸 이름을 그대로 쓴다.
_n = {'리간드별_접촉잔기수': {lab: sum(1 for r in RES if DATA[r].get(k))
                              for k, lab in ROWS},
      '공유_잔기수': len(SHARED)}
_json.dump(_n, open('img/_fignums_contacts4.json', 'w', encoding='utf-8'),
           ensure_ascii=False, indent=1)
print('그림 숫자 기록:', _n)
fig.savefig('img/p_contacts4.png', dpi=165, bbox_inches='tight')
print('img/p_contacts4.png 저장')
