# -*- coding: utf-8 -*-
"""후보 선별 경로 — 가로로 좁아지는 띠 하나. 자리를 가장 적게 쓴다.

수는 모두 원본 표에서 세어 온다. 여기 적어 두지 않는다.
색은 수업 포스터 양식의 남색 한 계열로 밝기만 바꾼다.
"""
import csv, io, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

plt.rcParams.update({'font.family': 'Malgun Gothic', 'axes.unicode_minus': False})
D = Path('D:/기초ai신약실습/파이프라인정리20261222')

def rows(f, sep=','):
    return list(csv.DictReader(io.open(D / f, encoding='utf-8-sig'), delimiter=sep))

GATE = rows('03품질게이트/stage3allfeaturesgate.csv')
p8 = [r for r in GATE if (r.get('통과게이트수') or '').strip() == '8']
lip = [r for r in p8 if (r.get('지질_계면활성제') or '').strip() == 'True']
n_struct = len(rows('04후보선별/선별후보화합물.csv'))
n_t16 = len(rows('05표적문헌조사/표적조사필요16.csv'))
n_evid = len({r['후보'] for r in rows('05표적문헌조사/16개유사체표적.csv')})

STEPS = [(len(GATE),        'LC-MS\nfeature'),
         # 8 개 게이트가 보는 것은 둘이다 — 이 피크가 진짜로 거기 있었는가
         # (RT 일치 · 세기 · 피크 모양 · 질량오차 · 국소 지배도) 와, MS2 가
         # 구조를 맞힐 만큼 좋은가 (조각 수 · 전구체 비중 · SIRIUS 설명력).
         # 칸에는 몇 개를 통과했는지가 아니라 무엇을 거르려 했는지를 적는다.
         (len(p8),          '구조를 볼 만한\n피크'),
         (len(p8)-len(lip), '지질\n제외'),
         (n_struct,         'SIRIUS\n구조 후보'),
         (n_t16,            '표적 조사\n대상'),
         (n_evid,           '유사체에\n활성 자료'),
         (1,                'Tryprostatin B\n선택')]
print('단계:', [(n, l.replace('\n', ' ')) for n, l in STEPS])

NAVY = '#1D4E4B'
SH = ['#CBDDD9', '#B2CCC7', '#99BBB4', '#80AAA2', '#67998F', '#4E887D', '#1D4E4B']

NAVY = '#1D4E4B'
SH = ['#CBDDD9', '#B2CCC7', '#99BBB4', '#80AAA2', '#67998F', '#4E887D', '#1D4E4B']

# 숫자는 도형 안에 크게 넣는다. 이름표는 한글 구절이라 안에 넣으면
# 읽을 수 없을 만큼 작아져서 도형 아래에 둔다.
fig, ax = plt.subplots(figsize=(5.9, 1.62), dpi=300)
ax.set_xlim(0, 100); ax.set_ylim(-1.62, 1.08); ax.axis('off')

k = len(STEPS)
xs = np.linspace(1.2, 98.8, k + 1)
GAPX, TIP = 0.40, 1.2                       # 칸 사이 틈, 화살촉 길이
for i, (n, lab) in enumerate(STEPS):
    x0, x1 = xs[i] + GAPX / 2, xs[i + 1] - GAPX / 2
    # 왼쪽이 높고 오른쪽이 낮은 화살표 꼴. 글자가 들어갈 만큼은 남긴다.
    h0 = 1.00 - 0.40 * (i / (k - 1))
    h1 = 1.00 - 0.40 * ((i + 1) / (k - 1))
    ax.add_patch(Polygon([(x0, h0), (x1 - TIP, h1), (x1, 0), (x1 - TIP, -h1),
                          (x0, -h0), (x0 + (TIP if i else 0), 0)],
                         closed=True, fc=SH[i], ec='white', lw=1.4, zorder=2))
    cx = (x0 + x1) / 2 - TIP / 3
    ax.text(cx, 0, f'{n:,}', ha='center', va='center',
            fontsize=10.5, fontweight='bold', zorder=3,
            color='white' if i >= 4 else NAVY)
    ax.text(cx, -1.20, lab, ha='center', va='center',
            fontsize=6.4, color='#333333', linespacing=1.25, zorder=3)

fig.subplots_adjust(left=0.002, right=0.998, top=0.995, bottom=0.005)
fig.savefig('img/p_funnel.png', dpi=300, facecolor='white')
from PIL import Image
print('저장: img/p_funnel.png', Image.open('img/p_funnel.png').size)
json.dump({'단계별_수': {l.replace('\n', ' '): n for n, l in STEPS},
           '지질_제외된_수': len(lip)},
          open('img/_fignums_funnel.json', 'w', encoding='utf-8'),
          ensure_ascii=False, indent=1)
