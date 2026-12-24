# -*- coding: utf-8 -*-
"""Tryprostatin B - LXRa 2D 상호작용 다이어그램 (PLIP 결과 기반)"""
import xml.etree.ElementTree as ET
import io
import numpy as np, math
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import matplotlib.font_manager as fm
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDepictor, Draw
from rdkit.Chem.Draw import rdMolDraw2D
RDLogger.DisableLog('rdApp.*')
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

CPLX = '../run3/out/docking_complex_for_PLIP.pdb'
XML  = '../run3/out/out_docking_complex_for_PLIP/docking_complex_for_PLIP_report.xml'
SMI  = 'CC(=CCC1=C(C2=CC=CC=C2N1)C[C@H]3C(=O)N4CCC[C@H]4C(=O)N3)C'
# 공유 잔기는 PLIP 표에서 뽑는다. O90 칸과 후보 칸이 둘 다 찬 줄이다.
import csv as _csv
with io.open('plip_contacts.csv', encoding='utf-8-sig') as _f:
    _rows = list(_csv.reader(_f))
SHARED = {int(''.join(c for c in r[0] if c.isdigit()))
          for r in _rows[1:] if r[1].strip() and r[2].strip()}
print('표에서 뽑은 공유 잔기 %d개: %s' % (len(SHARED), sorted(SHARED)))

# 1) 복합체에서 리간드 원자(번호, 좌표)를 읽는다
serials, coords = [], []
for l in open(CPLX):
    if l.startswith('HETATM') and l[17:20].strip() == 'LIG':
        serials.append(int(l[6:11])); coords.append([float(l[30+8*i:38+8*i]) for i in range(3)])
coords = np.array(coords)
ser2i = {s: i for i, s in enumerate(serials)}
print('리간드 중원자 %d개' % len(serials))

# 2) PDB 좌표 순서를 RDKit 분자에 맞춘다 (3D 좌표로 분자를 만들고 템플릿으로 결합차수 부여)
blk = ''.join(l for l in open(CPLX) if l.startswith('HETATM') and l[17:20].strip() == 'LIG')
raw = Chem.MolFromPDBBlock(blk, removeHs=False, sanitize=False)
tmpl = Chem.MolFromSmiles(SMI)
mol = AllChem.AssignBondOrdersFromTemplate(tmpl, raw)
print('결합차수 부여 성공, 원자 %d개' % mol.GetNumAtoms())
# PDB 순서 == RDKit 원자 순서 (MolFromPDBBlock은 파일 순서를 유지)

# 3) PLIP 상호작용을 읽는다
#    수소결합 거리는 dist_d-a(공여자-수용자 중원자 거리)를 쓴다. PLIP은 dist_h-a
#    (수소-수용자)도 주는데, 3D 그림과 숫자가 엇갈리지 않게 한쪽으로 맞췄다.
#    주의: PLIP의 ligcarbonidx/acceptoridx는 PDB serial과 일치하지 않는다
#    (openbabel 내부 번호라 한 칸씩 어긋난다). 대신 ligcoo 좌표로 원자를 찾는다.
def atom_at(el):
    """<ligcoo> 좌표에 해당하는 리간드 원자 인덱스"""
    if el is None:
        return None
    try:
        p = np.array([float(el.findtext(a)) for a in ('x', 'y', 'z')])
    except (TypeError, ValueError):
        return None
    d = np.linalg.norm(coords - p, axis=1)
    k = int(np.argmin(d))
    return k if d[k] < 0.05 else None

inter = []     # (종류, 잔기번호, 잔기이름, 리간드 원자 인덱스, 거리)
root = ET.parse(XML).getroot()
site = next(s for s in root.iter('bindingsite')
            if s.find('identifiers').findtext('hetid') == 'LIG')
ints = site.find('interactions')

for it in ints.find('hydrophobic_interactions'):
    inter.append(('소수성', int(it.findtext('resnr')), it.findtext('restype'),
                  atom_at(it.find('ligcoo')), float(it.findtext('dist'))))
hb = ints.find('hydrogen_bonds')
if hb is not None:
    for it in hb:
        inter.append(('수소결합', int(it.findtext('resnr')), it.findtext('restype'),
                      atom_at(it.find('ligcoo')), float(it.findtext('dist_d-a'))))
for tag, label in (('pi_stacks', 'π-스택'), ('salt_bridges', '염다리'),
                   ('water_bridges', '물다리'), ('halogen_bonds', '할로겐')):
    g = ints.find(tag)
    if g is None:
        continue
    for it in g:
        inter.append((label, int(it.findtext('resnr')), it.findtext('restype'),
                      atom_at(it.find('ligcoo')), None))
print('상호작용 %d건 (원자 특정 실패 %d건)'
      % (len(inter), sum(1 for x in inter if x[3] is None)))

# 잔기별로 묶는다 (같은 잔기의 여러 접촉은 대표 원자 하나로)
byres = {}
for kind, rn, rt, idx, d in inter:
    k = (rn, rt)
    byres.setdefault(k, {'kinds': set(), 'idxs': [], 'dists': []})
    byres[k]['kinds'].add(kind)
    if idx is not None: byres[k]['idxs'].append(idx)
    if d is not None: byres[k]['dists'].append(d)
print('접촉 잔기 %d개' % len(byres))

# 4) 2D 좌표 생성 후 그린다
# coordgen 을 쓸지 말지를 못박는다. RDKit 의 기본값은 판에 따라 다르고,
# 그림 2 는 이 그림에 맞추려고 끈 채로 본을 만든다. 여기서 기본값에 맡기면
# 판이 바뀔 때 두 그림이 다른 방향으로 그려진다 — Colab 의 2026.09 에서
# 실제로 그랬다. 같은 분자가 두 그림에서 다르게 놓이면 다른 물질로 보인다.
rdDepictor.SetPreferCoordGen(False)
AllChem.Compute2DCoords(mol)
conf = mol.GetConformer()
P = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y]
              for i in range(mol.GetNumAtoms())])

# 분자 캔버스. 거품은 '원자까지 거리 + 470 px' 에 앉으므로, 분자를 키우면
# 거품 고리는 그만큼은 안 커진다. 그래서 그림에서 구조가 차지하는 몫이
# 커지고, 단 폭에 맞췄을 때 그림이 더 높아진다 (12.2 -> 14 cm 대).
d = rdMolDraw2D.MolDraw2DCairo(4700, 4700)
o = d.drawOptions(); o.bondLineWidth = 22; o.scaleBondWidth = False
# RDKit 은 원자 글자를 기본 40 px 에서 막는다. 캔버스를 키우면 선만
# 굵어지고 NH · O 같은 글자는 그대로라 작아 보인다. 막은 것을 푼다.
o.maxFontSize = -1
o.additionalAtomLabelPadding = 0.12
rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
d.FinishDrawing()
open('img/_lig2d.png', 'wb').write(d.GetDrawingText())

# 원자의 픽셀 좌표를 얻는다
pix = np.array([list(d.GetDrawCoords(i)) for i in range(mol.GetNumAtoms())])

import PIL.Image as Image
img = Image.open('img/_lig2d.png')
W, H = img.size
PADX, PADT, PADB = 2600, 420, 980
fig = plt.figure(figsize=((W + 2*PADX)/150, (H + PADT + PADB)/150), dpi=150)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(-PADX, W + PADX); ax.set_ylim(H + PADB, -PADT); ax.axis('off')
ax.imshow(np.array(img), extent=[0, W, H, 0], zorder=2)

cen = pix.mean(axis=0)

# 색은 13주차 p.56 「Protein-Ligand Interaction Profiler」 쪽 그림의 규약을 따른다.
# 그 그림은 상호작용 종류마다 색을 정해 두고 아래에 색 견본 범례를 달았다.
# 색이 뜻하는 것은 "어떤 종류의 상호작용인가" 하나뿐이다.
TYPECOL = {
    '수소결합': ('#2FBF3F', '#1B7A26'),      # 칠 / 테두리·점선
    '소수성':   ('#F0C2DF', '#9C5580'),
    'π-스택':   ('#EE7FC0', '#B0397F'),
    '염다리':   ('#F6A623', '#9A6400'),
    '할로겐':   ('#7FD4E8', '#2B7D93'),
    '물다리':   ('#C9C2E8', '#6B5FA8'),
}
CRIM = '#1D4E4B'                              # 공결정과 공유하는 잔기 표시

items = sorted(byres.items(),
               key=lambda kv: (0 if '수소결합' in kv[1]['kinds'] else 1,
                               0 if kv[0][0] in SHARED else 1,
                               -len(kv[1]['idxs'])))
from matplotlib.patches import Ellipse
RX, RY = 381, 260                             # 잔기 타원 반지름(픽셀)


def on_mol(q):
    """거품이 구조 위에 앉는가. 지금까지는 거품끼리만 안 겹치게 보고
    구조는 보지 않아서, 자리가 빡빡해지면 분자 위로 올라앉았다."""
    d = (pix - q) / np.array([RX + 150.0, RY + 130.0])
    return bool((np.einsum('ij,ij->i', d, d) < 1.0).any())


# ── 거품 자리잡기 ────────────────────────────────────────────────
# 선이 엇갈리는 까닭은 하나다. 거품을 중요한 순서대로 하나씩 놓다 보면
# 나중에 놓는 것이 먼저 놓인 것을 넘어가면서 각도 차례가 뒤집힌다.
# 차례가 뒤집히면 두 선은 반드시 만난다. 그래서 먼저 모든 거품의 각도를
# 한꺼번에 정하고, 그 다음에 그린다.
#
#   1) 잔기마다 제 원자 쪽 각도를 구한다 (이게 가장 바라는 자리다).
#   2) 그 차례를 지키면서 최소 간격 GAPA 를 띄운다. 바라는 자리에서
#      가장 덜 움직이는 답은 등위회귀(PAVA)로 바로 나온다.
#   3) 반지름은 제 원자 거리 + 여유. 그래도 겹치거나 구조 위에 앉으면
#      각도는 그대로 두고 바깥으로만 민다. 각도를 건드리면 차례가 깨진다.

GAPA = math.radians(23.0)        # 거품 사이 최소 각 간격


def pava(y, w=None):
    """등위회귀 — 차례를 지키면서 y 에 가장 가까운 비내림 수열."""
    v, n = [], []
    for t in y:
        v.append(t); n.append(1)
        while len(v) > 1 and v[-2] > v[-1]:
            b, bn = v.pop(), n.pop()
            a, an = v.pop(), n.pop()
            v.append((a * an + b * bn) / (an + bn)); n.append(an + bn)
    out = []
    for t, c in zip(v, n):
        out += [t] * c
    return out


# 1) 바라는 각도와 반지름
want = []
for (rn, rt), info in items:
    idxs = info['idxs'] or [int(np.argmin(np.linalg.norm(pix - cen, axis=1)))]
    anchor = pix[idxs].mean(axis=0)
    v = anchor - cen
    n = float(np.linalg.norm(v)) or 1.0
    want.append({'key': (rn, rt), 'info': info, 'anchor': anchor,
                 'ang': math.atan2(v[1], v[0]), 'n': n})

# 2) 각도 차례를 지키며 간격을 띄운다. 원이므로 가장 넓게 벌어진 틈을
#    잘라 한 줄로 펴고 푼다.
want.sort(key=lambda d: d['ang'])
A = [d['ang'] for d in want]
k = max(range(len(A)), key=lambda i: (A[(i + 1) % len(A)] - A[i]) % (2 * math.pi))
want = want[k + 1:] + want[:k + 1]
base = want[0]['ang']
th = [(d['ang'] - base) % (2 * math.pi) for d in want]
fixed = [p + i * GAPA for i, p in
         enumerate(pava([t - i * GAPA for i, t in enumerate(th)]))]
span = fixed[-1] - fixed[0]
assert span < 2 * math.pi - GAPA, '거품 %d개를 %.0f도 간격으로 둘 자리가 없다' % (
    len(want), math.degrees(GAPA))
for d, f in zip(want, fixed):
    d['ang2'] = base + f

# 3) 반지름 — 겹치면 각도는 두고 바깥으로만
POS = {}
placed = []
for d in want:
    e = np.array([math.cos(d['ang2']) * 1.52, math.sin(d['ang2']) * 0.74])
    r = d['n'] + 470
    for _ in range(40):
        q = cen + e * r
        if not on_mol(q) and all(
                abs(q[0] - z[0]) > RX * 2.05 or abs(q[1] - z[1]) > RY * 2.25
                for z in placed):
            break
        r += 150
    POS[d['key']] = q
    placed.append(q)

_drift = sorted((abs(math.degrees((d['ang2'] - d['ang'] + math.pi)
                                  % (2 * math.pi) - math.pi)) for d in want),
                reverse=True)
print('거품이 제 원자 방향에서 틀어진 각도: 최대 %.0f도, 가운데 %.0f도'
      % (_drift[0], _drift[len(_drift) // 2]))

for (rn, rt), info in items:
    idxs = info['idxs'] or [int(np.argmin(np.linalg.norm(pix - cen, axis=1)))]
    pos = POS[(rn, rt)]
    # 각도는 닿는 원자들의 가운데로 잡았지만, 선이 가 닿을 곳은 실제
    # 원자여야 한다. 둘 이상에 닿으면 가운데는 두 원자 사이 빈 자리라
    # 점선이 허공을 가리킨다 (PHE315). 거품에서 가장 가까운 원자로 간다.
    anchor = pix[idxs][int(np.argmin(
        np.linalg.norm(pix[idxs] - pos, axis=1)))]

    kind = '수소결합' if '수소결합' in info['kinds'] else sorted(info['kinds'])[0]
    fc, ec = TYPECOL.get(kind, ('#DDDDDD', '#777777'))
    shared = rn in SHARED

    # 잔기에서 리간드 원자로 가는 점선. 색은 상호작용 종류를 따른다.
    # 점선은 원자에서 조금 떨어진 자리에서 시작해 거품 테두리에서 멈춘다.
    # 거품 복판까지 그으면 끝이 거품에 덮여 어디에 닿는지 안 보이고,
    # 너무 일찍 멈추면 끊어져 보인다.
    seg = pos - anchor
    sn = float(np.linalg.norm(seg))
    u2 = seg / sn
    # 거품은 타원이라 방향마다 테두리까지 거리가 다르다.
    rb = 1.0 / math.hypot(u2[0] / RX, u2[1] / RY)
    start = anchor + u2 * min(115.0, sn * 0.22)
    end = pos - u2 * (rb + 14)
    ax.plot([start[0], end[0]], [start[1], end[1]],
            ls=(0, (3.0, 2.6)), color=ec,
            lw=16.0 if kind == '수소결합' else 11.0,
            zorder=3, alpha=1.0, dash_capstyle='round')

    ax.add_patch(Ellipse(pos, RX * 2, RY * 2, facecolor=fc,
                         edgecolor=CRIM if shared else ec,
                         lw=9.0 if shared else 3.4, zorder=4))
    ax.text(pos[0], pos[1], '%s\nA:%d' % (rt.upper(), rn),
            ha='center', va='center', fontsize=51, fontweight='bold',
            color='#1A1A1A', zorder=5, linespacing=1.2)
    if info['dists']:
        # 거리 글씨는 점선이 나가는 쪽의 반대편에 붙인다. 늘 아래에 두면
        # 아래로 내려가는 점선이 글씨를 뚫고 지나간다.
        _sgn = -1.0 if u2[1] < -0.3 else 1.0
        # 거리는 버블 글자(51)보다 조금만 작게. 42 는 버블 옆에서 너무
        # 작아 읽히지 않았다.
        ax.text(pos[0], pos[1] + _sgn * (RY + 56), '%.2f Å' % min(info['dists']),
                ha='center', va='center', fontsize=46, color=ec, zorder=5)

# ---- 아래쪽 색 견본 범례 (수업 자료와 같은 모양) ----
used = []
for (rn, rt), info in items:
    k = '수소결합' if '수소결합' in info['kinds'] else sorted(info['kinds'])[0]
    if k not in used: used.append(k)
LEGY = 0.030
x = 0.30
for k in used:
    fc, ec = TYPECOL[k]
    ax.add_patch(plt.Rectangle((x, LEGY), 0.022, 0.030, transform=ax.transAxes,
                               facecolor=fc, edgecolor=ec, lw=2.2,
                               zorder=6, clip_on=False))
    ax.text(x + 0.030, LEGY + 0.015, k, transform=ax.transAxes,
            fontsize=48, va='center', color='#1A1A1A', zorder=6)
    x += 0.030 + len(k) * 0.0205 + 0.045
ax.add_patch(plt.Rectangle((x, LEGY), 0.022, 0.030, transform=ax.transAxes,
                           facecolor='white', edgecolor=CRIM, lw=6.0,
                           zorder=6, clip_on=False))
ax.text(x + 0.030, LEGY + 0.015, '공결정 작용제 O90도 접촉하는 잔기',
        transform=ax.transAxes, fontsize=48, va='center', color='#1A1A1A', zorder=6)
ax.text(0.30, LEGY + 0.072, '상호작용', transform=ax.transAxes,
        fontsize=51, fontweight='bold', color='#1A1A1A', zorder=6)

ax.text(0.012, 0.988, 'Tryprostatin B – LXRα (PDB 3IPS)  2D 상호작용 다이어그램',
        transform=ax.transAxes, fontsize=71, fontweight='bold', color=CRIM, va='top')

# 그림에 적은 숫자를 따로 남긴다.
import json as _json
_n = {'His421_수소결합_Å': round(min(byres[(421, 'HIS')]['dists']), 2),
      '상호작용_건수': len(inter),
      '접촉_잔기수': len(byres)}
_json.dump(_n, open('img/_fignums_diag2d.json', 'w', encoding='utf-8'),
           ensure_ascii=False, indent=1)
print('그림 숫자 기록:', _n)
fig.savefig('img/p_2d_interaction.png', dpi=150, facecolor='white')
# 바깥 흰 여백을 잘라낸다
import PIL.ImageChops as IC
im2 = Image.open('img/p_2d_interaction.png').convert('RGB')
bg = Image.new('RGB', im2.size, (255, 255, 255))
bbox = IC.difference(im2, bg).getbbox()
if bbox:
    m = 26
    bbox = (max(0, bbox[0]-m), max(0, bbox[1]-m),
            min(im2.width, bbox[2]+m), min(im2.height, bbox[3]+m))
    im2 = im2.crop(bbox)

# 제목과 그림 사이, 그림과 범례 사이에 빈 가로띠가 남는다. 90px만 남기고 접는다.
import numpy as _np
_a = _np.asarray(im2.convert('RGB')).sum(2)
_ink = _a < 740
_keep, _run, KEEPPX = [], 0, 90
for _i in range(im2.height):
    if _ink[_i].any():
        _run = 0; _keep.append(_i)
    else:
        _run += 1
        if _run <= KEEPPX:
            _keep.append(_i)
if len(_keep) < im2.height:
    im2 = Image.fromarray(_np.asarray(im2.convert('RGB'))[_keep])
    print('빈 가로띠 %d픽셀 접음' % (len(_a) - len(_keep)))
im2.save('img/p_2d_interaction.png')
print('여백 정리 후 크기:', im2.size)
