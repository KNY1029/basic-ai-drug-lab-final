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
from rdkit.Chem import AllChem, Draw
from rdkit.Chem.Draw import rdMolDraw2D
RDLogger.DisableLog('rdApp.*')
for nm in ('Malgun Gothic','MalgunGothic'):
    if any(f.name == nm for f in fm.fontManager.ttflist):
        plt.rcParams['font.family'] = nm; break
plt.rcParams['axes.unicode_minus'] = False

CPLX = '../run3/out/docking_complex_for_PLIP.pdb'
XML  = '../run3/out/out_docking_complex_for_PLIP/docking_complex_for_PLIP_report.xml'
SMI  = 'CC(=CCC1=C(C2=CC=CC=C2N1)C[C@H]3C(=O)N4CCC[C@H]4C(=O)N3)C'
# 공유 잔기는 PLIP 표에서 뽑는다. O90 칸과 후보 칸이 둘 다 찬 줄이다.
import csv as _csv
with io.open('plip_table_4.csv', encoding='utf-8-sig') as _f:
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
AllChem.Compute2DCoords(mol)
conf = mol.GetConformer()
P = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y]
              for i in range(mol.GetNumAtoms())])

# 분자 캔버스. 거품은 '원자까지 거리 + 470 px' 에 앉으므로, 분자를 키우면
# 거품 고리는 그만큼은 안 커진다. 그래서 그림에서 구조가 차지하는 몫이
# 커지고, 단 폭에 맞췄을 때 그림이 더 높아진다 (12.2 -> 14 cm 대).
d = rdMolDraw2D.MolDraw2DCairo(4700, 4700)
o = d.drawOptions(); o.bondLineWidth = 22; o.scaleBondWidth = False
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
    '소수성':   ('#F0C2DF', '#B5779E'),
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


placed = []
for (rn, rt), info in items:
    idxs = info['idxs'] or [int(np.argmin(np.linalg.norm(pix - cen, axis=1)))]
    anchor = pix[idxs].mean(axis=0)
    v = anchor - cen
    n = np.linalg.norm(v)
    if n < 1: v = np.array([1.0, 0.0]); n = 1.0
    u = v / n
    ang0 = math.atan2(u[1], u[0])
    pos, best = None, None
    # 거품은 분자 중심에서 제 원자 쪽으로 난 선 위에 놓는 것이 원칙이다.
    # 자리가 차 있으면 그 선에서 각도를 조금씩 틀어 보는데, 여기에 한계를
    # 두지 않으면 반 바퀴를 돌아 제 원자 반대편에 가서 앉는다. 틀 수 있는
    # 각도를 MAXDEG 로 묶고, 그래도 자리가 없으면 각도 대신 바깥으로 민다.
    MAXDEG, STEP = 55, 0.075
    NTRY = int(math.radians(MAXDEG) / STEP) * 2
    for ring in range(9):                      # 안 비면 한 겹 더 바깥으로
        r = n + 470 + ring * 260
        for t in range(NTRY):
            ang = ang0 + (t // 2 + 1) * STEP * (1 if t % 2 == 0 else -1)
            q = cen + np.array([math.cos(ang) * 1.52, math.sin(ang) * 0.74]) * r
            if on_mol(q):
                continue                       # 구조 위는 아예 후보에서 뺀다
            gap = min((np.linalg.norm(q - z) for z in placed), default=1e9)
            # 넉넉함과 '덜 틀어짐' 을 같이 본다. 넓기만 한 자리를 고르면
            # 제 원자에서 먼 데로 간다.
            _score = gap - 900 * abs(t // 2) * STEP
            if best is None or _score > best[0]: best = (_score, q)
            if gap > 700: pos = q; break
        if pos is not None: break
    if pos is None:
        # 다섯 겹을 다 돌아도 빈 자리가 없으면, 구조를 피한 자리 가운데
        # 가장 널널한 곳으로. 그런 자리조차 없으면 더 바깥으로 민다.
        pos = best[1] if best is not None else cen + np.array(
            [math.cos(ang0) * 1.52, math.sin(ang0) * 0.74]) * (n + 2100)
    placed.append(pos)

    kind = '수소결합' if '수소결합' in info['kinds'] else sorted(info['kinds'])[0]
    fc, ec = TYPECOL.get(kind, ('#DDDDDD', '#777777'))
    shared = rn in SHARED

    # 잔기에서 리간드 원자로 가는 점선. 색은 상호작용 종류를 따른다.
    seg = pos - anchor
    sn = np.linalg.norm(seg)
    start = anchor + seg / sn * min(62.0, sn * 0.30)
    ax.plot([start[0], pos[0]], [start[1], pos[1]],
            ls=(0, (2.4, 2.4)), color=ec, lw=5.0 if kind == '수소결합' else 3.4,
            zorder=3, alpha=0.95, dash_capstyle='round')

    ax.add_patch(Ellipse(pos, RX * 2, RY * 2, facecolor=fc,
                         edgecolor=CRIM if shared else ec,
                         lw=7.0 if shared else 2.4, zorder=4))
    ax.text(pos[0], pos[1], '%s\nA:%d' % (rt.upper(), rn),
            ha='center', va='center', fontsize=51, fontweight='bold',
            color='#1A1A1A', zorder=5, linespacing=1.2)
    if info['dists']:
        ax.text(pos[0], pos[1] + RY + 52, '%.2f Å' % min(info['dists']),
                ha='center', va='center', fontsize=42, color=ec, zorder=5)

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
ax.text(x + 0.030, LEGY + 0.015, '공결정 작용제 O90도 쥐는 잔기',
        transform=ax.transAxes, fontsize=48, va='center', color='#1A1A1A', zorder=6)
ax.text(0.30, LEGY + 0.072, '상호작용', transform=ax.transAxes,
        fontsize=51, fontweight='bold', color='#1A1A1A', zorder=6)

ax.text(0.012, 0.988, 'Tryprostatin B – LXRα (PDB 3IPS)  2D 상호작용 다이어그램',
        transform=ax.transAxes, fontsize=71, fontweight='bold', color=CRIM, va='top')

# 그림에 적은 숫자를 남긴다. 감사가 그림끼리 어긋나는지 본다.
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
