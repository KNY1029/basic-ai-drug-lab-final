# -*- coding: utf-8 -*-
"""후보(Tryprostatin B)와 유사체(Tryprostatin A) 구조 비교 그림.
   · 두 분자를 같은 방향으로 그린다 (B를 틀로 삼아 A의 좌표를 맞춘다)
   · 차이인 메톡시는 연한 음영으로만 표시한다 (산소 글자색은 빨강 유지)
   · 글자가 없는 탄소에는 동그라미를 두지 않는다 (결합만 칠한다)
"""
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from PIL import Image, ImageDraw, ImageFont
import io as _io
import numpy as np
RDLogger.DisableLog('rdApp.*')

SMI_B = 'CC(=CCC1=C(C2=CC=CC=C2N1)C[C@H]3C(=O)N4CCC[C@H]4C(=O)N3)C'
SMI_A = 'CC(=CCC1=C(C2=C(N1)C=C(C=C2)OC)C[C@H]3C(=O)N4CCC[C@H]4C(=O)N3)C'
W, H = 1500, 1150
HL = (1.00, 0.86, 0.45)        # 차이를 짚는 음영. 글자색과 섞이지 않는 호박색

b = Chem.MolFromSmiles(SMI_B)
a = Chem.MolFromSmiles(SMI_A)
print('B %s / A %s' % (Chem.rdMolDescriptors.CalcMolFormula(b),
                       Chem.rdMolDescriptors.CalcMolFormula(a)))

# 1) B의 2D 좌표를 먼저 정하고, A를 그 좌표에 맞춘다 → 같은 방향으로 보인다
rdDepictor.SetPreferCoordGen(True)
rdDepictor.Compute2DCoords(b)
rdDepictor.GenerateDepictionMatching2DStructure(a, b, acceptFailure=True)
mcs = a.GetSubstructMatch(b)
print('A 안에서 B와 겹치는 원자 %d개 / B 전체 %d개' % (len(mcs), b.GetNumAtoms()))

# 2) A에만 있는 메톡시(-OCH3) 찾기
extra = [i for i in range(a.GetNumAtoms()) if i not in set(mcs)]
ox = [i for i in extra if a.GetAtomWithIdx(i).GetSymbol() == 'O']
me = [i for i in extra if a.GetAtomWithIdx(i).GetSymbol() == 'C']
print('A에만 있는 원자: 산소 %s, 탄소 %s' % (ox, me))
hl_atoms = ox                                   # 글자 있는 원자만 동그라미
hl_bonds = []
for i in extra:
    for nb in a.GetAtomWithIdx(i).GetNeighbors():
        bd = a.GetBondBetweenAtoms(i, nb.GetIdx())
        if bd and bd.GetIdx() not in hl_bonds:
            hl_bonds.append(bd.GetIdx())
print('음영 결합 %d개' % len(hl_bonds))

def draw(mol, hl_a=(), hl_b=(), w=None, h=None):
    d = rdMolDraw2D.MolDraw2DCairo(w or W, h or H)
    o = d.drawOptions()
    o.bondLineWidth = 7
    o.scaleBondWidth = False
    o.highlightRadius = 0.30
    o.highlightBondWidthMultiplier = 8
    o.fillHighlights = True
    o.setHighlightColour(HL)
    o.clearBackground = True
    rdMolDraw2D.PrepareAndDrawMolecule(
        d, mol, highlightAtoms=list(hl_a), highlightBonds=list(hl_b),
        highlightAtomColors={i: HL for i in hl_a},
        highlightBondColors={i: HL for i in hl_b})
    d.FinishDrawing()
    return Image.open(_io.BytesIO(d.GetDrawingText())).convert('RGB')

# 3) 후보를 왼쪽에 크게, 유사체 둘을 오른쪽에 위아래로
SMI_I = 'CC(=CCN1C=C(C[C@H]2C(=O)N3CCC[C@H]3C(=O)N2)C2=CC=CC=C21)C'   # PubChem CID 102011067
iso = Chem.MolFromSmiles(SMI_I)
# 세 분자가 똑같이 가진 다이케토피페라진 고리를 기준으로 방향을 맞춘다.
# 인돌을 기준으로 삼으면 이성질체는 질소 자리가 달라 뒤집힌다.
CORE = Chem.MolFromSmarts('O=C1NC(Cc2c[nH0,nH]c3ccccc23)C(=O)N2CCCC12')
if not iso.HasSubstructMatch(CORE):
    CORE = Chem.MolFromSmarts('O=C1NCC(=O)N2CCCC12')
rdDepictor.GenerateDepictionMatching2DStructure(iso, b, refPatt=CORE, acceptFailure=True)
rdDepictor.GenerateDepictionMatching2DStructure(a, b, refPatt=CORE, acceptFailure=True)
ima = draw(a, hl_atoms, hl_bonds)
# 두 물질의 차이는 프레닐기가 붙은 자리뿐이다. 그 자리만 음영으로 짚는다.
_pren = Chem.MolFromSmiles('CC=C(C)C')
def bonds_of(mol, idxs):
    out = []
    for k in idxs:
        for nb in mol.GetAtomWithIdx(k).GetNeighbors():
            if nb.GetIdx() in idxs:
                bd = mol.GetBondBetweenAtoms(k, nb.GetIdx())
                if bd and bd.GetIdx() not in out:
                    out.append(bd.GetIdx())
    return out
iso_m = set(iso.GetSubstructMatch(_pren) or ())
iso_n = [k for k in iso_m
         for nb in iso.GetAtomWithIdx(k).GetNeighbors()
         if nb.GetSymbol() == 'N']
imb, ima = draw(b), draw(a, hl_atoms, hl_bonds)
imi = draw(iso, iso_n, bonds_of(iso, iso_m))
imb_big = draw(b, w=1380, h=1120)
print('이성질체 %s, 음영 결합 %d개' % (Chem.rdMolDescriptors.CalcMolFormula(iso),
                                 len(bonds_of(iso, iso_m))))

PAD, CAP = 40, 86
SW, SH = 1260, 1580                     # 오른쪽 작은 칸
def panel(img, w, h):
    im = img.copy(); im.thumbnail((w, h), Image.LANCZOS)
    bg = Image.new('RGB', (w, h), 'white')
    bg.paste(im, ((w - im.width) // 2, (h - im.height) // 2))
    return bg

PW, PH = 1380, 1120                     # 두 칸을 같은 크기로
out = Image.new('RGB', (PW * 2 + PAD * 3, PH + CAP + PAD * 2 + 40), 'white')
out.paste(panel(imb_big, PW, PH), (PAD, PAD))
out.paste(panel(ima, PW, PH), (PW + PAD * 2, PAD))
dr = ImageDraw.Draw(out)
try:
    fn = ImageFont.truetype('C:/Windows/Fonts/malgunbd.ttf', 46)
    fs = ImageFont.truetype('C:/Windows/Fonts/malgun.ttf', 38)
    fn2 = ImageFont.truetype('C:/Windows/Fonts/malgunbd.ttf', 37)
    fs2 = ImageFont.truetype('C:/Windows/Fonts/malgun.ttf', 32)
except OSError:
    fn = fs = fn2 = fs2 = ImageFont.load_default()
CR, GY = (0x1D, 0x4E, 0x4B), (90, 90, 90)
# 후보 칸만 테두리로 묶는다. 크기가 같아졌으니 어느 쪽이 후보인지는 이 선이 말해 준다.
dr.rectangle([PAD - 16, PAD - 16, PAD + PW + 15, PAD + PH + 8],
             outline=CR, width=7)

def label(x, y, w, t1, t2, f1, f2, dy=4):
    tw = dr.textlength(t1, font=f1) + dr.textlength('   ', font=f1) \
         + dr.textlength(t2, font=f2)
    x0 = x + (w - tw) / 2
    dr.text((x0, y), t1, font=f1, fill=CR)
    dr.text((x0 + dr.textlength(t1 + '   ', font=f1), y + dy), t2, font=f2, fill=GY)

label(PAD, PAD + PH + 46, PW,
      '후보  Tryprostatin B', 'C21H25N3O2', fn2, fs2)
label(PW + PAD * 2, PAD + PH + 46, PW,
      '유사체  Tryprostatin A', 'C22H27N3O3', fn2, fs2)
dr.text((PW + PAD * 2, PAD + PH + 88),
        'LXRα 직접 결합 실험이 있는 물질 (SPR Kd 10.2 nM)',
        font=fs2, fill=GY)
out.save('img/figB_analog.png')
print('저장: img/figB_analog.png', out.size)

# ── 그림 A : SIRIUS 1위(Deoxybrevianamide E) vs 2위(Tryprostatin B) ──
SMI_D = 'CC(C)(C=C)C1=C(C2=CC=CC=C2N1)C[C@H]3C(=O)N4CCC[C@H]4C(=O)N3'
d_ = Chem.MolFromSmiles(SMI_D)
print('1위 %s / 2위 %s' % (Chem.rdMolDescriptors.CalcMolFormula(d_),
                          Chem.rdMolDescriptors.CalcMolFormula(b)))
# 다이케토피페라진-인돌 뼈대를 틀로 삼아 두 그림의 방향을 맞춘다
core = Chem.MolFromSmarts('c1ccc2[nH]c(cc2c1)')
rdDepictor.Compute2DCoords(b)
rdDepictor.GenerateDepictionMatching2DStructure(d_, b, acceptFailure=True)
# 서로 다른 부분(프레닐기 붙는 방식)만 음영
m = d_.GetSubstructMatch(Chem.MolFromSmiles('CC(C)(C=C)')) or ()
m2 = b.GetSubstructMatch(Chem.MolFromSmiles('CC=C(C)C')) or ()
def bonds_of(mol, idxs):
    out = []
    for i in idxs:
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            if nb.GetIdx() in idxs:
                bd = mol.GetBondBetweenAtoms(i, nb.GetIdx())
                if bd and bd.GetIdx() not in out:
                    out.append(bd.GetIdx())
    return out
imd = draw(d_, (), bonds_of(d_, set(m)))
imb2 = draw(b, (), bonds_of(b, set(m2)))
out2 = Image.new('RGB', (W*2 + PAD*3, H + CAP + PAD), 'white')
out2.paste(imd, (PAD, PAD)); out2.paste(imb2, (W + PAD*2, PAD))
dr2 = ImageDraw.Draw(out2)
for x0, t1, t2 in ((PAD, 'SIRIUS 1위  Deoxybrevianamide E', 'CSI -26.447'),
                   (W + PAD*2, 'SIRIUS 2위  Tryprostatin B  (후보)', 'CSI -47.597')):
    w = dr2.textlength(t1 + '    ' + t2, font=fn)
    dr2.text((x0 + (W - w)/2, H + PAD + 12), t1, font=fn, fill=(31, 56, 100))
    dr2.text((x0 + (W - w)/2 + dr2.textlength(t1 + '    ', font=fn),
              H + PAD + 18), t2, font=fs, fill=(90, 90, 90))
out2.save('img/figA_isomers.png')
print('저장: img/figA_isomers.png', out2.size)
