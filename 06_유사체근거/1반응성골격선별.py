# -*- coding: utf-8 -*-
"""1단계: 구조 자체 점검 (네트워크 불필요).
 (a) SIRIUS SMILES가 기록된 InChIKey2D를 재현하는지
 (b) 반응성/비특이 골격 경고 — 도킹(가역·비공유 모델)으로 설명이 안 되는 계열을 미리 거른다.
     ETP 다이설파이드로 끝에 가서 발목 잡힌 경험을 반복하지 않으려는 검사다.
"""
import csv, sys, io
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
RDLogger.DisableLog('rdApp.*')

# 경고 골격. 문헌에서 '비특이 반응성'으로 자주 지목되는 것들.
ALERTS = [
    ('다이설파이드 S-S',      '[#16X2]-[#16X2]'),
    ('마이클 수용체(엔온)',   '[CX3]=[CX3]-[CX3]=[OX1]'),
    ('퀴논',                  'O=C1C=CC(=O)C=C1'),
    ('파라퀴논(융합)',        'O=C1C(=O)c2ccccc21'),
    ('에폭사이드',            'C1OC1'),
    ('알데하이드',            '[CX3H1](=O)[#6]'),
    ('나이트로',              '[$([NX3](=O)=O)]'),
    ('알파-할로카보닐',       '[CX3](=O)[CX4][F,Cl,Br,I]'),
    ('아자이드',              '[NX1]=[NX2]=[NX1]'),
    ('아크릴아마이드',        'C=CC(=O)N'),
]
PATS = [(n, Chem.MolFromSmarts(s)) for n, s in ALERTS]

src = Path(sys.argv[1])
with open(src, encoding='utf-8-sig', newline='') as f:
    rows = list(csv.DictReader(f))

o = io.StringIO()
o.write('후보 %d개 구조 점검\n\n' % len(rows))
o.write('%-30s %-14s %7s %5s %4s %-16s %s\n' % ('이름', '분자식', 'MW', '중원자', '회전', 'InChIKey2D 확인', '반응성 경고'))
clean, flagged, bad = [], [], []
for r in sorted(rows, key=lambda x: float(x['CSI']), reverse=True):
    m = Chem.MolFromSmiles(r['smiles'])
    if m is None:
        o.write('%-30s SMILES 파싱 실패\n' % r['name'][:30]); bad.append(r['name']); continue
    ik2 = Chem.MolToInchiKey(m).split('-')[0]
    ok = '일치' if ik2 == r['InChIkey2D'] else 'X %s' % ik2
    hits = [n for n, p in PATS if p is not None and m.HasSubstructMatch(p)]
    o.write('%-30s %-14s %7.1f %5d %4d %-16s %s\n' % (
        r['name'][:30], rdMolDescriptors.CalcMolFormula(m), Descriptors.MolWt(m),
        m.GetNumHeavyAtoms(), rdMolDescriptors.CalcNumRotatableBonds(m), ok,
        ', '.join(hits) if hits else '-'))
    (flagged if hits else clean).append((r['name'], hits))

o.write('\n=== 요약 ===\n')
o.write('경고 없음 %d개 / 경고 있음 %d개 / 파싱실패 %d개\n\n' % (len(clean), len(flagged), len(bad)))
o.write('[경고 있음]\n')
for n, h in flagged:
    o.write('  %-30s %s\n' % (n, ', '.join(h)))
o.write('\n[경고 없음]\n')
for n, _ in clean:
    o.write('  %s\n' % n)
Path(sys.argv[2]).write_text(o.getvalue(), encoding='utf-8')
