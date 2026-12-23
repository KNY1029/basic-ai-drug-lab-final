# -*- coding: utf-8 -*-
"""유사체 판정이 '이름'이 아니라 '구조'에 근거하는지 독립 검증.

질문: Melinacidin III라는 이름이 PubChem에 없는데, chaetocin이 유사체라는 판정은
      무엇에 근거했는가? 이름으로 연결한 것이라면 신뢰할 수 없다.

검사: SIRIUS가 직접 출력한 SMILES(이름과 무관)만으로
      (1) InChIKey 2D 골격이 기록과 일치하는지
      (2) 도킹에 쓴 PubChem 구조가 같은 골격인지
      (3) chaetocin과의 Tanimoto가 기록된 0.783을 재현하는지
"""
import sys, io
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

MOLS = {
    # SIRIUS가 출력한 SMILES 그대로 (입체화학 없음). 04후보선별/선별후보화합물.csv
    'SIRIUS-VerticillinB(1위)':
        'CC12C(=O)N3C4C(C(C3(C(=O)N1C)SS2)O)(C5=CC=CC=C5N4)C67C(C89C(=O)N(C(C(=O)N8C6NC1=CC=CC=C71)(SS9)CO)C)O',
    'SIRIUS-MelinacidinIII(2위)':
        'CN1C(=O)C23CC4(C(N2C(=O)C1(SS3)CO)NC5=CC=CC=C54)C67C(C89C(=O)N(C(C(=O)N8C6NC1=CC=CC=C71)(SS9)CO)C)O',
    # 도킹에 실제로 쓴 3D 구조의 출처 (PubChem, 입체화학 포함)
    'PubChem101289788(도킹에 씀)':
        'CN1C(=O)[C@@]23C[C@@]4([C@@H](N2C(=O)[C@@]1(SS3)CO)NC5=CC=CC=C54)'
        'C67[C@@H]([C@]89C(=O)N([C@](C(=O)N8[C@H]6NC1=CC=CC=C71)(SS9)CO)C)O',
    # 유사체 후보들 (PubChem, 이름↔CID 양방향 확인함)
    'Chaetocin(CID11657687)':
        'CN1C(=O)[C@@]23C[C@]4([C@@H](N2C(=O)[C@@]1(SS3)CO)NC5=CC=CC=C54)'
        '[C@]67C[C@]89C(=O)N([C@](C(=O)N8[C@H]6NC1=CC=CC=C71)(SS9)CO)C',
    'VerticillinA(CID72710747)':
        'C[C@]12C(=O)N3[C@@H]4[C@]([C@@H]([C@@]3(C(=O)N1C)SS2)O)(C5=CC=CC=C5N4)'
        '[C@]67[C@@H]([C@]89C(=O)N([C@](C(=O)N8[C@H]6NC1=CC=CC=C71)(SS9)C)C)O',
}

gen = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
o = io.StringIO()
info = {}
for k, smi in MOLS.items():
    m = Chem.MolFromSmiles(smi)
    if m is None:
        o.write(f'{k}: SMILES 파싱 실패\n'); continue
    ik = Chem.MolToInchiKey(m)
    info[k] = (m, gen.GetFingerprint(m), ik, rdMolDescriptors.CalcMolFormula(m))

o.write('=== 구조 확인 (이름 사용 안 함) ===\n')
for k, (m, fp, ik, f) in info.items():
    o.write(f'{k:30s} {f:18s} InChIKey2D {ik.split("-")[0]}  전체 {ik}\n')

o.write('\n=== 2D 골격 일치 여부 ===\n')
a = info['SIRIUS-MelinacidinIII(2위)'][2].split('-')[0]
b = info['PubChem101289788(도킹에 씀)'][2].split('-')[0]
o.write(f'SIRIUS 2위 SMILES의 골격      = {a}\n')
o.write(f'기록된 InChIkey2D 열          = OLXORCJJIALLFZ  -> {"일치" if a=="OLXORCJJIALLFZ" else "불일치"}\n')
o.write(f'도킹에 쓴 PubChem 구조의 골격 = {b}  -> {"일치" if a==b else "불일치"}\n')
a1 = info['SIRIUS-VerticillinB(1위)'][2].split('-')[0]
o.write(f'SIRIUS 1위 SMILES의 골격      = {a1}  (기록 YABFNIMWFFFBHC '
        f'-> {"일치" if a1=="YABFNIMWFFFBHC" else "불일치"})\n')

o.write('\n=== Morgan r=2, 2048bit Tanimoto (입체화학 무시) ===\n')
from rdkit import DataStructs
ks = list(info)
o.write(f'{"":30s}' + ''.join(f'{k[:14]:>16s}' for k in ks) + '\n')
for k1 in ks:
    row = ''.join(f'{DataStructs.TanimotoSimilarity(info[k1][1], info[k2][1]):16.3f}' for k2 in ks)
    o.write(f'{k1:30s}{row}\n')

o.write('\n=== 기록된 값 재현 확인 ===\n')
v = DataStructs.TanimotoSimilarity(info['SIRIUS-MelinacidinIII(2위)'][1],
                                   info['Chaetocin(CID11657687)'][1])
o.write(f'SIRIUS 2위 SMILES <-> chaetocin : {v:.4f}  (기록 0.7833)\n')
v2 = DataStructs.TanimotoSimilarity(info['PubChem101289788(도킹에 씀)'][1],
                                    info['Chaetocin(CID11657687)'][1])
o.write(f'도킹 구조          <-> chaetocin : {v2:.4f}\n')
v3 = DataStructs.TanimotoSimilarity(info['SIRIUS-VerticillinB(1위)'][1],
                                    info['Chaetocin(CID11657687)'][1])
o.write(f'SIRIUS 1위 SMILES <-> chaetocin : {v3:.4f}\n')
v4 = DataStructs.TanimotoSimilarity(info['SIRIUS-VerticillinB(1위)'][1],
                                    info['VerticillinA(CID72710747)'][1])
o.write(f'SIRIUS 1위 SMILES <-> VerticillinA : {v4:.4f}  (기록 0.8235)\n')

Path(sys.argv[1]).write_text(o.getvalue(), encoding='utf-8')
