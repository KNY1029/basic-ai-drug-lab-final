"""도킹에 쓸 리간드 3종을 만든다.

1. O90ref  — 재도킹 검증용 기준. 3IPS 체인 A의 **관측 좌표**를 그대로 쓰고,
             결합차수만 RCSB 이상(ideal) 구조를 템플릿 삼아 입힌다.
             (ModelServer SDF는 ' V2000' 줄이 빠져 나오는 문제가 있어 쓰지 않는다)
2. TryprostatinB — 우리 후보. PubChem CID 9863281 (제목 "Tryprostatin B"),
             InChIKey GLWYBXPXOSKQAW-OALUTQOASA-N, (3S,8aS).
             SIRIUS SMILES에는 입체 정보가 없으므로 PubChem에서 가져왔고,
             2D 골격(GLWYBXPXOSKQAW)이 SIRIUS 주석과 일치함을 아래에서 확인한다.
3. TryprostatinA — 유사체(실험 근거 보유). ChEMBL289159, (3S,8aS).
             후보와 입체배치가 같아야 비교가 공정하므로 CIP를 대조해 확인했다.

RDKit은 윈도우에서 한글 경로의 파일을 열지 못하므로, 파일 입출력은 모두
파이썬으로 텍스트를 읽고 쓰고 RDKit에는 문자열만 넘긴다.
3D 좌표는 ETKDGv3, 시드 42, 50개 생성 후 MMFF94로 최적화해 에너지 최소 구조를 쓴다.
"""
import sys
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
sys.stdout.reconfigure(encoding='utf-8')
RDLogger.DisableLog('rdApp.*')
ROOT = Path(__file__).parent

SM = {
    'TryprostatinB': 'CC(=CCC1=C(C2=CC=CC=C2N1)C[C@H]3C(=O)N4CCC[C@H]4C(=O)N3)C',
    'TryprostatinA': 'COc1ccc2c(C[C@@H]3NC(=O)[C@@H]4CCCN4C3=O)c(CC=C(C)C)[nH]c2c1',
}
SIRIUS_KEY2D = 'GLWYBXPXOSKQAW'   # SIRIUS 주석의 Tryprostatin B 2D 골격

# ---- 1. 기준 리간드 O90 (관측 좌표 + 이상 구조 결합차수) ----
obs = Chem.MolFromPDBBlock((ROOT / 'O90좌표.pdb').read_text(), removeHs=False, sanitize=False)
tpl = Chem.MolFromMolBlock((ROOT / 'O90_ideal.sdf').read_text(), removeHs=True)
assert obs is not None and tpl is not None, 'O90 입력 읽기 실패'
ref = AllChem.AssignBondOrdersFromTemplate(tpl, obs)
Chem.SanitizeMol(ref)
ref = Chem.AddHs(ref, addCoords=True)
(ROOT / 'O90ref.sdf').write_text(Chem.MolToMolBlock(ref) + '$$$$\n')
print('O90ref  중원자 %d, 전체원자 %d, 회전결합 %d -> O90ref.sdf'
      % (ref.GetNumHeavyAtoms(), ref.GetNumAtoms(),
         Chem.rdMolDescriptors.CalcNumRotatableBonds(ref)))

# ---- 2,3. 후보와 유사체 3D 생성 ----
for name, smi in SM.items():
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    key2d = Chem.MolToInchiKey(Chem.MolFromSmiles(smi)).split('-')[0]
    ps = AllChem.ETKDGv3()
    ps.randomSeed = 42
    ps.useSmallRingTorsions = True
    cids = AllChem.EmbedMultipleConfs(m, numConfs=50, params=ps)
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    best = min(range(len(cids)), key=lambda i: res[i][1])
    note = ''
    if name == 'TryprostatinB':
        note = '  (SIRIUS 2D 골격 일치: %s)' % ('예' if key2d == SIRIUS_KEY2D else '아니오!!')
    (ROOT / (name + '.sdf')).write_text(
        Chem.MolToMolBlock(m, confId=int(cids[best])) + '$$$$\n')
    print('%-14s 중원자 %d, 회전결합 %d, MMFF %.2f kcal/mol, 수렴 %s -> %s.sdf%s'
          % (name, m.GetNumHeavyAtoms(),
             Chem.rdMolDescriptors.CalcNumRotatableBonds(m),
             res[best][1], '예' if res[best][0] == 0 else '아니오', name, note))
