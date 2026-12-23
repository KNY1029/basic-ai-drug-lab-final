"""LXRα(3IPS) 도킹 결과를 공결정 리간드 O90의 결정 좌표와 대조한다.

기준 리간드 O90은 3IPS 체인 A의 **관측 좌표**이고, RMSD 비교에는
결합차수를 입힌 O90ref.sdf를 쓴다 (리간드준비.py에서 만든 파일).
RMSD는 원자 순서로 짝짓지 않고, 결합 연결성을 맞춘 뒤 대칭을 고려해 제자리에서 계산한다.
"""
import sys
from pathlib import Path
import gemmi
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(__file__).resolve().parent

def poses(pdbqt):
    """PDBQT의 각 MODEL에서 비수소 좌표를 뽑는다."""
    out, cur = [], []
    for ln in Path(pdbqt).read_text(encoding='utf-8', errors='replace').splitlines():
        if ln.startswith('MODEL'):
            cur = []
        elif ln.startswith('ENDMDL'):
            if cur: out.append(cur)
        elif ln.startswith(('ATOM', 'HETATM')):
            t = ln[77:79].strip().upper()
            if t.startswith('H') and t not in ('HD','HS'):   # 극성수소 타입 제외
                continue
            if t in ('H','HD','HS'):
                continue
            cur.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
    if cur and not out: out.append(cur)
    return out

def score(pdbqt):
    """출력 PDBQT 1위 모델의 Vina 결합에너지(kcal/mol)를 읽는다."""
    for ln in Path(pdbqt).read_text(encoding='utf-8', errors='replace').splitlines():
        if ln.startswith('REMARK VINA RESULT:'):
            return float(ln.split()[3])
    return None

def cen(p):
    n = len(p)
    return (sum(a[0] for a in p)/n, sum(a[1] for a in p)/n, sum(a[2] for a in p)/n)

def dist(a, b):
    return sum((x-y)**2 for x, y in zip(a, b)) ** 0.5

# 결정 좌표의 기준 리간드
st = gemmi.read_structure('3IPS.cif'); st.setup_entities(); st.remove_hydrogens()
ref = [(a.pos.x, a.pos.y, a.pos.z) for r in st[0]['A'] if r.name == 'O90' for a in r]
refc = cen(ref)
print(f'기준 리간드 O90 결정 좌표: 중원자 {len(ref)}개, 중심 ({refc[0]:.2f}, {refc[1]:.2f}, {refc[2]:.2f})\n')

# 수용체 (접촉 잔기 판정용)
rec = [(r.name, r.seqid.num, [(a.pos.x, a.pos.y, a.pos.z) for a in r])
       for r in st[0]['A'] if r.name not in ('HOH', 'O90', 'SO4')]

def contacts(pose, cut=4.0):
    s = set()
    for nm, num, ats in rec:
        for a in ats:
            if any(dist(a, p) < cut for p in pose):
                s.add((nm, num)); break
    return s

ref_con = contacts(ref)
print(f'O90 결정 접촉 잔기 {len(ref_con)}개\n')


def rmsd_vs_xtal(pdbqt):
    """재도킹 1위 포즈와 결정 좌표의 RMSD를 대칭을 고려해 계산한다."""
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolAlign
    from rdkit import RDLogger
    RDLogger.DisableLog('rdApp.*')
    # RDKit의 파일 읽기는 윈도우에서 비ASCII 경로를 처리하지 못하므로
    # 내용을 읽어 molblock으로 넘긴다.
    xtal = Chem.MolFromMolBlock((ROOT / 'O90ref.sdf').read_text(encoding='utf-8'),
                                removeHs=True)
    rows, started = [], False
    for ln in Path(pdbqt).read_text(encoding='utf-8', errors='replace').splitlines():
        if ln.startswith('MODEL'):
            started = (rows == []); continue
        if ln.startswith('ENDMDL'):
            break
        if started and ln.startswith(('ATOM', 'HETATM')):
            t = ln[77:79].strip().upper()
            if t in ('H', 'HD', 'HS'):
                continue
            # PDBQT 원자 타입 -> 원소. 'A'는 방향족 탄소다.
            # t[:1]만 쓰면 Cl이 C가 되어 템플릿 대조가 실패한다 (O90에는 Cl과 F3가 있다).
            el = {'A': 'C', 'NA': 'N', 'OA': 'O', 'SA': 'S',
                  'CL': 'Cl', 'BR': 'Br'}.get(t, t.capitalize())
            rows.append('HETATM%5d %-4s LIG A   1    %s  1.00  0.00          %2s'
                        % (len(rows) + 1, t[:4], ln[30:54], el))
    tmp = ROOT / '_redock_pose.pdb'
    tmp.write_text('\n'.join(rows) + '\nEND\n')
    pose = Chem.MolFromPDBBlock(tmp.read_text(encoding='utf-8'), removeHs=True, sanitize=False)
    tpl = Chem.MolFromSmiles(Chem.MolToSmiles(xtal))
    fixed = AllChem.AssignBondOrdersFromTemplate(tpl, pose)
    return rdMolAlign.CalcRMS(fixed, xtal)

TARGETS = (('O90재도킹26',        'O90 재도킹 26 Å (프로토콜 검증)'),
           ('O90재도킹34',        'O90 재도킹 34 Å (프로토콜 검증, 넓은 상자)'),
           ('TryprostatinB집중26', 'Tryprostatin B 집중 26 Å'),
           ('TryprostatinB자유34', 'Tryprostatin B 자유탐색 34 Å'),
           # 유사체. LXRα 직접 결합이 SPR로 보고됨 (Kd 10.2 nM, PMID 38334086).
           ('TryprostatinA집중26', 'Tryprostatin A 집중 26 Å (유사체)'),
           ('TryprostatinA자유34', 'Tryprostatin A 자유탐색 34 Å (유사체)'))
best = {}
centres = {}
for tag, label in TARGETS:
    f = ROOT / f'{tag}.pdbqt'
    if not f.exists():
        print(f'--- {label}: 파일 없음'); continue
    ps = poses(f)
    p1 = ps[0]
    c1 = cen(p1)
    sc = score(f)
    print(f'--- {label}  (포즈 {len(ps)}개, 중원자 {len(p1)}개) ---')
    print(f'    Vina 결합에너지: {sc} kcal/mol')
    print(f'    1위 포즈 중심 ({c1[0]:.2f}, {c1[1]:.2f}, {c1[2]:.2f})')
    print(f'    기준 리간드 중심까지 거리: {dist(c1, refc):.2f} Å')
    near = sum(1 for a in p1 if any(dist(a, r) < 4.0 for r in ref))
    print(f'    기준 리간드 원자와 4 Å 이내: {near}/{len(p1)}개')
    con = contacts(p1)
    sh = sorted(con & ref_con, key=lambda t: t[1])
    print(f'    접촉 잔기 {len(con)}개, 기준과 공통 {len(sh)}개')
    print('      공통:', ', '.join(f'{n}{i}' for n, i in sh) if sh else '없음')
    if len(p1) == len(ref):   # 재도킹이면 RMSD
        # 원자 순서로 짝지으면 안 된다. PDBQT와 결정 좌표의 원자 순서가 다르므로
        # 결합 연결성을 맞춘 뒤 대칭을 고려한 RMSD를 계산한다.
        print(f'    결정 좌표와 RMSD: {rmsd_vs_xtal(f):.3f} Å  (대칭 고려, 정렬 없이 제자리)')
    best[label] = (sc, dist(c1, refc), near, len(p1), len(sh))
    centres[label] = c1
    print()

print('=== 요약 ===')
print(f"{'작업':34s} {'Vina':>8s} {'기준중심거리':>11s} {'4Å이내':>10s} {'공통잔기':>8s}")
for k, (sc, d, nr, tot, shn) in best.items():
    print(f'{k:34s} {sc:8.3f} {d:9.2f} Å {nr:6d}/{tot:<4d} {shn:7d}')

# 집중탐색 26 Å끼리 1위 포즈 중심이 얼마나 가까운지. 같은 하위 포켓에 들어갔는지 본다.
print('\n=== 1위 포즈 중심 사이 거리 (집중 26 Å끼리, Å) ===')
pick = [(lab, c) for lab, c in centres.items() if '집중 26' in lab]
if pick:
    names = [l.split(' 집중')[0] for l, _ in pick]
    print(f"{'':22s}" + ''.join(f'{n[:16]:>18s}' for n in names))
    for (la, ca), na in zip(pick, names):
        row = ''.join(f'{dist(ca, cb):18.2f}' for _, cb in pick)
        print(f'{na[:20]:22s}' + row)
