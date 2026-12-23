# -*- coding: utf-8 -*-
"""PLIP 입력용 복합체 PDB 만들기.
PLIP은 단백질과 리간드가 한 PDB 안에 있어야 하고, HETATM 기록을 리간드로 본다.

입력 파일 이름(ASCII로 맞춘다. openbabel/RDKit이 윈도우 한글 경로를 못 여는 경우가 있다):
  3IPS.pdb  rec.pdbqt(3IPS준비.pdbqt)  tb.pdbqt(TryprostatinB집중26)  ta.pdbqt(TryprostatinA집중26)
수소는 PLIP이 OpenBabel로 직접 붙이므로(기본 동작) 세 파일 모두에서 수소를 제거해
같은 조건으로 맞춘다. 수업 노트북도 PDB 원본(수소 없음)을 그대로 넣는 방식이었다.
"""
import sys, re
from pathlib import Path

def elem_of(line):
    """PDB 77-78열의 원소기호. 없으면 원자이름에서 추정."""
    e = line[76:78].strip()
    if e:
        return e
    nm = line[12:16]
    # 13열이 공백이면 14열부터가 원소 (예: ' CA ' = C)
    return (nm[1] if nm[0] == ' ' else nm[0:2]).strip()

def strip_h(lines):
    out = []
    for ln in lines:
        if ln.startswith(('ATOM', 'HETATM')):
            if elem_of(ln).upper() in ('H', 'D'):
                continue
        out.append(ln)
    return out

def pdbqt_receptor_to_pdb(src):
    """PDBQT 수용체 → PDB. 뒤의 전하/원자형 2열을 떼고 원소기호를 다시 채운다."""
    out = []
    for ln in Path(src).read_text(errors='replace').splitlines():
        if not ln.startswith(('ATOM', 'HETATM')):
            continue
        at = ln[77:79].strip()          # autodock 원자형 (A, NA, OA, SA, C, N ...)
        e = {'A': 'C', 'NA': 'N', 'OA': 'O', 'SA': 'S', 'HD': 'H',
             'N': 'N', 'C': 'C', 'S': 'S', 'F': 'F', 'P': 'P',
             'Zn': 'ZN', 'ZN': 'ZN', 'Cl': 'CL', 'Br': 'BR', 'I': 'I'}.get(at, at)
        if e.upper() in ('H', 'D'):
            continue
        out.append(f'{ln[:66]:66s}          {e.upper():>2s}')
    return out

def pdbqt_ligand_model1(src, resname='LIG', chain='A', resseq=1901):
    """도킹 출력 PDBQT의 1위 모델만 HETATM으로."""
    txt = Path(src).read_text(errors='replace').splitlines()
    out, inside, serial = [], False, 1
    for ln in txt:
        if ln.startswith('MODEL'):
            if inside:
                break
            inside = True
            continue
        if ln.startswith('ENDMDL'):
            break
        if not inside or not ln.startswith(('ATOM', 'HETATM')):
            continue
        at = ln[77:79].strip()
        e = {'A': 'C', 'NA': 'N', 'OA': 'O', 'SA': 'S', 'HD': 'H',
             'N': 'N', 'C': 'C', 'S': 'S'}.get(at, at)
        if e.upper() in ('H', 'D'):
            continue
        name = f'{e.upper():<2s}{serial:<2d}'[:4]
        out.append('HETATM{:5d} {:4s}{:1s}{:3s} {:1s}{:4d}{:1s}   {:s}          {:>2s}'.format(
            serial, name, ' ', resname, chain, resseq, ' ', ln[30:54], e.upper()))
        serial += 1
    return out

def renumber(lines, start=1):
    out, n = [], start
    for ln in lines:
        if ln.startswith(('ATOM', 'HETATM')):
            out.append(f'{ln[:6]}{n:5d}{ln[11:]}')
            n += 1
        else:
            out.append(ln)
    return out, n

if __name__ == '__main__':
    W = Path(sys.argv[1])

    # 1) 결정구조: 3IPS 체인 A만. 단백질 + O90 + SO4 + 물.
    src = (W / '3IPS.pdb').read_text(errors='replace').splitlines()
    keep = []
    for ln in src:
        if ln.startswith(('ATOM', 'HETATM')):
            if ln[21] != 'A':
                continue
            keep.append(ln)
        elif ln.startswith('TER'):
            keep.append(ln)
    keep = strip_h(keep)
    (W / 'crystal_O90.pdb').write_text(
        'REMARK  3IPS chain A, hydrogens stripped\n' + '\n'.join(keep) + '\nEND\n')

    # 2)/3) 도킹 포즈: 도킹에 실제로 쓴 수용체(3IPS준비.pdbqt) + 1위 포즈
    rec = pdbqt_receptor_to_pdb(W / 'rec.pdbqt')
    # 후보 1종 + 유사체 1종. 없는 파일은 건너뛴다.
    pairs = (('dock_tryprostatinB', 'tb.pdbqt'),
             ('dock_tryprostatinA', 'ta.pdbqt'))
    for tag, lig in pairs:
        if not (W / lig).exists():
            print(f'{tag}: {lig} 없음 - 건너뜀')
            continue
        lg = pdbqt_ligand_model1(W / lig)
        body, n = renumber(rec, 1)
        body = body + ['TER']
        lg, _ = renumber(lg, n + 1)
        (W / f'{tag}.pdb').write_text(
            f'REMARK  3IPS receptor (as docked) + {tag} Vina pose 1, resname LIG A 1901\n'
            + '\n'.join(body + lg) + '\nEND\n')
        print(tag, '수용체', len(rec), '원자 / 리간드', len(lg), '원자')

    nl = sum(1 for l in keep if l.startswith(('ATOM', 'HETATM')))
    print('crystal_O90', nl, '원자')
