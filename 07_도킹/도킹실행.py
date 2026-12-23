"""LXRα(3IPS 체인 A)에 대한 도킹.

수용체  : 3IPS 체인 A, 2.26 Å, 야생형(변이 0), 결측 측쇄 원자 0개.
그리드  : 공결정 리간드 O90의 기하 중심 (22.135, -15.659, 18.682).
상자    : 26 Å(집중)과 34 Å(자유탐색) 두 가지.
          O90은 최장 원자간 거리가 18.1 Å로 길쭉해서, 상자를 꽉 끼게 잡으면
          탐색 공간이 좁아져 재도킹이 쉽게 맞는다. 검증이 검증답게 되도록
          집중 상자도 26 Å로 넉넉히 잡았다 (각 방향 여유 약 4 Å).

작업
  1. O90ref 재도킹  — 프로토콜 검증. 결정 포즈를 되찾아오는지 본다.
  2. TryprostatinB  — 우리 후보. 해당 피크의 두 번째 구조 후보.
  3. TryprostatinA  — 유사체. LXRα 직접 결합이 SPR로 보고됨 (Kd 10.2 nM,
                       Fang Y 외, J Nat Prod 87 (2024) 322, PMID 38334086).
                       같은 조건에서 돌려 후보 점수를 견주는 기준으로 쓴다.
"""
import os, shutil, subprocess, sys
from pathlib import Path
sys.stdout.reconfigure(encoding='utf-8')

ROOT = Path(__file__).parent
# vina 실행 파일은 저장소에 두지 않는다. PATH 에 있으면 그것을 쓰고,
# 아니면 VINA_EXE 환경변수로 가리킨다.
VINA = Path(os.environ.get('VINA_EXE') or shutil.which('vina') or 'vina.exe')
CENTER = (22.135, -15.659, 18.682)
RECEPTOR = ROOT / '3IPS준비.pdbqt'

JOBS = [
    ('O90ref',        26, 'O90재도킹26'),
    ('O90ref',        34, 'O90재도킹34'),
    ('TryprostatinB', 26, 'TryprostatinB집중26'),
    ('TryprostatinB', 34, 'TryprostatinB자유34'),
    ('TryprostatinA', 26, 'TryprostatinA집중26'),
    ('TryprostatinA', 34, 'TryprostatinA자유34'),
]

for lig, box, tag in JOBS:
    if (ROOT / f'{tag}.pdbqt').exists():
        print(f'=== {tag}: 결과가 이미 있어 건너뜀 ===', flush=True)
        continue
    cmd = [str(VINA), '--receptor', str(RECEPTOR), '--ligand', str(ROOT / f'{lig}.pdbqt'),
           '--center_x', str(CENTER[0]), '--center_y', str(CENTER[1]), '--center_z', str(CENTER[2]),
           '--size_x', str(box), '--size_y', str(box), '--size_z', str(box),
           '--exhaustiveness', '32', '--cpu', '4', '--num_modes', '10', '--seed', '42',
           '--out', str(ROOT / f'{tag}.pdbqt')]
    print(f'=== {tag}  (리간드 {lig}, 상자 {box} Å, exh 32) ===', flush=True)
    # vina는 윈도우 로캘(cp949) 바이트를 섞어 출력하므로 바이트로 받아 관대하게 디코딩한다.
    r = subprocess.run(cmd, capture_output=True, timeout=7200)
    so = (r.stdout or b'').decode('utf-8', errors='replace')
    se = (r.stderr or b'').decode('utf-8', errors='replace')
    (ROOT / f'{tag}.log').write_text(so + '\n' + se, encoding='utf-8')
    print('exit', r.returncode, flush=True)
    for line in so.splitlines()[-14:]:
        print('  ', line, flush=True)
    if r.returncode:
        print('실패:', se[-400:], flush=True)
print('\n전체 완료')
