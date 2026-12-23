"""3IPS 체인 A에서 LXRα 수용체와 기준 리간드 O90을 분리한다.

3IPS = "X-ray structure of benzisoxazole synthetic agonist bound to the LXR-alpha",
2.26 Å, 야생형(변이 0), 리간드 결합 도메인(UNP 182-447) + SRC-1 보조활성인자 펩타이드.

체인 구성
  A, B : LXRα LBD      C, D : SRC-1 펩타이드(676-700)
체인 A를 쓴다. 이유는 아래 두 가지다.
  - 체인 B는 무질서 고리(223-234)의 LEU233이 리간드 5 Å 안에 들어온다. 체인 A는 안 들어온다.
  - O90 평균 B인자가 A 62.9, B 64.4로 A가 조금 낫다.
결측 잔기는 체인 A 기준 59개지만 전부 N말단 His태그(165-204)와
바깥쪽 고리(223-234, 240-245)이고, 리간드에서 8.1~16.8 Å 떨어져 있어 포켓을 건드리지 않는다.
**결측 측쇄 원자는 0개다** (REMARK 470 없음).

보조활성인자 펩타이드는 AF-2 표면에 붙고 포켓에서 멀어 수용체에서 제외한다
(아래에서 실제 거리를 재서 출력한다).
SO4와 물은 제거한다.
"""
import sys
import gemmi
sys.stdout.reconfigure(encoding='utf-8')

st = gemmi.read_structure('3IPS.cif')
st.setup_entities()
st.remove_alternative_conformations()
st.remove_hydrogens()

# 보조활성인자가 포켓에서 얼마나 먼지 먼저 확인한다 (제외해도 되는지 근거를 남긴다)
m = st[0]
lig_pos = [a.pos for ch in m for r in ch if r.name == 'O90' and ch.name == 'A' for a in r]
for ch in m:
    if ch.name in ('C', 'D'):
        d = min(a.pos.dist(p) for r in ch for a in r for p in lig_pos)
        print(f'보조활성인자 체인 {ch.name} -> 체인 A의 O90 최단거리 {d:.1f} Å')

for ch in [c.name for c in m if c.name != 'A']:
    m.remove_chain(ch)

A = st[0]['A']
lig_res = [r for r in A if r.name == 'O90']
assert len(lig_res) == 1, f'O90 {len(lig_res)}개'
lig = lig_res[0]

# 그리드박스 중심은 잔기를 지우기 전에 계산해 둔다.
pos = [a.pos for a in lig]
cen = (sum(p.x for p in pos)/len(pos), sum(p.y for p in pos)/len(pos), sum(p.z for p in pos)/len(pos))

out = gemmi.Structure(); out.add_model(gemmi.Model('1'))
c = gemmi.Chain('A'); c.add_residue(lig); out[0].add_chain(c)
out.setup_entities(); out.write_pdb('O90좌표.pdb')
print(f'기준 리간드 O90  원자 {len(lig)}개 -> O90좌표.pdb')

st.remove_waters()
A = st[0]['A']
for i in range(len(A) - 1, -1, -1):
    if A[i].name in ('O90', 'SO4'):
        del A[i]
kinds = {}
for r in A:
    t = gemmi.find_tabulated_residue(r.name)
    k = 'AA' if (t and t.is_amino_acid()) else r.name
    kinds[k] = kinds.get(k, 0) + 1
st.setup_entities()
st.write_pdb('3IPS체인A수용체.pdb')
print('수용체 구성:', kinds, '-> 3IPS체인A수용체.pdb')

print('그리드박스 중심: %.3f %.3f %.3f' % cen)
open('박스중심.txt', 'w').write('%.3f %.3f %.3f\n' % cen)
