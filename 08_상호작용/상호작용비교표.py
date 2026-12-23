# -*- coding: utf-8 -*-
"""여러 PLIP XML에서 관심 리간드의 상호작용을 잔기 단위로 모아 비교표를 만든다."""
import sys, io, xml.etree.ElementTree as et
from pathlib import Path

KO = {'hydrophobic_interactions': '소수성', 'hydrogen_bonds': '수소결합',
      'water_bridges': '물다리', 'salt_bridges': '염다리',
      'pi_stacks': 'pi-stack', 'pi_cation_interactions': 'pi-양이온',
      'halogen_bonds': '할로젠', 'metal_complexes': '금속'}

def grab(path, hetid):
    root = et.parse(path).getroot()
    out = {}
    for bs in root.iter('bindingsite'):
        if bs.findtext('identifiers/hetid') != hetid:
            continue
        for inter in bs.find('interactions'):
            for e in inter:
                key = (e.findtext('restype') or '') + (e.findtext('resnr') or '')
                out.setdefault(key, []).append(KO.get(inter.tag, inter.tag))
    return out

cols = []
for spec in sys.argv[2:]:
    path, het, label = spec.split('|')
    cols.append((label, grab(path, het)))

allres = sorted({k for _, d in cols for k in d},
                key=lambda s: int(''.join(c for c in s if c.isdigit())))
o = io.StringIO()
o.write('| 잔기 | ' + ' | '.join(l for l, _ in cols) + ' |\n')
o.write('|---|' + '---|' * len(cols) + '\n')
for r in allres:
    cells = []
    for _, d in cols:
        v = d.get(r)
        cells.append('·'.join(sorted(set(v))) if v else '')
    o.write(f'| **{r}** | ' + ' | '.join(cells) + ' |\n')
o.write('| **합계** | ' + ' | '.join(str(sum(len(v) for v in d.values())) for _, d in cols) + ' |\n')
Path(sys.argv[1]).write_text(o.getvalue(), encoding='utf-8')
