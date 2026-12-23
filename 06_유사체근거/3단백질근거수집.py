# -*- coding: utf-8 -*-
"""3단계: 유사체(>=70%)의 단백질 표적 근거 수집. 세포주·개체 데이터는 제외.
ChEMBL target 엔드포인트로 target_type을 실제로 확인해 '단백질'을 추정이 아닌 사실로 판정한다.
"""
import json, sys, time, urllib.request
from pathlib import Path

BASE = 'https://www.ebi.ac.uk/chembl/api/data'
OUT = Path(sys.argv[1]); (OUT / 'c').mkdir(parents=True, exist_ok=True)

def get(url, cache, tries=3):
    p = OUT / 'c' / cache
    if p.exists():
        return json.loads(p.read_text(encoding='utf-8'))
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={'Accept': 'application/json'})
            with urllib.request.urlopen(req, timeout=180) as r:
                d = json.loads(r.read().decode())
            p.write_text(json.dumps(d), encoding='utf-8'); return d
        except Exception as e:
            if k == tries - 1:
                return {'error': str(e)}
            time.sleep(4)

rep = json.loads((OUT / '_similarity_report.json').read_text(encoding='utf-8'))
SKIP = {'Melbex'}                      # 본인이 IMPDH 근거 보유 -> 1순위
cand_hits, allids = {}, set()
for name, v in rep.items():
    if name in SKIP:
        continue
    ik = v['InChIKey2D']
    hits = [h for h in v['hits'] if h['ik'].split('-')[0] != ik and h['sim'] >= 70]
    cand_hits[name] = hits
    allids |= {h['id'] for h in hits}
print('후보 %d개, 70%% 이상 유사체 합집합 %d종' % (len(cand_hits), len(allids)), flush=True)

# 활성 수집
ids = sorted(allids)
acts = []
for i in range(0, len(ids), 40):
    chunk = ids[i:i+40]
    off = 0
    while True:
        d = get(f'{BASE}/activity?molecule_chembl_id__in={",".join(chunk)}'
                f'&format=json&limit=1000&offset={off}', f'act_{i}_{off}.json')
        a = d.get('activities', []) if isinstance(d, dict) else []
        acts += a
        tot = ((d.get('page_meta') or {}).get('total_count') or 0) if isinstance(d, dict) else 0
        off += 1000
        if off >= tot or not a:
            break
    print(f'  {i+len(chunk)}/{len(ids)} 누적 활성 {len(acts)}건', flush=True)

# 표적 유형을 실제 조회로 확정
tids = sorted({x.get('target_chembl_id') for x in acts if x.get('target_chembl_id')})
tinfo = {}
for i in range(0, len(tids), 50):
    chunk = tids[i:i+50]
    d = get(f'{BASE}/target?target_chembl_id__in={",".join(chunk)}&format=json&limit=100',
            f'tgt_{i}.json')
    for t in (d.get('targets', []) if isinstance(d, dict) else []):
        tinfo[t['target_chembl_id']] = (t.get('target_type'), t.get('pref_name'),
                                        t.get('organism'),
                                        [c.get('accession') for c in
                                         (t.get('target_components') or [])])
print('표적 %d종 유형 확인' % len(tinfo), flush=True)

PROT = {'SINGLE PROTEIN', 'PROTEIN COMPLEX', 'PROTEIN FAMILY', 'PROTEIN-PROTEIN INTERACTION'}
POT = {'IC50', 'Ki', 'Kd', 'EC50'}
by_mol = {}
for x in acts:
    ti = tinfo.get(x.get('target_chembl_id'))
    if not ti or ti[0] not in PROT:
        continue
    if x.get('standard_type') not in POT or not x.get('standard_value'):
        continue
    by_mol.setdefault(x['molecule_chembl_id'], []).append(
        (ti[1], x['target_chembl_id'], ti[2], ';'.join(a for a in ti[3] if a),
         x['standard_type'], float(x['standard_value']), x.get('standard_units'),
         x.get('assay_chembl_id'), x.get('document_chembl_id')))

out = {}
for name, hits in cand_hits.items():
    rows = []
    for h in sorted(hits, key=lambda z: -z['sim']):
        for r in by_mol.get(h['id'], []):
            rows.append({'analog': h['id'], 'analog_name': h['name'], 'sim': h['sim'],
                         'target': r[0], 'target_id': r[1], 'organism': r[2],
                         'uniprot': r[3], 'type': r[4], 'value': r[5], 'units': r[6],
                         'assay': r[7], 'doc': r[8]})
    out[name] = rows
    print(f'{name}: 단백질 근거 {len(rows)}건', flush=True)
(OUT / '_evidence.json').write_text(json.dumps(out, ensure_ascii=False), encoding='utf-8')
print('\n3단계 완료')
