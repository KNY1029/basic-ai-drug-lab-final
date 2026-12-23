# -*- coding: utf-8 -*-
"""2단계: 유사체·근거 재조사 (ChEMBL).
이전 조사의 결함 — similarity 70% 컷, 상위 12건만, 후보 본인 미조회 — 을 모두 고친다.
원본 응답을 전부 파일로 남겨 나중에 독립 대조가 가능하게 한다.
"""
import csv, json, sys, time, urllib.parse, urllib.request
from pathlib import Path

BASE = 'https://www.ebi.ac.uk/chembl/api/data'
OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
THRESH = 50          # 이전 70 -> 50
LIMIT = 1000         # 이전 상위 12건 -> 전체

def get(url, cache):
    p = OUT / cache
    if p.exists():
        return json.loads(p.read_text(encoding='utf-8'))
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={'Accept': 'application/json'})
            with urllib.request.urlopen(req, timeout=120) as r:
                d = json.loads(r.read().decode())
            p.write_text(json.dumps(d), encoding='utf-8')
            return d
        except Exception as e:
            if attempt == 2:
                p.write_text(json.dumps({'error': str(e)}), encoding='utf-8')
                return {'error': str(e)}
            time.sleep(3)

CLEAN = sys.argv[3].split(',')
with open(sys.argv[1], encoding='utf-8-sig', newline='') as f:
    rows = {r['name']: r for r in csv.DictReader(f)}

report = {}
for i, name in enumerate(CLEAN, 1):
    r = rows.get(name)
    if r is None:
        print(f'{i}/{len(CLEAN)} {name}: CSV에 없음', flush=True); continue
    smi = urllib.parse.quote(r['smiles'], safe='')
    d = get(f'{BASE}/similarity/{smi}/{THRESH}?format=json&limit={LIMIT}',
            f'sim_{name.replace(" ","_").replace("/","_")}.json')
    mols = d.get('molecules', []) if isinstance(d, dict) else []
    hits = [{'id': m['molecule_chembl_id'],
             'name': m.get('pref_name'),
             'sim': float(m.get('similarity', 0)),
             'ik': ((m.get('molecule_structures') or {}).get('standard_inchi_key') or '')}
            for m in mols]
    # 후보 본인이 ChEMBL에 있는가 (있으면 유사체를 볼 까닭이 없다)
    self_hits = [h for h in hits if h['ik'].split('-')[0] == r['InChIkey2D']]
    report[name] = {'InChIKey2D': r['InChIkey2D'], 'hits': hits, 'self': self_hits,
                    'error': d.get('error') if isinstance(d, dict) else None}
    print(f'{i}/{len(CLEAN)} {name}: 유사체 {len(hits)}종, 본인 등재 {len(self_hits)}건', flush=True)

(OUT / '_similarity_report.json').write_text(json.dumps(report, ensure_ascii=False), encoding='utf-8')
print('\n2단계 완료')
