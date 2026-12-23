# -*- coding: utf-8 -*-
"""4단계: 표적 UniProt -> 도킹 가능한 PDB 구조 점검.

이번에 KMT2A를 '구조 없음'으로 잘못 적어 G9a로 간 실수를 자동으로 막는 단계다.
각 표적에 대해 아래를 사실로 확인한다.
  (1) 실험구조가 실제로 존재하는가 (RCSB Search API, UniProt accession)
  (2) 공결정 리간드가 있는가, 그 중원자 수는 (우리 후보 대비 비율 0.8~1.3이 목표)
  (3) 구조 제목에 변이(mutation)가 적혀 있는가  <- 6U9K가 변이체였던 문제
  (4) 해상도
사용법: python stageD.py <출력폴더> <UniProt> <후보중원자수> [<UniProt> <중원자수> ...]
"""
import json, re, sys, time, urllib.request
from pathlib import Path

SEARCH = 'https://search.rcsb.org/rcsbsearch/v2/query'
GQL = 'https://data.rcsb.org/graphql'
SKIP_LIG = {'HOH','ZN','SO4','GOL','EDO','CL','NA','MG','ACT','PO4','DMS','PEG','CA','K',
            'IOD','TRS','MPD','FMT','NO3','BME','CAC','NH4','UNX','UNL','BR','MN','NI',
            'FE','CU','CD','CO','ACY','IMD','BCT','AZI','SCN','MLI','TLA','CIT','EPE',
            'MES','PGE','P6G','1PE','2PE','PE4','PG4','SPD','SPM','DTT','GSH',
            # 막단백질 결정화·정제에 쓰이는 지질·세제. 약물 리간드가 아니므로 제외한다.
            'OLA','OLC','OLB','PLM','MYR','STE','CLR','CHS','Y01','LMT','LMN','DMU',
            'BOG','BNG','NAG','MAN','BMA','GAL','PCW','PEE','PGW','POV','PC1','PEF',
            'HTG','C8E','PX4','D12','LDA','SOG','UND','DD9','R16','PEV','3PH','DGA'}

def post(url, body, cache, out):
    p = out / cache
    if p.exists():
        return json.loads(p.read_text(encoding='utf-8'))
    data = json.dumps(body).encode()
    for k in range(3):
        try:
            req = urllib.request.Request(url, data=data,
                                         headers={'Content-Type': 'application/json',
                                                  'Accept': 'application/json'})
            with urllib.request.urlopen(req, timeout=180) as r:
                if r.status == 204:
                    d = {'total_count': 0, 'result_set': []}
                else:
                    d = json.loads(r.read().decode())
            p.write_text(json.dumps(d), encoding='utf-8'); return d
        except urllib.error.HTTPError as e:
            if e.code == 204:
                p.write_text('{"total_count":0,"result_set":[]}', encoding='utf-8')
                return {'total_count': 0, 'result_set': []}
            if k == 2: return {'error': str(e)}
            time.sleep(4)
        except Exception as e:
            if k == 2: return {'error': str(e)}
            time.sleep(4)

def entries_for(acc, out):
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers."
                             "reference_sequence_identifiers.database_accession",
                "operator": "exact_match", "value": acc}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers."
                             "reference_sequence_identifiers.database_name",
                "operator": "exact_match", "value": "UniProt"}}]},
         "return_type": "entry",
         "request_options": {"paginate": {"start": 0, "rows": 500},
                             "results_content_type": ["experimental"]}}
    d = post(SEARCH, q, f'srch_{acc}.json', out)
    return [x['identifier'] for x in d.get('result_set', [])], d.get('total_count', 0)

def details(ids, out, tag):
    q = ('query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id '
         'struct{title} rcsb_entry_info{resolution_combined} '
         'nonpolymer_entities{nonpolymer_comp{chem_comp{id name formula formula_weight}}}}}')
    res = {}
    for i in range(0, len(ids), 50):
        d = post(GQL, {'query': q, 'variables': {'ids': ids[i:i+50]}},
                 f'gql_{tag}_{i}.json', out)
        for e in ((d.get('data') or {}).get('entries') or []):
            res[e['rcsb_id']] = e
    return res

def heavy(formula):
    return sum(int(n or 1) for el, n in
               re.findall(r'([A-Z][a-z]?)(\d*)', (formula or '').replace(' ', ''))
               if el and el != 'H')

MUT = re.compile(r'\b[A-Z]\d{2,5}[A-Z]\b|mutant|mutation', re.I)

if __name__ == '__main__':
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    args = sys.argv[2:]
    lines = []
    for acc, nheavy in zip(args[0::2], args[1::2]):
        nheavy = int(nheavy)
        ids, tot = entries_for(acc, out)
        lines.append(f'######## {acc}: 실험구조 {tot}건')
        if not ids:
            lines.append('    도킹 불가 - 구조 없음\n'); continue
        det = details(ids, out, acc)
        rows = []
        for pid, e in det.items():
            ligs = [(c['nonpolymer_comp']['chem_comp']['id'],
                     heavy(c['nonpolymer_comp']['chem_comp'].get('formula')),
                     (c['nonpolymer_comp']['chem_comp'].get('name') or '')[:40])
                    for c in (e.get('nonpolymer_entities') or [])]
            ligs = [l for l in ligs if l[0] not in SKIP_LIG and l[1] >= 15]
            if not ligs: continue
            r = (e['rcsb_entry_info'].get('resolution_combined') or [None])[0]
            t = e['struct']['title']
            best = min(ligs, key=lambda l: abs(nheavy / max(l[1], 1) - 1.0))
            rows.append((abs(nheavy / max(best[1], 1) - 1.0), pid, r, t, best))
        if not rows:
            lines.append('    공결정 리간드(중원자>=15)를 가진 구조 없음\n'); continue
        lines.append(f'    후보 중원자 {nheavy} 기준, 리간드 크기가 맞는 순서 상위 8건')
        lines.append('    %-6s %7s %6s %-7s %5s  %s' % ('PDB','해상도','리간드','중원자','비율','변이/제목'))
        for _, pid, r, t, b in sorted(rows)[:8]:
            mm = '변이!' if MUT.search(t) else '    '
            lines.append('    %-6s %7s %6s %-7d %5.2f  %s %s'
                         % (pid, r, b[0], b[1], nheavy / max(b[1], 1), mm, t[:58]))
        lines.append('')
    Path(sys.argv[1] + '/_pdb_report.txt').write_text('\n'.join(lines), encoding='utf-8')
    print('\n'.join(lines))
