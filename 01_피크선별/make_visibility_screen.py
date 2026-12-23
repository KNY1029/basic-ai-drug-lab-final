# -*- coding: utf-8 -*-
"""raw mzXML 전체에 대한 1차 '보이는 피크' 스크리닝 (파일 단위 병렬).

기존 docking_cases_v2 는 건드리지 않고 `final_results/visibility_screen` 에만 저장한다.
SIRIUS 주석이 없는 파일에도 적용할 수 있도록, 특정 화합물을 지정하지 않고
스펙트럼 전체 m/z 를 0.10 Da 빈으로 나눠 각 빈의 XIC에서 피크를 찾는다.

실행: python make_visibility_screen.py
코어 수 조절: $env:VIS_NWORKERS='8'; python make_visibility_screen.py
"""
import base64
import os
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from lxml import etree

DATA = r'D:\기초ai신약실습\질량분석 실습데이터(3)'
OUT = r'D:\기초ai신약실습\final_results\visibility_screen'

# ---------------- 가시성 기준 ----------------
BIN = 0.10
MZ_LO, MZ_HI = 50.0, 1200.0
NB = int((MZ_HI - MZ_LO) / BIN) + 1
MIN_INT = 2.0e5          # 후보 사전 필터
SNR_MIN = 12.0
FWHM_LO, FWHM_HI = 0.03, 0.15
NHALF_MIN = 8
HUMPS_MAX = 1            # 정점 높이 90% 이상으로 올라가는 언덕 수
HUMP_FRAC = 0.90
DRT_MAX = 0.20           # 같은 피크를 이웃 빈에서 중복 검출했을 때 병합 기준
DMZ_MERGE = 0.30
MIN_GLOBAL_FRAC = 0.001   # 파일 전체 최대 신호의 0.1% 이상만 유지
TOP_PER_FILE = 100000
NOISE_FLOOR = 1000.0
NWORKERS = max(1, int(os.environ.get('VIS_NWORKERS', '6')))

CRITERIA = [
    ('대상 m/z', '50–1200 Da 전체, 0.10 Da 빈'),
    ('추출 창', '±0.10 Da, raw MS1, 스무딩 없음'),
    ('최소 세기', '≥ 2.0 × 10^5 (후보 사전 필터)'),
    ('상대 가시성', '파일 전체 최대 신호의 0.1% 이상'),
    ('SNR', '≥ 12 (정점 ±0.5분 내 MAD noise, floor 1,000)'),
    ('FWHM', '0.03–0.15 분'),
    ('반고점 이상 연속 스캔', '≥ 8'),
    ('어깨 언덕 수', '≤ 1 (정점 90% 이상 높이의 국소극대)'),
    ('RT 기준', 'SIRIUS 주석 없음 → 피크 자체 정점 사용'),
    ('중복 병합', 'ΔRT ≤ 0.20분 & Δm/z ≤ 0.30 Da'),
    ('파일별 상한', '상위 %d개' % TOP_PER_FILE),
    ('처리 방식', '파일 단위 병렬 (기본 %d 워커)' % NWORKERS),
]


def local(tag):
    return tag.rsplit('}', 1)[-1]


def decode(text, prec):
    arr = np.frombuffer(base64.b64decode(text or ''),
                        dtype='>f4' if prec == 32 else '>f8')
    return arr[0::2].astype(float), arr[1::2].astype(float)


def hump_count(y, l, r, apex):
    """반고점 구간에서 apex 90% 이상으로 솟은 언덕 수 (지그제그 배제)."""
    lo, hi = max(l, 1), min(r, len(y) - 2)
    if hi < lo:
        return 0
    thr = apex * HUMP_FRAC
    seg = y[lo:hi + 1]
    above = seg >= thr
    if not above.any():
        return 0
    n = 0
    in_hump = False
    for v in above:
        if v and not in_hump:
            n += 1
            in_hump = True
        elif not v:
            in_hump = False
    return n


def detect(y, rt):
    """한 XIC 컬럼에서 기준을 통과하는 피크 리스트 반환."""
    out = []
    if y.size < 12 or float(y.max()) < MIN_INT:
        return out
    idx = np.where((y[1:-1] >= y[:-2]) & (y[1:-1] > y[2:]) & (y[1:-1] >= MIN_INT))[0] + 1
    for i in idx:
        apex = float(y[i])
        half = apex / 2.0
        l = int(i)
        while l > 0 and y[l - 1] >= half and (rt[i] - rt[l - 1]) <= 0.2:
            l -= 1
        r = int(i)
        while r < len(y) - 1 and y[r + 1] >= half and (rt[r + 1] - rt[i]) <= 0.2:
            r += 1
        fwhm = float(rt[r] - rt[l])
        nh = r - l + 1
        if not (FWHM_LO <= fwhm <= FWHM_HI and nh >= NHALF_MIN):
            continue
        humps = hump_count(y, l, r, apex)
        if humps > HUMPS_MAX:
            continue
        w = (rt >= rt[i] - 0.5) & (rt <= rt[i] + 0.5)
        w &= np.abs(rt - rt[i]) > 0.12
        vals = y[w]
        if vals.size >= 8:
            noise = max(1.4826 * float(np.median(np.abs(vals - np.median(vals)))), NOISE_FLOOR)
        else:
            noise = NOISE_FLOOR
        snr = apex / noise
        if snr < SNR_MIN:
            continue
        out.append(dict(apex_rt=float(rt[i]), apex=apex, fwhm=fwhm,
                        nhalf=nh, snr=float(snr), humps=humps, l=l, r=r))
    return out


def process_file(fn):
    """한 개 mzXML 처리 -> (행 리스트, 요약 dict). Pool 워커용 최상위 함수."""
    stem = fn[:-6] if fn.lower().endswith('.mzxml') else fn
    path = os.path.join(DATA, fn)
    rts, bincodes, ints, rawscans, bpc = [], [], [], [], []
    for _, el in etree.iterparse(path, events=('end',), huge_tree=True):
        if local(el.tag) != 'scan':
            continue
        if el.get('msLevel') == '1':
            rt = float(el.get('retentionTime', 'PT0S').replace('PT', '').replace('S', '')) / 60
            pk = el.find('{*}peaks')
            if pk is not None and pk.text:
                mz, ii = decode(pk.text, int(pk.get('precision', '32')))
            else:
                mz = ii = np.array([])
            ok = (mz >= MZ_LO) & (mz < MZ_HI) if len(mz) else np.array([], bool)
            codes = ((mz[ok] - MZ_LO) / BIN).astype(int) if ok.any() else np.array([], int)
            rts.append(rt); bincodes.append(codes); ints.append(ii[ok]); rawscans.append((mz, ii))
            bpc.append(float(ii.max()) if len(ii) else 0.0)
        el.clear()

    rt = np.asarray(rts, dtype=float)
    if rt.size < 12:
        return [], dict(file=stem, scans=len(rt), raw_localmax=0, peaks=0, kept=0)
    bpc = np.asarray(bpc, dtype=float)
    gmax = float(bpc.max())

    mat = np.zeros((len(rt), NB), dtype=np.float32)
    for n, (codes, vals) in enumerate(zip(bincodes, ints)):
        if codes.size == 0:
            continue
        order = np.argsort(codes)
        c = codes[order]; v = vals[order].astype(np.float32)
        uniq, start = np.unique(c, return_index=True)
        mat[n, uniq] = np.maximum.reduceat(v, start)

    cands = []
    active = np.where(mat.max(axis=0) >= MIN_INT)[0]
    raw_localmax = 0
    for b in active:
        y = mat[:, b]
        raw_localmax += int(np.sum((y[1:-1] >= y[:-2]) & (y[1:-1] > y[2:]) & (y[1:-1] >= MIN_INT)))
        for p in detect(y, rt):
            q = dict(p)
            q['bin_mz'] = MZ_LO + (b + 0.5) * BIN
            q['bin'] = int(b)
            cands.append(q)

    # 이웃 빈 중복 병합: RT·m/z 가 가까우면 가장 강한 것 하나만 남김
    cands.sort(key=lambda z: -z['apex'])
    merged = []
    for c in cands:
        dup = False
        for m in merged:
            if abs(c['apex_rt'] - m['apex_rt']) <= DRT_MAX and abs(c['bin_mz'] - m['bin_mz']) <= DMZ_MERGE:
                dup = True
                break
        if not dup:
            merged.append(c)
    merged = [m for m in merged if m['apex'] >= gmax * MIN_GLOBAL_FRAC]
    merged.sort(key=lambda z: -z['apex'])
    merged = merged[:TOP_PER_FILE]

    rows = []
    for rank, m in enumerate(merged, 1):
        j = int(np.argmin(np.abs(rt - m['apex_rt'])))
        mz_scan, ii_scan = rawscans[j]
        b = m['bin']
        lo, hi = m['bin_mz'] - BIN, m['bin_mz'] + BIN
        sel = (mz_scan >= lo) & (mz_scan < hi)
        mz_rep = float(mz_scan[sel][np.argmax(ii_scan[sel])]) if sel.any() else m['bin_mz']
        rows.append(dict(
            file=stem, rank=rank,
            apex_rt=round(m['apex_rt'], 4),
            mz=round(mz_rep, 5),
            bin_mz=round(m['bin_mz'], 2),
            apex=round(m['apex'], 1),
            snr=round(m['snr'], 1),
            fwhm=round(m['fwhm'], 4),
            nhalf=m['nhalf'],
            humps=m['humps'],
            bpc_at_apex=round(float(bpc[j]), 1),
            frac_global=round(m['apex'] / gmax, 6) if gmax > 0 else 0.0,
        ))
    return rows, dict(file=stem, scans=len(rt), raw_localmax=raw_localmax,
                      peaks=len(cands), kept=len(rows))


def main():
    os.makedirs(OUT, exist_ok=True)
    t0 = time.perf_counter()
    files = sorted(f for f in os.listdir(DATA) if f.lower().endswith('.mzxml'))
    print('mzXML 파일: %d | 워커: %d' % (len(files), NWORKERS), flush=True)

    rows, file_summary = [], []
    if NWORKERS == 1:
        for n, fn in enumerate(files, 1):
            r, s = process_file(fn)
            rows.extend(r); file_summary.append(s)
            print('  %2d/%d %-12s 원시 %5d -> 유지 %2d (%.1fs)' %
                  (n, len(files), s['file'], s['peaks'], s['kept'], time.perf_counter() - t0), flush=True)
    else:
        with Pool(NWORKERS) as pool:
            for n, (r, s) in enumerate(pool.imap_unordered(process_file, files, chunksize=1), 1):
                rows.extend(r); file_summary.append(s)
                if n % 5 == 0 or n == len(files):
                    print('  %2d/%d 완료 (누적 %d개, %.1fs)' %
                          (n, len(files), len(rows), time.perf_counter() - t0), flush=True)

    file_summary.sort(key=lambda z: z['file'])
    df = pd.DataFrame(rows)
    if not df.empty:
        df = df.sort_values(['file', 'rank']).reset_index(drop=True)
    fs = pd.DataFrame(file_summary)
    crit = pd.DataFrame(CRITERIA, columns=['항목', '기준'])
    top = df.groupby('file', sort=True).head(5).copy() if not df.empty else pd.DataFrame(columns=df.columns)

    # RT 클러스터 요약: 같은 시각의 이온들을 묶어 파일당 후보 수를 크게 줄임
    cl = []
    for f, s in df.groupby('file', sort=True):
        s = s.sort_values('apex_rt')
        groups, cur = [], []
        # 고정 창: 클러스터 첫 피크 기준 0.05분 안쪽만 묶는다.
        # (기존엔 마지막 행 기준 0.03분이라 여러 피크가 사슬처럼 이어져
        #  7~8.5분이 한 클러스터로 뭉치는 문제가 있었다.)
        for _, row in s.iterrows():
            if cur and row['apex_rt'] - cur[0]['apex_rt'] > 0.05:
                groups.append(cur); cur = []
            cur.append(row)
        if cur:
            groups.append(cur)
        for gi, g in enumerate(groups, 1):
            g = sorted(g, key=lambda r: -r['apex'])
            uniq, seen = [], []
            for r in g:
                if all(abs(r['mz'] - m) > 0.30 for m in seen):
                    seen.append(r['mz']); uniq.append(r)
                if len(uniq) >= 8:
                    break
            best = g[0]
            cl.append(dict(file=f, cluster=gi, rt=round(best['apex_rt'], 4),
                           n_ions=len(g), apex=round(best['apex'], 1),
                           snr=best['snr'], frac_global=best['frac_global'],
                           mz_top8='; '.join('%.5f' % r['mz'] for r in uniq)))
    cldf = pd.DataFrame(cl)
    if not cldf.empty:
        cldf = cldf.sort_values(['file', 'frac_global'], ascending=[True, False]).reset_index(drop=True)
        cldf['rank'] = cldf.groupby('file').cumcount() + 1

    df.to_csv(os.path.join(OUT, 'visibility_peaks_all.csv'), index=False, encoding='utf-8-sig')
    if not cldf.empty:
        cldf.to_csv(os.path.join(OUT, 'visibility_rt_clusters.csv'), index=False, encoding='utf-8-sig')
    out_xlsx = os.path.join(OUT, 'visibility_screen.xlsx')
    with pd.ExcelWriter(out_xlsx, engine='openpyxl') as w:
        fs.to_excel(w, sheet_name='파일별요약', index=False)
        cldf.to_excel(w, sheet_name='RT클러스터', index=False)
        top.to_excel(w, sheet_name='이온상위5', index=False)
        df.to_excel(w, sheet_name='전체피크', index=False)
        crit.to_excel(w, sheet_name='기준', index=False)
        w.sheets['파일별요약'].freeze_panes = 'A2'

    readme = """# 1차 가시성 스크리닝 (raw mzXML 전체)

- 대상: `D:\\기초ai신약실습\\질량분석 실습데이터(3)` 의 mzXML %d개 전체
- 기존 `docking_cases_v2` / `docking_cases` 는 수정하지 않았습니다.
- SIRIUS 주석이 없는 파일에도 적용할 수 있도록, **화합물을 지정하지 않고 스펙트럼 전체 m/z**를 대상으로 합니다.
- RT 기준은 SIRIUS 주석이 아니라 **검출된 피크 자체 정점**입니다.
- 따라서 이 결과는 "보이는 피크" 후보 목록이며, 동정은 이후 SIRIUS/8게이트 단계에서 수행합니다.
- 파일 단위 병렬 처리(%d 워커). 결과는 워커 수와 무관하게 파일명·rank로 정렬됩니다.

## 기준

%s

## 파일

- `visibility_peaks_all.csv` : 전체 통과 피크 (m/z 단위)
- `visibility_rt_clusters.csv` : RT 클러스터 요약 (파일당 약 60개, m/z 상위 8개 포함)
- `visibility_screen.xlsx` : 파일별 요약 / RT클러스터 / 이온상위5 / 전체피크 / 기준
- `make_visibility_screen.py`, `make_visibility_figs.py` : 재현 스크립트 (같은 폴더)

## 해석 주의

- `mz`는 피크 정점 스캔에서 해당 0.10 Da 빈 안의 가장 강한 이온의 실제 m/z입니다. 어댑트·동위원소일 수 있습니다.
- `bin_mz`는 0.10 Da 빈 중심값입니다. m/z 정밀 동정은 이후 SIRIUS 단계에서 해야 합니다.
- `humps`는 정점 높이 90%% 이상으로 솟은 언덕 수입니다. 2 이상이면 어깨·지그제그 피크라 제외했습니다.
- `frac_global`는 피크 세기 / 파일 전체 최대 BPC입니다. 파일 내부 상대 가시성 지표이며 절대 비교에 쓰지 마세요.
- SIRIUS/8게이트에 넣을 때는 `visibility_rt_clusters.csv`의 RT와 `mz_top8`을 사용하면 됩니다. 같은 RT 클러스터 안의 이온 중 어느 것이 실제 화합물인지는 SIRIUS 주석으로 판별해야 합니다.
""" % (len(files), NWORKERS, '\n'.join('- `%s`: %s' % (a, b) for a, b in CRITERIA))
    with open(os.path.join(OUT, 'README_1차.md'), 'w', encoding='utf-8') as fh:
        fh.write(readme)

    print('\n파일 %d개 | 통과 피크 %d개 | 파일당 평균 %.1f개 | 총 %.1fs' %
          (len(fs), len(df), len(df) / max(len(fs), 1), time.perf_counter() - t0))
    print('저장:', OUT)


if __name__ == '__main__':
    main()
