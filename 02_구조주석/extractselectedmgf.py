# -*- coding: utf-8 -*-
"""선별된 243개 BPC 피크(및 공용출 top5_mz)에 대해 원본 mzXML에서 MS1+MS2를 추출해
SIRIUS 6.5.4 입력용 통합 MGF를 병렬 생성한다.

규칙 (BHM29-2_work_record.docx 준수):
  - m/z 202.077 ± 0.01 제외
  - MS2 precursor 피크 유지
  - MS2 피크 3개 미만도 유지 (피크 0개만 제외)
  - 같은 FEATURE_ID로 MS1(동위원소 창) + MS2 스펙트럼을 묶어 SIRIUS에 입력
"""
import base64
import os
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from lxml import etree

DATA_DIR = r'D:\기초ai신약실습\질량분석 실습데이터(3)'
PEAKS_CSV = r'D:\기초ai신약실습\final_results\visibility_screen\selected_peaks_strict.csv'
OUT_DIR = r'D:\기초ai신약실습\final_results\sirius_selected'

ARTIFACT_MZ = 202.077
ARTIFACT_TOL = 0.01
RT_WIN_MIN = 0.15
MZ_TOL_PPM = 15.0
MZ_TOL_DA_MIN = 0.015
NWORKERS = 8

os.makedirs(OUT_DIR, exist_ok=True)


def local(tag):
    return tag.rsplit('}', 1)[-1]


def decode(text, prec):
    if not text:
        return np.array([], dtype=float), np.array([], dtype=float)
    arr = np.frombuffer(base64.b64decode(text), dtype='>f4' if prec == 32 else '>f8')
    return arr[0::2].astype(float), arr[1::2].astype(float)


def extract_one_file(arg):
    fn, peak_rows = arg
    path = os.path.join(DATA_DIR, fn + '.mzXML')
    ms1_scans = []  # (rt_min, mz_arr, ii_arr)
    ms2_scans = []  # (rt_min, prec_mz, ce, mz_arr, ii_arr, tic)

    for _, el in etree.iterparse(path, events=('end',), huge_tree=True):
        if local(el.tag) != 'scan':
            continue
        lvl = el.get('msLevel')
        if lvl in ('1', '2'):
            rt_min = float(el.get('retentionTime', 'PT0S').replace('PT', '').replace('S', '')) / 60.0
            pk = el.find('{*}peaks')
            if pk is not None and pk.text:
                mz, ii = decode(pk.text, int(pk.get('precision', '32')))
                pos = ii > 0
                mz, ii = mz[pos], ii[pos]
            else:
                mz = ii = np.array([], dtype=float)

            if lvl == '1':
                ms1_scans.append((rt_min, mz, ii))
            else:
                pm_el = el.find('{*}precursorMz')
                if pm_el is not None and pm_el.text and len(mz) > 0:
                    try:
                        prec_mz = float(pm_el.text.strip())
                    except ValueError:
                        prec_mz = None
                    if prec_mz is not None:
                        ce = el.get('collisionEnergy', '')
                        ms2_scans.append((rt_min, prec_mz, ce, mz, ii, float(ii.sum())))
        el.clear()

    ms1_rts = np.array([s[0] for s in ms1_scans], dtype=float)
    mgf_blocks = []
    manifest_rows = []

    for p in peak_rows:
        rt_peak = float(p['rt_peak'])
        peak_rank = int(p['rank'])
        top5_str = str(p.get('top5_mz', ''))
        ion_mzs = [float(x.strip()) for x in top5_str.split(';') if x.strip()]
        if not ion_mzs:
            ion_mzs = [float(p['mz'])]

        # Find nearest MS1 scan to rt_peak
        ms1_idx = int(np.argmin(np.abs(ms1_rts - rt_peak))) if len(ms1_rts) else -1

        for ion_idx, ion_mz in enumerate(ion_mzs, 1):
            if abs(ion_mz - ARTIFACT_MZ) <= ARTIFACT_TOL:
                continue
            tol_da = max(MZ_TOL_DA_MIN, ion_mz * MZ_TOL_PPM * 1e-6)
            matched = []
            for s in ms2_scans:
                s_rt, s_prec, s_ce, s_mz, s_ii, s_tic = s
                if abs(s_rt - rt_peak) <= RT_WIN_MIN and abs(s_prec - ion_mz) <= tol_da:
                    matched.append(s)

            fid = '%s__P%02d__I%d__RT%.3f__MZ%.4f' % (fn, peak_rank, ion_idx, rt_peak, ion_mz)
            if not matched:
                manifest_rows.append(dict(
                    feature_id=fid, file=fn, peak_rank=peak_rank, ion_rank=ion_idx,
                    is_rep_mz=(ion_idx == 1), rt_peak=rt_peak, target_mz=ion_mz,
                    has_ms2=False, n_ms2_scans=0, best_ms2_peaks=0, prec_mz_used=None,
                    rt_ms2_used=None
                ))
                continue

            # Select best MS2 scan per collision energy (up to 3 scans, highest TIC)
            by_ce = {}
            for s in matched:
                ce_key = s[2]
                if ce_key not in by_ce or s[5] > by_ce[ce_key][5]:
                    by_ce[ce_key] = s
            chosen_ms2 = sorted(by_ce.values(), key=lambda x: -x[5])[:3]
            best_s = chosen_ms2[0]
            prec_used = best_s[1]
            rt_sec = best_s[0] * 60.0

            # MS1 isotope window around prec_used ([prec - 1.5, prec + 6.5])
            if ms1_idx >= 0:
                _, m1_mz, m1_ii = ms1_scans[ms1_idx]
                win = (m1_mz >= prec_used - 1.5) & (m1_mz <= prec_used + 6.5)
                if win.any():
                    lines = [
                        'BEGIN IONS',
                        'FEATURE_ID=%s' % fid,
                        'PEPMASS=%.5f' % prec_used,
                        'RTINSECONDS=%.2f' % rt_sec,
                        'CHARGE=1+',
                        'MSLEVEL=1',
                    ]
                    for m_v, i_v in zip(m1_mz[win], m1_ii[win]):
                        lines.append('%.5f %.1f' % (m_v, i_v))
                    lines.append('END IONS')
                    mgf_blocks.append('\n'.join(lines))

            # MS2 block(s) — keep precursor & keep <3 peaks (only 0 peaks excluded)
            for s_rt, s_prec, s_ce, s_mz, s_ii, s_tic in chosen_ms2:
                lines = [
                    'BEGIN IONS',
                    'FEATURE_ID=%s' % fid,
                    'PEPMASS=%.5f' % s_prec,
                    'RTINSECONDS=%.2f' % (s_rt * 60.0),
                    'CHARGE=1+',
                    'MSLEVEL=2',
                ]
                if s_ce:
                    lines.append('COLLISION_ENERGY=%s' % s_ce)
                for m_v, i_v in zip(s_mz, s_ii):
                    lines.append('%.5f %.1f' % (m_v, i_v))
                lines.append('END IONS')
                mgf_blocks.append('\n'.join(lines))

            manifest_rows.append(dict(
                feature_id=fid, file=fn, peak_rank=peak_rank, ion_rank=ion_idx,
                is_rep_mz=(ion_idx == 1), rt_peak=rt_peak, target_mz=ion_mz,
                has_ms2=True, n_ms2_scans=len(chosen_ms2), best_ms2_peaks=len(best_s[3]),
                prec_mz_used=round(prec_used, 5), rt_ms2_used=round(best_s[0], 4)
            ))

    return fn, mgf_blocks, manifest_rows


def main():
    t0 = time.perf_counter()
    peaks_df = pd.read_csv(PEAKS_CSV)
    by_file = [(fn, g.to_dict('records')) for fn, g in peaks_df.groupby('file', sort=True)]
    print('MGF 병렬 추출 시작: 파일 %d개 / 피크 %d개 / 워커 %d' %
          (len(by_file), len(peaks_df), NWORKERS), flush=True)

    all_blocks = []
    all_manifest = []
    with Pool(NWORKERS) as pool:
        for fn, blocks, mrows in pool.map(extract_one_file, by_file):
            all_blocks.extend(blocks)
            all_manifest.extend(mrows)

    mgf_path = os.path.join(OUT_DIR, 'selected_peaks_all53.mgf')
    with open(mgf_path, 'w', encoding='utf-8') as fh:
        fh.write('\n\n'.join(all_blocks) + '\n')

    mdf = pd.DataFrame(all_manifest)
    mdf.to_csv(os.path.join(OUT_DIR, 'mgf_manifest.csv'), index=False, encoding='utf-8-sig')

    has_ms2 = mdf[mdf['has_ms2']]
    rep_df = mdf[mdf['is_rep_mz']]
    rep_hit = rep_df[rep_df['has_ms2']]
    peak_any = mdf.groupby(['file', 'peak_rank'])['has_ms2'].any()
    no_ms2_peaks = peak_any[~peak_any].reset_index()
    no_ms2_peaks = no_ms2_peaks.merge(peaks_df, left_on=['file', 'peak_rank'], right_on=['file', 'rank'])
    no_ms2_peaks.to_csv(os.path.join(OUT_DIR, 'peaks_without_ms2.csv'), index=False, encoding='utf-8-sig')

    print('완료 (%.1fs):' % (time.perf_counter() - t0))
    print('  전체 ion 후보 (top5_mz): %d개 -> MS2 매칭 성공: %d개 화합물 (MGF 블록 %d개)' %
          (len(mdf), len(has_ms2), len(all_blocks)))
    print('  피크 단위 커버리지: 대표 m/z 매칭 %d/%d개 | top5_mz 중 1개 이상 매칭 %d/%d개' %
          (len(rep_hit), len(peaks_df), int(peak_any.sum()), len(peaks_df)))
    print('  MS2 전혀 없는 피크: %d개 -> peaks_without_ms2.csv 저장' % len(no_ms2_peaks))
    print('  저장:', mgf_path)


if __name__ == '__main__':
    main()
