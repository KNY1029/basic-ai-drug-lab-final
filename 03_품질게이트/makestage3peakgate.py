# -*- coding: utf-8 -*-
"""3차 정밀 품질 게이트 선별 (개선된 EIC 5 + MS2 3 게이트 + CANOPUS + 구조 신뢰도 Tiering).

기존 peak_gate_분석보고서.docx의 8개 게이트를 계승하되 다음 3가지를 개선:
  1. M1(조각 수) 분자량 적응형: m/z < 400은 전구체 제외 >= 6개, m/z >= 400은 >= 10개 + explainedPeaks >= 5
  2. CANOPUS(NPClassifier / ClassyFire) 기반 지질·지방산·계면활성제 정밀 태깅
     (약리활성 핵심 계열인 Terpenoids / Steroids / Prenol lipids는 지질 제외 대상에서 보호!)
  3. 구조 일치 신뢰도(CSI:FingerID, ConfidenceScoreApproximate)를 결합한 Tier A / B / C 등급화

출력 (별도 폴더):
  - D:\기초ai신약실습\final_results\stage3_peak_gate\
"""
import base64
import os
import re
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from lxml import etree
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils.dataframe import dataframe_to_rows

DATA_DIR = r'D:\기초ai신약실습\질량분석 실습데이터(3)'
SIRIUS_DIR = r'D:\기초ai신약실습\final_results\sirius_selected'
SUM_DIR = os.path.join(SIRIUS_DIR, 'selected_peaks_all53')
OUT_DIR = r'D:\기초ai신약실습\final_results\stage3_peak_gate'
os.makedirs(OUT_DIR, exist_ok=True)

NWORKERS = 8

BADNAME_RE = re.compile(r'^(|\(?(이름 없음|unnamed|null|none|nan)\)?)$', re.I)
SURFACTANT_KW = re.compile(
    r'(polyethylene|peg[\-\s]?\d|polysorbate|tween|triton|siloxane|phthalate|dodecyl|lauryl|'
    r'stearate|palmitate|oleate|linoleate|myristate|phosphocholine|phosphoethanolamine|'
    r'glycerophospho|lysopc|lysope|ceramide|sphingosine|triacylglycerol|diacylglycerol|'
    r'monoacylglycerol|hexadecan|octadecan|tetradecan|eicosan)',
    re.I
)
JUNK_LIPID_CLASS = {
    'Fatty Acyls', 'Glycerophospholipids', 'Glycerolipids', 'Sphingolipids',
    'Saccharolipids', 'Polyketides'  # Wait: Polyketides are bioactive! Keep Polyketides!
}
JUNK_LIPID_CLASS = {
    'Fatty Acyls', 'Glycerophospholipids', 'Glycerolipids', 'Sphingolipids', 'Saccharolipids'
}


def local(tag):
    return tag.rsplit('}', 1)[-1]


def decode(text, prec):
    if not text:
        return np.array([], dtype=float), np.array([], dtype=float)
    arr = np.frombuffer(base64.b64decode(text), dtype='>f4' if prec == 32 else '>f8')
    return arr[0::2].astype(float), arr[1::2].astype(float)


def is_recognizable_name(name):
    if pd.isna(name):
        return False
    s = str(name).strip()
    if BADNAME_RE.match(s):
        return False
    if len(s) > 45:
        return False
    if len(s) > 30 and re.search(r'\d+[,\-]\d+', s):
        return False
    if s.count('[') >= 2 or s.count('(') >= 3:
        return False
    return True


def is_lipid_or_surfactant(row):
    """CANOPUS + El Gordo + 키워드 기반 비후보 지질/계면활성제 판별 (Terpenoids/Steroids 보호)."""
    pathway = str(row.get('NPC#pathway', '') or '')
    cf_class = str(row.get('ClassyFire#class', '') or '')
    elgordo = str(row.get('lipidClass', '') or '').strip()
    name = str(row.get('name', '') or '')

    # Terpenoids & Steroids are high-value natural products -> protect unless surfactant
    if 'Terpenoids' in pathway or cf_class in ('Prenol lipids', 'Steroids and steroid derivatives'):
        return bool(SURFACTANT_KW.search(name))
    if pathway == 'Fatty acids' or cf_class in JUNK_LIPID_CLASS:
        return True
    if elgordo and elgordo.lower() not in ('nan', 'none', ''):
        return True
    if SURFACTANT_KW.search(name):
        return True
    return False


def compute_file_metrics(arg):
    fn, rows = arg
    path = os.path.join(DATA_DIR, fn + '.mzXML')
    ms1_rts, ms1_scans = [], []
    ms2_scans = []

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
                ms1_rts.append(rt_min)
                ms1_scans.append((mz, ii))
            else:
                pm_el = el.find('{*}precursorMz')
                if pm_el is not None and pm_el.text and len(mz) > 0:
                    try:
                        prec = float(pm_el.text.strip())
                        ms2_scans.append((rt_min, prec, mz, ii, float(ii.sum())))
                    except ValueError:
                        pass
        el.clear()

    rt_arr = np.asarray(ms1_rts, dtype=float)
    out = []
    for r in rows:
        fid = r['mappingFeatureId']
        ion_mz = float(r['ionMass'])
        rt_sirius = float(r['retentionTimeInMinutes'])
        tol_eic = max(0.01, ion_mz * 15e-6)

        # Build EIC in [rt_sirius - 1.0, rt_sirius + 1.0]
        w_idx = np.where((rt_arr >= rt_sirius - 1.0) & (rt_arr <= rt_sirius + 1.0))[0]
        if len(w_idx) < 5:
            out.append(dict(mappingFeatureId=fid, rt_eic_apex=np.nan, d_rt=np.nan,
                            eic_apex=np.nan, eic_fwhm=np.nan, eic_dom=np.nan,
                            n_frag=0, prec_frac=np.nan))
            continue

        rt_w = rt_arr[w_idx]
        y_w = np.zeros(len(w_idx), dtype=float)
        for k, si in enumerate(w_idx):
            mz_s, ii_s = ms1_scans[si]
            if len(mz_s):
                hit = np.abs(mz_s - ion_mz) <= tol_eic
                if hit.any():
                    y_w[k] = float(ii_s[hit].max())

        # Local apex within ±0.20 min of rt_sirius
        loc = np.abs(rt_w - rt_sirius) <= 0.20
        if not loc.any() or float(y_w[loc].max()) <= 0:
            out.append(dict(mappingFeatureId=fid, rt_eic_apex=np.nan, d_rt=np.nan,
                            eic_apex=0.0, eic_fwhm=np.nan, eic_dom=0.0,
                            n_frag=0, prec_frac=np.nan))
            continue

        loc_i = int(np.where(loc)[0][np.argmax(y_w[loc])])
        apex = float(y_w[loc_i])
        rt_apex = float(rt_w[loc_i])
        d_rt = abs(rt_apex - rt_sirius)

        # FWHM
        half = apex / 2.0
        l = loc_i
        while l > 0 and y_w[l - 1] >= half:
            l -= 1
        ri = loc_i
        while ri < len(y_w) - 1 and y_w[ri + 1] >= half:
            ri += 1
        fwhm = float(rt_w[ri] - rt_w[l])

        # Local dominance within ±0.90 min
        w9 = np.abs(rt_w - rt_apex) <= 0.90
        dom = apex / float(y_w[w9].max()) if w9.any() and y_w[w9].max() > 0 else 0.0

        # Best matching MS2 scan near rt_sirius
        tol_p = max(0.015, ion_mz * 15e-6)
        ms2_hits = [s for s in ms2_scans if abs(s[0] - rt_sirius) <= 0.15 and abs(s[1] - ion_mz) <= tol_p]
        if ms2_hits:
            best_m2 = max(ms2_hits, key=lambda x: x[4])
            m2_mz, m2_ii = best_m2[2], best_m2[3]
            non_prec = np.abs(m2_mz - best_m2[1]) > 0.05
            n_frag = int(non_prec.sum())
            prec_mask = np.abs(m2_mz - best_m2[1]) <= 0.05
            prec_int = float(m2_ii[prec_mask].max()) if prec_mask.any() else 0.0
            tot_int = float(m2_ii.sum())
            prec_frac = prec_int / tot_int if tot_int > 0 else 1.0
        else:
            n_frag = 0
            prec_frac = 1.0

        out.append(dict(
            mappingFeatureId=fid,
            rt_eic_apex=round(rt_apex, 4),
            d_rt=round(d_rt, 4),
            eic_apex=round(apex, 1),
            eic_fwhm=round(fwhm, 4),
            eic_dom=round(dom, 3),
            n_frag=n_frag,
            prec_frac=round(prec_frac, 3),
        ))
    return out


def add_sheet(wb, title, df):
    ws = wb.create_sheet(title)
    for row in dataframe_to_rows(df, index=False, header=True):
        ws.append(row)
    for cell in ws[1]:
        cell.font = Font(bold=True, color='FFFFFF')
        cell.fill = PatternFill('solid', fgColor='1F4E78')
        cell.alignment = Alignment(horizontal='center')
    ws.freeze_panes = 'A2'
    for col in ws.columns:
        max_len = max((len(str(c.value or '')) for c in col[:200]), default=8)
        ws.column_dimensions[col[0].column_letter].width = min(max(max_len + 2, 10), 42)
    return ws


def main():
    t0 = time.perf_counter()
    s1 = pd.read_csv(os.path.join(SUM_DIR, 'structure_identifications.tsv'), sep='\t')
    f1 = pd.read_csv(os.path.join(SUM_DIR, 'formula_identifications.tsv'), sep='\t')
    c1 = pd.read_csv(os.path.join(SUM_DIR, 'canopus_structure_summary.tsv'), sep='\t')
    manifest = pd.read_csv(os.path.join(SIRIUS_DIR, 'mgf_manifest.csv'))

    f_cols = ['mappingFeatureId', 'numExplainedPeaks', 'explainedIntensity',
              'massErrorPrecursor(ppm)', 'lipidClass']
    c_cols = ['mappingFeatureId', 'NPC#pathway', 'NPC#superclass', 'NPC#class',
              'ClassyFire#superclass', 'ClassyFire#class', 'ClassyFire#most specific class']
    m_cols = ['feature_id', 'file', 'peak_rank', 'ion_rank', 'is_rep_mz', 'rt_peak', 'target_mz']

    df = s1.merge(manifest[m_cols], left_on='mappingFeatureId', right_on='feature_id', how='left')
    df = df.merge(f1[f_cols].drop_duplicates('mappingFeatureId'), on='mappingFeatureId', how='left')
    df = df.merge(c1[c_cols].drop_duplicates('mappingFeatureId'), on='mappingFeatureId', how='left')

    # Parallel EIC + MS2 metric extraction from 53 mzXML files
    by_file = [(fn, g[['mappingFeatureId', 'ionMass', 'retentionTimeInMinutes']].to_dict('records'))
               for fn, g in df.groupby('file', sort=True)]
    metrics = []
    with Pool(NWORKERS) as pool:
        for res in pool.map(compute_file_metrics, by_file):
            metrics.extend(res)
    mdf = pd.DataFrame(metrics)
    df = df.merge(mdf, on='mappingFeatureId', how='left')

    # --- 8 Gates (Improved) ---
    df['G1_RT일치'] = df['d_rt'] <= 0.05
    df['G2_세기'] = df['eic_apex'] >= 1.0e6
    df['G3_피크모양'] = df['eic_fwhm'].between(0.03, 0.25)
    df['G4_질량오차'] = df['massErrorPrecursor(ppm)'].abs() <= 5.0
    df['G5_국소지배도'] = df['eic_dom'] >= 0.50

    min_frag_req = np.where(df['ionMass'] < 400.0, 6, 10)
    df['M1_조각수(적응형)'] = (df['n_frag'] >= min_frag_req) & (df['numExplainedPeaks'] >= 5)
    df['M2_전구체비중'] = df['prec_frac'] < 0.80
    df['M3_SIRIUS설명력'] = (df['SiriusScoreNormalized'] >= 0.50) & (df['explainedIntensity'] >= 0.50)

    gate_cols = ['G1_RT일치', 'G2_세기', 'G3_피크모양', 'G4_질량오차',
                 'G5_국소지배도', 'M1_조각수(적응형)', 'M2_전구체비중', 'M3_SIRIUS설명력']
    df['통과게이트수'] = df[gate_cols].sum(axis=1).astype(int)
    df['게이트8전체통과'] = df[gate_cols].all(axis=1)
    df['실패게이트'] = df.apply(lambda r: ', '.join(c for c in gate_cols if not bool(r[c])) or '없음', axis=1)

    df['일반명여부'] = df['name'].apply(is_recognizable_name)
    df['지질_계면활성제'] = df.apply(is_lipid_or_surfactant, axis=1)
    df['약물성질량범위'] = df['ionMass'].between(150.0, 850.0)

    # --- Tiering ---
    def assign_tier(r):
        csi = float(r['CSI:FingerIDScore']) if pd.notna(r['CSI:FingerIDScore']) else -999.0
        conf = float(r['ConfidenceScoreApproximate']) if pd.notna(r['ConfidenceScoreApproximate']) else 0.0
        g8 = bool(r['게이트8전체통과'])
        g7 = int(r['통과게이트수']) >= 7
        ok_name = bool(r['일반명여부'])
        non_lip = not bool(r['지질_계면활성제'])
        ok_mw = bool(r['약물성질량범위'])

        if g8 and non_lip and ok_name and ok_mw and (csi >= -100.0 or (conf >= 0.50 and csi >= -130.0)):
            return 'Tier A (최우선)'
        if g8 and non_lip and ok_name and (csi >= -200.0 or conf >= 0.30):
            return 'Tier B (유망)'
        if g7 and non_lip and ok_name and ok_mw and csi >= -80.0:
            return 'Tier B (유망-7/8고득점)'
        return 'Tier C (보류/참고)'

    df['Tier'] = df.apply(assign_tier, axis=1)

    # Sort full feature table
    feat_cols = [
        'Tier', 'file', 'peak_rank', 'rt_peak', 'ion_rank', 'is_rep_mz', 'ionMass',
        'name', 'CSI:FingerIDScore', 'ConfidenceScoreApproximate', 'ConfidenceScoreExact',
        'SiriusScoreNormalized', 'explainedIntensity', 'numExplainedPeaks',
        'molecularFormula', 'adduct', 'xlogp',
        'NPC#pathway', 'NPC#superclass', 'NPC#class', 'ClassyFire#class',
        '통과게이트수', '실패게이트', '일반명여부', '지질_계면활성제',
        'd_rt', 'eic_apex', 'eic_fwhm', 'massErrorPrecursor(ppm)', 'eic_dom',
        'n_frag', 'prec_frac', 'smiles', 'InChIkey2D', 'dbflags', 'mappingFeatureId'
    ]
    df_out = df[feat_cols].sort_values(
        ['Tier', 'CSI:FingerIDScore'], ascending=[True, False]
    ).reset_index(drop=True)

    # Deduplicated unique compound tables for Tier A and Tier B
    def make_unique_table(sub_df):
        if sub_df.empty:
            return pd.DataFrame()
        rows = []
        for ik, g in sub_df.groupby('InChIkey2D', sort=False):
            best = g.sort_values(['CSI:FingerIDScore', 'eic_apex'], ascending=[False, False]).iloc[0]
            rows.append(dict(
                Tier=best['Tier'],
                name=best['name'],
                CSI_best=round(float(best['CSI:FingerIDScore']), 2),
                ConfApprox_best=round(float(best['ConfidenceScoreApproximate']), 3) if pd.notna(best['ConfidenceScoreApproximate']) else np.nan,
                SiriusNorm=round(float(best['SiriusScoreNormalized']), 3) if pd.notna(best['SiriusScoreNormalized']) else np.nan,
                formula=best['molecularFormula'],
                adduct=best['adduct'],
                ionMass=round(float(best['ionMass']), 4),
                xlogp=round(float(best['xlogp']), 2) if pd.notna(best['xlogp']) else np.nan,
                NPC_pathway=best['NPC#pathway'],
                NPC_superclass=best['NPC#superclass'],
                NPC_class=best['NPC#class'],
                rep_file=best['file'],
                rep_rt=best['rt_peak'],
                rep_is_base_mz=bool(best['is_rep_mz']),
                n_files=int(g['file'].nunique()),
                n_features=len(g),
                files=', '.join(sorted(set(g['file']))),
                gates=f"{int(best['통과게이트수'])}/8",
                failed_gates=best['실패게이트'],
                eic_apex=best['eic_apex'],
                ppm=round(float(best['massErrorPrecursor(ppm)']), 2) if pd.notna(best['massErrorPrecursor(ppm)']) else np.nan,
                n_frag=int(best['n_frag']),
                smiles=best['smiles'],
                InChIkey2D=ik,
                dbflags=best['dbflags'],
            ))
        return pd.DataFrame(rows).sort_values(['Tier', 'CSI_best'], ascending=[True, False]).reset_index(drop=True)

    tierA = make_unique_table(df_out[df_out['Tier'].str.startswith('Tier A')])
    tierB = make_unique_table(df_out[df_out['Tier'].str.startswith('Tier B')])

    # Gate pass rate summary
    gate_sum = []
    for c in gate_cols:
        n_ok = int(df[c].sum())
        gate_sum.append(dict(게이트=c, 통과_feature=n_ok, 전체_feature=len(df), 통과율=f"{100.0*n_ok/len(df):.1f}%"))
    gate_sum.append(dict(게이트='8/8 전체 통과', 통과_feature=int(df['게이트8전체통과'].sum()),
                         전체_feature=len(df), 통과율=f"{100.0*df['게이트8전체통과'].mean():.1f}%"))
    gate_sum_df = pd.DataFrame(gate_sum)

    df_out.to_csv(os.path.join(OUT_DIR, 'stage3_all_features_gate.csv'), index=False, encoding='utf-8-sig')
    tierA.to_csv(os.path.join(OUT_DIR, 'stage3_tierA_candidates.csv'), index=False, encoding='utf-8-sig')
    tierB.to_csv(os.path.join(OUT_DIR, 'stage3_tierB_candidates.csv'), index=False, encoding='utf-8-sig')

    wb = Workbook()
    wb.remove(wb.active)
    add_sheet(wb, 'TierA_최우선후보', tierA if not tierA.empty else pd.DataFrame({'비고': ['없음']}))
    add_sheet(wb, 'TierB_유망후보', tierB if not tierB.empty else pd.DataFrame({'비고': ['없음']}))
    add_sheet(wb, '게이트_통과율', gate_sum_df)
    add_sheet(wb, '전체_게이트판정', df_out)
    wb.save(os.path.join(OUT_DIR, 'stage3_peak_gate.xlsx'))

    readme = f"""# 3차 정밀 품질 게이트 선별 (EIC 5 + MS2 3 + CANOPUS + Tiering)

- 대상: 1차 BPC 가시성 통과 243개 피크(53개 파일) → SIRIUS 구조 주석 획득 **{len(df)}개 feature**
- 실행 시간: {time.perf_counter() - t0:.1f}초

## 게이트 기준 (peak_gate_분석보고서.docx 계승 및 개선)
- **EIC 5개**: `G1` ΔRT ≤ 0.05분, `G2` apex ≥ 1×10⁶, `G3` FWHM 0.03–0.25분, `G4` |ppm| ≤ 5, `G5` 국소지배도 ≥ 0.50
- **MS2 3개 (개선)**:
  - `M1` 분자량 적응형 조각 수 (`m/z < 400` → ≥ 6개, `m/z ≥ 400` → ≥ 10개) + SIRIUS 설명 피크 ≥ 5개
  - `M2` 전구체 비중 < 0.80
  - `M3` `SiriusScoreNormalized ≥ 0.50` AND `explainedIntensity ≥ 0.50`
- **CANOPUS 지질 필터**: `Fatty Acyls / Glycerophospholipids / Glycerolipids / Sphingolipids` 및 계면활성제 제외, **Terpenoids / Steroids (Prenol lipids)는 약리활성 핵심 계열로 보호**

## 최종 결과 요약
- 8/8 게이트 전체 통과 feature: **{int(df['게이트8전체통과'].sum())} / {len(df)}개 ({100.0*df['게이트8전체통과'].mean():.1f}%)**
- **Tier A (최우선 도킹/검증 후보)**: 고유 화합물 **{len(tierA)}개**
- **Tier B (유망 검토 후보)**: 고유 화합물 **{len(tierB)}개**
- **Tier C (보류/참고)**: 나머지 feature 전부 `전체_게이트판정` 시트에 실패 게이트 사유와 함께 보존

## 파일
- `stage3_peak_gate.xlsx`: `TierA_최우선후보` / `TierB_유망후보` / `게이트_통과율` / `전체_게이트판정`
- `stage3_tierA_candidates.csv`, `stage3_tierB_candidates.csv`, `stage3_all_features_gate.csv`
- `make_stage3_peak_gate.py`: 재현 스크립트
"""
    with open(os.path.join(OUT_DIR, 'README.md'), 'w', encoding='utf-8') as fh:
        fh.write(readme)

    print(f"Stage 3 완료 ({time.perf_counter() - t0:.1f}s):")
    print(f"  전체 구조주석 feature: {len(df)} | 8/8 통과: {int(df['게이트8전체통과'].sum())} ({100.0*df['게이트8전체통과'].mean():.1f}%)")
    print(f"  Tier A 고유 화합물: {len(tierA)}개 | Tier B 고유 화합물: {len(tierB)}개")
    if not tierA.empty:
        print("\n=== Tier A 최우선 후보 (상위 20) ===")
        print(tierA[['name', 'CSI_best', 'ConfApprox_best', 'formula', 'ionMass', 'NPC_pathway', 'rep_file', 'rep_rt', 'n_files']].head(20).to_string(index=False))


if __name__ == '__main__':
    main()
