# -*- coding: utf-8 -*-
"""BPC-first + XIC 검증 기반 크로마토그램 피크 선택 및 시각화.

원본 mzXML 53개에서 실제 BPC 크로마토그램에 뚜렷하게 드러나는 피크를 검출하고,
각 피크 정점의 대표 m/z(배경 이온 202.077±0.01 제외)와 상위 공용출 이온(SIRIUS 입력용)을
추출한 뒤 XIC 피크 형성 여부를 검증한다.

선택 규칙
  1. BPC 5점 가우시안형 스무딩([1,4,6,4,1]/16)으로 고강도 피크 꼭대기의 1스캔 미세 떨림 제거
  2. RT >= 5.0분 (문서화 규칙)
  3. 5.0 <= RT < 9.0분:
       - BPC 돌출도(prominence): 전체 최대의 >= 3.0%, 또는 (전체 최대 >= 2.0% AND 5~9분 최대 >= 8.0%)
       - 돌출 비율(prom_ratio = prom / height) >= 0.45
       - 로컬 베이스라인 대비 높이(SBR, ±0.60분 15% 백분위 대비) >= 2.5
       - 반치폭(FWHM) 0.025 ~ 0.25분, 반치 이상 스캔 >= 5
       - 원본 BPC 거칠기(roughness) <= 1.65
  4. RT >= 9.0분 (뚜렷한 단일 피크만, 그림에 ! 표시):
       - BPC 돌출도 >= 전체 최대의 8.0%
       - 돌출 비율 >= 0.65, SBR >= 4.0
       - FWHM 0.03 ~ 0.18분, 반치 이상 스캔 >= 6
       - 주변 ±0.30분 내 높이 25% 이상 이웃 피크 0개 (고립 단일 피크)
       - 원본 BPC 거칠기 <= 1.45 (빗살 진동·컬럼 워시 제외)
  5. 대표 m/z 추출 및 XIC 검증:
       - 정점 스캔에서 배경 이온(m/z 202.077 ± 0.01)을 제외한 최강 이온을 대표 m/z로 선택
       - 상위 5개 공용출 이온(Δm/z > 0.30 Da)을 `top5_mz`에 함께 기록 (SIRIUS 입력용)
       - 대표 m/z XIC(±0.05 Da)가 정점에서 로컬 베이스라인 대비 >= 40% 돌출되는지 검증

출력 (이 스크립트와 같은 폴더)
  selected_peaks_strict.csv
  selected_chromatograms/<file>.png
  selected_chromatograms/README.md
  처리과정_요약.md
"""
import base64
import os
import time
from io import BytesIO
from multiprocessing import Pool

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'Malgun Gothic'
plt.rcParams['axes.unicode_minus'] = False
import numpy as np
import pandas as pd
from lxml import etree

BASE = r'D:\기초ai신약실습\final_results\visibility_screen'
DATA = r'D:\기초ai신약실습\질량분석 실습데이터(3)'
FIGDIR = os.path.join(BASE, 'selected_chromatograms')
SUMMARY = os.path.join(BASE, '처리과정_요약.md')

# --- 공통 기준 ---
RT_MIN = 5.0
CAUTION_RT = 9.0
MIN_SEP_MIN = 0.08
ARTIFACT_MZ = 202.077
ARTIFACT_TOL = 0.01
XIC_WIN_DA = 0.05
XIC_PROM_MIN = 0.40

# --- 5~9분 구간 기준 ---
PROM_GLOBAL_59 = 0.03
PROM_GLOBAL_59_ALT = 0.02
PROM_LOCAL_59_ALT = 0.08
PROM_RATIO_59 = 0.45
SBR_59 = 2.5
FWHM_LO_59, FWHM_HI_59 = 0.025, 0.25
NHALF_59 = 5
ROUGH_59 = 1.65

# --- 9분 이상 구간 기준 (뚜렷한 단일 피크만) ---
PROM_GLOBAL_9P = 0.08
PROM_RATIO_9P = 0.65
SBR_9P = 4.0
FWHM_LO_9P, FWHM_HI_9P = 0.03, 0.18
NHALF_9P = 6
ISO_WIN_9P = 0.30
ISO_FRAC_9P = 0.25
ROUGH_9P = 1.45

COLORS = ['#c0392b', '#2471a3', '#1e8449', '#8e44ad', '#d35400',
          '#16a085', '#2c3e50', '#7d3c98', '#b7950b', '#2980b9']

os.makedirs(FIGDIR, exist_ok=True)


def local(tag):
    return tag.rsplit('}', 1)[-1]


def decode(text, prec):
    arr = np.frombuffer(base64.b64decode(text or ''),
                        dtype='>f4' if prec == 32 else '>f8')
    return arr[0::2].astype(float), arr[1::2].astype(float)


def parse_file(fn):
    path = os.path.join(DATA, fn + '.mzXML')
    rts, bpc, scans = [], [], []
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
            rts.append(rt)
            bpc.append(float(ii.max()) if len(ii) else 0.0)
            scans.append((mz, ii))
        el.clear()
    return np.array(rts), np.array(bpc), scans


def xic(scans, target, win=XIC_WIN_DA):
    out = []
    for mz, ii in scans:
        if not len(mz):
            out.append(0.0)
            continue
        hit = np.abs(mz - target) <= win
        out.append(float(ii[hit].max()) if hit.any() else 0.0)
    return np.array(out)


def smooth5(y):
    k = np.array([1.0, 4.0, 6.0, 4.0, 1.0]) / 16.0
    if len(y) < 5:
        return y.copy()
    return np.convolve(np.pad(y, 2, mode='edge'), k, mode='valid')


def find_bpc_peaks(fn, rt, bpc, scans):
    """BPC-first 피크 검출 후 대표 m/z 추출 및 XIC 검증."""
    if len(rt) < 12:
        return []
    bpc_s = smooth5(bpc)
    gmax = float(bpc_s.max())
    raw_gmax = float(bpc.max())
    if gmax <= 0 or raw_gmax <= 0:
        return []

    m59 = (rt >= RT_MIN) & (rt < CAUTION_RT)
    max_5_9 = float(bpc_s[m59].max()) if m59.any() else gmax

    # 스무딩 BPC 국소극대 추출 및 최소 간격 병합
    raw_idx = np.where((bpc_s[1:-1] >= bpc_s[:-2]) & (bpc_s[1:-1] > bpc_s[2:]))[0] + 1
    raw_idx = sorted(raw_idx, key=lambda idx: -bpc_s[idx])
    kept_idx = []
    for idx in raw_idx:
        if all(abs(rt[idx] - rt[j]) >= MIN_SEP_MIN for j in kept_idx):
            kept_idx.append(idx)
    kept_idx.sort()

    sig_peaks = [idx for idx in kept_idx if bpc_s[idx] >= 0.02 * gmax]

    results = []
    for i in kept_idx:
        t = float(rt[i])
        if t < RT_MIN:
            continue
        h = float(bpc_s[i])

        # 좌우 골짜기 및 돌출도(Prominence) 계산 (±0.50분 한도, 더 높은 피크에서 중단)
        l_lim = int(np.searchsorted(rt, t - 0.50))
        r_lim = int(np.searchsorted(rt, t + 0.50))

        vl, l_idx = h, i
        for k in range(i - 1, max(l_lim - 1, -1), -1):
            if bpc_s[k] > h:
                break
            if bpc_s[k] < vl:
                vl = float(bpc_s[k])
                l_idx = k

        vr, r_idx = h, i
        for k in range(i + 1, min(r_lim + 1, len(bpc_s))):
            if bpc_s[k] > h:
                break
            if bpc_s[k] < vr:
                vr = float(bpc_s[k])
                r_idx = k

        valley = max(vl, vr)
        prom = h - valley
        prom_ratio = prom / h if h > 0 else 0.0

        # 로컬 베이스라인 대비 높이 (SBR)
        w_base = (rt >= t - 0.60) & (rt <= t + 0.60)
        base_loc = float(np.percentile(bpc_s[w_base], 15)) if w_base.any() else 0.0
        sbr = h / max(base_loc, 1.0)

        # 반치폭(FWHM) 및 스캔 수
        half_lvl = valley + 0.5 * prom
        li = i
        while li > l_idx and bpc_s[li - 1] >= half_lvl:
            li -= 1
        ri = i
        while ri < r_idx and bpc_s[ri + 1] >= half_lvl:
            ri += 1
        fwhm = float(rt[ri] - rt[li])
        nhalf = int(ri - li + 1)

        # 원본 BPC 거칠기 (매끄러운 단일 피크는 ~1.0, 지그제그/진동은 >1.5)
        seg_raw = bpc[li:ri + 1]
        if len(seg_raw) >= 3 and prom > 0:
            tv_raw = float(np.abs(np.diff(seg_raw)).sum())
            expected = 2.0 * max(float(seg_raw.max()) - float(min(seg_raw[0], seg_raw[-1])), 1.0)
            roughness = tv_raw / expected
        else:
            roughness = 9.9

        caution = bool(t >= CAUTION_RT)
        if not caution:
            ok_prom = (
                (prom >= PROM_GLOBAL_59 * gmax)
                or (prom >= PROM_GLOBAL_59_ALT * gmax and prom >= PROM_LOCAL_59_ALT * max_5_9)
            )
            ok = (
                ok_prom
                and prom_ratio >= PROM_RATIO_59
                and sbr >= SBR_59
                and FWHM_LO_59 <= fwhm <= FWHM_HI_59
                and nhalf >= NHALF_59
                and roughness <= ROUGH_59
            )
        else:
            # 9분 이상: 뚜렷한 고립 단일 피크만 허용
            n_near = sum(
                1 for j in sig_peaks
                if j != i and abs(rt[j] - t) <= ISO_WIN_9P and bpc_s[j] >= ISO_FRAC_9P * h
            )
            ok = (
                prom >= PROM_GLOBAL_9P * gmax
                and prom_ratio >= PROM_RATIO_9P
                and sbr >= SBR_9P
                and FWHM_LO_9P <= fwhm <= FWHM_HI_9P
                and nhalf >= NHALF_9P
                and n_near == 0
                and roughness <= ROUGH_9P
            )

        if not ok:
            continue

        # 정점 위치 미세 보정 (±0.03분 내 원본 BPC 최대)
        w_ap = np.abs(rt - t) <= 0.03
        exact_i = int(np.where(w_ap)[0][np.argmax(bpc[w_ap])]) if w_ap.any() else i
        t_exact = float(rt[exact_i])
        apex_bpc = float(bpc[exact_i])

        # 대표 m/z 및 상위 5개 공용출 이온 추출 (202.077±0.01 제외)
        mz_arr, ii_arr = scans[exact_i]
        if len(mz_arr) == 0:
            continue
        order = np.argsort(-ii_arr)
        top_ions = []
        for idx_ion in order:
            m_val = float(mz_arr[idx_ion])
            i_val = float(ii_arr[idx_ion])
            if abs(m_val - ARTIFACT_MZ) <= ARTIFACT_TOL:
                continue
            if all(abs(m_val - prev_m) > 0.30 for prev_m, _ in top_ions):
                top_ions.append((m_val, i_val))
            if len(top_ions) >= 5:
                break
        if not top_ions:
            continue
        rep_mz, rep_int = top_ions[0]

        # 대표 m/z XIC 피크 형성 여부 검증
        y_xic = xic(scans, rep_mz, win=XIC_WIN_DA)
        y_xic_s = smooth5(y_xic)
        w_x = (rt >= t_exact - 0.50) & (rt <= t_exact + 0.50)
        x_base = float(np.percentile(y_xic_s[w_x], 15)) if w_x.any() else 0.0
        x_apex = float(y_xic_s[exact_i])
        if x_apex <= 0 or (x_apex - x_base) / x_apex < XIC_PROM_MIN:
            continue

        results.append(dict(
            file=fn,
            rt_peak=round(t_exact, 4),
            mz=round(rep_mz, 5),
            apex_bpc=round(apex_bpc, 1),
            rep_int=round(rep_int, 1),
            frac_global=round(apex_bpc / raw_gmax, 4),
            prom_ratio=round(prom_ratio, 3),
            sbr=round(sbr, 2),
            fwhm=round(fwhm, 4),
            nhalf=nhalf,
            roughness=round(roughness, 2),
            caution=caution,
            top5_mz='; '.join('%.4f' % m for m, _ in top_ions),
        ))

    # 세기 순으로 rank 부여하되 그림은 RT 순으로 표시
    results.sort(key=lambda z: -z['apex_bpc'])
    for rnk, p in enumerate(results, 1):
        p['rank'] = rnk
    results.sort(key=lambda z: z['rt_peak'])
    return results


def draw(fn, rt, bpc, sel):
    """BPC 한 장에 검출된 피크 위치와 대표 m/z만 깔끔하게 표시."""
    n = len(sel)
    fig, ax = plt.subplots(figsize=(13, 5.2))
    ax.plot(rt, bpc, color='#4b4b4b', lw=0.9)
    ax.set_title('%s  |  marked peaks: %d  (BPC-first + XIC verified, RT >= %.0f min)' %
                 (fn, n, RT_MIN), fontsize=11)
    ax.set_xlabel('Retention time (min)')
    ax.set_ylabel('Base peak intensity')
    ax.grid(alpha=0.2)

    ymax = float(bpc.max()) if len(bpc) else 1.0
    ax.set_ylim(-0.04 * ymax, 1.16 * ymax)

    for k, p in enumerate(sel):
        t = p['rt_peak']
        mz = float(p['mz'])
        caution = bool(p['caution'])
        c = '#b03a2e' if caution else COLORS[k % len(COLORS)]
        ax.axvline(t, color=c, ls='-.' if caution else '--',
                   lw=1.2 if caution else 0.85, alpha=0.82)
        j = int(np.argmin(np.abs(rt - t)))
        ax.plot([t], [bpc[j]], marker='v', color=c, ms=5)
        txt = '%.2fm\n%.2f' % (t, mz)
        if caution:
            txt += ' !'
        ax.text(t, bpc[j] + 0.015 * ymax, txt, color=c, fontsize=6.6,
                ha='center', va='bottom', rotation=90, rotation_mode='anchor')

    if any(p['caution'] for p in sel):
        ax.text(0.01, 0.94, '! = RT >= 9 min (단일 피크 주의)', transform=ax.transAxes,
                fontsize=8, color='#b03a2e',
                bbox=dict(facecolor='white', alpha=0.75, edgecolor='none'))
    if n == 0:
        ax.text(0.5, 0.5, 'no marked peaks (RT >= 5 min)', ha='center', va='center',
                transform=ax.transAxes, color='#7f8c8d')

    fig.tight_layout()
    buf = BytesIO()
    fig.savefig(buf, format='png', dpi=130)
    plt.close(fig)
    with open(os.path.join(FIGDIR, fn + '.png'), 'wb') as fh:
        fh.write(buf.getvalue())


def process(fn):
    rt, bpc, scans = parse_file(fn)
    kept = find_bpc_peaks(fn, rt, bpc, scans)
    draw(fn, rt, bpc, kept)
    return fn, len(rt), kept


def write_summary(total_files, total_scans, kdf):
    n_peaks = len(kdf)
    n_files_with = int(kdf['file'].nunique()) if n_peaks else 0
    n_caution = int(kdf['caution'].sum()) if n_peaks else 0
    avg_per = n_peaks / max(total_files, 1)

    lines = [
        '# BPC-first + XIC 검증 기반 피크 선택 처리 과정 요약\n',
        '- 대상: 원본 mzXML **%d개**, MS1 스캔 **%s개**' % (total_files, format(total_scans, ',')),
        '- 실행: `make_visibility_figs.py` (BPC-first 피크 검출 → 대표 m/z 추출 → XIC 검증 → 그림 저장)',
        '- 산출 위치: `D:\\기초ai신약실습\\final_results\\visibility_screen`',
        '- 기존 `docking_cases` / `docking_cases_v2` / `batch_sirius` 는 수정하지 않았습니다.\n',
        '## 1. 방식 변경 이유 (기존 XIC-first 방식의 한계 해결)\n',
        '- 기존 방식은 스무딩 없는 raw XIC에서 `lm≤1, rev≤1`과 `noise_floor`를 적용해, 고강도 진짜 피크(예: `BHM27-2` 6.87분·5.87분, `BHM29-2` 7.40분·6.40분)가 미세 1스캔 떨림이나 깨끗한 바닥(MAD=0) 때문에 대거 탈락했습니다.',
        '- 동시에 BPC 돌출도를 검사하지 않아, 평평한 바닥 구간(예: `BHM27-2` 8.23분, `BHM24-3` 5.88분)이나 9분 이후 빗살 진동 구간이 피크로 잘못 표시되었습니다.',
        '- 이를 해결하기 위해 **BPC 자체에서 뚜렷한 피크를 먼저 검출**하고, 각 피크의 **대표 m/z 및 상위 5개 공용출 이온을 추출한 뒤 XIC로 검증**하는 방식으로 개편했습니다.\n',
        '## 2. 최종 선택 결과\n',
        '- 전체 선택 피크: **%d개** (53개 파일 중 **%d개** 파일에서 검출, 전체 파일 평균 **%.1f개**)' % (n_peaks, n_files_with, avg_per),
        '- RT 5~9분 구간: **%d개**' % (n_peaks - n_caution),
        '- RT ≥ 9분 구간 (뚜렷한 고립 단일 피크만, `!` 표시): **%d개**\n' % n_caution,
        '## 3. 적용 기준\n',
        '| 항목 | 5.0 ≤ RT < 9.0분 | RT ≥ 9.0분 (주의 `!`) | 이유 |',
        '|---|---|---|---|',
        '| BPC 스무딩 | 5점 가우시안형 `[1,4,6,4,1]/16` | 동일 | 꼭대기 1스캔 미세 떨림 제거 |',
        '| 최소 피크 간격 | 0.08분 | 0.08분 | 같은 피크 중복 표시 방지 |',
        '| BPC 돌출도 (Prominence) | 전체 최대 ≥ 3% (또는 전체 ≥ 2% & 5~9분 최대 ≥ 8%) | 전체 최대 ≥ 8% | 평평한 바닥·미세 노이즈 차단 |',
        '| 돌출 비율 (`prom_ratio`) | ≥ 0.45 | ≥ 0.65 | 높은 베이스라인 위 얕은 요철 제거 |',
        '| 로컬 베이스라인 대비 (`SBR`) | ≥ 2.5 | ≥ 4.0 | 베이스라인 대비 뚜렷한 상승 확인 |',
        '| 반치폭 (`FWHM`) | 0.025–0.25분 (스캔 ≥ 5) | 0.03–0.18분 (스캔 ≥ 6) | 좁은 스파이크·넓은 컬럼 워시 언덕 제외 |',
        '| 원본 거칠기 (`roughness`) | ≤ 1.65 | ≤ 1.45 | 삐쭉삐쭉한 지그제그·진동 제거 |',
        '| 고립 단일 피크 조건 | 제한 없음 | ±0.30분 내 높이 25% 이상 이웃 0개 | 9분대 빗살 진동·다중 뭉침 배제 |',
        '| 배경 이온 제외 | `m/z 202.077 ± 0.01` 제외 | 동일 | 알려진 배경 이온 배제 |',
        '| XIC 검증 | 대표 m/z XIC(±0.05 Da) 돌출 ≥ 40% | 동일 | 평탄한 배경 이온 오검출 차단 |\n',
        '## 4. 산출물 및 SIRIUS 연계\n',
        '- `selected_peaks_strict.csv`: 파일별 선택 피크 목록 (`rt_peak`, `mz`, `top5_mz`, `apex_bpc`, `frac_global`, `prom_ratio`, `sbr`, `fwhm`, `roughness`, `caution`)',
        '- `selected_chromatograms/`: 파일별 BPC 크로마토그램 PNG **53개** (피크 1개당 마커 1개, 라벨 겹침 최소화)',
        '- SIRIUS 계산 시 `selected_peaks_strict.csv`의 `file`, `rt_peak`, `mz` (및 공용출 이온 `top5_mz`)를 기준으로 해당 RT 구간의 MS1/MS2 스펙트럼을 바로 추출해 사용할 수 있습니다.\n',
    ]
    with open(SUMMARY, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines))


def main():
    t0 = time.perf_counter()
    files = sorted(f[:-6] for f in os.listdir(DATA) if f.lower().endswith('.mzxml'))
    print('BPC-first 피크 선택 시작: 파일 %d개' % len(files), flush=True)

    kept_rows = []
    total_scans = 0
    for n, fn in enumerate(files, 1):
        _, n_scans, kept = process(fn)
        total_scans += n_scans
        kept_rows.extend(kept)
        if n % 10 == 0 or n == len(files):
            print('  %2d/%d 처리·그림 저장 (누적 피크 %d개, %.1fs)' %
                  (n, len(files), len(kept_rows), time.perf_counter() - t0), flush=True)

    cols = ['file', 'rank', 'rt_peak', 'mz', 'apex_bpc', 'rep_int', 'frac_global',
            'prom_ratio', 'sbr', 'fwhm', 'nhalf', 'roughness', 'caution', 'top5_mz']
    kdf = pd.DataFrame(kept_rows, columns=cols)
    if not kdf.empty:
        kdf = kdf.sort_values(['file', 'rt_peak']).reset_index(drop=True)
    kdf.to_csv(os.path.join(BASE, 'selected_peaks_strict.csv'),
               index=False, encoding='utf-8-sig')

    write_summary(len(files), total_scans, kdf)

    n_peaks = len(kdf)
    n_files_with = int(kdf['file'].nunique()) if n_peaks else 0
    n_caution = int(kdf['caution'].sum()) if n_peaks else 0
    readme = """# 선택 피크 크로마토그램 (BPC-first + XIC 검증)

원본 mzXML 53개의 BPC 크로마토그램에서 실제로 뚜렷하게 보이는 피크를 검출하고,
각 피크의 대표 m/z(배경 이온 `202.077 ± 0.01` 제외)와 상위 5개 공용출 이온을 추출·검증했습니다.

- 전체 선택 피크: **%d개** (53개 중 **%d개** 파일에서 검출, 평균 **%.1f개/파일**)
- RT 5~9분: **%d개** / RT ≥ 9분 (고립 단일 피크 `!`): **%d개**
- 그림은 파일 전체 BPC 한 장이며, 피크 1개당 점선·화살표·라벨(`RT / m/z`) 1개만 표시합니다.
- 상세 지표 및 SIRIUS 입력용 `top5_mz`는 상위 폴더의 `selected_peaks_strict.csv`, 기준 요약은 `처리과정_요약.md`에 있습니다.
""" % (n_peaks, n_files_with, n_peaks / max(len(files), 1), n_peaks - n_caution, n_caution)
    with open(os.path.join(FIGDIR, 'README.md'), 'w', encoding='utf-8') as fh:
        fh.write(readme)

    print('완료: 총 %d개 피크 (5~9분 %d개, 9분+ 단일 %d개) | 검출 파일 %d/%d | %.1fs' %
          (n_peaks, n_peaks - n_caution, n_caution, n_files_with, len(files), time.perf_counter() - t0))


if __name__ == '__main__':
    main()
