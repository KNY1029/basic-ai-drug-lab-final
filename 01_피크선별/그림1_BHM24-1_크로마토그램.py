# -*- coding: utf-8 -*-
"""BHM24-1 후보 피크(m/z 352.2020) 크로마토그램 — 포스터용"""
import re, base64, struct, zlib, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.font_manager as fm
for nm in ('Malgun Gothic','MalgunGothic'):
    if any(f.name == nm for f in fm.fontManager.ttflist):
        plt.rcParams['font.family'] = nm; break
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['mathtext.fontset'] = 'dejavusans'

# 원자료 mzXML 은 수업에서 받은 것이라 저장소에 두지 않는다.
# 경로를 인자로 넘기거나 아래 기본값을 고치면 된다.
#   python 그림1_BHM24-1_크로마토그램.py BHM24-1.mzXML
SRC   = sys.argv[1] if len(sys.argv) > 1 else 'BHM24-1.mzXML'
TARGET, PPM = 352.2020, 5.0
ATTR  = re.compile(r'(\w+)="([^"]*)"')

def decode(txt, attrs):
    raw = base64.b64decode(txt)
    if attrs.get('compressionType') == 'zlib':
        raw = zlib.decompress(raw)
    prec = int(attrs.get('precision', '32'))
    fmt = '>%d%s' % (len(raw)//(prec//8), 'f' if prec == 32 else 'd')
    v = struct.unpack(fmt, raw)
    return np.array(v[0::2]), np.array(v[1::2])

bpc, eic, ms2 = [], [], []
txt = open(SRC, 'r', encoding='utf-8', errors='replace').read()
lo, hi = TARGET*(1-PPM/1e6), TARGET*(1+PPM/1e6)
for m in re.finditer(r'<scan\s+([^>]*)>(.*?)(?=<scan\s|</msRun>)', txt, re.S):
    a = dict(ATTR.findall(m.group(1)))
    rt = float(re.sub(r'[^0-9.\-]', '', a.get('retentionTime', '0')))/60.0
    lvl = a.get('msLevel')
    if lvl == '2':
        pm = re.search(r'<precursorMz[^>]*>([\d.]+)</precursorMz>', m.group(2))
        if pm and lo <= float(pm.group(1)) <= hi:
            ms2.append(rt)
        continue
    if lvl != '1':
        continue
    bpc.append((rt, float(a.get('basePeakIntensity', 0))))
    p = re.search(r'<peaks([^>]*)>([^<]*)</peaks>', m.group(2))
    if not p or not p.group(2).strip():
        eic.append((rt, 0.0)); continue
    mz, it = decode(p.group(2), dict(ATTR.findall(p.group(1))))
    sel = (mz >= lo) & (mz <= hi)
    eic.append((rt, float(it[sel].sum()) if sel.any() else 0.0))

bpc = np.array(bpc); eic = np.array(eic)
apex = eic[np.argmax(eic[:, 1])]
print('스캔 MS1 %d개, MS2(전구체 일치) %d개' % (len(bpc), len(ms2)))
print('EIC 꼭대기  RT %.4f분  세기 %.3e' % (apex[0], apex[1]))
print('MS2 채집 시각:', ['%.4f' % t for t in ms2[:6]])

NAVY, RED, GREEN, GREY = '#1D4E4B', '#A44A28', '#2E7D32', '#808080'
fig, ax = plt.subplots(1, 2, figsize=(17.4, 5.6), dpi=150,
                       gridspec_kw={'width_ratios': [1.25, 1]})

# (A) BPC 전체 구간
ax[0].plot(bpc[:, 0], bpc[:, 1], lw=1.0, color=NAVY)
ax[0].axvline(apex[0], color=RED, ls='--', lw=2.0)
ax[0].annotate('후보 피크\nm/z 352.2020\nRT %.2f분' % apex[0],
               xy=(apex[0], bpc[np.argmin(abs(bpc[:, 0]-apex[0])), 1]),
               xytext=(apex[0]+1.6, bpc[:, 1].max()*0.74),
               fontsize=18, color=RED, fontweight='bold',
               arrowprops=dict(arrowstyle='->', color=RED, lw=2.4))
ax[0].set_title('(A)  BPC — BHM24-1 전체 크로마토그램',
                fontsize=21, weight='bold', loc='left', color=NAVY)

# (B) EIC 확대
win = (eic[:, 0] > apex[0]-0.55) & (eic[:, 0] < apex[0]+0.55)
ax[1].plot(eic[win, 0], eic[win, 1], 'o-', ms=5, lw=2.0, color=RED)
ax[1].axvline(apex[0], color=NAVY, ls='--', lw=1.8,
              label='EIC 꼭대기  %.3f분' % apex[0])
for i, t in enumerate(ms2[:1]):
    ax[1].axvline(t, color=GREEN, ls=':', lw=2.6,
                  label='MS/MS 채집  %.3f분' % t)
ax[1].legend(fontsize=16, loc='upper right', framealpha=0.93)
ax[1].set_title('(B)  EIC — m/z 352.2020 ± 5 ppm',
                fontsize=21, weight='bold', loc='left', color=NAVY)
ins = ax[1].inset_axes([0.055, 0.40, 0.30, 0.40])
ins.plot(eic[:, 0], eic[:, 1], lw=1.0, color=RED)
ins.set_title('전 구간', fontsize=13, pad=3)
ins.tick_params(labelsize=11); ins.set_yticks([])

for a2 in ax:
    a2.set_xlabel('머무름 시간 (분)', fontsize=18)
    a2.set_ylabel('세기', fontsize=18)
    a2.tick_params(labelsize=15)
    a2.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
    a2.yaxis.get_offset_text().set_fontsize(14)

plt.tight_layout()
plt.savefig('img/p_chrom.png', dpi=150, facecolor='white')
print('저장: img/p_chrom.png')
