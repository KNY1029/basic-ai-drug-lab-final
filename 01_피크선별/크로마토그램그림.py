# -*- coding: utf-8 -*-
# 크로마토그램그림.py  —  BHM28-10 후보 피크(m/z 713.0973)의 포스터용 4분할 그림
#
# 실행:
#   python 크로마토그램그림.py <원본.mzXML> <202제외.mzXML> <출력폴더>
# 예:
#   python 크로마토그램그림.py \
#     "D:/기초ai신약실습/질량분석 실습데이터(3)/BHM28-10.mzXML" \
#     "D:/기초ai신약실습/질량분석 실습데이터(3)_no202/BHM28-10.mzXML" \
#     "D:/기초ai신약실습/파이프라인정리20261222/01피크선별"
#
# 주의: RDKit/matplotlib 모두 윈도우에서 한글 경로를 못 여는 경우가 있어
#       입력 mzXML은 ASCII 경로로 복사해 넘기는 편이 안전하다.
import sys, re, base64, struct, zlib, os
sys.stdout.reconfigure(encoding='utf-8')
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

FONT = next((c for c in ['Malgun Gothic', 'NanumGothic', 'Gulim']
             if any(c.lower() in f.name.lower() for f in font_manager.fontManager.ttflist)), None)
if FONT:
    plt.rcParams['font.family'] = FONT
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['mathtext.fontset'] = 'dejavusans'   # 위·아래첨자는 수식 글꼴로

ATTR = re.compile(r'(\w+)="([^"]*)"')

def read(path, want_eic=False):
    txt = open(path, 'r', encoding='utf-8', errors='replace').read()
    bpc, eic = [], []
    for m in re.finditer(r'<scan\s+([^>]*)>(.*?)(?=<scan\s|</msRun>)', txt, re.S):
        a = dict(ATTR.findall(m.group(1)))
        if a.get('msLevel') != '1':
            continue
        rt = float(re.sub(r'[^0-9.\-]', '', a.get('retentionTime', '0'))) / 60.0
        bpc.append((rt, float(a.get('basePeakIntensity', 0))))
        if not want_eic:
            continue
        p = re.search(r'<peaks([^>]*)>([^<]*)</peaks>', m.group(2))
        if not p or not p.group(2).strip():
            continue
        pa = dict(ATTR.findall(p.group(1)))
        raw = base64.b64decode(p.group(2))
        if pa.get('compressionType') == 'zlib':
            raw = zlib.decompress(raw)
        v = struct.unpack(('>%dd' % (len(raw)//8)) if pa.get('precision') == '64'
                          else ('>%df' % (len(raw)//4)), raw)
        eic.append((rt, sum(i for mz, i in zip(v[0::2], v[1::2])
                            if abs(mz - 713.0973) <= 713.0973 * 5e-6)))
    bpc.sort(); eic.sort()
    return bpc, eic

bpc_o, eic = read(sys.argv[1], want_eic=True)
bpc_n, _   = read(sys.argv[2])

RED, BLUE, GREEN, GREY, SLATE = '#c0392b', '#2471a3', '#1e8449', '#95a5a6', '#4d5656'
fig, ax = plt.subplots(2, 2, figsize=(12.5, 7.2))

# (A) 원본 BPC
x, y = zip(*bpc_o)
ax[0][0].plot(x, y, lw=0.7, color=GREY)
ax[0][0].set_title('(A)  BPC — 원본', fontsize=12.5, weight='bold', loc='left')
ax[0][0].text(0.03, 0.95, 'm/z 202.0777 배경 이온이\nMS1 2,209 스캔 전부에 존재',
              transform=ax[0][0].transAxes, ha='left', va='top', fontsize=9.5, color=SLATE)

# (B) 202 제외 BPC — 세척 구간 때문에 축이 눌리므로 y 상한 지정
x, y = zip(*bpc_n)
YMAX = 4.2e8
ax[0][1].plot(x, y, lw=0.7, color=SLATE)
ax[0][1].set_ylim(0, YMAX)
ax[0][1].set_title('(B)  BPC — m/z 202.0777 제외', fontsize=12.5, weight='bold', loc='left')
ax[0][1].axvline(7.4994, color=RED, ls='--', lw=1.2)
ax[0][1].text(7.62, 2.25e8, '후보 피크\n7.50분', color=RED, fontsize=9.5,
              ha='left', va='center')
ax[0][1].text(0.03, 0.95, '9분 이후 컬럼 세척 구간은 축 밖',
              transform=ax[0][1].transAxes, ha='left', va='top', fontsize=8.5, color=GREY)

# (C) EIC 확대 + 전 구간 삽입
w = [(r, i) for r, i in eic if 7.25 < r < 7.85]
wx, wy = zip(*w)
ax[1][0].plot(wx, wy, 'o-', ms=3.2, lw=1.3, color=RED)
ax[1][0].axvline(7.4994, color=BLUE, ls='--', lw=1.2, label='EIC 꼭대기  7.4994분')
ax[1][0].axvline(7.5486, color=GREEN, ls=':', lw=1.8, label='MS2 채집  7.5486분')
ax[1][0].legend(fontsize=9, loc='upper right', framealpha=0.92)
ax[1][0].set_title('(C)  EIC   m/z 713.0973 ± 5 ppm', fontsize=12.5, weight='bold', loc='left')
ins = ax[1][0].inset_axes([0.06, 0.44, 0.32, 0.40])
ex, ey = zip(*eic)
ins.plot(ex, ey, lw=0.8, color=RED)
ins.set_title('전 구간 (피크 1개)', fontsize=8, pad=2)
ins.tick_params(labelsize=6.5); ins.set_yticks([])

for a2 in (ax[0][0], ax[0][1], ax[1][0]):
    a2.set_xlabel('머무름 시간 (분)', fontsize=10)
    a2.set_ylabel('세기', fontsize=10)
    a2.tick_params(labelsize=9)

# (D) 정보표 — 첨자는 mathtext로
ax[1][1].axis('off')
ax[1][1].text(0.0, 1.0, 'BHM28-10   후보 피크', fontsize=13.5, weight='bold', va='top')
rows = [('m/z (실측)', '713.0973'),
        ('부가이온', r'$\mathdefault{[M+H]^{+}}$'),
        ('분자식', r'$\mathdefault{C_{30}H_{28}N_{6}O_{7}S_{4}}$'),
        ('질량 오차', '-0.193 ppm'),
        ('머무름 시간', '7.50 분'),
        ('EIC 꼭대기 세기', r'$\mathdefault{1.27 \times 10^{8}}$'),
        ('피크 폭 (FWHM)', '0.052 분'),
        ('MS2 스캔', '6430  (7.5486 분)'),
        ('충돌 에너지', '30'),
        ('MS2 조각 수', '30'),
        ('SIRIUS 설명 강도', '0.819'),
        ('노이즈 대비 세기', '430 배'),
        ('MS2 분리창 간섭', '없음'),
        ('구조 후보 1위', 'Verticillin B'),
        ('구조 후보 2위', 'Melinacidin III')]
yy = 0.895
for k, v in rows:
    ax[1][1].text(0.015, yy, k, fontsize=10.5, va='top', color='#34495e')
    ax[1][1].text(0.47, yy, v, fontsize=10.5, va='top')
    yy -= 0.0615

plt.tight_layout()
out = os.path.join(sys.argv[3], 'Fig_BHM28-10_크로마토그램.png')
plt.savefig(out, dpi=200, facecolor='white')
print('저장:', out)
