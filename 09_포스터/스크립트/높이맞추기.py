# -*- coding: utf-8 -*-
"""글상자가 실제로 얼마나 높은지 파워포인트에게 물어 적어 둔다.

poster.py 는 글자 너비를 어림해 줄 수를 세는데, 그 어림이 15% 쯤 크게
잡힌다. 그래서 글상자가 글보다 길어지고 절 사이에 빈칸이 뜬다.
파워포인트는 자기가 그린 글의 높이를 알고 있다 (TextRange.BoundHeight).

    python poster.py        # 어림으로 한 번 그린다 (_블록.json 이 나온다)
    python 높이맞추기.py     # 그 파일을 열어 재고 _측정높이.json 에 적는다
    python poster.py        # 잰 값으로 다시 그린다
    python 폰트심기.py       # 글꼴을 심는다

글을 고치면 열쇠(글 내용의 해시)가 달라져 그 상자만 다시 어림으로
돌아간다. 그 때는 위 네 줄을 다시 돌리면 된다.
"""
import io, json, os, subprocess, sys

PPTX = 'TryprostatinB_LXRa_최종포스터.pptx'
BLOCKS, OUT = '_블록.json', '_측정높이.json'

if not os.path.exists(BLOCKS):
    sys.exit('%s 가 없다 — poster.py 를 먼저 돌릴 것' % BLOCKS)
blocks = json.load(io.open(BLOCKS, encoding='utf-8'))

PS = r'''
$ErrorActionPreference = 'Stop'
$pp = New-Object -ComObject PowerPoint.Application
$pr = $pp.Presentations.Open('%s', $true, $false, $false)
foreach ($s in $pr.Slides.Item(1).Shapes) {
  if ($s.HasTextFrame -eq -1 -and $s.TextFrame2.TextRange.Length -gt 0) {
    $v = @($s.Left, $s.Top, $s.Width, $s.TextFrame2.TextRange.BoundHeight)
    ($v | ForEach-Object { ($_ / 28.3465).ToString('F3',
        [Globalization.CultureInfo]::InvariantCulture) }) -join ';'
  }
}
$pr.Close(); $pp.Quit()
''' % os.path.abspath(PPTX)

r = subprocess.run(['powershell', '-NoProfile', '-Command', PS],
                   capture_output=True, text=True, encoding='utf-8')
if r.returncode:
    sys.exit('파워포인트에게 묻지 못했다:\n' + (r.stderr or '')[-600:])

shapes = []
for ln in r.stdout.splitlines():
    f = ln.split(';')
    if len(f) == 4:
        try: shapes.append(tuple(float(v) for v in f))
        except ValueError: pass

meas, miss = {}, 0
for b in blocks:
    # 같은 자리, 같은 너비의 글상자를 찾는다. 자리는 이번 판의 좌표다.
    hit = [h for x, y, w, h in shapes
           if abs(x - b['x']) < 0.03 and abs(y - b['y']) < 0.03
           and abs(w - b['w']) < 0.03]
    if len(hit) == 1:
        meas[b['열쇠']] = round(hit[0], 3)
    else:
        miss += 1
        print('   (!) %s (%.1f, %.1f) 를 가리지 못했다 — 맞는 상자 %d 개'
              % (b['열쇠'], b['x'], b['y'], len(hit)))

json.dump(meas, io.open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('글상자 %d 개 중 %d 개를 쟀다 (%s)' % (len(blocks), len(meas), OUT))
if miss:
    print('못 잰 %d 개는 어림 그대로 간다' % miss)
