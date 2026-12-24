# -*- coding: utf-8 -*-
"""포스터에 글꼴을 심는다. poster.py 를 돌린 뒤 마지막에 한 번 돌린다.

왜 필요한가. 포스터는 맑은 고딕 하나로 짜여 있는데 pptx 안에는 글꼴이
들어 있지 않다. 출력소 장비에 맑은 고딕이 없으면 다른 글꼴로 바뀌고,
90 x 120 cm 판에서는 줄바꿈이 밀려 표와 그림 설명이 칸 밖으로 넘친다.

python-pptx 로는 심을 수 없다. 파워포인트에게 시켜야 한다 —
SaveAs 의 세 번째 인자가 '글꼴 포함' 이다. 그래서 이 단계는 poster.py
다음에 따로 있고, 이 뒤에 python-pptx 로 다시 열어 저장하면 심은 글꼴이
날아간다. 순서를 지킬 것.
"""
import os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    HERE, 'TryprostatinB_LXRa_최종포스터.pptx')

PS = r'''
$ErrorActionPreference = 'Stop'
$pp = New-Object -ComObject PowerPoint.Application
$pr = $pp.Presentations.Open('%s', $false, $false, $false)
# 24 = ppSaveAsOpenXMLPresentation, -1 = msoTrue (글꼴 포함)
$pr.SaveAs('%s', 24, -1)
$pr.Close(); $pp.Quit()
''' % (SRC, SRC)
subprocess.run(['powershell', '-NoProfile', '-NonInteractive', '-Command', PS],
               check=True, capture_output=True)

z = zipfile.ZipFile(SRC)
fonts = [n for n in z.namelist() if n.startswith('ppt/fonts/')]
mb = os.path.getsize(SRC) / 1048576.0
if not fonts:
    sys.exit('글꼴이 심기지 않았다 — 그 글꼴이 포함을 막아 두었을 수 있다. '
             'PDF 로 내보내 제출할 것.')
print('글꼴 %d개 심음  %s' % (len(fonts), ', '.join(os.path.basename(f) for f in fonts)))
print('파일 크기 %.1f MB' % mb)
