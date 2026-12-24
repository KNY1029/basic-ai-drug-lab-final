# -*- coding: utf-8 -*-
"""Tryprostatin B - LXRa 결합 포즈 3D 그림 (3Dmol.js + Edge 헤드리스)"""
import json, os, subprocess, sys, textwrap
from pathlib import Path

CPLX   = Path('../run3/out/docking_complex_for_PLIP.pdb')
XTAL   = Path('../run3/out/crystal_O90.pdb')
OUT    = Path('img/p_pose3d.png')
# 두 목록 모두 PLIP 표에서 뽑는다. 손으로 적지 않는다.
import csv as _csv, io as _io
with _io.open('plip_contacts.csv', encoding='utf-8-sig') as _f:
    _rows = [r for r in _csv.reader(_f)][1:]
_num = lambda t: int(''.join(c for c in t if c.isdigit()))
SHARED = sorted(_num(r[0]) for r in _rows if r[1].strip() and r[2].strip())
OTHER  = sorted(_num(r[0]) for r in _rows if r[2].strip() and not r[1].strip())
print('공유 %d개 %s / 후보만 %d개 %s' % (len(SHARED), SHARED, len(OTHER), OTHER))

cplx = CPLX.read_text()
# 결정 구조에서 O90만 뽑는다
o90 = ''.join(l for l in XTAL.read_text().splitlines(keepends=True)
              if l.startswith('HETATM') and l[17:20].strip() == 'O90')
print('복합체 %d줄, O90 %d원자' % (len(cplx.splitlines()), len(o90.splitlines())))

html = """<!DOCTYPE html><html><head><meta charset="utf-8">
<script src="https://cdn.jsdelivr.net/npm/3dmol@2.4.2/build/3Dmol-min.js"></script>
<style>html,body{margin:0;padding:0;background:#fff}
#v{width:%dpx;height:%dpx;position:relative}</style></head><body>
<div id="v"></div>
<script>
const CPLX = %s;
const O90  = %s;
const SHARED = %s;
const OTHER = %s;
const SHOW_O90 = %s;
const v = $3Dmol.createViewer(document.getElementById('v'),
          {backgroundColor:'white', antialias:true});
v.addModel(CPLX, 'pdb');
// 단백질: 연한 카툰 (수업 자료와 같은 회색)
v.setStyle({}, {});
v.setStyle({hetflag:false},
  {cartoon:{color:'#CFD8E2', opacity:0.55, thickness:0.38, arrows:false}});
// 포켓을 반투명 표면으로 덮는다. 13주차 p.51 처럼 단백질이 비쳐 보여야
// 리간드가 어디에 들어앉았는지 읽힌다.
// 포켓을 반투명하게 덮는다. addSurface 는 웹 워커를 쓰는데 로컬 페이지에서는
// 돌지 않아 그림에 아무것도 안 나온다. 옅은 반투명 구로 같은 느낌을 낸다.
v.addStyle({resi: SHARED.concat(OTHER), hetflag:false},
           {sphere:{radius:1.75, opacity:0.11, color:'#8FA2A0'}});
// 포켓의 나머지 접촉 잔기: 가는 막대, 라벨 없음
OTHER.forEach(function(r){
  v.addStyle({resi:r, hetflag:false},
             {stick:{radius:0.075, color:'#A9B1B0', opacity:0.5}});
});
// 공결정 작용제와 공유하는 6개: 굵은 막대 + 라벨 (수업 자료는 마젠타)
SHARED.forEach(function(r){
  v.addStyle({resi:r, hetflag:false},
             {stick:{radius:0.22, colorscheme:'magentaCarbon'}});
});
// 후보 리간드가 주인공: 가장 굵게, 청록 (수업 자료의 리간드 색)
// 수업 자료와 같은 청록. 적색맹에서 옅은 회색 카툰과 밝기가 가깝지만
// 굵기가 0.38 대 0.075 라 색이 아니어도 리간드가 가려지지 않는다.
v.setStyle({resn:'LIG'}, {stick:{radius:0.38, colorscheme:'cyanCarbon'}});
// 잔기 라벨
var TIP = {257:'CZ', 260:'CD1', 261:'CB', 299:'CD1', 315:'CZ', 421:'NE2'};
// 리간드 가운데를 구하고, 라벨을 그 반대쪽으로 밀어내 구조를 덮지 않게 한다.
var lg = v.selectedAtoms({resn:'LIG'});
var cx=0, cy=0, cz=0;
lg.forEach(function(a){ cx+=a.x; cy+=a.y; cz+=a.z; });
cx/=lg.length; cy/=lg.length; cz/=lg.length;
if(!SHOW_O90) SHARED.forEach(function(r){
  var atoms = v.selectedAtoms({resi:r, atom:TIP[r], hetflag:false});
  if(!atoms.length){ atoms = v.selectedAtoms({resi:r, atom:'CA', hetflag:false}); }
  if(atoms.length){
    var a = atoms[0];
    var dx=a.x-cx, dy=a.y-cy, dz=a.z-cz;
    var n=Math.sqrt(dx*dx+dy*dy+dz*dz) || 1;
    var OUT = 2.0;   // 옹스트롬. 구조 바깥으로 밀어낸다. 더 밀면 가장자리
                     // 잔기의 이름표가 그림 밖으로 나가 잘린다.
    v.addLabel(a.resn.charAt(0)+a.resn.slice(1,3).toLowerCase()+r,
      {position:{x:a.x+dx/n*OUT, y:a.y+dy/n*OUT, z:a.z+dz/n*OUT},
       backgroundColor:'#3C2340', backgroundOpacity:0.78,
       fontColor:'white', fontSize:34, borderThickness:0, inFront:true});
    v.addCylinder({start:{x:a.x, y:a.y, z:a.z},
                   end:{x:a.x+dx/n*(OUT-1.0), y:a.y+dy/n*(OUT-1.0), z:a.z+dz/n*(OUT-1.0)},
                   radius:0.045, color:'#6E5570'});
  }
});
// His421 수소결합: 노란 점선과 거리 (수업 자료 p.52 와 같은 방식)
var hb = v.selectedAtoms({resi:421, atom:'NE2', hetflag:false});
var lo = v.selectedAtoms({resn:'LIG'}).filter(function(a){return a.elem==='O';});
if(hb.length && lo.length){
  var best=null, bd=1e9;
  lo.forEach(function(a){
    var d=Math.sqrt(Math.pow(a.x-hb[0].x,2)+Math.pow(a.y-hb[0].y,2)+Math.pow(a.z-hb[0].z,2));
    if(d<bd){bd=d; best=a;}
  });
  v.addCylinder({start:{x:hb[0].x,y:hb[0].y,z:hb[0].z},
                 end:{x:best.x,y:best.y,z:best.z},
                 radius:0.11, color:'#E8A200', dashed:true, fromCap:1, toCap:1});
  if(!SHOW_O90) v.addLabel('N\u00B7\u00B7\u00B7O '+bd.toFixed(2)+' \u00C5',
    {position:{x:(hb[0].x+best.x)/2, y:(hb[0].y+best.y)/2, z:(hb[0].z+best.z)/2},
     backgroundColor:'#C98A1E', backgroundOpacity:0.78, fontColor:'white',
     fontSize:38, borderThickness:0, inFront:true});
}
// 겹쳐 보기는 따로 작은 그림으로 뺀다. 여기서는 후보 하나만 보인다.
if(SHOW_O90){
  v.addModel(O90, 'pdb');
  v.setStyle({model:1}, {stick:{radius:0.20, colorscheme:'orangeCarbon'}});
}
v.zoomTo({or: [{resn:'LIG'}, {resi:SHARED, hetflag:false}]});
v.zoom(1.00);
// 시점은 손으로 고른 값이 아니다. 리간드 중원자를 화면에 비췄을 때
// 가장 넓게 보이면서 His421 수소결합이 화면 안에 눕는 각도를 3도 간격
// 격자에서 찾은 값이다 (리간드 투영 넓이 x 결합이 눕는 정도^2).
// 계산은 run3/out/docking_complex_for_PLIP.pdb 좌표로 한다.
v.rotate(12, 'x'); v.rotate(21, 'y');
v.render();
window.__ready = true;
</script></body></html>
"""

# 그림에 적는 거리를 파이썬에서도 재어 남긴다 (JS 와 같은 정의: NE2 - 가장 가까운 리간드 O)
import json as _json, math as _math
def _at(lines, cond):
    out = []
    for l in lines:
        if l.startswith(('ATOM', 'HETATM')) and cond(l):
            out.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return out
_L = cplx.splitlines()
_ne2 = _at(_L, lambda l: l[17:20].strip() == 'HIS' and l[22:26].strip() == '421'
           and l[12:16].strip() == 'NE2')
_lo = _at(_L, lambda l: l[17:20].strip() == 'LIG' and l[12:16].strip().startswith('O'))
_d = min(_math.dist(a, b) for a in _ne2 for b in _lo) if _ne2 and _lo else None
_n = {'His421_수소결합_Å': round(_d, 2) if _d else None,
      '공유_잔기수': len(SHARED), '후보만_잔기수': len(OTHER)}
_json.dump(_n, open('img/_fignums_pose3d.json', 'w', encoding='utf-8'),
           ensure_ascii=False, indent=1)
print('그림 숫자 기록:', _n)

EDGE = r'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe'

def shoot(name, w, h, show_o90):
    """3Dmol 장면 하나를 그려 PNG 로 받는다"""
    page = html % (w, h, json.dumps(cplx), json.dumps(o90),
                   json.dumps(SHARED), json.dumps(OTHER),
                   'true' if show_o90 else 'false')
    f = Path('pose3d_%s.html' % name)
    f.write_text(page, encoding='utf-8')
    out = Path('img/_pose_%s.png' % name).resolve()
    cmd = [EDGE, '--headless=new', '--no-sandbox',
           # 3Dmol.js 는 WebGL 로 그린다. 그래픽 카드가 없는 자리에서는 크롬이
           # 소프트웨어 WebGL 을 막아 두어, 틀과 글자만 남고 분자가 비어 버린다.
           # 종료코드는 0 이고 파일도 생기므로 겉으로는 성공처럼 보인다.
           '--enable-unsafe-swiftshader', '--use-gl=angle',
           '--use-angle=swiftshader', '--enable-webgl',
           '--hide-scrollbars', '--force-device-scale-factor=1',
           '--window-size=%d,%d' % (w, h), '--virtual-time-budget=30000',
           '--screenshot=' + str(out),
           'file:///' + str(f.resolve()).replace('\\', '/')]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=240)
    print('  %-6s 종료코드 %d  생성 %s' % (name, r.returncode, out.exists()))
    assert out.exists(), (r.stdout or '') + (r.stderr or '')
    # 파일이 생겼다고 그려진 것은 아니다. 내용이 비었는지 본다.
    import numpy as _np
    from PIL import Image as _Im
    _g = _np.asarray(_Im.open(out).convert('L'))
    _ink = float((_g < 240).mean())
    print('    잉크 비율 %.3f' % _ink)
    assert _ink > 0.02, '%s 가 비었다. WebGL 이 그려지지 않았다.' % out.name
    return out

# 메인 — 후보 하나만. 겹쳐 보기는 작은 그림으로 따로.
shoot('main', 2200, 1760, False)
shoot('over', 900, 760, True)

# ── 제목·범례를 붙여 포스터용 그림으로 합성 ──────────────────────────
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.font_manager as fm
import numpy as np, PIL.Image as Image
from matplotlib.lines import Line2D
for nm in ('Malgun Gothic', 'MalgunGothic'):
    if any(f.name == nm for f in fm.fontManager.ttflist):
        plt.rcParams['font.family'] = nm; break
plt.rcParams['axes.unicode_minus'] = False

main = Image.open('img/_pose_main.png').convert('RGB')
over = Image.open('img/_pose_over.png').convert('RGB')
W, H = main.size
TOP, BOT = 126, 216
fig = plt.figure(figsize=(W/150, (H + TOP + BOT)/150), dpi=150)
ax = fig.add_axes([0, 0, 1, 1]); ax.axis('off')
ax.set_xlim(0, W); ax.set_ylim(H + TOP + BOT, 0)
ax.add_patch(plt.Rectangle((0, 0), W, TOP + H + BOT, fc='white', ec='none', zorder=0))
ax.imshow(np.array(main), extent=[0, W, TOP + H, TOP], zorder=1)

# 겹쳐 보기 — 왼쪽 아래에 작게. 오른쪽 아래는 His421 과 거리 표시가 있어
# 작은 그림을 놓으면 그걸 가린다. 주인공은 어디까지나 후보 하나다.
ow, oh = over.size
sc = (W * 0.225) / ow
iw, ih = ow * sc, oh * sc
ix, iy = 18, TOP + H - ih - 14
ax.imshow(np.array(over), extent=[ix, ix + iw, iy + ih, iy], zorder=2)
ax.add_patch(plt.Rectangle((ix, iy), iw, ih, fill=False, ec='#8C9AAC', lw=2.0, zorder=3))
ax.text(ix + 6, iy - 10, 'O90(주황)과 겹쳐 본 것',
        fontsize=21, color='#444C57', ha='left', va='bottom', zorder=4)

ax.text(14, TOP/2, 'Tryprostatin B – LXRα 결합 포켓 (3IPS 체인 A)',
        fontsize=31, fontweight='bold', color='#1D4E4B', va='center')
# 점수는 도킹 요약표에서 읽는다. 포스터 표가 쓰는 바로 그 파일이라
# 둘이 어긋날 수 없다. 그림 안의 구조도 같은 run3 결과다.
with _io.open('../run3/out/docking_summary.csv', encoding='utf-8-sig') as _f:
    _SC = float(next(r for r in _csv.DictReader(_f)
                     if list(r.values())[0] == 'Tryprostatin B 26 A')
                ['Vina (kcal/mol)'])
_n['Vina_kcal_per_mol'] = _SC
_json.dump(_n, open('img/_fignums_pose3d.json', 'w', encoding='utf-8'),
           ensure_ascii=False, indent=1)
ax.text(W - 14, TOP/2, 'Vina  %.3f kcal/mol' % _SC,
        fontsize=27, color='#595959', va='center', ha='right')

handles = [
    Line2D([], [], color='#00C8C8', lw=10, label='Tryprostatin B (도킹 최상위 포즈)'),
    Line2D([], [], color='#C832A0', lw=7,  label='O90과 공유하는 접촉 잔기 6개 (자주색)'),
    Line2D([], [], color='#C9CED6', lw=4,  label='후보만의 접촉 잔기 8개 (옅게)'),
    Line2D([], [], color='#E0A800', lw=5, ls=(0, (2, 2)),
           label='His421 수소결합 (거리 표시)'),
]
ax.legend(handles=handles, loc='lower center',
          bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False,
          fontsize=27, handlelength=1.6, columnspacing=2.0, handletextpad=0.7)
fig.savefig('img/p_pose3d.png', dpi=150, facecolor='white')
print('저장: img/p_pose3d.png', Image.open('img/p_pose3d.png').size)
