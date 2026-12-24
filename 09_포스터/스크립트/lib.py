# -*- coding: utf-8 -*-
from pptx.util import Cm, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE
from PIL import Image

# 기본 파랑도 크림슨도 아닌 색으로 간다. 깊은 청록을 주색으로 쓰고
# 주의 표시는 테라코타를 쓴다. 두 색은 색상이 멀어 서로 섞이지 않는다.
NAVY  = RGBColor(0x1D, 0x4E, 0x4B)   # 절 제목 띠와 강조 (깊은 청록)
DARK  = RGBColor(0x13, 0x33, 0x31)   # 큰 제목
INK   = RGBColor(0x1A, 0x1A, 0x1A)
GREY  = RGBColor(0x59, 0x59, 0x59)
LIGHT = RGBColor(0xEC, 0xF2, 0xF0)   # 주색의 아주 옅은 바탕
BAND  = RGBColor(0xD6, 0xE3, 0xDF)
RED   = RGBColor(0x8A, 0x52, 0x48)   # 주의 (채도 낮춘 벽돌빛)
AMBER = RGBColor(0x8A, 0x52, 0x48)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
RULE  = RGBColor(0xC2, 0xD2, 0xCE)   # 표의 가로줄
HEAD  = RGBColor(0xDF, 0xEA, 0xE7)   # 절 제목 띠의 옅은 바탕
FONT  = '맑은 고딕'
SCALE = 1.42   # 90x120 cm(A0급) 가독성 보정


# ---- 글상자 높이: 어림이 아니라 잰 값을 쓴다 ----------------------------
# est_h 는 글자 너비를 어림해 줄 수를 센다. 그 어림이 15% 쯤 크게 잡혀서
# 글상자가 글보다 길었고, 절 사이에 쓸데없는 빈칸이 생겼다. 파워포인트는
# 자기가 그린 글의 높이를 알고 있으므로(TextRange.BoundHeight) 그 값을
# 받아 쓴다. 순서는 poster.py → 높이맞추기.py → poster.py 다. 잰 값이
# 아직 없으면 어림으로 간다 — 처음 돌릴 때와 글이 바뀐 자리가 그렇다.
import hashlib as _hl, io as _io, json as _js, os as _os
_MEASFILE = '_측정높이.json'
_MEAS = _js.load(_io.open(_MEASFILE, encoding='utf-8')) if _os.path.exists(_MEASFILE) else {}
_LOG = []          # 이번에 그린 글상자들 — 높이맞추기.py 가 읽는다

def _key(text):
    return _hl.md5(text.encode('utf-8')).hexdigest()[:16]

def dump_log(path='_블록.json'):
    _js.dump(_LOG, _io.open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    _n = sum(1 for b in _LOG if b['잰값'])
    print('글상자 %d개 — 잰 값을 쓴 것 %d개' % (len(_LOG), _n))


def tb(slide, x, y, w, h, align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP):
    s = slide.shapes.add_textbox(Cm(x), Cm(y), Cm(w), Cm(h))
    f = s.text_frame
    f.word_wrap = True
    f.margin_left = f.margin_right = Cm(0.25)
    f.margin_top = f.margin_bottom = Cm(0.12)
    f.vertical_anchor = anchor
    f.paragraphs[0].alignment = align
    return s, f

def para(f, text, size=20, bold=False, color=INK, first=False,
         space_before=5, space_after=5, align=PP_ALIGN.LEFT, line=1.08, italic=False):
    p = f.paragraphs[0] if first else f.add_paragraph()
    p.alignment = align
    p.space_before = Pt(space_before)
    p.space_after = Pt(space_after)
    p.line_spacing = line
    r = p.add_run(); r.text = text
    r.font.size = Pt(size * SCALE); r.font.bold = bold; r.font.italic = italic
    r.font.color.rgb = color; r.font.name = FONT
    return p

def runs(f, parts, size=20, first=False, space_before=5, space_after=5, line=1.08,
         align=PP_ALIGN.LEFT):
    """parts = [(text, bold, color), ...] 한 문단 안에서 서식을 섞는다."""
    p = f.paragraphs[0] if first else f.add_paragraph()
    p.alignment = align
    p.space_before = Pt(space_before); p.space_after = Pt(space_after)
    p.line_spacing = line
    for t, b, c in parts:
        r = p.add_run(); r.text = t
        r.font.size = Pt(size * SCALE); r.font.bold = b; r.font.color.rgb = c; r.font.name = FONT
    return p

def rect(slide, x, y, w, h, fill=None, line=None, lw=1.0, shape=MSO_SHAPE.RECTANGLE):
    s = slide.shapes.add_shape(shape, Cm(x), Cm(y), Cm(w), Cm(h))
    if fill is None:
        s.fill.background()
    else:
        s.fill.solid(); s.fill.fore_color.rgb = fill
    if line is None:
        s.line.fill.background()
    else:
        s.line.color.rgb = line; s.line.width = Pt(lw)
    s.shadow.inherit = False
    return s

SECGAP = 0.7        # 제목 띠 앞 여백. 모든 섹션이 이 값 하나를 쓴다.


def section(slide, x, y, w, title, num=None, gap=None):
    """제목 띠를 그리고 본문 시작 y를 돌려준다.

    띠 앞 여백은 여기서 붙인다. 부르는 쪽에서 저마다 y 를 더하면
    섹션마다 간격이 달라진다. 단 맨 위 섹션은 gap=0 으로 부른다."""
    y += SECGAP if gap is None else gap
    H = 1.5 * SCALE
    rect(slide, x, y, w, H, fill=NAVY)
    _, f = tb(slide, x + 0.55, y + 0.05, w - 0.9, H - 0.1, anchor=MSO_ANCHOR.MIDDLE)
    label = ('%s  %s' % (num, title)) if num else title
    para(f, label, size=25, bold=True, color=WHITE, first=True, space_before=0, space_after=0)
    return y + H + 0.5

def pic(slide, path, x, y, w, cap=None, cap_size=14, scale=1.0):
    im = Image.open(path)
    pw = w * scale                      # 그림만 좁히고 캡션은 단 폭 그대로
    h = pw * im.height / im.width
    slide.shapes.add_picture(path, Cm(x + (w - pw) / 2), Cm(y), Cm(pw), Cm(h))
    bottom = y + h
    if cap:
        # 캡션이 두 줄 이상이면 그만큼 자리를 잡아야 다음 문단과 겹치지 않는다
        ch = est_h([(cap, cap_size, 1.1, 0, 0)], w)
        _, f = tb(slide, x, bottom + 0.08, w, ch, align=PP_ALIGN.CENTER)
        para(f, cap, size=cap_size, color=GREY, italic=True, first=True,
             space_before=0, space_after=0, align=PP_ALIGN.CENTER)
        bottom += ch + 0.08
    return bottom

def table(slide, x, y, w, head, rows, widths, fs=16, hfs=16, rh=0.95, hh=1.0):
    """간단한 표. widths 합 = w (cm)"""
    nr, nc = len(rows) + 1, len(head)
    shp = slide.shapes.add_table(nr, nc, Cm(x), Cm(y), Cm(w), Cm(hh + rh * len(rows)))
    t = shp.table
    t.first_row = True; t.horz_banding = False
    for i, cw in enumerate(widths):
        t.columns[i].width = Cm(cw)
    t.rows[0].height = Cm(hh)
    for i in range(len(rows)):
        t.rows[i + 1].height = Cm(rh)
    def put(cell, text, bold, color, size, align=PP_ALIGN.LEFT):
        cell.margin_left = cell.margin_right = Cm(0.18)
        cell.margin_top = cell.margin_bottom = Cm(0.06)
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE
        f = cell.text_frame; f.word_wrap = True
        lines = str(text).split('\n')
        for j, ln in enumerate(lines):
            p = f.paragraphs[0] if j == 0 else f.add_paragraph()
            p.alignment = align
            p.space_before = Pt(0); p.space_after = Pt(0); p.line_spacing = 1.0
            r = p.add_run(); r.text = ln
            r.font.size = Pt(size * SCALE); r.font.bold = bold
            r.font.color.rgb = color; r.font.name = FONT
    def _hair(cell):
        """칸 둘레에 가는 줄을 둔다. 세로줄이 없으면 칸이 어디서 갈리는지 안 보인다.
        a:lnL/R/T/B 는 스키마가 이 순서를 지키게 돼 있어 순서대로 붙인다."""
        from pptx.oxml.ns import qn
        tc = cell._tc.get_or_add_tcPr()
        for tag in ('a:lnL', 'a:lnR', 'a:lnT', 'a:lnB'):
            el = tc.find(qn(tag))
            if el is not None:
                tc.remove(el)
        # tcPr 의 자식 차례는 스키마가 정한다: lnL, lnR, lnT, lnB ... 그다음 채우기.
        # cell.fill.solid() 가 이미 a:solidFill 을 넣어 두므로 append 하면 차례가
        # 어긋나 파워포인트가 줄을 통째로 무시한다. 앞쪽에 끼워 넣어야 한다.
        for tag in reversed(('a:lnL', 'a:lnR', 'a:lnT', 'a:lnB')):
            ln = tc.makeelement(qn(tag), {'w': '15875', 'cap': 'flat',
                                          'cmpd': 'sng', 'algn': 'ctr'})
            fill = ln.makeelement(qn('a:solidFill'), {})
            clr = ln.makeelement(qn('a:srgbClr'), {'val': '8CA8A2'})
            fill.append(clr); ln.append(fill)
            tc.insert(0, ln)

    for c, htxt in enumerate(head):
        cell = t.cell(0, c)
        cell.fill.solid(); cell.fill.fore_color.rgb = NAVY
        put(cell, htxt, True, WHITE, hfs, PP_ALIGN.CENTER)
    for r_i, row in enumerate(rows):
        for c, v in enumerate(row):
            cell = t.cell(r_i + 1, c)
            cell.fill.solid(); cell.fill.fore_color.rgb = WHITE
            _hair(cell)
            al = PP_ALIGN.CENTER if c > 0 else PP_ALIGN.LEFT
            put(cell, v, False, INK, fs, al)
    return y + hh + rh * len(rows)


# ===== 텍스트 높이 추정 =====
PT_CM = 0.03528

def _ems(text):
    """한글은 1em, 라틴/숫자는 약 0.55em로 세어 유효 글자폭을 구한다."""
    t = 0.0
    for ch in text:
        o = ord(ch)
        if o < 0x300:        t += 0.55      # 라틴·숫자·기호
        elif 0x2000 <= o < 0x2200: t += 0.6 # 화살표·불릿 등
        else:                t += 1.0       # 한글·CJK
    return t

def est_h(specs, width_cm):
    """specs = [(text, size, line, space_before, space_after), ...] -> 높이(cm)"""
    usable = width_cm - 0.5          # 좌우 여백
    total = 0.0
    for text, size, line, sb, sa in specs:
        em = size * SCALE * PT_CM
        per_line = max(1.0, usable / em)
        lines = max(1, int(_ems(text) / per_line) + (1 if _ems(text) % per_line else 0))
        total += lines * em * 1.22 * line + (sb + sa) * PT_CM
    return total + 0.3               # 상하 여백

def block(slide, x, y, w, items, gap_after=0.0):
    """items = [(parts, size, line, sb, sa)] — parts는 str 또는 [(text,bold,color),...]
    높이를 추정해 상자를 만들고 다음 y를 돌려준다."""
    specs = []
    for parts, size, line, sb, sa in items:
        txt = parts if isinstance(parts, str) else ''.join(p[0] for p in parts)
        specs.append((txt, size, line, sb, sa))
    _txt = '\n'.join(t for t, *_ in specs)
    _k = _key(_txt)
    # 잰 값에는 글 높이만 들어 있다. 글상자의 위아래 여백을 더해 준다.
    h = (_MEAS[_k] + 0.30) if _k in _MEAS else est_h(specs, w)
    _LOG.append({'열쇠': _k, 'x': round(x, 2), 'y': round(y, 2),
                 'w': round(w, 2), 'h': round(h, 2), '잰값': _k in _MEAS})
    _, f = tb(slide, x, y, w, h)
    for i, (parts, size, line, sb, sa) in enumerate(items):
        if isinstance(parts, str):
            para(f, parts, size=size, first=(i == 0), line=line,
                 space_before=sb, space_after=sa)
        else:
            runs(f, parts, size=size, first=(i == 0), line=line,
                 space_before=sb, space_after=sa)
    return y + h + gap_after
