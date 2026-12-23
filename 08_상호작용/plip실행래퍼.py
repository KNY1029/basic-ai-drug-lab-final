# -*- coding: utf-8 -*-
"""PLIP 실행 래퍼.
윈도우용 openbabel 휠(3.1.1.23)에는 InChI 플러그인이 컴파일돼 있지 않아
plip이 리간드 InChIKey를 쓰려 할 때 멈춘다. InChIKey는 XML 보고서의
<identifiers><inchikey> 항목에만 들어가고 상호작용 판정에는 전혀 쓰이지 않으므로
그 한 줄만 빈 문자열로 넘긴다. 그 외 PLIP 동작은 그대로다.
"""
import sys
from openbabel import pybel

_orig_write = pybel.Molecule.write


def _write(self, format="smi", filename=None, overwrite=False, opt=None):
    if format in ('inchikey', 'inchi') and filename is None:
        return ''          # 이 환경에서는 InChI를 만들 수 없다
    return _orig_write(self, format, filename, overwrite, opt)


pybel.Molecule.write = _write

from plip.plipcmd import main   # noqa: E402

if __name__ == '__main__':
    sys.argv[0] = 'plip'
    main()
