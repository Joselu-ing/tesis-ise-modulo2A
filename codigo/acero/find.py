import sys, ezdxf, re
from ezdxf import recover
doc, aud = recover.readfile(sys.argv[1]); pat = re.compile(sys.argv[2], re.I)
for e in doc.modelspace():
    t = e.dxftype()
    if t in ("TEXT", "MTEXT"):
        s = e.plain_text() if t == "MTEXT" else e.dxf.text
        if pat.search(s or ""):
            p = e.dxf.insert; print(round(p.x, 1), round(p.y, 1), repr(s[:70]))
