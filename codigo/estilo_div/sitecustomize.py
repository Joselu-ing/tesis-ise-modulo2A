# Combina la división en paneles (interior) con el estilo común (exterior).
import os
_d = os.path.dirname(os.path.abspath(__file__))
for _m in ("../dividir/sitecustomize.py", "../estilo/sitecustomize.py"):
    _p = os.path.normpath(os.path.join(_d, _m))
    exec(compile(open(_p, encoding="utf-8").read(), _p, "exec"), {"__name__": "sitecustomize_" + os.path.basename(os.path.dirname(_p)), "__file__": _p})
