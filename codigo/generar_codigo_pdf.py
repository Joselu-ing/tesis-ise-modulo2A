"""Genera CODIGO_FUENTE_COMPLETO.pdf con todos los programas del anexo digital.
Uso (desde la raíz del repositorio):  python codigo/generar_codigo_pdf.py
Requiere XeLaTeX (TeX Live o MiKTeX) con los paquetes listings, fontspec y hyperref."""
import os, subprocess, glob, shutil, datetime
RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXT = (".py", ".edp", ".idp", ".sh")
# Archivos de entrada que FreeFEM genera para cada caso (no son código escrito a mano)
def generado(f): return os.path.basename(f).startswith(("_e_", "_r_"))
GRUPOS = [
    ("Modelos 3D, análisis E.030 y verificación con ETABS", ["codigo/run_s2"], ["codigo/run_s2/encam/gen.py", "codigo/run_s2/encam/run.py"]),
    ("Armado de los planos del expediente", ["codigo/acero"], []),
    ("Interacción suelo–estructura, pushover, desempeño y tiempo-historia", ["codigo/ise", "codigo/ise/opensees", "codigo/ise/freefem", "codigo/ise/res_ise"], []),
    ("Zapatas y cabeceo", ["codigo/zap"], ["codigo/zap_run.sh", "codigo/zap_run2.sh"]),
    ("Modelos del suelo en FreeFEM", ["codigo/FreeFEM/2D", "codigo/FreeFEM/3D", "codigo/FreeFEM/generadores_malla"], []),
    ("Herramienta general sismo\\_ise", ["codigo/sismo_ise/sismo_ise", "codigo/sismo_ise/validacion"], []),
    ("Análisis complementarios", ["analisis_complementarios"], []),
    ("Estilo y regeneración de las figuras", ["codigo/estilo", "codigo/dividir", "codigo/estilo_div", "codigo/solo_color"], ["codigo/generar_codigo_pdf.py"]),
]
def esc(s): return s.replace("\\", "/").replace("_", "\\_").replace("#", "\\#").replace("&", "\\&")
def lenguaje(f): return {".py": "Python", ".sh": "bash"}.get(os.path.splitext(f)[1], "C")
partes = []
for titulo, carpetas, extra in GRUPOS:
    arch = []
    for c in carpetas:
        arch += sorted(f for f in glob.glob(os.path.join(RAIZ, c, "*")) if f.endswith(EXT) and not generado(f))
    arch += [os.path.join(RAIZ, e) for e in extra if os.path.exists(os.path.join(RAIZ, e))]
    if not arch: continue
    partes.append(f"\\section{{{titulo}}}")
    for f in arch:
        rel = os.path.relpath(f, RAIZ)
        partes.append(f"\\subsection{{{esc(rel)}}}\n\\lstinputlisting[language={lenguaje(f)}]{{{f}}}")
doc = r"""\documentclass[10pt,a4paper]{article}
\usepackage[margin=2cm]{geometry}\usepackage{fontspec}\usepackage{xcolor}\usepackage{listings}
\usepackage[hidelinks]{hyperref}\usepackage{polyglossia}\setdefaultlanguage{spanish}
\setmainfont{DejaVu Serif}\setmonofont[Scale=0.88]{DejaVu Sans Mono}
\lstset{basicstyle=\ttfamily\scriptsize, columns=fullflexible, keepspaces=true, breaklines=true, extendedchars=true,
  postbreak=\mbox{\textcolor{gray}{$\hookrightarrow$}\space}, frame=single, rulecolor=\color{gray!50},
  backgroundcolor=\color{gray!5}, numbers=left, numberstyle=\tiny\color{gray}, showstringspaces=false, tabsize=4,
  keywordstyle=\color[HTML]{1F3A68}\bfseries, commentstyle=\color{gray!90!black}\itshape, stringstyle=\color[HTML]{8B1A1A}}
\setcounter{tocdepth}{2}\makeatletter\renewcommand*\l@subsection{\@dottedtocline{2}{1.5em}{3.2em}}\makeatother
\begin{document}
\begin{titlepage}\centering\vspace*{3cm}
{\large Anexo digital}\\[1em]{\Huge Código fuente completo}\\[2em]
{\large Influencia de la interacción suelo–estructura en el desempeño sísmico del Pabellón de Aulas Módulo 2A EPIC-UNSCH al añadir un nivel: análisis pushover comparativo}\\[3em]
Bach. Jose Luis Gomez Huamani\\Universidad Nacional de San Cristóbal de Huamanga\\[2em]
Versión final: $D_f = 2.40$~m y módulo de elasticidad esperado en los modelos no lineales (""" + datetime.date.today().strftime("%d/%m/%Y") + r""")\\[2em]
\begin{minipage}{0.85\textwidth}\small Programas en Python (OpenSeesPy) y FreeFEM, tal como se entregan en el anexo digital
(\url{https://github.com/Joselu-ing/tesis-ise-modulo2A}). Cada script se ejecuta desde su propia carpeta; el archivo
LEEME.md explica la instalación y el orden de ejecución. No se incluyen los archivos de entrada de FreeFEM que se generan
automáticamente para cada caso (nombres que empiezan con \texttt{\_e\_} o \texttt{\_r\_}).\end{minipage}
\end{titlepage}
\tableofcontents\newpage
""" + "\n".join(partes) + "\n\\end{document}\n"
tmp = os.path.join(RAIZ, "_codigo_pdf_tmp"); os.makedirs(tmp, exist_ok=True)
open(os.path.join(tmp, "codigo.tex"), "w", encoding="utf-8").write(doc)
for _ in range(3):
    subprocess.run(["xelatex", "-interaction=nonstopmode", "codigo.tex"], cwd=tmp, stdout=subprocess.DEVNULL)
shutil.copy(os.path.join(tmp, "codigo.pdf"), os.path.join(RAIZ, "CODIGO_FUENTE_COMPLETO.pdf"))
shutil.rmtree(tmp); print("CODIGO_FUENTE_COMPLETO.pdf generado")
