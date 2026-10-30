"""Compile docs/paper/pocket_evolution_briefing.typ to PDF (and optional PNG page previews).
Numbers in the .typ source are transcribed from REPORT.md v5 / CLAIMS.md / results files (claim IDs in brackets);
the build only typesets, it does not recompute anything. Usage: python build_paper.py [--preview DIR]"""
import os, sys
import typst
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SRC = os.path.join(ROOT, "docs", "paper", "pocket_evolution_briefing.typ")
OUT = os.path.join(ROOT, "docs", "paper", "pocket_evolution_briefing.pdf")
typst.compile(SRC, output=OUT, root=ROOT)
if "--preview" in sys.argv:
    prev = sys.argv[sys.argv.index("--preview") + 1]
    typst.compile(SRC, output=os.path.join(prev, "page{p}.png"), root=ROOT, format="png", ppi=60)
print(OUT)
