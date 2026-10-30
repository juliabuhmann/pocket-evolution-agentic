"""Compile docs/briefing/briefing.typ to docs/briefing/briefing.pdf (and PNG page previews in /tmp).
Numbers in the .typ source are transcribed from REPORT.md / CLAIMS.md and the V1/V2 SUMMARY files, with claim IDs."""
import os, sys
import typst
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SRC = os.path.join(ROOT, "docs", "briefing", "briefing.typ")
OUT = os.path.join(ROOT, "docs", "briefing", "briefing.pdf")
typst.compile(SRC, output=OUT, root=ROOT)
if "--preview" in sys.argv:
    prev = sys.argv[sys.argv.index("--preview") + 1]
    typst.compile(SRC, output=os.path.join(prev, "page{p}.png"), root=ROOT, format="png", ppi=110)
print(OUT)
