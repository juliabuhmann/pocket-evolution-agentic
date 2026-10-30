#!/usr/bin/env python3
"""Look up candidate references for LITERATURE.md on Crossref and record the top hit.

Input : scripts/literature/ref_queries.tsv  (key <TAB> bibliographic query string)
Output: results/literature/crossref_verification.tsv
        (key, query, DOI, year, journal, first author, title of top Crossref hit)

This is a lookup aid only: a top hit is NOT proof the intended paper was found.
Each row must be checked by eye (title/author/year match) before citing.
"""
import csv
import sys
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[2]
QUERIES = ROOT / "scripts" / "literature" / "ref_queries.tsv"
OUT = ROOT / "results" / "literature" / "crossref_verification.tsv"
API = "https://api.crossref.org/works"
SLEEP_S = 1.0  # politeness delay between Crossref requests


def lookup(query: str) -> dict:
    if query.startswith("doi:"):  # direct DOI resolution
        r = requests.get(f"{API}/{query[4:]}", timeout=30)
        r.raise_for_status()
        return _fmt(r.json()["message"])
    r = requests.get(
        API,
        params={
            "query.bibliographic": query,
            "rows": 1,
            "select": "DOI,title,author,container-title,issued",
        },
        timeout=30,
    )
    r.raise_for_status()
    items = r.json()["message"]["items"]
    if not items:
        return {}
    return _fmt(items[0])


def _fmt(it: dict) -> dict:
    auth = it.get("author") or [{}]
    return {
        "doi": it.get("DOI", ""),
        "year": (it.get("issued", {}).get("date-parts") or [[""]])[0][0],
        "journal": (it.get("container-title") or [""])[0],
        "first_author": auth[0].get("family", ""),
        "title": " ".join((it.get("title") or [""])[0].split()),
    }


def main() -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    rows = [l.rstrip("\n").split("\t", 1) for l in QUERIES.read_text().splitlines()
            if l.strip() and not l.startswith("#")]
    with OUT.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["key", "query", "doi", "year", "journal", "first_author", "title"])
        for key, q in rows:
            try:
                h = lookup(q)
            except Exception as e:  # network errors are recorded, not hidden
                h = {"title": f"ERROR {e}"}
            w.writerow([key, q, h.get("doi", ""), h.get("year", ""), h.get("journal", ""),
                        h.get("first_author", ""), h.get("title", "")])
            time.sleep(SLEEP_S)
    print(f"wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
