"""Dump all M-CSA entries (with residues, EC, reference UniProt) from the public API into data/raw/mcsa/entries.json."""
import json, requests
url = "https://www.ebi.ac.uk/thornton-srv/m-csa/api/entries/?format=json&page_size=100"
res = []
while url:
    d = requests.get(url, timeout=120).json(); res += d["results"]; url = d["next"]
json.dump(res, open("data/raw/mcsa/entries.json", "w"))
print(len(res), "entries")
