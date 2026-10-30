#!/usr/bin/env python
"""Score the A4 AF3 deep-dive jobs against the PREREG "AF3 success criteria".

Status: first attempt; outputs not independently checked.

Inputs: scripts/af3/a4_jobs.tsv, results/a4/af3/site_residues.json (scripts/af3/a4_site_residues.py),
        AF3 outputs in data/large/af3_out/a4/<job>/.
Per job (primary = AF3 top-ranked model over all seeds x samples) and per sample:
  contacts  = protein residues with a heavy atom < CONTACT_CUTOFF_A of any ligand heavy atom (all copies pooled;
              scripts/af3/ligand_contacts.py)
  frac_in_site = |contacts ∩ BURROW site lining residues| / |contacts|   (0 if no contacts)
  lig_iptm  = mean over ligand chains of chain_pair_iptm[protein][ligand]; lig_plddt = mean ligand-atom pLDDT
  placed    = frac_in_site >= FRAC_IN_SITE_MIN and (lig_iptm >= IPTM_MIN or lig_plddt >= PLDDT_MIN)
Per protein: supportive = shared placed and decoy frac_in_site < shared frac_in_site ("decoy worse on contacts").
Per case: supportive if both proteins supportive, partial if one.
Outputs: results/a4/af3/af3_results.tsv (primary), af3_samples.tsv (all samples), af3_cases.tsv.
"""
import csv
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ligand_contacts import ligand_contacts  # noqa: E402

WS = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
AF3_OUT = os.path.join(WS, "data/large/af3_out/a4")
RES = os.path.join(WS, "results/a4/af3")
# PREREG.md "AF3 success criteria (deep dives; <= 12 jobs)"
CONTACT_CUTOFF_A = 4.5
FRAC_IN_SITE_MIN = 0.5
IPTM_MIN = 0.5
PLDDT_MIN = 70.0


def job_name(r):
    return f"a4_{r['case'].lower()}_{r['acc'].lower()}_{r['role']}_{r['ligand'].lower()}"


def score(cif, summ_json, lig, site):
    hits, plddt = ligand_contacts(cif, lig, CONTACT_CUTOFF_A)
    res = sorted({h[1] for h in hits if h[0] == "A"})
    inside = [r for r in res if r in site]
    frac = len(inside) / len(res) if res else 0.0
    sc = json.load(open(summ_json))
    cp = sc["chain_pair_iptm"]
    iptm = [cp[0][k] for k in range(1, len(cp))]
    lig_iptm = sum(iptm) / len(iptm)
    placed = frac >= FRAC_IN_SITE_MIN and (lig_iptm >= IPTM_MIN or plddt >= PLDDT_MIN)
    return {"ranking_score": round(sc["ranking_score"], 3), "ptm": sc["ptm"], "iptm": sc["iptm"],
            "has_clash": sc["has_clash"], "lig_iptm": round(lig_iptm, 3),
            "lig_iptm_per_copy": ";".join(f"{x:.2f}" for x in iptm), "lig_plddt": round(plddt, 1),
            "n_contacts": len(res), "n_contacts_in_site": len(inside), "frac_in_site": round(frac, 3),
            "site_coverage": round(len(inside) / len(site), 3), "placed": placed,
            "contacts": ",".join(map(str, res)),
            "contacts_outside_site": ",".join(str(r) for r in res if r not in site)}


def write_tsv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main():
    jobs = list(csv.DictReader(open(os.path.join(WS, "scripts/af3/a4_jobs.tsv")), delimiter="\t"))
    sites = json.load(open(os.path.join(RES, "site_residues.json")))
    prim, samples = [], []
    for r in jobs:
        name, site = job_name(r), set(sites[r["site_id"]]["residues"])
        d = os.path.join(AF3_OUT, name)
        top = os.path.join(d, f"{name}_model.cif")
        if not os.path.exists(top):
            print(f"missing: {name}")
            continue
        base = {k: r[k] for k in ("case", "acc", "site_id", "role", "ligand", "n_copies", "msa_source")}
        base["job"] = name
        prim.append({**base, **score(top, os.path.join(d, f"{name}_summary_confidences.json"), r["ligand"], site)})
        for sd in sorted(glob.glob(os.path.join(d, "seed-*_sample-*"))):
            tag = os.path.basename(sd)
            s = score(os.path.join(sd, f"{name}_{tag}_model.cif"),
                      os.path.join(sd, f"{name}_{tag}_summary_confidences.json"), r["ligand"], site)
            samples.append({**base, "sample": tag, **s})
    # sample-level robustness: fraction of samples placed
    for p in prim:
        ss = [s for s in samples if s["job"] == p["job"]]
        p["n_samples"] = len(ss)
        p["frac_samples_placed"] = round(sum(s["placed"] for s in ss) / len(ss), 2) if ss else None
        p["median_frac_in_site_samples"] = sorted(s["frac_in_site"] for s in ss)[len(ss) // 2] if ss else None
    cases = []
    for (case, acc) in dict.fromkeys((p["case"], p["acc"]) for p in prim):
        sh = next((p for p in prim if p["case"] == case and p["acc"] == acc and p["role"] == "shared"), None)
        de = next((p for p in prim if p["case"] == case and p["acc"] == acc and p["role"] == "decoy"), None)
        if sh is None or de is None:
            continue
        sup = sh["placed"] and de["frac_in_site"] < sh["frac_in_site"]
        cases.append({"case": case, "acc": acc, "shared": sh["ligand"], "decoy": de["ligand"],
                      "shared_placed": sh["placed"], "shared_frac_in_site": sh["frac_in_site"],
                      "decoy_placed": de["placed"], "decoy_frac_in_site": de["frac_in_site"],
                      "decoy_worse_on_contacts": de["frac_in_site"] < sh["frac_in_site"],
                      "protein_supportive": sup})
    for c in cases:
        both = [x["protein_supportive"] for x in cases if x["case"] == c["case"]]
        c["case_verdict"] = ("supportive" if all(both) and len(both) == 2 else
                             "partial" if any(both) else "not supportive")
    os.makedirs(RES, exist_ok=True)
    write_tsv(os.path.join(RES, "af3_results.tsv"), prim)
    if samples:
        write_tsv(os.path.join(RES, "af3_samples.tsv"), samples)
    if cases:
        write_tsv(os.path.join(RES, "af3_cases.tsv"), cases)
    for p in prim:
        print(p["job"], p["ranking_score"], p["lig_iptm"], p["lig_plddt"], p["frac_in_site"], p["placed"],
              p["frac_samples_placed"])
    for c in cases:
        print(c)


if __name__ == "__main__":
    main()
