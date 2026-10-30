# Pocket evolution across the protein universe: an agentic-AI case study

This repository is an **exercise in testing agentic AI for bioinformatics**. One AI agent (Claude) acted as the
principal investigator: it designed the study, pre-registered it, delegated implementation to AI sub-agents, had
every headline number re-computed by independent AI verifiers, ran agent review rounds, and wrote the reports. A
human gave the initial brief (process/PROMPT.md), extended the time budget twice and asked for the write-ups.
**No human scientist has reviewed the analyses or conclusions.** Treat the results as a first pass by an automated
research team, documented so that people can check it.

**Read first:** [`docs/paper/pocket_evolution_briefing.pdf`](docs/paper/pocket_evolution_briefing.pdf), a 10-page
briefing for a broad scientific audience, covering both the biology and the agentic process.

## The scientific question

Do binding pockets evolve mainly by descent (inherited along orthologs) or by convergence (similar pockets arising
independently in unrelated proteins), and in what proportion? The study uses 1,781,400 pocket sites on 453,269
AlphaFold DB models from 46 reference proteomes. Pockets come from BURROW and are compared with pocketcompare
fingerprints. Relationships come from Ancestra and OMA orthology, eight homology annotation sources and Foldseek.
Ligands come from experimental structures (BioLiP2, UniProt).

## Main findings (details and caveats in the briefing and in docs/REPORT.md)

| Question | Answer | Status |
|---|---|---|
| Do pockets descend by orthology? | Yes. 37.5 % of sites are retained at the aligned position in 1:1 orthologs, against 0.6 % for a shifted control. The detection ceiling is 64 %. Matched sites keep their shape. | pre-registered, verified |
| Is there convergence (analogy)? | Real but small. Very similar unrelated small-molecule pockets share a ligand class 6.8× [3.6, 13.1] more often than expected. The pre-registered all-ligand effect (15.5×) is 84 % ribosomal RNA surfaces. | post hoc / pre-registered, verified |
| To what extent? | 119 lineage-merged small-molecule events, mostly rigid cofactors and metals. Textbook convergent active sites (aaRS class I/II, Ser-His-Asp triads) are not recovered as pocket shape. | verified |
| Share of descent vs other? | By fingerprint, a site's nearest cross-protein neighbour is homologous 35 %, unrelated 51 %, undetermined 14 %. Fingerprint-independent superposition re-ranking raises homologs to 46–51 % for three of four scores, so part of the unrelated majority is descriptor resolution and sparse sampling. | pre-registered / exploratory |

## What the agentic exercise showed

- **Worked:** pre-registration (kept an inconvenient pre-registered number visible); independent re-implementation
  by verifiers that could not read the original code (found a sampling-dependent result and a taxonomy bug); a
  claims ledger; a release audit of about 440 numbers against source files; revising the headline after a stress
  test instead of defending it.
- **Failed or weak:** runtime estimates (off by more than 2×); agent-typed timestamps (git is the clock); status
  labels drifting across files; an ill-posed positive control; one shell killed by an over-broad `pkill`. See
  `process/LESSONS.md`.
- About 17 hours between the first and last analysis commits, on four 24-GB GPUs, with no root access.

## Repository layout

| Path | Contents |
|---|---|
| `docs/paper/` | Research briefing (PDF + Typst source) |
| `docs/briefing/` | Two-page summary briefing |
| `docs/REPORT.md` | Full technical report (v5) |
| `docs/DATA.md`, `docs/TOOLS.md`, `docs/AF3.md` | Data sources, versions and licences; tool notes; AlphaFold 3 setup |
| `process/` | The agentic record: brief (PROMPT), design, pre-registration with addenda, deviations log, claims ledger, research tree, lessons, literature review, agent reviews |
| `scripts/` | All analysis code, by analysis step (sites, orthology, homology, a1–a4, af3, controls, v1–v3b, verification_independent, report, briefing) |
| `results/` | Summary tables, verification reports and per-analysis figures (small files only) |
| `figures/` | Report figures |
| `config/paths.example.env` | External data locations the scripts expect |
| `REPRODUCE.md` | Step-by-step pipeline, inputs, outputs and hardware |

## Reproducing

See [`REPRODUCE.md`](REPRODUCE.md). In short: install the environments, point `config/paths.env` (copied from
`config/paths.example.env`) at local copies of the AFDB pocket atlas, AlphaFold DB v6 and the PDB, fetch public data
with the fetch scripts, and run the steps in order. Large and generated data are not in the repository and are
rebuilt by the scripts. Restricted data are never included: AlphaFold 3 weights, BioLiP files and cached MSAs.
**The pipeline was not re-run end-to-end from this cleaned repository**, so expect path or environment fixes.

## Licence and credit

Code: MIT (see `LICENSE`). Third-party data and tools keep their own licences (`docs/DATA.md`). The study builds on
BURROW, pocketcompare and Ancestra (github.com/zoidpuff, github.com/evocellnet), AlphaFold DB, AlphaFold 3, Foldseek,
OMA, BioLiP2 and the other resources listed in `docs/DATA.md`. Method ideas taken from the literature are credited in
the briefing (section 9) and in `process/LITERATURE.md`.
