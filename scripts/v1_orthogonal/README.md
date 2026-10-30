# V1 – orthogonal pocket similarity (PREREG.md Addendum B)

Status: first attempt, not independently verified. Post hoc relative to the original pre-registration (see Addendum B).

## Declared before running on real data

- **Primary score: `S_sup`** (sequence-order-independent superposition of typed lining-residue pseudo-atoms;
  iterative Kabsch + Hungarian from 4 principal-axes seeds and up to 40 typed CA-triangle seeds; normalised by the
  larger pocket's residue count). V1a/V1b and the frozen interpretation rule are applied to `S_sup` only.
- **Secondary score: `S_pm`** (PocketMatch-like typed pairwise-distance-distribution score, alignment-free).
  Reported alongside, never used for the verdict. On toy data it FAILS the a-priori "random pocket → low S" check
  (random median 0.62 vs. criterion < 0.5; `results/v1_orthogonal/toy_tests.txt`), so it discriminates weakly and
  should be read as supporting information only.
- Neither score uses the pocketcompare fingerprint, the sequence alignment, or the fold; residue identity enters only as
  a 6-class coarse chemical type of the side-chain pseudo-atom.

## Files

- `pocketsim.py` – pseudo-atom representation, `S_sup`, `S_pm`, minimal mmCIF parser.
- `test_pocketsim.py` – toy tests (identical, rotated/translated/permuted, random, noise monotonicity) →
  `results/v1_orthogonal/toy_tests.{tsv,txt}`.
- `run_v1.py` – query sampling (seed 0), comparator selection, structure extraction, scoring, statistics →
  `results/v1_orthogonal/`.

- `sensitivity_v1.py` – EXPLORATORY, post hoc (added after seeing results): size normalisation / size-matched subsets,
  V1b by sequence-identity bin, untyped geometry-only variant of `S_sup`.
- `summarize_v1.py` – writes `results/v1_orthogonal/SUMMARY.txt` from the tables.

Run order (`.venv`): `test_pocketsim.py` → `run_v1.py` → `sensitivity_v1.py` → `summarize_v1.py`.
Large intermediates (extracted pockets, log) go to `data/large/v1/` (not committed).
