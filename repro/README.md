# Correlated random Yukawa couplings and d-wave pairing: reproduction package

This package regenerates every number and the new figures of the paper
*Can the Planckian bath of a cuprate strange metal also be its d-wave glue?*
(source in `../manuscript/`).

## Quick start

```
pip install -r requirements.txt
./run_all.sh
```

`run_all.sh` takes a few minutes on a laptop. It reads the stored solver tables in `data/`, writes the
printed results to `outputs/*.txt` (and `.json`), redraws Figs. 5-7 directly into `../manuscript/figures/`, and runs
`check_numbers.py`, which compares every number in `../manuscript/correlated_bath_pairing.tex` with the outputs.
The current result is in `outputs/check_numbers.txt`: 175 distinct numbers, 152 printed by `run_all.sh`,
23 found only in the stored solver tables, 0 unexplained.

## What is where

| Folder | Contents |
|---|---|
| `../manuscript/` | The paper: LaTeX source, bibliography, PDF and `figures/`, which every figure script writes into |
| `saddles/` | The saddle-point solutions (`.npz`) behind every table in `data/` |
| `data/prb/` | Saddle-point summaries of the correlated-bath model: phase-diagram and critical-point tables, bond weights, competing channels, transport-to-entropy ratios |
| `data/admr/` | Joint refits of the published Nd-LSCO angle-dependent magnetoresistance, and the lattice profiles used in them. `wrap_data/` holds the published data (Grissonnanche et al., Nature 595, 667 (2021); Warwick Research Archive item 152398, CC-BY 4.0) |
| `data/glue/` | The coupling scan, shape scan, two-sector model, and the other candidate glues of App. D (O_x/O_y, three-band, loop current, nematic, d-density wave) |
| `scripts/numbers/` | The scripts `run_all.sh` calls; each prints one block of results |
| `scripts/solvers/` | The saddle-point solvers and the drivers that produced `data/` |
| `scripts/admr/` | Chambers-formula code and the ADMR fits |
| `scripts/figures/` | Figures: `make_new_figs.py` (Figs. 5-7), `make_figs.py`, `make_fig_schematic.py` and `../admr/fig_admr_bound.py` (Figs. 1-4 and 8, carried over from the earlier draft; these write into `../manuscript/figures/` but are not called by `run_all.sh`; some of their inputs still follow the earlier folder layout) |
| `outputs/` | What `run_all.sh` prints |

## What is not rerun

The saddle-point solutions are included in `saddles/` (1,499 `.npz` files, 225 MB) but are not recomputed by
`run_all.sh`; the solver rows that log their run time add up to about 31 hours.
`data/` holds the summary of each solution (Tc, eigenvalues, rates, Q) as the solvers wrote it, and the
`file` field in the `.jsonl` tables names the saddle each row came from, relative to `saddles/` or to its run folder there.
The analysis scripts look for the saddles in `saddles/` (override with the `SADDLES` environment variable).
The solver drivers in `scripts/solvers/` reproduce any row, and `scripts/solvers/check_saddle.py`
re-solves one point from two different starting points and compares it with the logged values.

`NUMBERS.md` lists the source of each headline number.
