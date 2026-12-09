# Correlated random Yukawa couplings and d-wave pairing

Manuscript and complete reproduction package for
*Can the Planckian bath of a cuprate strange metal also be its d-wave glue?*
(D. Škrgić and D. Stojković).

| Folder | Contents |
|---|---|
| `manuscript/` | LaTeX source, bibliography, compiled PDF, `figures/`, and the claim-evidence table (`CLAIMS.md`) |
| `repro/` | Scripts, stored solver tables, saddle-point solutions and printed outputs; see `repro/README.md` |

The two halves are linked: the figure scripts in `repro/` write straight into `manuscript/figures/`, and
`repro/check_numbers.py` checks every number in `manuscript/correlated_bath_pairing.tex` against the outputs.
To rebuild everything after a change:

```
cd repro && pip install -r requirements.txt && ./run_all.sh
cd ../manuscript && latexmk -pdf correlated_bath_pairing.tex
```
