# Erv1C and cytochrome c: does a lower docking score mean a shorter gap?

**Jagadrupa Sahoo**<br>
MSc Bioinformatics and Systems Biology, University of Manchester · Research Project 2 (BIOL61280), 2022<br>
Supervised by Dr Hui Lu and Dr Steve Prince

[Read the illustrated research brief (3 pages)](docs/research_project_2.pdf) · [Inspect the data](data/final_round.csv) · [Review the archive checks](docs/evidence.md)

**The two measures moved together in only three of seven comparisons.** The variant had a lower HADDOCK score in every comparison. The gap between FAD and haem shortened in three and lengthened in four. The distinction matters because a docking score describes the whole complex, while the gap describes a particular pair of atoms.

![Seven paired gap changes in angstroms. The direction switches within G1 and G5. Both G6 comparisons have a longer gap.](figures/gaps.svg)

## From the MSc project to the reanalysis

In 2022 I used HADDOCK to study how a change in the active site of Erv1C, the C-terminal domain of Erv1, might affect its interaction with cytochrome c. I compared structural orientations, estimated binding energies and examined the interface between the proteins. The dissertation selected one cluster per form and orientation.

In 2026 I returned to the dissertation and archived coordinates to ask **how much the selected cluster influenced the conclusion**. I transcribed all 16 final-round rows, compared the forms within each shared orientation and checked the reported distances against the archived files. This is a retrospective analysis of existing models. I did not repeat the docking runs.

## What changes when the other clusters are included?

G1, G5 and G6 each have one wild-type reference. G2, G3 and G4 have no variant counterpart in the final-round tables. A positive change means that the variant gap was longer.

| Orientation | Selected gap change (Å) | All reported gap changes (Å) | Interpretation |
|---|---:|---|---|
| G1 | −1.885 | −1.885, +1.275 | Direction depends on cluster |
| G5 | −2.702 | −2.702, −1.024, +0.645 | Direction depends on cluster |
| G6 | +0.493 | +0.493, +5.406 | Both gaps are longer |

Choosing one variant for each orientation yields 12 possible combinations. Only **four of 12** reproduce the dissertation's pattern of shorter gaps in G1 and G5. These are counts of possible choices, not estimates of their probability. Several comparisons reuse the same wild-type model.

![Two selections have no shorter gap, six have one, four have two and none has three.](figures/selections.svg)

## How well do the archived coordinates agree?

The archive contained 34 numbered coordinate exports in two folders. Eighteen contained the named cofactor atoms. Five of 16 table rows had a compatible distance at the reported precision. Only one of the six selected rows in the matched comparison had a compatible value. **No selected pair could be fully verified from these files.**

![Four wild-type distances and one variant distance have a compatible archived value.](figures/coverage.svg)

The results above therefore describe the **printed tables**. A compatible number alone cannot identify the original model. File versions, atom labels and cluster membership remain open questions. Neither scores nor static distances establish enzyme activity or electron transfer rates.

## Reproduce the results

From the repository root with Python 3.10 or later, run the following commands. The numerical analysis and tests use the standard library and need no private files.

```sh
python3 compare.py
python3 code/analyse.py
python3 -m unittest discover -s tests -v
```

To rebuild the figures and PDF in a virtual environment, run these additional commands.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python code/report.py
```

| Resource | Purpose |
|---|---|
| [Table 8](models.csv) and [original comparison](changes.csv) | Recreate the three dissertation selections |
| [Tables 4 and 7](data/final_round.csv) and [all seven pairs](data/results/pairs.csv) | Check sensitivity to cluster choice |
| [Twelve combinations](data/results/selections.csv) | Count the shorter gaps under each selection |
| [Source differences](data/results/discrepancies.csv) | Preserve the conflicting G5 score and G6 atom labels |
| [Derived archive measurements](data/archive.csv) and [checks](data/results/coordinate_checks.csv) | Repeat the compatibility calculation without access to the private PDB files |
| [Evidence and limitations](docs/evidence.md) | Trace each source, decision and unresolved discrepancy |

The next priority is to identify the exact cluster member and original ChimeraX atom selections for each reported measurement. This would test whether the same conclusions hold for the recovered structures.
