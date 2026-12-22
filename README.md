# Erv1C and cytochrome c: how do the two cofactors meet?

**Jagadrupa Sahoo**<br>
MSc Bioinformatics and Systems Biology, University of Manchester · Research Project 2 (BIOL61280)<br>
Supervised by Dr Hui Lu and Dr Steve Prince

**[Explore the nine models in 3D](https://jagadrupa.github.io/erv1c-cytochrome-c/)** · [Full research report (PDF)](https://jagadrupa.github.io/erv1c-cytochrome-c/research_project_2.pdf) · [LaTeX](docs/research_project_2.tex) · [Inspect the data](data/final_round.csv) · [Review the archive checks](docs/evidence.md)

The docking models suggested that the FAD and haem rings often sit almost perpendicular to each other. How much does that conclusion depend on which structures we can recover?

[![Interactive model showing Erv1C in teal and blue, cytochrome c in orange and two cofactor planes](figures/explorer.png)](https://jagadrupa.github.io/erv1c-cytochrome-c/)

**The three models that also reproduce their printed cofactor gaps lie between 83.7° and 87.7°. Across all nine contact-matched models the range widens to 23.5°–87.7°.** The three easiest to verify by both methods are the three closest to perpendicular. All three are wild type. This small, selected subset cannot establish a preferred angle for the variant.

In the [viewer](https://jagadrupa.github.io/erv1c-cytochrome-c/), choose **Edge-on** and switch between G3 WT and G1 WT. The gold disc represents the nearer FAD ring system and the pink disc represents haem. Switching to **Complex** places the rings back in the surrounding proteins.

## Which structures could be recovered?

I compared 129 distances from nine archived contact reports with 20 candidate coordinate files. Each report had one complete heavy-atom match in that set. One match, the G1 variant, came from an earlier export. The contact evidence connects files to reports, while the link to the final docking tables remains incomplete.

The original question concerned how a change at the Erv1C active site might affect cytochrome c reduction. I used HADDOCK to compare the two forms and examined the predicted binding energies, interfaces and cofactor geometry. Measuring the ring angles directly adds a check on the visual interpretation. Changing the atoms used to fit either plane shifts each of the nine angles by less than 1°. The spread persists across the 18 numbered structures, including those outside the contact set.

[Orientation results](data/results/orientations.csv) · [Contact comparisons](data/results/contact_checks.csv) · [Geometry and recovery checks](docs/geometry.md)

## Does a lower docking score mean a shorter gap?

**The two measures moved together in only three of seven comparisons.** The variant had a lower HADDOCK score in every comparison. The gap between FAD and haem shortened in three and lengthened in four. The docking score describes the whole complex, while the gap describes a particular pair of atoms.

![Seven paired gap changes in angstroms. The direction switches within G1 and G5. Both G6 comparisons have a longer gap.](figures/gaps.svg)

## What changes when the other clusters are included?

G1, G5 and G6 each have one wild-type reference. G2, G3 and G4 have no variant counterpart in the final-round tables. A positive change means that the variant gap was longer.

| Orientation | Selected gap change (Å) | All reported gap changes (Å) | Interpretation |
|---|---:|---|---|
| G1 | −1.885 | −1.885, +1.275 | Direction depends on cluster |
| G5 | −2.702 | −2.702, −1.024, +0.645 | Direction depends on cluster |
| G6 | +0.493 | +0.493, +5.406 | Both gaps are longer |

Choosing one variant for each orientation yields 12 possible combinations. Only **four of 12** reproduce the dissertation's pattern of shorter gaps in G1 and G5. These are counts of possible choices, not estimates of their probability. Several comparisons reuse the same wild-type model.

![Two selections have no shorter gap, six have one, four have two and none has three.](figures/selections.svg)

## How well do the archived coordinates agree across all clusters?

The archive contained 34 numbered coordinate exports in two folders. Eighteen contained the named cofactor atoms. Five of 16 table rows had a compatible distance at the reported precision. Only one of the six selected rows in the matched comparison had a compatible value. **No selected pair could be fully verified from these files.**

![Four wild-type distances and one variant distance have a compatible archived value.](figures/coverage.svg)

The score and gap comparison therefore describes the **printed tables**. The angle measurements come directly from archived coordinates. A compatible number alone cannot identify the original model. File versions, atom labels and cluster membership remain open questions. Neither scores nor static distances establish enzyme activity or electron transfer rates.

## Reproduce the results

From the repository root with Python 3.10 or later, run the following commands. The numerical analysis and tests use the standard library and need no private files.

```sh
python3 compare.py
python3 code/analyse.py
python3 -m unittest discover -s tests -v
```

The [full report](docs/research_project_2.pdf) uses XeLaTeX (TeX Live with fontspec, adjustbox, titlesec, booktabs and caption) and a locally installed copy of Times New Roman. With those available, rebuild the manuscript and its figures in a virtual environment.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python code/report.py
```

| Resource | Purpose |
|---|---|
| [Earlier docking records](data/earlier_rounds.csv) | Follow the first two rounds. The invalid negative separation is retained verbatim in the CSV and flagged in the supplement. |
| [Dissertation Table 8](models.csv) and [original comparison](changes.csv) | Recreate the three dissertation selections |
| [Dissertation Tables 4 and 7](data/final_round.csv) and [all seven pairs](data/results/pairs.csv) | Check sensitivity to cluster choice |
| [Twelve combinations](data/results/selections.csv) | Count the shorter gaps under each selection |
| [Source differences](data/results/discrepancies.csv) | Preserve the conflicting G5 score and G6 atom labels |
| [Derived archive measurements](data/archive.csv) and [checks](data/results/coordinate_checks.csv) | Repeat the compatibility calculation without access to the private PDB files |
| [Evidence and limitations](docs/evidence.md) | Trace each source, decision and unresolved discrepancy |

Open `docs/index.html` in a browser to use the viewer offline after cloning. The page uses local scripts and reduced traces. The [recovery notes](docs/geometry.md) explain which checks require access to the private archive.
