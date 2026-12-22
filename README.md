# Erv1C and cytochrome c: how do the two cofactors meet?

**Jagadrupa Sahoo**<br>
MSc Bioinformatics and Systems Biology, University of Manchester · Research Project 2 (BIOL61280)<br>
Supervised by Dr Hui Lu and Dr Steve Prince

**[Explore the nine models in 3D](https://jagadrupa.github.io/erv1c-cytochrome-c/)** · [Full research report (PDF)](https://jagadrupa.github.io/erv1c-cytochrome-c/research_project_2.pdf) · [LaTeX](docs/research_project_2.tex) · [Inspect the data](data/final_round.csv)

Does replacing the CNWC active-site motif of yeast Erv1C with CEEC bring its flavin closer to the haem of cytochrome *c*? The CEEC variant scored lower in all seven docking comparisons. The gap shortened in three and lengthened in four.

[![Interactive model showing Erv1C in teal and blue, cytochrome c in orange and two cofactor planes](figures/explorer.png)](https://jagadrupa.github.io/erv1c-cytochrome-c/)

## Ring orientation

The angle between the flavin and haem planes ranged from **23.5° to 87.7°** across nine archived structures. In the [explorer](https://jagadrupa.github.io/erv1c-cytochrome-c/), choose **Edge-on** and switch from G1 WT to G3 WT to see the two extremes. The gold disc represents the nearer FAD ring system and the magenta disc represents haem.

I identified the structures using 129 heavy-atom distances from nine interface contact reports. Changing the atoms used to fit either plane shifted every angle by less than 1°.

## Selected docking results

The scores, gaps and predicted binding free energies below come from the [original final-round tables](data/final_round.csv). WT denotes wild type. The ring angles above were calculated independently from archived structures.

<!-- docking:start -->
| Group | Form | Cluster | HADDOCK score | Gap (Å) | FAD / haem | ΔG (kcal/mol) |
|---|---|---:|---:|---:|---|---:|
| G1 | WT | 6 | −84.5 | 11.049 | C2 / C3C | −9.8 |
| G1 | variant | 3 | −94.4 | 9.164 | C2 / C3C | −9.9 |
| G2 | WT | 7 | −89.5 | 7.685 | C2 / C3C | −9.4 |
| G3 | WT | 1 | −93.0 | 8.143 | C2 / C3C | −9.8 |
| G4 | WT | 1 | −96.0 | 8.422 | C2 / C2D | −10.5 |
| G5 | WT | 1 | −67.8 | 10.824 | C2 / C3C | −8.9 |
| G5 | variant | 6 | −78.0 | 8.122 | N3 / C2D | −9.8 |
| G6 | WT | 3 | −92.5 | 8.173 | C2 / C3C | −9.1 |
| G6 | variant | 10 | −102.3 | 8.666 | C2 / C3C | −10.1 |
<!-- docking:end -->

## What changes when the other clusters are included?

G1, G5 and G6 each have one wild-type reference. G2, G3 and G4 have no variant counterpart in the final-round tables. Each change is the variant gap minus the wild-type gap. A positive value indicates a longer gap.

| Orientation | Selected gap change (Å) | All reported gap changes (Å) | Interpretation |
|---|---:|---|---|
| G1 | −1.885 | −1.885, +1.275 | Direction depends on cluster |
| G5 | −2.702 | −2.702, −1.024, +0.645 | Direction depends on cluster |
| G6 | +0.493 | +0.493, +5.406 | Both gaps are longer |

Choosing one variant for each orientation yields 12 possible combinations. Only **four of 12** reproduce the dissertation's pattern of shorter gaps in G1 and G5. These are counts of possible choices, not estimates of their probability. Several comparisons reuse the same wild-type model.

![Two selections have no shorter gap, six have one, four have two and none has three.](figures/selections.svg)

![Seven paired gap changes in angstroms. The direction switches within G1 and G5. Both G6 comparisons have a longer gap.](figures/gaps.svg)

Docking scores describe the whole complex. Each gap measures the separation between two particular cofactor atoms. Neither quantity establishes how rapidly electrons transfer between the proteins.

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
| [Earlier docking records](data/earlier_rounds.csv) | Follow the first two rounds |
| [Final-round clusters](data/final_round.csv) and [all seven pairs](data/results/pairs.csv) | Compare alternative clusters |
| [Twelve combinations](data/results/selections.csv) | Count the shorter gaps under each selection |
| [Ring angles](data/results/orientations.csv) and [geometry methods](docs/geometry.md) | Examine sensitivity to plane definition |
| [Technical notes](docs/evidence.md) | Trace data sources and analysis decisions |

Open `docs/index.html` in a browser to use the viewer offline. Running `python3 code/analyse.py` refreshes the selected docking results in this README and the explorer.
