# Erv1C and cytochrome c

**Jagadrupa Sahoo**  
MSc Bioinformatics and Systems Biology, University of Manchester, 2022  
Research Project 2 (BIOL61280), supervised by Dr Hui Lu and Dr Steve Prince

## Does a lower docking score always accompany a shorter cofactor distance?

In this project I studied how changes at the active site of Erv1C, the C-terminal domain of Erv1, might affect its interaction with cytochrome c. I compared structural models of the wild-type and variant complexes using HADDOCK. The dissertation reports six selected wild-type models and three variant models. Three orientations occur in both sets, allowing a paired comparison.

**G6 is the exception.** Across all three orientations the variant had a more negative docking score, but in G6 the distance between the edges of FAD and haem increased by 0.493 Å. The docking score describes the complex as a whole, while the distance describes a specific feature of its geometry.

## Matched model comparisons

Each entry is the variant value minus the wild-type value for the same orientation. Negative distances in this table indicate a smaller gap.

| Orientation | Change in HADDOCK score | Change in FAD–haem gap (Å) | Change in predicted ΔG (kcal/mol) |
|:--|--:|--:|--:|
| G1 | -9.9 | -1.885 | -0.1 |
| G5 | -10.5 | -2.702 | -0.9 |
| G6 | -9.8 | +0.493 | -1.0 |

These are selected structural predictions. The three orientations are not independent experimental replicates. The comparison cannot establish a change in electron transfer rate or enzyme activity.

## Reproduce the comparison

Run `python3 compare.py` with Python 3.8 or later. It reads [the six model records](models.csv), checks that each orientation has exactly one model of each form, writes [the paired changes](changes.csv) and prints the rows above. Only the Python standard library is needed.

This retrospective analysis reconstructs the arithmetic from the dissertation. It does not rerun the original docking calculations.

## Source and transcription notes

Source: J. Sahoo, Manchester MSc dissertation on Erv1C active-site mutations and cytochrome c reductase function, 2022, section 3.5, Table 8, printed page 32 (PDF page 40).

The data follow the labelled rows of Table 8. Two assignments in the adjacent prose conflict with the table.

- **G5 distance.** The text swaps the two forms. Table 8 assigns 10.824 Å to wild type and 8.122 Å to the variant.
- **G6 docking score.** The text reverses the scores. Table 8 assigns −92.5 to wild type and −102.3 to the variant.

The earlier model selection discussion on printed page 30 also gives the variant values of 8.122 Å for G5 and −102.3 for G6. The CSV retains the reported ± terms as `reported_spread`. They are not used to calculate significance or confidence intervals.

The original report, laboratory materials and model files remain outside this repository.
