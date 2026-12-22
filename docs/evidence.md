# Evidence and limitations

## Source ledger

Jagadrupa Sahoo, MSc Bioinformatics and Systems Biology, University of Manchester, 2022. Research Project 2 (BIOL61280), on the cytochrome c reductase function of Erv1C. Printed page numbers differ from PDF page numbers by eight.

| Source | Printed page | PDF page | Use |
|---|---:|---:|---|
| Table 4 | 24 | 32 | Nine final-round wild-type records |
| Table 7 | 30 | 38 | Seven final-round variant records |
| Table 8 | 32 | 40 | Six records forming three matched pairs |
| Sections 3.5 and 3.6.1 | 31–33 | 39–41 | Check comparison direction and labels |

The tables were transcribed from the rendered pages. No extracted table image, original dissertation, private link or raw model is required for the public calculations.

## Reading the files

The primary key is group, form and cluster. G1 through G6 denote orientations. Cluster numbers are local to a group and form. WT denotes wild type. In the two final-round tables, 1 in the selected column indicates a bold row. A selection does not imply a paired observation. The matched subset uses only shared orientations.

Distances are in angstroms. The first atom label belongs to FAD and the second to haem. The reported gap is specific to those labels, which can vary across clusters. It is not necessarily the shortest distance between any two atoms of the cofactors. Predicted binding energies are in kcal/mol. HADDOCK scores are reported in score units. The spread column preserves the printed ± term without assuming a sampling distribution.

The original comparison uses Table 8. The extended comparison uses Tables 4 and 7 consistently across selected and unselected rows. Both subtract wild type from variant. The 12 selections are the Cartesian product of the available variant clusters across shared groups. No weights, significance tests or biological replicate counts are assigned to these choices.

## Source disagreements

- In section 3.5 the G5 distances and G6 scores are reversed in parts of the prose. The labelled Table 8 rows determine the original comparison. Section 3.6.1 also gives the G5 distances in the table's order.
- The G5 wild-type score is −67.8 in Table 4 and −67.5 in Table 8. The selected score difference is −10.2 or −10.5, respectively. Neither reading changes the sign.
- The G6 variant gap of 8.666 Å is labelled C2/C3C in Table 7 and N3/C2D in Table 8. Neither label reproduces that value in the numbered MD3 exports under the stated rule.
- The G4 selected wild-type row says cluster 1 but carries a parenthetical identifier ending in C4. The cluster column and page 23 text both say 1. This row is outside the matched analysis.

## Coordinate checks

The private Drive archive includes intermediate runs as well as duplicate-looking filenames. The check is restricted to numbered PDB exports in HD3 (18) and MD3 (16). The folder assignments to wild type and variant are working assumptions. The archive lacks an authoritative mapping from filenames to the final table rows. The unnumbered view export and other run directories do not enter the main comparison.

The script reads PDB ATOM and HETATM records, then measures Euclidean distances for the recorded FAD and HEC labels. Where multiple copies exist, it retains the minimum for that named pair. It does not fit structures, infer chains from the report or substitute another labelled pair. Blank cells mean unavailable coordinates. The SHA-256 field identifies the input bytes. Seven decimal places retain numerical precision for checking rounding, not physical accuracy.

For each row, the code checks every eligible file in the corresponding folder for an absolute difference at most 0.0005 Å, half the last reported unit. This is a strict transcription check. It cannot establish model identity. A failure to match does not establish that the published number was wrong.

A separate HD2 file labelled W_G1_C6 is retained as a provenance check and excluded from the final-round scan. Its C2/C3C distance differs from 11.049 Å. The HD3 file 9_6.pdb gives 11.049 Å after rounding for C2/C3D, a different pair. Counting this as a match would silently change the question.

To regenerate the derived archive file with authorised access, place the two numbered collections and HD2/W_G1_C6 under a local archive directory. Keep it outside version control.

```sh
python3 code/archive.py /path/to/archive > /tmp/rp2-check.csv
diff -u data/archive.csv /tmp/rp2-check.csv
```

## Next checks in order

1. Recover the exact cluster-member identifiers and saved ChimeraX measurement selections. Reconcile orientation names before attributing any discrepancy to the structures.
2. Repeat the check with the original chain and atom assignments fixed in advance. Keep both unresolved and resolved rows visible.
3. If all member models can be recovered, report within-cluster variation separately from variation across orientations. An extra model of a shared structure does not add a biological replicate.
