# How the structures were identified

A model can match a contact report without matching a docking table. The two checks answer different questions.

## Matching the contacts

I used the nine archived PPCheck reports as records of the protein geometry. Each usable distance specifies two atoms by chain, residue number and atom name. I retained the two-decimal rows with a complete atom pair on chains A and B, excluding hydrogen labels because they differ across exports. That gave 129 distances, between 6 and 18 per report.

The [comparison matrix](../data/results/contact_checks.csv) counts agreements within 0.005 Å of each printed value. Its 20 candidates comprise nine numbered HD3 and nine numbered MD3 exports with cofactors, the explicit HD2 file labelled W_G1_C6 and the earlier M_HD2 file for 9_3. The last candidate was added after the numbered MD3 file failed to reproduce the contact pattern. This is a retrospective search. The comparison set does not include every intermediate docking file.

Each contact report matched every eligible distance in one candidate. A full contact match identifies a compatible interface among those candidates. It cannot certify byte identity, recover unmeasured atoms, or establish which run supplied the table. Protein-only copies may have the same contacts. The derived traces in the viewer come from the cofactor-bearing exports.

- **G1 wild type.** The contact file labelled w_9_3 matches HD3/9_6.pdb at all six eligible distances. The printed gap is compatible with a different haem atom label in this file. The viewer leaves the gap unresolved.
- **G1 variant.** The m_9_3 report matches M_HD2/9_3.pdb at all 17 eligible distances. The partial view export also agrees, but contains only one Erv1C subunit. The complete earlier export is displayed. The MD3 file with the same numeric name fails the contact check.
- **Group assignments.** The wild-type G2 and G3 assignments agree with the reported labels and gaps. G4 is the remaining wild-type contact model by elimination. G1, G5 and G6 use the contact patterns and cluster labels in the comparison. Treat all assignments as working reconstructions.

## Measuring ring orientation

I fitted planes by centring ring coordinates and taking the right singular vector corresponding to the smallest singular value. The acute angle is the inverse cosine of the absolute dot product of the two unit normals. Flipping either normal leaves the angle unchanged.

The primary calculation uses the four haem nitrogens and the 14 atoms of the FAD isoalloxazine ring system. I selected the FAD whose ring centroid lies nearer the haem nitrogen centroid. Two alternative fits use the full haem macrocycle or just the terminal six-membered FAD ring. These checks change one plane at a time. The primary and alternative estimates are in [orientations.csv](../data/results/orientations.csv). The [broader archive check](../data/results/numbered_angles.csv) includes all 18 numbered exports with cofactors.

The nine poses cover 23.5° to 87.7°. The three that pass both the contact check and the original selected-row gap check occupy the high end. Their shared wild-type status and selection by archive compatibility limit comparisons between forms. These are model poses. They cannot tell us how frequently any angle occurs in solution or measure activity.

## Verification

Run the standard tests in the README to compare the displayed angles with the stored plane vectors, check the candidate matrix and reproduce the summary. The viewer uses smoothed, subsampled alpha-carbon traces and fitted discs. Disc radii are illustrative. All measurements precede smoothing.

To regenerate the derived geometry locally, use NumPy and the private archive. Place the original files at the relative paths listed in the matrix. Convert each of the nine PPCheck PDFs to the matching text filename in the bonds directory with Poppler's `pdftotext -layout`. Then run `python3 code/geometry.py /path/to/archive`. The script reads only the archived structures and report text. Raw coordinates, protein-only copies and private PDFs are excluded from the repository.
