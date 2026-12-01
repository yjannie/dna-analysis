# Lambda DNA EcoRI validation

## Input
- Reference: bacteriophage lambda genome, NCBI accession `NC_001416.1`
- Length: 48,502 bp
- DNA model: linear, double-stranded DNA
- Enzyme: EcoRI
- Analysis: sequence-based prediction assuming complete digestion; this is not a wet-lab experiment.

## Result
The program found 5 EcoRI recognition sites and predicted 6 fragments:

| Fragment | Length (bp) |
|---|---:|
| 1 | 21,226 |
| 2 | 4,878 |
| 3 | 5,643 |
| 4 | 7,421 |
| 5 | 5,804 |
| 6 | 3,530 |
| **Total** | **48,502** |

The predicted fragment lengths match the reference EcoRI digest map used for comparison. The fragment-length sum also equals the input sequence length.

## Files
- `summary.csv`: program output summary.
- `digest_map.png` and `fragment_lengths.png`: generated plots (not included in this commit).

## Scope
This validates the program's predicted EcoRI digest for this reference sequence against a known digest map. It does not demonstrate a physical restriction digest, and does not validate every supported enzyme or DNA topology.
