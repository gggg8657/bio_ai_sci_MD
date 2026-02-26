# Paper Validation: FlexPepDock ddG Comparison

## Overview

Computational validation of SST14 peptide variants binding to SSTR2 receptor
using PyRosetta FlexPepDock refinement + InterfaceAnalyzerMover ddG.

- **Target**: SSTR2 (Somatostatin receptor type 2, 369 aa)
- **Reference peptide**: SST14 (AGCKNFFWKTFTSC, 14 aa)
- **Template PDB**: AlphaFold3 predicted complex (`fold_test1_model_0.pdb`)
- **Protocol**: FlexPepDock refinement, 10 independent trials per candidate
- **Scoring**: InterfaceAnalyzerMover interface dG (kcal/mol)
- **Statistics**: Median ddG reported (outliers with ddG > 0 excluded)

## Candidate Panel

| ID     | Category | Sequence         | Description |
|--------|----------|------------------|-------------|
| LIT-01 | Literature | AGCKNFFWKTFTSC | WT SST14 (reference baseline) |
| LIT-02 | Literature | FCCKNFFWKTCTSC | Octreotide pharmacophore-mapped 14-mer |
| LIT-03 | Literature | WGCKNYFWKVCTSC | Lanreotide pharmacophore-mapped 14-mer |
| SAN-01 | Sanity   | AGCKNFF**A**KTFTSC | W8A (Trp8 is binding pocket core residue) |
| SAN-02 | Sanity   | AGCKNFFW**A**TFTSC | K9A (Lys9 interacts with D122/Q126/Y302) |
| NOV-01 | Novel    | YSCKNFFWKTFTSN   | Agentic pipeline iter-1 best (seed 7000) |
| NOV-02 | Novel    | AGCKNDFWKTFGSE   | Agentic pipeline iter-2 best (seed 7000) |

## Results

| ID     | median ddG | mean ddG | stdev | best ddG | n_ok/10 | Delta vs WT |
|--------|-----------|----------|-------|----------|---------|-------------|
| LIT-01 | -38.03    | -33.70   | 12.12 | -48.03   | 10/10   | (reference) |
| SAN-01 | -31.22    | -31.61   |  2.60 | -37.11   | 10/10   | +6.80       |
| SAN-02 | -34.95    | -27.91   | 14.20 | -43.68   | 10/10   | +3.08       |
| NOV-01 | -22.88    | -23.61   |  8.86 | -39.28   |  8/10   | +15.15      |
| NOV-02 | -38.43    | -38.82   |  3.58 | -43.56   | 10/10   | -0.41       |
| LIT-02 | -40.40    | -38.45   |  6.44 | -45.62   | 10/10   | -2.37       |
| LIT-03 | -33.60    | -25.76   | 13.43 | -40.38   |  9/10   | +4.42       |

*Delta: positive = weaker binding vs WT, negative = stronger binding vs WT*

## Interpretation

### Sanity checks (negative controls)
- **SAN-01 (W8A)**: +6.80 kcal/mol weaker than WT. Trp8 is a known critical
  residue at the bottom of the SSTR2 binding pocket. Alanine substitution
  correctly destabilizes binding. Low stdev (2.60) indicates robust result.
- **SAN-02 (K9A)**: +3.08 kcal/mol weaker. Lys9 forms polar contacts with
  D122, Q126, and Y302 on SSTR2. Result directionally correct.

### Literature positive controls
- **LIT-02 (Octreotide-mapped)**: -2.37 kcal/mol improvement over WT.
  Consistent with Octreotide's known high SSTR2 affinity (IC50 ~0.4 nM).
  Stdev 6.44 indicates reasonable convergence.
- **LIT-03 (Lanreotide-mapped)**: +4.42 weaker than WT. This likely reflects
  limitations of the L-amino acid 14-mer approximation: Lanreotide contains
  D-amino acids and 2-Naphthylalanine that cannot be modeled with standard
  MutateResidue. Result should be interpreted cautiously.

### Novel candidates (agentic pipeline)
- **NOV-02 (AGCKNDFWKTFGSE)**: Effectively WT-equivalent (delta -0.41).
  Conservative mutations at non-core positions (N5D, F11G, T12S, S13E)
  maintained binding affinity. Notably lowest stdev (3.58) across all
  candidates, suggesting a stable binding pose.
- **NOV-01 (YSCKNFFWKTFTSN)**: Significantly weaker (+15.15). Mutations at
  positions 1 (A1Y) and 2 (G2S) plus C-terminal changes (S13N) disrupted
  binding. Only 8/10 trials converged, indicating structural instability.

## Methodology Notes

1. **Stochastic variance**: FlexPepDock refinement uses Monte Carlo sampling.
   Individual trial ddG values can vary by 10-20 kcal/mol. We run 10
   independent trials and report the median to reduce noise.
2. **Outlier filtering**: Trials producing ddG > 0 (catastrophic refinement
   failures) are excluded from statistics.
3. **Starting pose**: All candidates start from the same refined baseline PDB
   (WT SST14 FlexPepDock-refined complex) with MutateResidue applied.
   This ensures fair comparison by using identical backbone conformations.
4. **Limitations**: D-amino acids and non-standard residues (present in
   Octreotide and Lanreotide) cannot be modeled with standard PyRosetta
   MutateResidue. Literature controls use L-amino acid approximations mapped
   to a 14-mer scaffold.

## Experiment Metadata

- **Date**: 2026-02-26
- **System**: Intel i7-13700K (24 cores), 125 GB RAM, RTX 4090
- **PyRosetta**: Conda env `bio-tools`
- **Trials per candidate**: 10
- **Parallel workers**: 8
- **Raw data**: `validation_results.json`
