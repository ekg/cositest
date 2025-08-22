# CosiGT: Diploid Genotyping Evaluation on HLA-F Pangenome Graphs

## Overview

This repository contains a comprehensive evaluation of the CosiGT (Cosine Genotyping) algorithm for diploid genotyping on HLA-F pangenome graphs. We systematically evaluate the impact of k-mer size on genotyping accuracy using hold-two-out validation.

## Key Findings

- **Optimal k-mer size**: k=51-101 for HLA-F genotyping
- **Best performance**: k=101 with 100% accuracy and mean QV=36.4
- **Sequence identity**: >99.9% when correctly genotyped
- **Method**: Hold-two-out validation successfully simulates realistic diploid genotyping

## Repository Structure

```
.
├── README.md                       # This file
├── CLAUDE.md                       # Detailed methodology documentation
├── RESULTS_SUMMARY.md             # Summary of findings
├── cosigt_evaluation_report.pdf   # Complete report with visualizations
├── cosigt_evaluation_report.tex   # LaTeX source for report
│
├── Scripts/
│   ├── hold_two_out.sh           # Diploid hold-two-out evaluation
│   ├── evaluate_diploid.sh       # Main evaluation pipeline
│   ├── calculate_real_qv.sh      # QV calculation with allwave
│   ├── compute_real_qv.py        # Python QV computation
│   └── visualize_results.R       # R visualization scripts
│
├── Data/
│   ├── hla-f.fa.gz               # Input HLA-F sequences
│   ├── hla-f.paf                 # Pairwise alignments
│   └── hla-f.k*.gfa             # Pangenome graphs (k=0,25,51,101,179,311)
│
├── Results/
│   ├── results_real/             # Evaluation results with real QV scores
│   └── plots_real/               # Visualization plots
│
└── src/
    ├── main.rs                   # Rust implementation
    └── cosine.rs                 # Cosine distance calculations
```

## Quick Start

### Prerequisites

```bash
# Required tools
- allwave      # Pairwise alignment
- seqwish      # Graph construction
- odgi         # Graph manipulation
- wgsim        # Read simulation
- gafpack      # Coverage vectors
- R + ggplot2  # Visualization
```

### Running the Evaluation

```bash
# 1. Generate pangenome graphs
for k in 0 25 51 101 179 311; do
    seqwish -s hla-f.fa.gz -g hla-f.k$k.gfa -t 8 -p hla-f.paf -k $k -P
    odgi sort -i hla-f.k$k.gfa -p Ygs -o - | odgi view -i - -g > hla-f.k$k.sorted.gfa
done

# 2. Run diploid evaluation
./evaluate_diploid.sh

# 3. Calculate real QV scores
python3 compute_real_qv.py

# 4. Generate visualizations
Rscript visualize_results.R

# 5. Compile report
lualatex cosigt_evaluation_report.tex
```

## Methods

### Hold-Two-Out Validation

1. Remove two haplotypes from the pangenome graph
2. Simulate reads from the held-out diploid genotype (30x coverage)
3. Map reads to the reduced graph
4. Compute coverage vectors with gafpack
5. Predict genotype using cosine distance
6. Evaluate accuracy with allwave pairwise alignments

### QV Score Calculation

QV scores represent sequence identity between predicted and true genotypes:
- QV = -10 × log₁₀(1 - identity)
- QV 30 = 99.9% identity
- QV 40 = 99.99% identity

## Results Summary

| k-value | Accuracy | Mean QV | Identity | Status |
|---------|----------|---------|----------|---------|
| 0       | 20%      | 19.1    | 97.4%    | Poor    |
| 25      | 70%      | 28.8    | 99.7%    | Fair    |
| **51**  | **100%** | **34.1** | **99.96%** | **Optimal** |
| **101** | **100%** | **36.4** | **99.97%** | **Optimal** |
| 179     | 90%      | 33.7    | 99.8%    | Good    |
| 311     | 100%     | 31.5    | 99.9%    | Overfit |

## Visualizations

See `cosigt_evaluation_report.pdf` for complete visualizations including:
- PAF dotplots showing sequence similarity
- Graph visualizations for each k-mer size
- QV score distributions
- Accuracy comparisons
- Identity distributions
- Performance metrics

## Citation

If you use this evaluation pipeline or the CosiGT algorithm, please cite:

```
CosiGT: Diploid Genotyping Evaluation on HLA-F Pangenome Graphs
[Year] [Journal/Preprint]
```

## License

MIT License - See LICENSE file for details

## Contact

For questions or issues, please open a GitHub issue or contact the maintainers.

## Acknowledgments

This work uses tools from the pangenome community:
- allwave (Erik Garrison)
- seqwish (Erik Garrison)
- odgi (Andrea Guarracino et al.)
- gafpack (Hannes Hettling)