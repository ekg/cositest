# CosiGT Hold-One-Out Genotyping Evaluation

## Project Goal
Evaluate which graph construction (k-mer values: 0, 25, 51, 101, 179, 311) works best with the CosiGT algorithm for genotyping by comparing path coverage vector pairs to read alignment coverage vectors.

## Method Overview
1. **Hold-two-out validation**: Remove TWO haplotypes from the graph to simulate a diploid individual
2. **Read simulation**: Generate reads from both held-out haplotypes (50/50 mixture for heterozygous, all from one for homozygous)
3. **Mapping**: Align reads to sequences using BWA or Minimap2
4. **Graph injection**: Inject alignments into graph using gfainject
5. **Vector generation**: Create coverage vectors with gafpack
6. **Genotyping**: Compare vectors using cosine distance to find best diploid genotype pair
7. **Accuracy**: Measure QV based on correct genotype calls (both alleles correct = QV40, one correct = QV20, none = QV10)

## Graph Files
- `hla-f.k0.gfa` - k=0 (no kmer matching)
- `hla-f.k25.gfa` - k=25
- `hla-f.k51.gfa` - k=51
- `hla-f.k101.gfa` - k=101
- `hla-f.k179.gfa` - k=179
- `hla-f.k311.gfa` - k=311

## Pipeline Components

### 1. Graph Manipulation (odgi)
- Extract path names from graph
- Remove TWO paths for diploid hold-out
- Use grep to filter out path lines, then odgi prune to remove 0-coverage nodes
- Sort with odgi sort -p Ygs
- Extract sequences for simulation

### 2. Read Simulation
- Extract held-out genome sequences
- Simulate reads with controlled coverage and error rates
- Tools: wgsim, art_illumina, or custom simulator

### 3. Read Mapping
- Map simulated reads to graph sequences
- Tools: BWA-MEM or Minimap2
- Output: SAM/BAM format

### 4. Graph Injection (gfainject)
- Convert alignments to GAF format
- Inject into pangenome graph
- Preserve alignment coordinates

### 5. Coverage Vectors (gafpack)
- Generate coverage vectors for:
  - Simulated read alignments
  - Reference path coverages
- Output: Vector representation for comparison

### 6. Genotyping (Cosine Distance)
- Calculate cosine similarity between:
  - Read coverage vectors
  - Path coverage vectors
- Select best matching genotype

### 7. Accuracy Measurement
- Pairwise alignment of predicted vs true genotype
- Calculate QV score: -10 * log10(error_rate)
- Report per-graph and per-sample metrics

## Dependencies
- odgi: Graph manipulation
- gfainject: Alignment injection
- gafpack: Coverage vector generation
- bwa/minimap2: Read alignment
- wgsim/art: Read simulation
- Rust: Main evaluation framework

## Output Format
Results will be stored as:
```
results/
├── k0/
│   ├── sample_1/
│   │   ├── reads.fq
│   │   ├── alignments.gaf
│   │   ├── vectors.json
│   │   └── genotype.txt
│   └── metrics.csv
├── k25/
...
```

## Metrics
- Genotyping accuracy (%)
- QV score per sample
- Cosine distance distributions
- Runtime performance
- Memory usage