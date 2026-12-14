# Show examples of high-scoring false positives and low-scoring false negatives in the training set

Related results: Figure S1 & S2

Notes for where to download dataset from public source, how to used the provided dataset and scripts to generate the results: [Analysis_FPs_FNs.txt](Analysis_FPs_FNs.txt)

## Training set and prediction results:
- [out_inter_pairs_v3.txt](out_inter_pairs_v3.txt) - list of inter homolog domains in the training set from CATH
- [out_intra_pairs_v3.txt](out_intra_pairs_v3.txt) - list of intra homolog domains in the training set from CATH
- [all_pairs.tsv.gz](all_pairs.tsv.gz) - homology detection result of the training set from CATH


## Figures:
- [FigS1.high_score_FPs.v3.svg](FigS1.high_score_FPs.v3.svg) - Figure S1. Top ten highest scoring false positive predictions
- [FigS2.low_score_FNs.v3.svg](FigS2.low_score_FNs.v3.svg) - Figure S2. Top ten lowest scoring false negative predictions


## Scripts:
- `score_percentile.1.r` - calculate the score percentile from permuting the amino acid sequences