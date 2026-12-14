# Preparing test set from ECOD and SCOPe, and benchmarking homology detection tools

Related results: Figure 1

Notes for where to download dataset from public source, how to used the provided dataset and scripts to generate the results: [Benchmark_ECOD/Analysis_benchmark_ECOD.txt](Analysis_benchmark_ECOD.txt), [Benchmark_SCOPe/Analysis_benchmark_SCOPe.txt](Analysis_benchmark_SCOPe.txt)

## Test set domain list:
- [Benchmark_ECOD/df_ecod_inter_pairs.1.csv](df_ecod_inter_pairs.1.csv) - list of inter homolog domains in the test set from ECOD
- [Benchmark_ECOD/df_ecod_intra_pairs.1.csv](df_ecod_intra_pairs.1.csv) - list of intra homolog domains in the test set from ECOD
- [Benchmark_SCOPe/df_scope_inter_pairs.1.csv](df_scope_inter_pairs.1.csv) - list of inter homolog domains in the test set from SCOPe
- [Benchmark_SCOPe/df_scope_intra_pairs.1.csv](df_scope_intra_pairs.1.csv) - list of intra homolog domains in the test set from SCOPe

## Scripts:
- `parse_outfmt0.9.py` - parse result from US-align