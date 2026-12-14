# Preparing test set from ECOD and SCOPe, and benchmarking homology detection tools

Related results: Figure 1

Notes for where to download dataset from public source, how to used the provided dataset and scripts to generate the results: [Analysis_benchmark_ECOD.txt](Benchmark_ECOD/Analysis_benchmark_ECOD.txt), [Analysis_benchmark_SCOPe.txt](Benchmark_SCOPe/Analysis_benchmark_SCOPe.txt)

## Test set domain list:
- [df_ecod_inter_pairs.1.csv](Benchmark_ECOD/df_ecod_inter_pairs.1.csv) - list of inter homolog domains in the test set from ECOD
- [df_ecod_intra_pairs.1.csv](Benchmark_ECOD/df_ecod_intra_pairs.1.csv) - list of intra homolog domains in the test set from ECOD
- [df_scope_inter_pairs.2.csv](Benchmark_SCOPe/df_scope_inter_pairs.2.csv) - list of inter homolog domains in the test set from SCOPe
- [df_scope_intra_pairs.2.csv](Benchmark_SCOPe/df_scope_intra_pairs.2.csv) - list of intra homolog domains in the test set from SCOPe

## Scripts:
- `parse_outfmt0.9.py` - parse result from US-align