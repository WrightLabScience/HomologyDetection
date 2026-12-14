# Generate training data for homology detection.

Related results: Figure 1

Notes for where to download dataset from public source, how to used the provided dataset and scripts to generate the results: [Analysis_training.txt](Analysis_training.txt)

## data:
- [inter_pairs_v3.csv](inter_pairs_v3.csv) - list of inter-homolog CATH domain pairs
- [intra_pairs_v3.csv](intra_pairs_v3.csv) - list of intra-homolog CATH domain pairs
- [out_inter_pairs_v3.txt](out_inter_pairs_v3.txt) - inter-homolog domain pairs with features parsed from USalign result
- [out_intra_pairs_v3.txt](out_intra_pairs_v3.txt) - intra-homolog domain pairs with features parsed from USalign result

## Scripts:
- `parse_outfmt0.5.py` - parse features from USalign result 
- `USalign.cpp` - modified USalign tool to output secondary structure information