# Detect homology between TED domain pairs in proteomes.

Related results: Figure 2 & 3

Notes for where to download dataset from public source, how to used the provided dataset and scripts to generate the results: [Analysis_detect_homolog_TED.txt](Analysis_detect_homolog_TED.txt)

## data:
- [extract_TED_table.zip](extract_TED_table.zip) - list of TED domains and CATH annotation

## Scripts:
- `GetDomains.4.r` - download TED domains
- `parse_outfmt0.8.py` - parse USalign result
- `pelican_USalign_GLM.1.sh` - copy domain files on OSG using pelican, run USalign, and parse result
- `USalign.cpp` - modified USalign tool to output secondary structure information