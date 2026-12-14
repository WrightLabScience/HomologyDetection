# Data and materials for the homology detection manuscript

Notes, scripts, and dataset used in the manuscript: 
"Protein structural comparisons uncover extensive domain reuse but constrained proliferation"

This study develops a homology detection method based on protein structure similarity. The results reveal that proteomes contain more redundancy than previously appreciated, and domain family sizes display consistent deviations from pure power-law distributions.



- Construct training data from CATH domain database
    - Folder: [Training](Training/)
    - Related results: Figure 1


- Construct test data from ECOD and SCOPe domain database
    - Folder: [Benchmark](Benchmark/)
    - Related results: Figure 1


- Detect homologous domains in proteomes
    - Folder: [Detect_homolog_TED](Detect_homolog_TED/)
    - Related results: Figures 2 & 3


- Lookup CATH domain annotation
    - Folder: [CATH_annotation](CATH_annotation/)
    - Related results: Figure 4


- Examples of high-scoring FPs and low-scoring FNs
    - Folder: [FPs_FNs](FPs_FNs/)
    - Related results: Figure S1 & S2