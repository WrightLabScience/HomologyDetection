# Data and materials for the homology detection manuscript

Notes, scripts, and dataset used in the manuscript: 
"Protein structural comparisons uncover extensive domain reuse but constrained proliferation"

This study develops a homology detection method based on protein structure similarity. The results reveal that proteomes contain more redundancy than previously appreciated, and domain family sizes display consistent deviations from pure power-law distributions.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25190302.svg)](https://doi.org/10.5281/zenodo.25190302)


- Construct training data from CATH domain database
    - Folder: [Training](Training/)
    - Related results: Figure 1


- Train the model for homology detection
    - Note/Script: [FitGLM_v1.R](FitGLM_v1.R)
    - Related results: Figure 1 & S4, Table S1 & S2


- Examples of high-scoring FPs and low-scoring FNs
    - Folder: [FPs_FNs](FPs_FNs/)
    - Related results: Figure S1 & S2


- Construct test data from ECOD and SCOPe domain database
    - Folder: [Benchmark](Benchmark/)
    - Related results: Figure 1


- Detect homologous domains in proteomes
    - Folder: [Detect_homolog_TED](Detect_homolog_TED/)
    - Related results: Figures 2 & 3


- Analyze domain redundancy in TED proteomes
    - Note/Script: [AnalyzeMultiple_v16.R](AnalyzeMultiple_v16.R)
    - Input files: 
        - [cath-b-newest-names.txt](cath-b-newest-names.txt): CATH group ID to functional annotation
        - [phyliptree.phy](phyliptree.phy): taxa tree from NCBI
        - [proteomes_v3.txt](proteomes_v3.txt): list of proteomes from TED used in this analysis
    - Result plots:
        - [TaxaPlots](TaxaPlots/): Distributions of homologs in multiple proteomes
    - Related results: Figures 2, 3, 4, S3