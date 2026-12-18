GENE ANALYSIS

See ../README.md for the paper's figure numbers, input commands and upload guidance.
The local scripts retain their G1 to G7 source numbering. In the merged article,
G3 and G5 are Figures 1 and 2. G1, G2, G4, G7 and G6 are Supplementary Figures
S1, S2, S3, S4 and S5, respectively. Use assemble_figures.py at the level above
to generate the submission set in the correct order.

Public sperm protein evidence is derived exclusively from PXD037531. The NCBI
matrix for GSE40181 contains one mRNA library, GSM987942. Gene-level public
observations were exported from processed measurements. Repeated symbol records
are resolved by highest testis median and then Ensembl identifier.

The inputs include 283 reproductive reference genes, GENCODE v49 genomic
features on GRCh38 primary chromosomes, frozen tractability and protein
annotations, the two higher-review-status ClinVar lists, 2025 Enrichr GO
libraries, tissue medians for the seven examples and the relevant STRING
protein information and associations before applying the score cut-off.
The supplied result files give the 8,171-gene master, all 20,100 GO tests,
the 168 primary chromosome tests, sensitivity results, 50 genomic results
and all ten distributions of 10,000 matched random draws. The gene matrix
used by the merged comparison is in ../Comparison/inputs.

The six workbooks are provided in the supplementary material. The packaged
versions of old Excel and slide authoring utilities may require specialised
JavaScript dependencies. The main analytic scripts and all PDF plotting
scripts are Python. No spreadsheet or slide authoring library is needed
to recreate the study measurements or publication PDFs.
