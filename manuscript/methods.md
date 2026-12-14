# Materials and Methods

## Data source
Processed RNA-sequencing data were obtained from the NCBI Gene Expression Omnibus (GEO) under accession
[GSE295048](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE295048) (PMID 42958367). The dataset comprises
the human colorectal cancer cell lines HCT116 and SW480 and their radioresistant derivatives (HCT116R and SW480R),
profiled in biological triplicate (n = 12 libraries; GSM8941119–GSM8941130). According to the depositors, total
RNA was extracted from untreated cells in logarithmic growth phase, poly(A)+ libraries were prepared, and paired-end
sequencing was performed on an Illumina platform (GPL24676). The author-supplied gene-level FPKM matrix
(`GSE295048_all_samples_FPKM.csv.gz`) and the series matrix were used as input.

## Pre-processing and quality control
Twenty rows of the deposited FPKM matrix in which free-text gene annotations had been written into the expression
columns were removed, leaving 17,704 annotated genes. Duplicated gene symbols were collapsed by retaining the entry
with the highest mean FPKM. Genes were considered expressed if FPKM ≥ 1 in all three replicates of at least one
experimental group, yielding 13,123 genes. Expression values were transformed as log2(FPKM + 1). Global structure was
assessed by principal component analysis (PCA) of the 2,000 most variable genes and by Pearson correlation between samples.

## Differential expression analysis
Differential expression was assessed with limma (v3.58.1) using a cell-means model with four groups
(HCT116 parental, HCT116R, SW480 parental, SW480R). Because raw read counts were not deposited, the limma-trend
approach was applied to log2(FPKM + 1) values with robust empirical Bayes moderation (`eBayes(trend = TRUE, robust = TRUE)`).
Contrasts were defined for resistant versus parental cells within each line, for the average of the two
within-line effects ("shared"), and for the difference between the two within-line effects ("interaction").
P values were adjusted with the Benjamini–Hochberg procedure. Genes with FDR < 0.05 and |log2 fold change| ≥ 1 were
called differentially expressed genes (DEGs). Consensus DEGs were defined as genes meeting these criteria in both
cell lines with the same direction of change.

## Gene set enrichment analysis
Pre-ranked gene set enrichment analysis was performed with fgsea (v1.28.0) using the moderated t-statistic of each
contrast as the ranking metric. Gene sets were the MSigDB Hallmark collection and the Reactome subset of the curated
canonical pathways (C2:CP:REACTOME), retrieved with msigdbr (v26.2.0). Gene sets of 15–500 genes were tested and
the multilevel algorithm was used with `eps = 0`; a random seed of 42 was set. Pathways with FDR < 0.05 were
considered significant.

## Software and reproducibility
All analyses were performed in R 4.3.3 with data.table, ggplot2, ggrepel and pheatmap. The complete pipeline,
including download of the public input files, is available at https://github.com/naseyeon24-hub/GSE295048_radioresistance_CRC and can be re-run with
`bash scripts/run_all.sh`. Package versions are recorded in `env/sessionInfo.txt`.
