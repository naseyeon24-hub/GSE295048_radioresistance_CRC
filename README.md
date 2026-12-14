# Transcriptomic reanalysis of acquired radioresistance in colorectal cancer cells (GSE295048)

Reproducible reanalysis of public bulk RNA-seq data comparing two human colorectal cancer cell lines
(HCT116, SW480) with their radioresistant derivatives (HCT116R, SW480R), three biological replicates each.

> **Data:** NCBI GEO [GSE295048](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE295048) (PMID 42958367).
> Only author-processed FPKM values are public; this analysis starts from that matrix.

## Key findings

| | HCT116R vs HCT116 | SW480R vs SW480 |
|---|---|---|
| DEGs (FDR < 0.05, \|log2FC\| ≥ 1) | 609 (222 up / 387 down) | 712 (639 up / 73 down) |
| Top up-regulated Hallmarks | E2F targets, G2/M checkpoint, MYC targets, DNA repair, UPR | TNFα/NF-κB, hypoxia, EMT, KRAS, inflammatory response |
| Top down-regulated Hallmarks | TNFα/NF-κB, hypoxia, EMT, glycolysis | E2F targets, G2/M checkpoint, MYC targets, DNA repair |

- The two resistant lines follow **largely opposite programs**: genome-wide log2FC correlation r = −0.12,
  Hallmark NES correlation r = −0.73 — a *proliferative / DNA-repair* state (HCT116R) versus an
  *inflammatory / mesenchymal / hypoxic, low-proliferation* state (SW480R).
- **22 consensus DEGs** change in the same direction in both lines, including up-regulated
  *IL32, IFITM1, LCN2, CA9, PLAU, SMAD3, EMP1, PTGES, CASP4* and down-regulated *TP53I3, NGFR, FAIM, DCBLD2*
  ([Table 1](results/tables/Table_1_consensus_DEGs.csv)).
- Data-quality note: Y-chromosome genes (*RPS4Y1, DDX3Y*) are lost in all HCT116R replicates.

<p align="center">
<img src="results/figures/Fig2C_logFC_concordance.png" width="45%">
<img src="results/figures/Fig2D_consensus_heatmap.png" width="40%">
</p>

## Repository layout

```
scripts/
  00_download.sh                 download FPKM matrix + series matrix from GEO
  01_preprocess.R                clean matrix, filter, log2 transform, PCA / correlation QC
  02_differential_expression.R   limma-trend DE, consensus DEGs, volcano / concordance / heatmap
  03_pathway_gsea.R              fgsea on Hallmark + Reactome
  utils.R                        palettes, thresholds, figure helpers
  run_all.sh                     run the whole pipeline
results/
  figures/                       Fig1–3, FigS1 (PDF + 300-dpi PNG)
  tables/                        Table 1, Tables S1–S4, DEG summary, key numbers
manuscript/
  methods_journal.md, Methods_GSE295048.docx   journal-format Methods with references
  methods.md  results.md  figure_legends.md   manuscript-ready English text
env/sessionInfo.txt              R and package versions
```

## Reproduce

Requirements: R ≥ 4.3 with `limma`, `fgsea`, `msigdbr`, `data.table`, `ggplot2`, `ggrepel`, `pheatmap`; `curl`.

```r
install.packages(c("BiocManager", "data.table", "ggplot2", "ggrepel", "pheatmap", "msigdbr"))
BiocManager::install(c("limma", "fgsea"))
```

```bash
bash scripts/run_all.sh
```

Runtime is about 2 minutes on a standard workstation.

## Methods summary
Malformed rows in the deposited matrix (n = 20) were removed; genes with FPKM ≥ 1 in all replicates of at least one
group were retained (13,123 genes). log2(FPKM + 1) values were analysed with limma-trend (robust eBayes) using a
four-group cell-means model; DEGs were defined as FDR < 0.05 and |log2FC| ≥ 1. Pre-ranked GSEA used fgsea with
moderated t-statistics against MSigDB Hallmark and Reactome. Full journal-format text: [manuscript/methods_journal.md](manuscript/methods_journal.md) ([Word](manuscript/Methods_GSE295048.docx)).

## Limitations
- Raw counts are not deposited; FPKM-based limma-trend is used instead of count-based models (DESeq2/edgeR).
  Re-quantification from SRA FASTQ files (SRX28458631–SRX28458642) would allow a count-based analysis.
- Two cell-line models, no in vivo or patient validation; findings are hypothesis-generating.

## Citation
If you use this analysis, please cite the original data (GEO GSE295048, PMID 42958367) and this repository
(see [CITATION.cff](CITATION.cff)).

## License
Code: MIT. Results derived from public GEO data.
