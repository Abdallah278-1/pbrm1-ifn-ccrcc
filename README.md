# PBRM1-mutant clear cell renal carcinoma shows a weaker tumour interferon response

A paired tumour–normal RNA-seq analysis of TCGA-KIRC, written in R.

## Question

Does the tumour change gene expression **differently** when *PBRM1* is mutated?

*PBRM1* is the second most frequently mutated gene in clear cell renal cell carcinoma (ccRCC). Instead of comparing mutant and wild-type tumours directly, this project compares each tumour with **its own normal kidney tissue**, and then asks whether that tumour-vs-normal change differs between *PBRM1*-mutant and wild-type patients (a paired interaction design).

## Data

| Data | Source |
|---|---|
| RNA-seq (STAR counts, TPM) | TCGA-KIRC, GDC, downloaded in R with `TCGAbiolinks` |
| Somatic mutations | TCGA-KIRC Masked Somatic Mutation (MAF), GDC |
| Survival endpoints | TCGA Pan-Cancer Clinical Data Resource (TCGA-CDR) |
| Gene sets | MSigDB Hallmark (`msigdbr`), GO Biological Process (`org.Hs.eg.db`) |

## Pipeline

### 1. Data loading and cleaning
- 60,660 genes × 614 samples (541 primary tumours, 72 normals, 1 additional new primary).
- Kept raw counts (`unstranded`), removed the new primary tumour.
- Removed duplicate aliquots: one sample per patient per tissue type (sorted by barcode for reproducibility) → 533 tumours.
- Removed PAR_Y duplicate genes and Ensembl version suffixes.

### 2. Paired cohort
- 72 patients with both tumour and normal tissue (144 samples).
- Design: `~ patient + condition` (normal = reference).

### 3. Quality control
- **Sample QC**, flagged within each condition by 3 MADs (`scuttle::isOutlier`): library size, detected genes (≥ 10 counts), top-20 gene share, mitochondrial share.
- Sample–sample correlation (VST, blind) and a group-discordance check (sample more correlated with the opposite condition).
- Rule: remove a patient (whole pair) if a sample failed ≥ 2 checks or was group-discordant → **6 patients removed, 66 pairs (132 samples) kept** (`tables/removed_samples.csv`).
- **Gene filter:** ≥ 10 counts in ≥ 66 samples (smallest group) → **20,157 genes** kept (`tables/gene_filter_summary.csv`).

### 4. Normalization
- DESeq2 median-of-ratios size factors; checked against library size and with raw vs normalized boxplots.
- *CA9* (a ccRCC marker) used as a label sanity check.
- VST (blind) for visualisation.

### 5. Exploratory analysis (PCA)
- PC1 (61% of variance) separated tumour from normal (condition adjusted R² = 0.95).
- PC1 genes: *CA9, NDUFA4L2, ANGPTL4, CD70* (tumour side) vs *UMOD, SLC12A1, AQP2, KCNJ1* (normal kidney side).
- Tissue source site and plate did not drive PC1; both are absorbed by the `patient` term in the paired design, so no batch term was added.

### 6. Differential expression

**A. Baseline: tumour vs normal** (`~ patient + condition`, padj < 0.05, `lfcThreshold = 1`)
- 2,000 genes up and 2,325 down in tumour.
- Top genes: *CA9, NDUFA4L2* up (HIF targets); *UMOD, AQP2, SLC12A1, KCNJ1* down (kidney function).
- This acts as a positive control for the pipeline.

**B. PBRM1 interaction (main question)**
- *PBRM1* status from the MAF: mutant = truncating (frameshift, nonsense, splice site). Missense-only and non-sequenced patients excluded.
- Label check: *PBRM1* mRNA is lower in mutant tumours (Wilcoxon p = 0.0046), consistent with nonsense-mediated decay.
- 61 pairs (33 wild-type, 28 mutant).
- Design (DESeq2 vignette, "individuals nested within groups"): `~ pbrm1 + pbrm1:patient.n + pbrm1:condition`, with all-zero columns removed from the model matrix.
- Contrast: tumour effect in mutant vs tumour effect in wild-type.
- **238 genes** with padj < 0.05 (75 higher, 163 lower in mutant). Top: *STK33* (tumour log2FC −1.5 in wild-type vs −5.7 in mutant), *TEX15, CHRDL1, PCDH10*.

### 7. Functional enrichment
- **Baseline (GSEA, Hallmark):** up in tumour — allograft rejection, interferon-γ/α response, inflammatory response, E2F/G2M, hypoxia, glycolysis, EMT; down — oxidative phosphorylation, fatty acid, bile acid and xenobiotic metabolism. ORA (GO BP, universe = tested genes) agreed: immune activation up, kidney development and ion transport down.
- **Interaction (GSEA, Hallmark):** 14 sets with padj < 0.05, 13 of them **lower in mutant**, mostly immune.
  - **Interferon-γ response:** NES −2.36, padj 3 × 10⁻¹²
  - **Interferon-α response:** NES −2.29, padj 4 × 10⁻⁸
  - Interferon signalling is induced in tumours of both groups, but less in *PBRM1*-mutant tumours — consistent with previous reports that *PBRM1* loss dampens interferon signalling.

### 8. Immune deconvolution
- quanTIseq and EPIC (`immunedeconv`) on TPM of the 61 paired tumours.
- No cell type differed significantly between mutant and wild-type after correction; a non-significant trend toward fewer CD8⁺ T cells in mutant tumours (quanTIseq only).
- Agreement between the two tools was low, so these estimates are treated with caution.

### 9. Survival
- All TCGA-KIRC patients with sequencing and TCGA-CDR endpoints: **354 patients** (135 mutant, 219 wild-type).
- **Overall survival:** no difference (log-rank p = 0.7); adjusted Cox HR 0.81 (95% CI 0.53–1.24).
- **Progression-free interval:** shorter in mutant patients (log-rank p = 0.039; HR 1.53, p = 0.04), but **not after adjustment** for age, stage, grade and *BAP1* (HR 1.27, 95% CI 0.83–1.97, p = 0.27).
- Stage and grade were the dominant independent predictors.

## Main findings

1. The pipeline reproduces known ccRCC biology (HIF activation, loss of kidney function, immune infiltration).
2. *PBRM1*-mutant tumours show a **weaker induction of interferon and immune programmes** relative to their own normal tissue.
3. Deconvolution did not show a clear difference in immune cell amounts, which suggests (but does not prove) that this is not simply due to fewer immune cells.
4. *PBRM1* mutation is **not an independent predictor** of overall survival or progression after clinical adjustment.

## Limitations

- Small paired cohort (61 pairs) for the interaction analysis.
- Deconvolution tools disagreed and are estimates, not measurements.
- No sex-based identity check of sample pairs.
- *PBRM1* lies on chromosome 3p, which is often lost in ccRCC; copy-number status was not modelled.
- Age showed a minor violation of the proportional hazards assumption in the overall-survival Cox model (*PBRM1* did not).
- No independent validation cohort yet (e.g. CPTAC ccRCC).

## Repository structure

```
├── scripts/      # R analysis script (pbrm1_analysis.R)
├── figures/      # all plots (qc_*, norm_*, pca_*, de_*, enrich_*, deconv_*, surv_*)
├── tables/       # result tables (CSV)
└── README.md
```

## Main R packages

TCGAbiolinks, SummarizedExperiment, DESeq2, apeglm, ashr, scuttle, ggplot2, ggrepel, pheatmap, fgsea, msigdbr, clusterProfiler, org.Hs.eg.db, immunedeconv, survival, survminer.

## References

- Love MI, Huber W, Anders S. DESeq2. *Genome Biology* 2014.
- Liu J et al. An integrated TCGA pan-cancer clinical data resource (TCGA-CDR). *Cell* 2018.
- Liao L et al. Multiple tumor suppressors regulate a HIF-dependent negative feedback loop via ISGF3 in human clear cell renal cancer. *eLife* 2018.
- The Cancer Genome Atlas Research Network. Comprehensive molecular characterization of clear cell renal cell carcinoma. *Nature* 2013.

## Data use

TCGA data are publicly available from the NCI Genomic Data Commons.
