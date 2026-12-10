# rnaseq-differential-expression

A bulk RNA-seq differential expression pipeline: QC/trim -> splice-aware
alignment (HISAT2) -> gene-level quantification (featureCounts) -> DESeq2
differential expression (median-of-ratios normalization, dispersion
shrinkage, apeglm LFC shrinkage) -> GO/KEGG over-representation enrichment
(clusterProfiler).

Designed around a minimum of 3 biological replicates per condition — see
"Key engineering decisions" for why that number isn't arbitrary.

## Repository structure

```
rnaseq-differential-expression/
├── README.md
├── LICENSE
├── environment.yml
├── .gitignore
├── run_pipeline.sh
├── config/
│   ├── params.sh
│   └── samplesheet.csv
├── scripts/
│   ├── 01_qc_and_trim.sh
│   ├── 02_build_index.sh
│   ├── 03_align_hisat2.sh
│   └── 04_count_featurecounts.sh
├── R/
│   ├── deseq2_analysis.R
│   └── enrichment_go_kegg.R
└── .github/workflows/ci.yml
```

## Workflow

```
 raw FASTQ (per sample, from config/samplesheet.csv)
       |
       v
 [01] FastQC + fastp ------------------------> results/*.fastp.{json,html}
       |
       v
 [02] HISAT2 index build (one-time, splice-site/exon aware from GTF)
       |
       v
 [03] HISAT2 alignment (splice-aware) | samtools sort --> work/*.sorted.bam
       |
       v
 [04] featureCounts (gene x sample raw count matrix) --> results/counts.txt
       |
       v
 DESeq2: median-of-ratios normalization
         -> dispersion estimation + shrinkage
         -> Wald test -> apeglm LFC shrinkage
         -> PCA / MA plot / volcano plot --------------> results/deseq2/
       |
       v
 clusterProfiler: GO (BP) + KEGG ORA on significant genes --> results/enrichment/
```

## Dataset

Any paired-end bulk RNA-seq dataset with >= 3 biological replicates per
condition. `config/samplesheet.csv` is a template (treatment vs control, 3
reps each) — point `fastq_r1`/`fastq_r2` at your own files, or a small public
dataset (e.g. an SRA BioProject with a 3-vs-3 design restricted to one
chromosome for a fast first run). Reference FASTA/GTF URLs in
`config/params.sh` are marked `# VERIFY URL/ACCESSION BEFORE RUNNING`.

## Installation

```bash
git clone https://github.com/vansh3002/rnaseq-differential-expression.git
cd rnaseq-differential-expression
conda env create -f environment.yml
conda activate rnaseq-de
```

## Quickstart

```bash
bash run_pipeline.sh
```

Or step by step: `bash scripts/01_qc_and_trim.sh`, `bash scripts/02_build_index.sh`
(once), `bash scripts/03_align_hisat2.sh`, `bash scripts/04_count_featurecounts.sh`,
then `Rscript R/deseq2_analysis.R` and `Rscript R/enrichment_go_kegg.R`.

## Expected outputs & results

| Output | What to check | Sanity range | My run |
|---|---|---|---|
| HISAT2 alignment rate | overall + unique alignment % | > 90% for a clean library on the matching reference | `[TBD - paste measured value from my run]` |
| featureCounts assignment rate | % reads assigned to a gene feature | > 70% typical for exon-level counting | `[TBD - paste measured value from my run]` |
| PCA (`pca.png`) | does PC1 separate by condition, not by batch/lane? | — | `[TBD - describe what you actually see]` |
| Genes tested / significant | padj < 0.05 & \|log2FC\| > 1 | highly assay-dependent — no universal "right" number | `[TBD - paste measured value from my run]` |
| GO/KEGG enrichment | do enriched terms make biological sense for your treatment? | — | `[TBD - paste measured value from my run]` |

## Key engineering decisions & trade-offs

- **>= 3 biological replicates per condition, non-negotiable.** DESeq2's
  dispersion estimation borrows statistical strength across replicates
  within a condition; with 2 replicates the per-gene dispersion estimates
  are too noisy to trust, and with 1 there is no within-condition variance
  to estimate from at all.
- **HISAT2, not STAR.** STAR's genome index typically needs ~30GB+ RAM for a
  human genome; HISAT2's FM-index-based approach needs a few GB. For a
  fresher-scale/single-machine setup this is the deciding factor, not raw
  speed — STAR is faster per-read once its index is loaded.
- **Raw integer counts into DESeq2, not pre-normalized TPM/FPKM.** DESeq2's
  negative-binomial model and its own median-of-ratios size-factor
  normalization are fit from the raw count distribution; feeding it
  already-normalized values double-corrects and breaks the model's
  assumptions.
- **apeglm LFC shrinkage, applied after the Wald test, not before.** It
  shrinks the log-fold-change estimate (useful for ranking and the volcano
  plot) without altering the p-value itself — shrinking first would corrupt
  the hypothesis test.
- **PCA generated and meant to be looked at before reading the DE gene
  list.** A PC1 that separates samples by sequencing batch instead of by
  condition is a sign the "significant genes" list downstream is actually
  picking up a confound, not the biology being tested.
- **ORA (`enrichGO`/`enrichKEGG`), not GSEA.** The input here is a
  thresholded significant-gene list; ORA is the method built for that input
  shape. GSEA would be the right choice only if ranking the whole tested
  gene list by statistic without a hard significance cutoff.

## Known limitations

- `R/*.R` are complete and syntactically valid but have **not been executed**
  in this environment — no R/Bioconductor install was available locally when
  this repo was built, and Bioconductor packages (DESeq2, apeglm,
  clusterProfiler, org.Hs.eg.db) are too heavy to realistically CI-build on
  every push, so CI only parse-checks the R syntax (see `.github/workflows/ci.yml`),
  not a real run. Run it yourself and paste real numbers into the table above
  before using any of them in an interview or on a CV.
- No batch-correction step (e.g. `limma::removeBatchEffect`) if PCA reveals a
  real batch confound — the pipeline tells you to look, not what to do about
  what you see.
- Single hard-coded contrast (treatment vs control); a 3+ condition design
  needs the `results(dds, contrast=...)` call generalized.

## Pre-push checklist

- [ ] `conda env create -f environment.yml && conda activate rnaseq-de` succeeds
- [ ] `shellcheck scripts/*.sh run_pipeline.sh config/params.sh` is clean
- [ ] `run_pipeline.sh` completes end to end on your own data
- [ ] Replace every `[TBD - paste measured value from my run]` with real numbers
- [ ] Replace `vansh3002` here and `[ YOUR FULL NAME ]` in `LICENSE`

## Push to GitHub

```bash
cd rnaseq-differential-expression
git init
git add .
git commit -m "Initial commit: bulk RNA-seq differential expression pipeline"
git branch -M main
git remote add origin https://github.com/vansh3002/rnaseq-differential-expression.git
git push -u origin main
```
