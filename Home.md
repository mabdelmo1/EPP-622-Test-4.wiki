# EPP 622 Test 4 – Option 1: RNA-Seq

## Overview

For Test 4, I completed an RNA-seq differential-expression workflow using the *Arabidopsis thaliana* cold-stress dataset provided for Module 4.

The workflow included:

- Raw-read quality assessment with FastQC and MultiQC
- Alignment to the TAIR10 reference genome with STAR
- BAM statistics with samtools and MultiQC
- Gene-level counting with featureCounts
- Differential-expression analysis with DESeq2
- Addition of Arabidopsis gene symbols and gene names to the DESeq2 results
- PCA, MA, and volcano plots
- GO Biological Process enrichment as the "one step past" analysis

The differential-expression comparison was:

**3 h cold stress vs 0 h control**

Therefore:

- Positive log2 fold change = higher expression after 3 h cold stress
- Negative log2 fold change = lower expression after 3 h cold stress

---

## 1. Project Setup

Main project directory:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq
```

Project structure:

```text
test4_rnaseq/
├── 01_fastqc
├── 02_star
├── 03_featureCounts
├── 04_deseq2
└── 05_enrichment
```

The GO analysis was ultimately performed from `04_deseq2` so that the DESeq2 results could be used directly.

---

## 2. Software

I used the conda environment `rnaseq` for the command-line RNA-seq tools.

The environment was activated with:

```bash
conda activate rnaseq
```

Software versions used:

| Software | Version |
|---|---:|
| FastQC | 0.13.0 |
| MultiQC | 1.35 |
| STAR | 2.7.10b |
| samtools | 1.25 |
| featureCounts | 2.1.1 |
| R | 4.6.0 |
| clusterProfiler | 4.20.0 |
| enrichplot | 1.32.0 |

R packages used included:

- DESeq2
- ggplot2
- pheatmap
- EnhancedVolcano
- ggrepel
- AnnotationDbi
- org.At.tair.db
- clusterProfiler
- enrichplot

The shared Module 4 R library was added using:

```r
.libPaths(c(
  "/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R",
  .libPaths()
))
```

To run the saved R analysis script from the ISAAC command line, I loaded the R 4.6.0 module:

```bash
module load R/4.6.0-apptainer
```

The complete analysis script can be run with:

```bash
Rscript \
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/deseq2_go_analysis.R
```

The final saved R script was syntax-checked and successfully run from beginning to end.

---

## 3. Input Data and Sample Metadata

Raw reads were provided in:

```text
/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/
```

The six samples used for this analysis were:

| Sample ID | Condition | Time | SRA accession |
|---|---|---:|---|
| Col_0h_rep1 | Control | 0 h | SRR18313928 |
| Col_0h_rep2 | Control | 0 h | SRR18313927 |
| Col_0h_rep3 | Control | 0 h | SRR18313918 |
| Col_3h_rep1 | Cold stress | 3 h | SRR18313902 |
| Col_3h_rep2 | Cold stress | 3 h | SRR18313922 |
| Col_3h_rep3 | Cold stress | 3 h | SRR18313921 |

The original metadata file was:

```text
/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/metadata.txt
```

I also used:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/sample_metadata.csv
```

Contents:

```csv
sample_id,time,condition,replicate,sra_accession
Col_0h_rep1,0h,normal,rep1,SRR18313928
Col_0h_rep2,0h,normal,rep2,SRR18313927
Col_0h_rep3,0h,normal,rep3,SRR18313918
Col_3h_rep1,3h,cold,rep1,SRR18313902
Col_3h_rep2,3h,cold,rep2,SRR18313922
Col_3h_rep3,3h,cold,rep3,SRR18313921
```

---

## 4. Reference Genome and Annotation

Reference genome:

```text
/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/GCA_000001735.2_TAIR10.1_genomic.fna
```

Annotation:

```text
/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff
```

The dataset consists of 150-bp paired-end reads.

---

## 5. Raw Read Quality Assessment

The course update indicated that trimming was not required for this dataset, so the raw reads were used directly.

Working directory:

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/01_fastqc
```

FastQC/MultiQC SLURM script:

```bash
#!/bin/bash
#SBATCH --job-name=test4_fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mabdelmo@vols.utk.edu
#SBATCH -o fastqc_%j.out
#SBATCH -e fastqc_%j.err

eval "$(conda shell.bash hook)"
conda activate rnaseq

mkdir -p fastqc_output

fastqc \
  --outdir fastqc_output \
  -t 4 \
  /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*.fastq.gz

multiqc \
  fastqc_output \
  -o .
```

I confirmed that all 12 FASTQ files generated FastQC reports:

```bash
find fastqc_output -name "*_fastqc.html" | wc -l
```

Output:

```text
12
```

### Raw-Read MultiQC Report

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/01_fastqc/multiqc_report.html
```

### QC Interpretation

All samples passed important sequence-quality checks including:

- Per-base sequence quality
- Per-sequence quality
- Per-sequence GC content
- Per-base N content
- Overrepresented sequences
- Adapter content

FastQC reported some warnings or failures for:

- Per-base sequence content
- Sequence-length distribution
- Sequence-duplication levels

These did not indicate that trimming was necessary. Sequence quality was high, adapter content passed, and the course instructions stated that trimming was unnecessary for this dataset.

Therefore, I continued using the raw reads.

---

## 6. STAR Genome Index

Working directory:

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star
```

STAR index SLURM script:

```bash
#!/bin/bash
#SBATCH --job-name=test4_star_index
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mabdelmo@vols.utk.edu
#SBATCH -o star_index_%j.out
#SBATCH -e star_index_%j.err

eval "$(conda shell.bash hook)"
conda activate rnaseq

mkdir -p Star_index

STAR \
  --runMode genomeGenerate \
  --genomeDir ./Star_index \
  --genomeFastaFiles /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/GCA_000001735.2_TAIR10.1_genomic.fna \
  --runThreadN 8 \
  --genomeSAindexNbases 12 \
  --sjdbGTFfile /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff \
  --sjdbGTFtagExonParentTranscript Parent \
  --sjdbGTFtagExonParentGene gene \
  --sjdbGTFtagExonParentGeneName locus_tag \
  --sjdbOverhang 149
```

`--sjdbOverhang 149` was used because the reads are 150 bp long.

The STAR index was stored in:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Star_index
```

---

## 7. STAR Mapping and samtools Statistics

All six paired-end samples were aligned using STAR.

```bash
#!/bin/bash
#SBATCH --job-name=test4_star_map
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mem=64G
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mabdelmo@vols.utk.edu
#SBATCH -o star_mapping_%j.out
#SBATCH -e star_mapping_%j.err

eval "$(conda shell.bash hook)"
conda activate rnaseq

RAW=/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw
INDEX=/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Star_index

for R1 in ${RAW}/*_1.fastq.gz
do
    R2="${R1/_1.fastq.gz/_2.fastq.gz}"

    SAMPLE="${R1##*/}"
    SAMPLE="${SAMPLE%_1.fastq.gz}"

    echo "Mapping sample: ${SAMPLE}"

    STAR \
      --genomeDir ${INDEX} \
      --readFilesIn ${R1} ${R2} \
      --readFilesCommand zcat \
      --outFileNamePrefix ${SAMPLE}. \
      --outSAMtype BAM SortedByCoordinate \
      --runThreadN 8 \
      --outTmpDir ./tmp_${SAMPLE}

    BAM=${SAMPLE}.Aligned.sortedByCoord.out.bam

    samtools index -@ 8 ${BAM}

    samtools stats \
      -@ 8 \
      ${BAM} \
      > ${SAMPLE}.samtools.stats.txt
done

multiqc . \
  -o ./mapping_multiqc \
  -n mapping_multiqc_report.html
```

BAM integrity was checked using:

```bash
for BAM in *.Aligned.sortedByCoord.out.bam
do
    samtools quickcheck -v "$BAM"
done
```

No output was returned, meaning no obvious BAM-format problems were detected.

---

## 8. BAM Output Files

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep1.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep2.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep3.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep1.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep2.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep3.Aligned.sortedByCoord.out.bam
```

BAM index files (`.bam.bai`) were also generated.

---

## 9. samtools Statistics and Mapping MultiQC

`samtools stats` was generated for every BAM.

Full paths:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep1.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep2.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep3.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep1.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep2.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep3.samtools.stats.txt
```

These statistics were combined with the mapping outputs using MultiQC.

Mapping MultiQC report:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/mapping_multiqc/mapping_multiqc_report.html
```

For the unique, multimapped, and unmapped fractions requested in the reflection, I used the STAR `Log.final.out` statistics.

---

## 10. STAR Mapping Summary

| Sample | Input reads | Uniquely mapped reads | Unique % | Multiple loci % | Unmapped: too short |
|---|---:|---:|---:|---:|---:|
| Col_0h_rep1 | 25,963,950 | 25,283,688 | 97.38% | 1.09% | 1.53% |
| Col_0h_rep2 | 26,387,873 | 25,683,053 | 97.33% | 1.08% | 1.59% |
| Col_0h_rep3 | 24,861,325 | 24,190,692 | 97.30% | 1.10% | 1.60% |
| Col_3h_rep1 | 26,889,089 | 26,177,791 | 97.35% | 1.07% | 1.57% |
| Col_3h_rep2 | 28,472,222 | 27,763,006 | 97.51% | 1.01% | 1.48% |
| Col_3h_rep3 | 25,054,679 | 24,374,512 | 97.29% | 1.15% | 1.56% |

The average unique-mapping rate was approximately **97.36%**.

Only approximately **1.01–1.15%** mapped to multiple loci.

Approximately **1.48–1.60%** were reported as unmapped because they were too short.

Reads reported as unmapped because of excessive mismatches were approximately **0%**.

The mapping statistics were highly consistent among all six samples, and I did not identify an obvious mapping QC problem.

---

## 11. Gene-Level Counting with featureCounts

Working directory:

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/03_featureCounts
```

featureCounts SLURM script:

```bash
#!/bin/bash
#SBATCH --job-name=test4_featurecounts
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mabdelmo@vols.utk.edu
#SBATCH -o featurecounts_%j.out
#SBATCH -e featurecounts_%j.err

eval "$(conda shell.bash hook)"
conda activate rnaseq

BAMDIR=/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star
GFF=/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff

featureCounts \
  -p \
  -s 2 \
  -T 8 \
  -t gene \
  -g ID \
  -F GTF \
  -a ${GFF} \
  -o combined.counts.txt \
  ${BAMDIR}/Col_0h_rep1.Aligned.sortedByCoord.out.bam \
  ${BAMDIR}/Col_0h_rep2.Aligned.sortedByCoord.out.bam \
  ${BAMDIR}/Col_0h_rep3.Aligned.sortedByCoord.out.bam \
  ${BAMDIR}/Col_3h_rep1.Aligned.sortedByCoord.out.bam \
  ${BAMDIR}/Col_3h_rep2.Aligned.sortedByCoord.out.bam \
  ${BAMDIR}/Col_3h_rep3.Aligned.sortedByCoord.out.bam

multiqc . \
  -o featurecounts_multiqc \
  -n featurecounts_multiqc_report.html
```

The library was treated as reverse stranded using:

```text
-s 2
```

---

## 12. featureCounts Outputs

Counts matrix:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/03_featureCounts/combined.counts.txt
```

featureCounts summary:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/03_featureCounts/combined.counts.txt.summary
```

featureCounts MultiQC:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/03_featureCounts/featurecounts_multiqc/featurecounts_multiqc_report.html
```

The count matrix contained:

```text
33,245 genes × 6 samples
```

---

## 13. featureCounts Summary

| Sample | Assigned | MultiMapping | NoFeature | Ambiguous |
|---|---:|---:|---:|---:|
| Col_0h_rep1 | 96.42% | 2.74% | 0.57% | 0.28% |
| Col_0h_rep2 | 96.46% | 2.71% | 0.56% | 0.28% |
| Col_0h_rep3 | 96.44% | 2.76% | 0.53% | 0.27% |
| Col_3h_rep1 | 96.36% | 2.66% | 0.71% | 0.27% |
| Col_3h_rep2 | 96.50% | 2.52% | 0.72% | 0.26% |
| Col_3h_rep3 | 96.18% | 2.83% | 0.72% | 0.26% |

Average values:

- **Assigned:** 96.39%
- **MultiMapping:** 2.70%
- **NoFeature:** 0.63%
- **Ambiguous:** 0.27%

The assignment rates were high and consistent across all six samples.

---

## 14. Differential Expression with DESeq2

Working directory:

```r
setwd(
  "/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2"
)
```

The featureCounts matrix was loaded with:

```r
fc <- read.table(
  "../03_featureCounts/combined.counts.txt",
  header = TRUE,
  row.names = 1,
  comment.char = "#",
  sep = "\t",
  check.names = FALSE
)

count_matrix <- fc[, 6:ncol(fc)]

colnames(count_matrix) <- basename(
  colnames(count_matrix)
)

colnames(count_matrix) <- sub(
  "\\.Aligned\\.sortedByCoord\\.out\\.bam$",
  "",
  colnames(count_matrix)
)
```

Metadata were loaded with:

```r
samples <- read.csv(
  "sample_metadata.csv",
  stringsAsFactors = FALSE
)

rownames(samples) <- samples$sample_id

samples$time <- factor(
  samples$time,
  levels = c("0h", "3h")
)

count_matrix <- count_matrix[
  ,
  samples$sample_id
]

stopifnot(
  all(
    colnames(count_matrix) ==
      rownames(samples)
  )
)
```

The DESeq2 dataset was constructed with:

```r
dds <- DESeqDataSetFromMatrix(
  countData = round(
    as.matrix(count_matrix)
  ),
  colData = samples,
  design = ~ time
)

dds <- DESeq(dds)
```

The contrast was:

```r
res <- results(
  dds,
  contrast = c(
    "time",
    "3h",
    "0h"
  ),
  alpha = 0.05
)
```

Therefore:

- Positive log2FC = **upregulated after cold stress**
- Negative log2FC = **downregulated after cold stress**

### Significance Threshold

Genes were considered significantly differentially expressed at:

```text
Benjamini-Hochberg adjusted p-value (padj) < 0.05
```

No additional minimum fold-change threshold was required for the main significant-DEG list.

### Saving DESeq2 Results

The complete DESeq2 results were converted to a dataframe and sorted by adjusted p-value, with absolute log2 fold change used as a secondary sorting criterion.

```r
res_df <- as.data.frame(res)

res_df$gene <- rownames(res_df)

res_df <- res_df[
  order(
    res_df$padj,
    -abs(
      res_df$log2FoldChange
    ),
    na.last = TRUE
  ),
]

write.csv(
  res_df,
  "star_featurecounts_results.csv",
  row.names = FALSE
)

res_sig <- subset(
  res_df,
  !is.na(padj) &
    padj < 0.05
)

write.csv(
  res_sig,
  "star_featurecounts_sig_results.csv",
  row.names = FALSE
)

cat(
  "Genes with nonzero counts:",
  26059,
  "\n"
)

cat(
  "Significant genes:",
  nrow(res_sig),
  "\n"
)

cat(
  "Upregulated:",
  sum(
    res_sig$log2FoldChange > 0
  ),
  "\n"
)

cat(
  "Downregulated:",
  sum(
    res_sig$log2FoldChange < 0
  ),
  "\n"
)
```

Normalized counts were obtained directly from the DESeq2 object and saved as:

```r
normalized_counts <- counts(
  dds,
  normalized = TRUE
)

write.csv(
  normalized_counts,
  "normalized_counts.csv"
)
```

---

## 15. Adding Gene Symbols and Gene Names

To make the DESeq2 results easier to interpret and to identify the COR and CBF genes required for the reflection, I added Arabidopsis gene symbols and gene names.

```r
library(AnnotationDbi)
library(org.At.tair.db)

res_df <- as.data.frame(res)

res_df$gene <- rownames(res_df)

res_df$TAIR <- sub(
  "^gene-",
  "",
  res_df$gene
)

res_df$SYMBOL <- mapIds(
  org.At.tair.db,
  keys = res_df$TAIR,
  column = "SYMBOL",
  keytype = "TAIR",
  multiVals = "first"
)

res_df$GENENAME <- mapIds(
  org.At.tair.db,
  keys = res_df$TAIR,
  column = "GENENAME",
  keytype = "TAIR",
  multiVals = "first"
)
```

I checked the annotated dataframe with:

```r
head(
  res_df[
    ,
    c(
      "TAIR",
      "SYMBOL",
      "GENENAME",
      "baseMean",
      "log2FoldChange",
      "pvalue",
      "padj"
    )
  ]
)
```

Annotated results were saved as:

```r
write.csv(
  res_df,
  "star_featurecounts_results_annotated.csv",
  row.names = FALSE
)
```

Significant annotated results were saved as:

```r
sig_annotated <- res_df[
  !is.na(res_df$padj) &
    res_df$padj < 0.05,
]

write.csv(
  sig_annotated,
  "star_featurecounts_sig_results_annotated.csv",
  row.names = FALSE
)
```

---

## 16. Differential-Expression Results

DESeq2 reported:

- **Genes with nonzero total read count:** 26,059
- **Significant genes at padj < 0.05:** 8,163
- **Upregulated:** 4,302
- **Downregulated:** 3,861
- **Outliers:** 12
- **Low-count genes independently filtered:** 2,988

Approximately **31.3%** of genes with nonzero counts were significantly differentially expressed.

Full DESeq2 results:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_results.csv
```

Significant DEGs:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_sig_results.csv
```

Annotated full results:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_results_annotated.csv
```

Annotated significant results:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_sig_results_annotated.csv
```

Normalized counts:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/normalized_counts.csv
```

---

## 17. COR and CBF Genes Among the Top 200 DEGs

The reflection specifically asked me to examine the **top 200 DEGs**, rather than only the top 20.

I selected significant genes, sorted them by adjusted p-value, used absolute log2 fold change as a secondary sorting criterion, and kept the first 200 genes.

```r
top200 <- res_df[
  !is.na(res_df$padj) &
    res_df$padj < 0.05,
]

top200 <- top200[
  order(
    top200$padj,
    -abs(
      top200$log2FoldChange
    )
  ),
]

top200 <- head(
  top200,
  200
)

top200_cold_genes <- top200[
  !is.na(top200$SYMBOL) &
    grepl(
      "CBF|COR|DREB",
      top200$SYMBOL,
      ignore.case = TRUE
    ),
  c(
    "TAIR",
    "SYMBOL",
    "GENENAME",
    "baseMean",
    "log2FoldChange",
    "padj"
  )
]

top200_cold_genes
```

The search also returned DREB genes because `DREB` was included in the search pattern. For the COR/CBF reflection, I focused on genes annotated specifically as COR or CBF.

| TAIR ID | Gene Symbol | Base Mean | log2 Fold Change | Adjusted p-value | Direction |
|---|---|---:|---:|---:|---|
| AT4G25470 | ATCBF2 | 16,302.83 | 9.487 | 0 | Up |
| AT4G25480 | ATCBF3 | 12,053.86 | 9.628 | 1.54 × 10^-109 | Up |
| AT1G20440 | AtCOR47 | 30,396.30 | 2.216 | 0 | Up |
| AT5G52310 | COR78 | 8,977.30 | 1.855 | 1.36 × 10^-112 | Up |

All four COR/CBF genes identified within the top 200 DEGs had positive log2 fold changes and were therefore **upregulated after 3 h of cold stress**.

---

## 18. PCA

PCA was performed after variance-stabilizing transformation.

```r
vsd <- vst(
  dds,
  blind = FALSE
)

pca_data <- plotPCA(
  vsd,
  intgroup = "time",
  returnData = TRUE
)

percentVar <- round(
  100 * attr(
    pca_data,
    "percentVar"
  )
)

pca_data$name <- rownames(
  pca_data
)

library(ggrepel)

pca_plot <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = time,
    label = name
  )
) +
  geom_point(
    size = 4
  ) +
  geom_text_repel(
    size = 4,
    max.overlaps = Inf
  ) +
  xlab(
    paste0(
      "PC1: ",
      percentVar[1],
      "% variance"
    )
  ) +
  ylab(
    paste0(
      "PC2: ",
      percentVar[2],
      "% variance"
    )
  ) +
  theme_bw() +
  ggtitle(
    "PCA: 0 h vs 3 h cold stress"
  ) +
  theme(
    plot.margin = margin(
      10,
      30,
      10,
      30
    )
  )

ggsave(
  "PCA_0h_vs_3h.png",
  pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)
```

During analysis, I regenerated the PCA with improved non-overlapping sample labels. The final command above overwrote the earlier PCA file and corresponds to the figure shown below.

Output:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/PCA_0h_vs_3h.png
```

### PCA Interpretation

- PC1 explained **97%** of total variance.
- PC2 explained approximately **2%**.
- The three 0 h samples clustered together.
- The three 3 h samples clustered together.
- The treatments were completely separated along PC1.
- No obvious replicate outlier was observed.

### Figure 1 – PCA

![PCA 0h vs 3h](https://raw.githubusercontent.com/mabdelmo1/EPP-622-Test-4/main/PCA_0h_vs_3h.png)

**Figure 1.** Principal-component analysis of the RNA-seq samples. The 0 h control and 3 h cold-stressed samples are completely separated along PC1, which explains 97% of the total variation.

---

## 19. MA Plot

The MA plot was generated and saved using:

```r
png(
  "MA_plot_0h_vs_3h.png",
  width = 1800,
  height = 1400,
  res = 200
)

plotMA(
  res,
  ylim = c(-12, 12),
  alpha = 0.05,
  main = "3 h cold stress vs 0 h"
)

dev.off()
```

Output:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/MA_plot_0h_vs_3h.png
```

### Figure 2 – MA Plot

![MA Plot](https://raw.githubusercontent.com/mabdelmo1/EPP-622-Test-4/main/MA_plot_0h_vs_3h.png)

**Figure 2.** MA plot showing significant positive and negative expression changes across a broad range of normalized gene-expression levels.

---

## 20. Volcano Plot

A volcano plot was generated as an additional differential-expression visualization. Selected CBF and COR genes were highlighted to make the cold-response genes easier to identify.

```r
important_genes <- c(
  "gene-AT4G25490",
  "gene-AT4G25470",
  "gene-AT4G25480",
  "gene-AT5G51990",
  "gene-AT2G42540",
  "gene-AT2G42530",
  "gene-AT1G20440"
)

png(
  "volcano_0h_vs_3h.png",
  width = 2000,
  height = 1600,
  res = 200
)

EnhancedVolcano(
  res,
  lab = rownames(res),
  selectLab = important_genes,
  x = "log2FoldChange",
  y = "padj",
  pCutoff = 0.05,
  FCcutoff = 1,
  title = "3 h cold stress vs 0 h",
  subtitle = "Arabidopsis thaliana",
  drawConnectors = TRUE
)

dev.off()
```

The `FCcutoff = 1` setting was used only to visually categorize genes in the volcano plot. The statistical criterion used to define the main significant-DEG list remained:

```text
padj < 0.05
```

During analysis, I regenerated the volcano plot with selected cold-response genes labeled. The final command above overwrote the earlier version and corresponds to the figure shown below.

Output:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/volcano_0h_vs_3h.png
```

### Figure 3 – Volcano Plot

![Volcano Plot](https://raw.githubusercontent.com/mabdelmo1/EPP-622-Test-4/main/volcano_0h_vs_3h.png)

**Figure 3.** Volcano plot for 3 h cold stress versus 0 h control, showing a large number of significantly differentially expressed genes with both positive and negative expression changes.

---

## 21. One Step Past: GO Functional Enrichment

For the required "one step past" analysis, I performed Gene Ontology Biological Process enrichment separately for significantly upregulated and downregulated genes.

```r
library(clusterProfiler)
library(enrichplot)
library(org.At.tair.db)

res_df$TAIR <- sub(
  "^gene-",
  "",
  res_df$gene
)

background_genes <- res_df$TAIR[
  res_df$baseMean > 0
]

up_genes <- res_df$TAIR[
  !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    res_df$log2FoldChange > 0
]

down_genes <- res_df$TAIR[
  !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    res_df$log2FoldChange < 0
]
```

Gene-set sizes:

- **Background:** 26,059
- **Upregulated:** 4,302
- **Downregulated:** 3,861

GO enrichment:

```r
go_up <- enrichGO(
  gene = up_genes,
  universe = background_genes,
  OrgDb = org.At.tair.db,
  keyType = "TAIR",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

go_down <- enrichGO(
  gene = down_genes,
  universe = background_genes,
  OrgDb = org.At.tair.db,
  keyType = "TAIR",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)
```

Results were saved with:

```r
write.csv(
  as.data.frame(go_up),
  "GO_BP_upregulated.csv",
  row.names = FALSE
)

write.csv(
  as.data.frame(go_down),
  "GO_BP_downregulated.csv",
  row.names = FALSE
)
```

Dotplots were generated with:

```r
p_go_down <- dotplot(
  go_down,
  showCategory = 15
) +
  ggtitle(
    "GO Biological Processes: Downregulated by Cold"
  )

ggsave(
  "GO_BP_downregulated_dotplot.png",
  p_go_down,
  width = 9,
  height = 7,
  dpi = 300
)

p_go_up <- dotplot(
  go_up,
  showCategory = 15
) +
  ggtitle(
    "GO Biological Processes: Upregulated by Cold"
  )

ggsave(
  "GO_BP_upregulated_dotplot.png",
  p_go_up,
  width = 9,
  height = 7,
  dpi = 300
)
```

---

## 22. GO Enrichment of Upregulated Genes

| GO Term | Count | Adjusted p-value |
|---|---:|---:|
| Response to hypoxia | 146 | 8.14 × 10^-41 |
| Response to decreased oxygen levels | 147 | 8.14 × 10^-41 |
| Response to oxygen levels | 147 | 9.75 × 10^-41 |
| Cellular response to hypoxia | 134 | 6.51 × 10^-40 |
| Circadian rhythm | 78 | 1.13 × 10^-18 |
| Cellular response to lipid | 166 | 5.44 × 10^-17 |
| Regulation of defense response | 117 | 5.79 × 10^-15 |
| Response to fungus | 130 | 3.56 × 10^-14 |
| Response to water | 149 | 2.43 × 10^-13 |
| Regulation of response to stress | 149 | 3.39 × 10^-13 |

Full results:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/GO_BP_upregulated.csv
```

Plot:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/GO_BP_upregulated_dotplot.png
```

### Figure 4 – Upregulated GO Enrichment

![GO Upregulated](https://raw.githubusercontent.com/mabdelmo1/EPP-622-Test-4/main/GO_BP_upregulated_dotplot.png)

**Figure 4.** GO Biological Process enrichment of genes upregulated after 3 h of cold treatment.

The upregulated genes were enriched for several environmental and stress-response processes, including oxygen-related responses, defense responses, response to water, and regulation of stress responses.

The enrichment of hypoxia-related terms does not necessarily mean that the seedlings were physically hypoxic. These GO categories contain genes that can participate in multiple environmental-stress pathways.

---

## 23. GO Enrichment of Downregulated Genes

| GO Term | Count | Adjusted p-value |
|---|---:|---:|
| Amino acid metabolic process | 150 | 4.82 × 10^-23 |
| Organic acid biosynthetic process | 168 | 2.20 × 10^-22 |
| Carboxylic acid biosynthetic process | 168 | 2.20 × 10^-22 |
| Generation of precursor metabolites and energy | 143 | 2.27 × 10^-21 |
| Alpha-amino acid metabolic process | 110 | 4.73 × 10^-20 |
| Amino acid biosynthetic process | 84 | 7.96 × 10^-20 |
| Photosynthesis | 86 | 5.42 × 10^-17 |
| Plastid organization | 114 | 2.53 × 10^-16 |
| Sulfur compound metabolic process | 127 | 6.27 × 10^-16 |

Full results:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/GO_BP_downregulated.csv
```

Plot:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/GO_BP_downregulated_dotplot.png
```

### Figure 5 – Downregulated GO Enrichment

![GO Downregulated](https://raw.githubusercontent.com/mabdelmo1/EPP-622-Test-4/main/GO_BP_downregulated_dotplot.png)

**Figure 5.** GO Biological Process enrichment of genes downregulated after 3 h of cold treatment.

The downregulated genes were enriched for amino-acid metabolism and biosynthesis, photosynthesis, plastid organization, sulfur metabolism, and energy-related processes.

Together, the upregulated and downregulated enrichment results indicate a major transcriptional reorganization during cold stress, with increased expression of stress-response pathways and reduced expression of several metabolic and photosynthetic processes.

---

# Reflection

## 1. COR and CBF Expression

To answer this question, I examined the **top 200 significant DEGs**, rather than only the top 20.

Because my DESeq2 contrast was:

```text
3 h cold stress vs 0 h control
```

a positive log2 fold change indicates higher expression in the cold-stressed samples.

Within the top 200 DEGs, I identified two CBF genes and two COR genes:

- **CBF2 / AT4G25470:** log2FC = **9.49**
- **CBF3 / AT4G25480:** log2FC = **9.63**
- **COR47 / AT1G20440:** log2FC = **2.22**
- **COR78 / AT5G52310:** log2FC = **1.86**

All four genes had positive log2 fold changes and were therefore **upregulated after 3 h of cold stress**.

The CBF genes showed especially strong induction, with log2 fold changes greater than 9, while COR47 and COR78 also showed clear increases in expression. This is consistent with activation of the CBF/COR cold-response pathway in *Arabidopsis thaliana*. These results are consistent with the cold-response data in Ding et al. (2022), where cold strongly induced CBF genes, and with the Figure 9 model in which the CPK28–NLP7 pathway promotes cold-induced transcriptional reprogramming.

---

## 2. Mapping QC and featureCounts

STAR showed very consistent mapping results across all six samples.

Between **97.29% and 97.51%** of reads mapped uniquely, with an average unique-mapping rate of approximately **97.36%**.

Only approximately **1.01–1.15%** mapped to multiple loci.

Approximately **1.48–1.60%** were reported as unmapped because they were too short, while essentially **0%** were rejected because of excessive mismatches.

These results do not indicate an obvious mapping red flag because the unique-mapping percentage was very high and consistent across all six biological replicates.

A **uniquely mapped** read has one best genomic location.

A **multimapping** read has acceptable alignments to more than one genomic location, making its origin uncertain.

An **unmapped** read does not produce an acceptable alignment to the reference genome under the aligner's criteria.

For featureCounts, approximately **96.18–96.50%** of reads were assigned to annotated features.

Approximately **2.52–2.83%** were unassigned because of multimapping.

Approximately **0.53–0.72%** were classified as `NoFeature`.

`NoFeature` means that the read aligned to the genome but did not overlap an annotated gene feature that could be assigned using the supplied annotation.

Approximately **0.26–0.28%** were classified as `Ambiguous`.

`Ambiguous` means that an aligned read overlapped more than one annotated feature, so featureCounts could not uniquely assign it to a single gene.

Overall, I do not see a red flag in the featureCounts results. The assignment rate was approximately 96% in every sample, and all of the unassigned categories were low and consistent across replicates.

A much lower assignment percentage, or one sample having very different proportions from the others, would make me investigate mapping quality, strandedness, annotation compatibility, or sample quality.

---

## 3. PCA and Replicate Behavior

The PCA showed very clear grouping by treatment.

The three 0 h samples clustered together, while the three 3 h cold-stress samples formed a separate cluster.

PC1 explained **97% of the total variation**, indicating that cold treatment was the dominant source of expression variation.

There was no obvious replicate outlier.

If one replicate behaved differently in a real project, I would not immediately remove it.

I would first investigate:

- Raw-read QC
- Library quality
- Mapping statistics
- Count distributions
- Sample metadata
- Potential contamination
- Possible sample mix-up
- Possible batch effects

A replicate should only be removed when there is strong evidence for a technical problem or another defensible reason.

Removing a replicate decreases sample size and statistical power, affects the estimate of within-group variability and dispersion, and could bias the differential-expression results if the decision to remove it was based only on whether the sample supported the expected biological result.

---

## 4. Effect of Annotation Choice

Gene-level counting depends directly on the genome annotation used.

One specific example is annotation completeness.

If a gene or exon is absent from the annotation, reads can align correctly to the genome but cannot be assigned to that gene by featureCounts.

Those reads could instead contribute to the `Unassigned_NoFeatures` category.

This would reduce the observed count for that gene and could reduce statistical power or prevent the gene from being identified as significantly differentially expressed.

Differences in transcript isoforms, overlapping genes, or feature boundaries could also alter how reads are assigned and therefore change the final set of significant genes.

---

## Main Output Files

### Sample Metadata

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/sample_metadata.csv
```

### Raw-Read MultiQC

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/01_fastqc/multiqc_report.html
```

### Mapping MultiQC

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/mapping_multiqc/mapping_multiqc_report.html
```

### samtools Statistics

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep1.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep2.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep3.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep1.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep2.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep3.samtools.stats.txt
```

### BAM Files

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep1.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep2.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep3.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep1.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep2.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep3.Aligned.sortedByCoord.out.bam
```

### Counts Matrix

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/03_featureCounts/combined.counts.txt
```

### featureCounts Summary

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/03_featureCounts/combined.counts.txt.summary
```

### featureCounts MultiQC

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/03_featureCounts/featurecounts_multiqc/featurecounts_multiqc_report.html
```

### Full DESeq2 Results

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_results.csv
```

### Significant DESeq2 Results

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_sig_results.csv
```

### Annotated Full Results

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_results_annotated.csv
```

### Annotated Significant Results

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_sig_results_annotated.csv
```

### Normalized Counts

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/normalized_counts.csv
```

### PCA

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/PCA_0h_vs_3h.png
```

### MA Plot

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/MA_plot_0h_vs_3h.png
```

### Volcano Plot

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/volcano_0h_vs_3h.png
```

### GO Upregulated Results

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/GO_BP_upregulated.csv
```

### GO Downregulated Results

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/GO_BP_downregulated.csv
```

### GO Upregulated Plot

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/GO_BP_upregulated_dotplot.png
```

### GO Downregulated Plot

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/GO_BP_downregulated_dotplot.png
```

### Complete R Analysis Script

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/deseq2_go_analysis.R
```

---

## Conclusion

The RNA-seq workflow produced high-quality and consistent results.

STAR showed an average unique-mapping rate of approximately **97.36%**, and featureCounts assigned approximately **96.39%** of reads to annotated features.

DESeq2 identified **8,163 significantly differentially expressed genes** at `padj < 0.05`:

- **4,302 upregulated**
- **3,861 downregulated**

The PCA showed strong separation between the 0 h and 3 h samples, with PC1 explaining **97%** of the total variation.

Within the top 200 DEGs, CBF2, CBF3, COR47, and COR78 were all upregulated during cold stress.

The additional GO enrichment analysis showed that upregulated genes were enriched for environmental and stress-response processes, whereas downregulated genes were enriched for photosynthesis, amino-acid metabolism, biosynthesis, plastid organization, and other metabolic functions.

Overall, the analysis shows a strong and coordinated transcriptional response to 3 h of cold stress.