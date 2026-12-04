# EPP 622 Test 4 – Option 1: RNA-Seq

## Overview

For Test 4, I completed an RNA-seq differential-expression workflow using the *Arabidopsis thaliana* cold-stress dataset provided for Module 4.

The workflow included:

- Raw-read quality assessment with FastQC and MultiQC
- Alignment to the TAIR10 reference genome with STAR
- BAM statistics with samtools and MultiQC
- Gene-level read counting with featureCounts
- Differential-expression analysis with DESeq2
- PCA, MA, and volcano plots
- Functional enrichment analysis using GO Biological Process enrichment

The differential-expression comparison was:

**3 h cold stress vs 0 h control**

Positive log2 fold-change values therefore indicate genes that were **upregulated after 3 h of cold stress**, while negative values indicate genes that were **downregulated after cold stress**.

---

## 1. Project Setup

My main project directory was:

```bash
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq
```

I created directories for each major stage:

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo

mkdir -p test4_rnaseq
cd test4_rnaseq

mkdir -p 01_fastqc
mkdir -p 02_star
mkdir -p 03_featureCounts
mkdir -p 04_deseq2
mkdir -p 05_enrichment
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

The GO enrichment was ultimately run in `04_deseq2` so that the DESeq2 results could be used directly.

---

## 2. Software

I created a conda environment containing the command-line software needed for the analysis:

```bash
conda create -n rnaseq \
-c conda-forge \
-c bioconda \
fastqc \
multiqc \
star \
samtools \
subread \
-y
```

I then activated the environment:

```bash
conda activate rnaseq
```

Software versions:

| Software | Version |
|---|---:|
| FastQC | 0.13.0 |
| MultiQC | 1.35 |
| STAR | 2.7.10b |
| samtools | 1.25 |
| featureCounts | 2.1.1 |
| R | 4.6.0 |
| clusterProfiler | 4.20.0 |

Additional R packages used included DESeq2, ggplot2, pheatmap, EnhancedVolcano, ggrepel, enrichplot, and `org.At.tair.db`.

---

## 3. Input Data and Sample Metadata

Raw RNA-seq reads were provided in:

```text
/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/
```

There were 12 FASTQ files representing six paired-end samples.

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

I also created a metadata file for the six samples used in this analysis:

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

The dataset contains 150-bp paired-end reads.

---

## 5. Raw Read Quality Assessment with FastQC and MultiQC

The course update clarified that trimming was not necessary for this dataset, so I used the raw reads directly.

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

Submitted with:

```bash
sbatch fastqc_raw.qsh
```

The job completed successfully.

I confirmed that all 12 FASTQ files produced FastQC HTML reports:

```bash
find fastqc_output -name "*_fastqc.html" | wc -l
```

Output:

```text
12
```

### Raw-read MultiQC Report

Full path:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/01_fastqc/multiqc_report.html
```

### QC Interpretation

All samples passed important quality checks including:

- Per-base sequence quality
- Per-sequence quality scores
- Per-sequence GC content
- Per-base N content
- Overrepresented sequences
- Adapter content

FastQC reported warnings or failures for sequence duplication, sequence-length distribution, and some per-base sequence-content metrics.

These results did not indicate that trimming was necessary. The sequence-quality and adapter-content results were good, and the course instructions indicated that trimming was unnecessary for this dataset. Therefore, I continued with the raw reads.

---

## 6. STAR Genome Index

I generated a STAR genome index using the TAIR10 reference genome and supplied annotation.

Working directory:

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star
```

SLURM script:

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

Submitted with:

```bash
sbatch star_index.qsh
```

Job ID:

```text
6684681
```

Status:

```text
COMPLETED
ExitCode: 0:0
```

STAR index directory:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Star_index
```

---

## 7. STAR Mapping

All six paired-end samples were mapped to the TAIR10 reference genome.

The mapping script also:

- Produced coordinate-sorted BAM files
- Indexed each BAM
- Generated `samtools stats` for each sample
- Generated a mapping MultiQC report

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

    STAR \
      --genomeDir ${INDEX} \
      --readFilesIn ${R1} ${R2} \
      --readFilesCommand zcat \
      --outFileNamePrefix ${SAMPLE}. \
      --outSAMtype BAM SortedByCoordinate \
      --runThreadN 8 \
      --outTmpDir ./tmp_${SAMPLE}

    BAM=${SAMPLE}.Aligned.sortedByCoord.out.bam

    samtools index \
      -@ 8 \
      ${BAM}

    samtools stats \
      -@ 8 \
      ${BAM} \
      > ${SAMPLE}.samtools.stats.txt

done

multiqc . \
  -o ./mapping_multiqc \
  -n mapping_multiqc_report.html
```

Submitted with:

```bash
sbatch star_mapping.qsh
```

Job ID:

```text
6684767
```

Status:

```text
COMPLETED
Elapsed: 00:55:04
ExitCode: 0:0
```

BAM integrity was checked using:

```bash
for BAM in *.Aligned.sortedByCoord.out.bam
do
    samtools quickcheck -v "$BAM"
done
```

No output was produced, indicating that no obvious BAM problems were detected.

---

## 8. BAM Output Files

The six required BAM files are:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep1.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep2.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep3.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep1.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep2.Aligned.sortedByCoord.out.bam
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep3.Aligned.sortedByCoord.out.bam
```

BAM index files (`.bam.bai`) were generated for all six samples.

---

## 9. samtools Statistics and Mapping MultiQC

`samtools stats` was generated for every BAM.

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep1.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep2.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_0h_rep3.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep1.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep2.samtools.stats.txt
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/Col_3h_rep3.samtools.stats.txt
```

Mapping MultiQC report:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/mapping_multiqc/mapping_multiqc_report.html
```

---

## 10. STAR Mapping Summary

| Sample | Input reads | Uniquely mapped reads | Unique % | Multi-locus % | Unmapped: too short |
|---|---:|---:|---:|---:|---:|
| Col_0h_rep1 | 25,963,950 | 25,283,688 | 97.38% | 1.09% | 1.53% |
| Col_0h_rep2 | 26,387,873 | 25,683,053 | 97.33% | 1.08% | 1.59% |
| Col_0h_rep3 | 24,861,325 | 24,190,692 | 97.30% | 1.10% | 1.60% |
| Col_3h_rep1 | 26,889,089 | 26,177,791 | 97.35% | 1.07% | 1.57% |
| Col_3h_rep2 | 28,472,222 | 27,763,006 | 97.51% | 1.01% | 1.48% |
| Col_3h_rep3 | 25,054,679 | 24,374,512 | 97.29% | 1.15% | 1.56% |

The average unique-mapping rate was approximately **97.36%**.

Only approximately **1.01–1.15%** of reads mapped to multiple loci.

Approximately **1.48–1.60%** of reads were classified as unmapped because they were too short.

Reads classified as unmapped because of too many mismatches were approximately **0%**.

The high and consistent unique-mapping percentages across all six samples indicate that there were no obvious mapping QC problems.

---

## 11. Gene-Level Counting with featureCounts

Gene-level counts were generated with featureCounts.

Working directory:

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/03_featureCounts
```

The libraries were counted as reverse-stranded using:

```text
-s 2
```

SLURM script:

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

Submitted using:

```bash
sbatch featurecounts.qsh
```

Job ID:

```text
6685587
```

Status:

```text
COMPLETED
Elapsed: 00:01:30
ExitCode: 0:0
```

---

## 12. featureCounts Output Files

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

- **Assigned:** approximately 96.39%
- **MultiMapping:** approximately 2.70%
- **NoFeature:** approximately 0.63%
- **Ambiguous:** approximately 0.27%

The assignment rates were high and consistent across all six samples.

`Unassigned_Unmapped` was reported as zero by featureCounts because the program operated on reads present in the aligned BAM files. Therefore, the STAR output is more appropriate for determining the fraction of the original reads that did not map.

---

## 14. Differential Expression with DESeq2

Differential-expression analysis was performed using DESeq2 in RStudio.

Full R script:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/deseq2_go_analysis.R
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

colnames(count_matrix) <- basename(colnames(count_matrix))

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

count_matrix <- count_matrix[, samples$sample_id]

stopifnot(
  all(colnames(count_matrix) == rownames(samples))
)
```

The DESeq2 object was created using:

```r
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(count_matrix)),
  colData = samples,
  design = ~ time
)

dds <- DESeq(dds)
```

The contrast was:

```r
res <- results(
  dds,
  contrast = c("time", "3h", "0h"),
  alpha = 0.05
)
```

Therefore:

- Positive log2 fold change = **upregulated after cold stress**
- Negative log2 fold change = **downregulated after cold stress**

### Significance Threshold

Genes were considered significantly differentially expressed when:

```text
Benjamini-Hochberg adjusted p-value (padj) < 0.05
```

I did not apply an additional minimum fold-change cutoff to define statistical significance.

---

## 15. Differential-Expression Results

DESeq2 reported:

```text
Genes with nonzero total read count: 26,059

Significant genes at padj < 0.05: 8,163

Upregulated: 4,302

Downregulated: 3,861

Outliers: 12

Low-count genes independently filtered: 2,988
```

Approximately **31.3%** of genes with nonzero counts were significantly differentially expressed.

Full results:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_results.csv
```

Significant results:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_sig_results.csv
```

Normalized counts:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/normalized_counts.csv
```

---

## 16. Selected Top Differentially Expressed Genes

| Gene | Base Mean | log2 Fold Change |
|---|---:|---:|
| AT4G25470 | 16,302.83 | 9.49 |
| AT1G11210 | 3,600.19 | 7.41 |
| AT1G76650 | 3,287.39 | 6.80 |
| AT5G37260 | 14,588.91 | 6.02 |
| AT1G22570 | 2,432.66 | 5.70 |
| AT1G27730 | 2,691.11 | 5.55 |
| AT1G51090 | 2,113.96 | 5.53 |
| AT1G07135 | 1,614.15 | 5.49 |
| AT4G29780 | 4,741.84 | 5.41 |
| AT5G20230 | 4,272.08 | 5.23 |

AT4G25470 corresponds to **CBF2/DREB1C**, which showed one of the strongest expression changes in the dataset.

---

## 17. CBF and COR Genes

I specifically examined CBF and COR genes associated with the Arabidopsis cold-response pathway.

| Gene | Locus | log2 Fold Change | Direction |
|---|---|---:|---|
| CBF1 / DREB1B | AT4G25490 | 9.37 | Up |
| CBF2 / DREB1C | AT4G25470 | 9.49 | Up |
| CBF3 / DREB1A | AT4G25480 | 9.63 | Up |
| CBF4 / DREB1D | AT5G51990 | 8.76 | Up |
| COR47 | AT1G20440 | 2.22 | Up |
| COR15B | AT2G42530 | 3.94 | Up |
| COR15A | AT2G42540 | 1.55 | Up |

All of these genes were significantly **upregulated** after 3 h of cold treatment.

The CBF transcription factors had especially large responses, with log2 fold changes ranging from approximately 8.8 to 9.6.

---

## 18. PCA

Variance-stabilizing transformation was used before PCA:

```r
vsd <- vst(dds, blind = FALSE)

pca_data <- plotPCA(
  vsd,
  intgroup = "time",
  returnData = TRUE
)
```

PCA output:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/PCA_0h_vs_3h.png
```

### PCA Interpretation

PC1 explained **97% of the total variance** and clearly separated the 0 h control samples from the 3 h cold-stress samples.

PC2 explained approximately **2%** of the variance.

The three replicates within each treatment grouped together, and there was no obvious outlier.

**INSERT PCA FIGURE HERE**

![PCA: 0 h vs 3 h cold stress](PCA_0h_vs_3h.png)

**Figure 1.** Principal-component analysis of variance-stabilized RNA-seq counts. The three 0 h control replicates cluster separately from the three 3 h cold-stress replicates along PC1, which explains 97% of the total variation.

---

## 19. MA Plot

The MA plot was generated using:

```r
plotMA(
  res,
  ylim = c(-12, 12),
  alpha = 0.05,
  main = "3 h cold stress vs 0 h"
)
```

Full output path:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/MA_plot_0h_vs_3h.png
```

**INSERT MA PLOT HERE**

![MA plot: 3 h cold vs 0 h](MA_plot_0h_vs_3h.png)

**Figure 2.** MA plot for 3 h cold stress versus 0 h control. Significant genes occur across a broad range of normalized expression values and include both strongly upregulated and strongly downregulated genes.

---

## 20. Volcano Plot

A volcano plot was created as an additional visualization.

Full path:

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/volcano_0h_vs_3h.png
```

The CBF and COR genes were specifically labeled to highlight the cold-response pathway.

**INSERT VOLCANO PLOT HERE**

![Volcano plot: 3 h cold vs 0 h](volcano_0h_vs_3h.png)

**Figure 3.** Volcano plot of differential expression after 3 h cold stress. CBF and COR genes show strong positive log2 fold-change values, consistent with activation of the cold-response pathway.

---

## 21. One Step Past: GO Functional Enrichment

For the required additional analysis, I performed Gene Ontology Biological Process enrichment.

The significant genes were separated into upregulated and downregulated groups.

The enrichment background consisted of all genes with nonzero expression.

```r
library(clusterProfiler)
library(enrichplot)
library(org.At.tair.db)

res_df$TAIR <- sub("^gene-", "", res_df$gene)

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

Input sizes:

```text
Background genes: 26,059
Upregulated genes: 4,302
Downregulated genes: 3,861
```

Enrichment analysis:

```r
go_up <- enrichGO(
  gene          = up_genes,
  universe      = background_genes,
  OrgDb         = org.At.tair.db,
  keyType       = "TAIR",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05
)

go_down <- enrichGO(
  gene          = down_genes,
  universe      = background_genes,
  OrgDb         = org.At.tair.db,
  keyType       = "TAIR",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05
)
```

---

## 22. GO Enrichment of Upregulated Genes

Some of the strongest enriched Biological Process terms were:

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

**INSERT GO-UP PLOT HERE**

![GO enrichment of upregulated genes](GO_BP_upregulated_dotplot.png)

**Figure 4.** GO Biological Process enrichment of genes significantly upregulated after 3 h of cold stress.

The upregulated genes were enriched for several environmental and stress-response processes, including responses to oxygen availability, water, defense, and other stress-related signals.

The enrichment of terms such as response to hypoxia should not necessarily be interpreted as evidence that the seedlings were physically hypoxic. GO terms can contain genes shared among several environmental stress pathways.

---

## 23. GO Enrichment of Downregulated Genes

The strongest downregulated categories included:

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

**INSERT GO-DOWN PLOT HERE**

![GO enrichment of downregulated genes](GO_BP_downregulated_dotplot.png)

**Figure 5.** GO Biological Process enrichment of genes significantly downregulated after 3 h of cold stress.

The downregulated genes were strongly enriched for amino-acid metabolism and biosynthesis, photosynthesis, plastid organization, sulfur metabolism, and energy-related processes.

Together, the upregulated and downregulated GO results suggest that the plant shifts transcription toward environmental stress responses while reducing several photosynthetic and metabolic processes during cold treatment.

---

## 24. Reflection

### COR and CBF Expression

The CBF and COR genes showed a strong transcriptional response after 3 h of cold treatment. Because my DESeq2 contrast was defined as **3 h cold versus 0 h control**, positive log2 fold-change values represent increased expression during cold stress.

CBF1, CBF2, CBF3, and CBF4 had log2 fold changes of approximately **9.37, 9.49, 9.63, and 8.76**, respectively. COR47 had a log2 fold change of **2.22**, COR15B was **3.94**, and COR15A was **1.55**.

Therefore, both the CBF transcription factors and the COR genes I examined were **upregulated in the cold-stressed samples**. This agrees with the expected activation of the CBF/COR cold-response pathway.

### Mapping QC and featureCounts

STAR showed very consistent mapping among all six samples. Between **97.29% and 97.51%** of reads mapped uniquely, with an average unique-mapping rate of approximately **97.36%**.

Only approximately **1.01–1.15%** of reads mapped to multiple loci. Approximately **1.48–1.60%** of reads were unmapped because they were classified by STAR as too short, while essentially **0%** were rejected because of excessive mismatches.

I do not consider these values a red flag because the unique-mapping percentage is very high and the results are very similar across all six biological replicates.

A uniquely mapped read has one best genomic alignment. A multimapping read has acceptable alignments to multiple genomic locations, making its origin uncertain. An unmapped read does not produce an acceptable alignment to the reference using the aligner's criteria.

featureCounts assigned approximately **96.18–96.50%** of fragments to annotated genes. Approximately **2.52–2.83%** were classified as multimapping and approximately **0.53–0.72%** were classified as `NoFeature`.

`NoFeature` indicates that an aligned fragment did not overlap a gene feature that could be counted using the supplied annotation. The high and consistent assignment rates suggest that there was no major counting problem.

### PCA and Replicates

The PCA showed very clear grouping by treatment. The three 0 h samples clustered together, while the three 3 h cold-stress samples formed a separate cluster.

PC1 explained **97% of the total variation**, indicating that cold treatment was the major source of expression variation in this dataset. There was no obvious replicate behaving as an outlier.

If a replicate behaved very differently in a real RNA-seq experiment, I would not automatically remove it. I would first investigate the raw-read QC, library quality, mapping statistics, count distributions, sample metadata, contamination, and possible batch effects.

A sample should generally only be removed when there is strong evidence for a technical failure or another defensible reason. Removing a replicate decreases statistical power, changes the estimate of within-group variability, and could bias the differential-expression analysis if the decision is based only on whether the sample supports the expected biological result.

### Effect of Annotation Choice

Gene-level counting depends directly on the supplied genome annotation.

One specific example is annotation completeness. If a gene or exon is missing from the annotation, reads may align correctly to the reference genome but cannot be assigned to that gene by featureCounts. Those reads may instead be classified as `Unassigned_NoFeatures`.

This would reduce the observed count for that gene and could decrease statistical power or prevent it from being detected as significantly differentially expressed.

Annotation choices involving overlapping genes, isoforms, or feature boundaries could also change how reads are assigned and therefore alter which genes are eventually identified as significant.

---

## 25. Main Output Files

### Raw-Read MultiQC

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/01_fastqc/multiqc_report.html
```

### Mapping MultiQC

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/02_star/mapping_multiqc/mapping_multiqc_report.html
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

### Full DESeq2 Results

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_results.csv
```

### Significant DESeq2 Results

```text
/lustre/isaac24/proj/UTK0505/mabdelmo/test4_rnaseq/04_deseq2/star_featurecounts_sig_results.csv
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

## 26. Conclusion

The RNA-seq workflow produced high-quality and consistent alignment and gene-count results.

STAR showed an average unique-mapping rate of approximately **97.36%**, and featureCounts assigned approximately **96.39%** of fragments to annotated genes.

DESeq2 identified **8,163 significantly differentially expressed genes** at `padj < 0.05`, including **4,302 upregulated** and **3,861 downregulated** genes.

The PCA showed nearly complete separation of the 0 h and 3 h samples, with PC1 explaining **97%** of the total variation.

CBF and COR genes were strongly induced during cold stress, consistent with the expected Arabidopsis cold-response pathway.

The additional GO enrichment analysis showed that upregulated genes were enriched for environmental and stress-response processes, while downregulated genes were enriched for photosynthesis, amino-acid metabolism, biosynthetic pathways, plastid organization, and other metabolic processes.

Overall, the results show a strong and coordinated transcriptional response to 3 h of cold stress.