# Yeast heat shock RNA-seq

A small RNA-seq pipeline that takes public sequencing reads from yeast (*Saccharomyces cerevisiae*) and finds which genes switch on or off during heat shock.

It runs every step from raw reads to a table of genes: download, quality check, cleaning, counting, and comparing conditions.

## Dataset

- Source: ENA / NCBI project **PRJNA994119**, Illumina HiSeq 4000, single-end 50 bp reads.
- Comparison: normal growth (control) vs heat shock, 2 replicates each. Sample sheet: [`samples.csv`](samples.csv).
- The project also has samples treated with 5-phIAA (an auxin-degron drug), which are left for a later comparison.

| Run | Sample | Condition | Reads | Assigned to genes |
|---|---|---|---|---|
| SRR25248677 | control_A | control | 11,797,269 | 86.6% |
| SRR25248676 | control_B | control | 11,958,075 | 87.4% |
| SRR25248679 | heatshock_A | heat shock | 28,033,552 | 84.4% |
| SRR25248678 | heatshock_B | heat shock | 26,714,638 | 84.3% |

## Pipeline

| Step | Tool | What it does |
|---|---|---|
| 1. Download | `curl` (ENA), `fasterq-dump` (NCBI) | get the raw reads (FASTQ) |
| 2. Quality check | FastQC 0.13 | report on read quality, GC content, adapters |
| 3. Cleaning | fastp 1.4 | trim low-quality ends, remove bad reads |
| 4. Counting | salmon 2.12 | match reads to the 6,027 yeast coding sequences and count reads per gene |
| 5. Comparison | Python, pandas, Biopython ([`scripts/merge_counts.py`](scripts/merge_counts.py)) | one table of all genes with names, TPM per sample and heat shock / control fold change |

Gene sequences: NCBI yeast reference genome R64 (`GCF_000146045.2_R64_cds_from_genomic.fna`).

## How to run

Software is installed with conda in two environments: `rnaseq` (FastQC, fastp, salmon) and `bioinfo` (Python, pandas, Biopython).

    conda create -n rnaseq -c conda-forge -c bioconda fastqc fastp salmon
    conda activate rnaseq

    # quality check
    fastqc --outdir results/fastqc data/raw/*.fastq.gz

    # clean and count each sample
    for run in SRR25248677 SRR25248676 SRR25248679 SRR25248678
    do
    fastp -i data/raw/$run.fastq.gz -o data/clean/$run.fastq.gz --html results/fastp/$run.html --json results/fastp/$run.json --cut_front --cut_tail
    done

    salmon index -t ref/yeast_cds.fna -i ref/salmon_index -k 25
    for run in SRR25248677 SRR25248676 SRR25248679 SRR25248678
    do
    salmon quant -i ref/salmon_index -l A -r data/clean/$run.fastq.gz -p 4 -o results/salmon/$run
    done

    # combine and compare
    conda activate bioinfo
    python scripts/merge_counts.py

Raw data, references and results are not stored in this repository (see `.gitignore`); the commands above recreate them.

## Quality control

- All samples: 50 bp reads, 41% GC (matching the 40.2% average of yeast coding genes), no adapters detected.
- fastp kept more than 99.99% of reads in every sample.
- Duplication (65 to 75%) and uneven base content in the first ~10 bases are flagged by FastQC but are normal for RNA-seq.
- Heat shock samples were sequenced about 2.3x deeper than controls, so samples are compared with TPM, which corrects for sequencing depth and gene length.
- Salmon detected a stranded library (SR).

**A data note:** the three files downloaded from ENA had the same quality score (Q30) on every base, so their quality information was simplified. The fourth sample, downloaded from NCBI because ENA was very slow, kept the original varying scores. This only affects quality reports, not gene counting.

## Results

Heat shock causes a strong, clear response that matches the known yeast **Environmental Stress Response** (Gasch et al., 2000).

**Most increased in heat shock** (TPM average, fold change):

| Gene | Control | Heat shock | Fold change | Role |
|---|---|---|---|---|
| TMA10 | 41 | 30,652 | 731x | stress-response protein |
| HSP26 | 8 | 4,043 | 450x | small heat shock protein (chaperone) |
| SSA4 | 6 | 2,841 | 399x | Hsp70 chaperone |
| BTN2 | 13 | 3,119 | 228x | stress-response protein |
| HSP42 | 21 | 3,270 | 151x | small heat shock protein |
| TSL1 | 2 | 359 | 112x | trehalose synthesis (stress-protective sugar) |
| HSP78 | 9 | 1,125 | 110x | chaperone |
| HSP12 | 196 | 10,818 | 55x | membrane-protecting heat shock protein |

**Most decreased in heat shock:** mostly genes for building ribosomes (NSR1, ALB1, NOG1, NOG2, RLP24, REI1, CIC1, PUF6) and the phosphate transporter PHO84, all down 25 to 100x. Under stress, the cells pause growth and redirect resources to protection.

The most highly expressed gene overall is **TDH3** (glycolysis), followed by other glycolysis, fermentation and translation genes, as expected for growing yeast.

## Limitations and next steps

- Only 2 replicates per group, and fold changes are not yet tested statistically. Next: DESeq2 for proper differential expression.
- Automate the whole pipeline with Snakemake.
- Combine all reports with MultiQC.
- Add the 5-phIAA samples.

## About

Built by Tomer, a biotechnology student at the Technion, as part of a bioinformatics self-study project.
