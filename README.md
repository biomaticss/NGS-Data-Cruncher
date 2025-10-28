# NGS-Data-Cruncher


[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A51.0-brightgreen.svg)](https://snakemake.readthedocs.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

This is a **Snakemake**-based NGS (Next-Generation Sequencing) data analysis workflow supporting **multi-sample parallel processing**. It includes two variants:
- **DNA-Seq**: For variant detection (SNP/Indel Calling), based on BWA + GATK.
- **RNA-Seq**: For transcript expression quantification, based on **STAR** alignment + **featureCounts** counting.

Suitable for human genome (hg38) or other references. Easily extensible to HPC clusters.

## Features
- **Parallel Processing**: Automatically utilizes multi-cores, supporting multiple samples (e.g., 10+ samples).
- **Modular**: Switch between DNA/RNA variants via `config.yaml`.
- **Quality Control**: Integrates FastQC and Trimmomatic.
- **Reproducible**: Snakemake ensures consistent results, with Conda environment support.
- **Outputs**: QC reports, BAM files, VCF (DNA), or count tables (RNA).

## Requirements
- **System**: Linux/Unix (Ubuntu recommended).
- **Tools**: Install via Conda (see Installation section).
- **Input**: Paired-end FASTQ files (e.g., `sample1_R1.fastq.gz`), reference genome FASTA, and GTF (RNA required).
- **Resources**: >16GB RAM per sample, SSD storage.

## Installation
1. Clone the repository:
   ```
   git clone https://github.com/yourusername/ngs-pipeline.git
   cd ngs-pipeline
   ```

2. Create Conda environment:
   ```
   conda create -n ngs-pipeline -c bioconda -c conda-forge snakemake=8.16.0 star=2.7.10b trimmomatic=0.39 bwa samtools gatk4 subread=2.0.6 fastqc bcftools
   conda activate ngs-pipeline
   ```

3. Download reference files (hg38 example):
   - FASTA: Download from [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/) `hg38.fa.gz` and unzip.
   - GTF: Download from [GENCODE](https://www.gencodegenes.org/human/) `gencode.v44.annotation.gtf.gz` and unzip.
   - Adapters: Trimmomatic includes `TruSeq3-PE-2.fa`.

   Place files in the repository root and update `config.yaml`.

## Configuration
Edit `config.yaml`:
```yaml
samples:  # Your sample list
  - sample1
  - sample2

threads: 8  # CPU threads
ref_genome: hg38.fa
gtf: gencode.v44.annotation.gtf  # RNA-Seq specific
variant: rna  # 'dna' or 'rna'
outdir: results
```

- Input FASTQ: Place in `fastq/` directory (auto-named `{sample}_R{1,2}.fastq.gz`).

## Usage
1. **Run the Pipeline**:
   ```
   snakemake --cores 8 --use-conda --rerun-incomplete
   ```
   - `--cores N`: Parallel threads.
   - `--dry-run`: Preview rules.
   - DNA-Seq: Outputs VCF in `results/{sample}/variants/`.
   - RNA-Seq: Outputs counts in `results/{sample}/counts/`, report in `results/{sample}/final_report.txt`.

2. **View Results**:
   - QC: `results/{sample}/qc/*.html` (open in browser).
   - BAM Visualization: Load with IGV.
   - RNA Counts: Use DESeq2/R for differential expression (not integrated, extensible).

3. **Cluster Run** (optional, SLURM example):
   ```
   snakemake --cluster "sbatch -A {cluster.account} -c {cluster.cores} -p {cluster.partition} -t {cluster.time} -o {cluster.out} -e {cluster.err}" --jobs 100 --latency-wait 60
   ```

## Output Structure
```
results/
├── sample1/
│   ├── qc/          # FastQC reports
│   ├── trim/        # Trimmed FASTQ (temp)
│   ├── align/       # BAM files
│   ├── variants/    # VCF (DNA)
│   │   └── sample1_filtered.vcf
│   └── counts/      # Count tables (RNA)
│       └── sample1_counts.txt
└── sample2/         # ... (parallel)
    └── final_report.txt
```

## Troubleshooting
- **Error: Tool not found**: Ensure Conda environment is activated, check paths.
- **Out of memory**: Reduce `threads` or use `--resources mem_mb=32000`.
- **STAR index failure**: Check GTF compatibility (`--sjdbOverhang = read_length-1`).
- **Logs**: Snakemake generates `.snakemake/log/`.

## Extensions
- **Add HISAT2/HTSeq**: Modify RNA rules in Snakefile (e.g., `hisat2 -p {threads} ... | htseq-count`).
- **Downstream Analysis**: Integrate R rules for DESeq2 (differential expression).
- **Single-end Data**: Adjust Trimmomatic/alignment to SE mode.
- **Customization**: Snakemake is easy to modify; see [docs](https://snakemake.readthedocs.io/).

## Contributing & Issues
PRs welcome! For bugs or feature requests, open an Issue.

## License
MIT License - see [LICENSE](LICENSE).

---
```
