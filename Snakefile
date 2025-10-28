import os
from pathlib import Path

configfile: "config.yaml"


SAMPLES = config["samples"]
THREADS = config["threads"]
REF = config["ref_genome"]
GTF = config.get("gtf", "")  # RNA-Seq 
VARIANT = config["variant"]
ADAPTERS = config["adapters"]
OUTDIR = config["outdir"]

# output
rule all:
    input:
        expand(OUTDIR + "/{sample}/final_report.txt", sample=SAMPLES)

# FastQC
rule fastqc:
    input:
        r1 = "fastq/{sample}_R1.fastq.gz",
        r2 = "fastq/{sample}_R2.fastq.gz"
    output:
        html_r1 = OUTDIR + "/{sample}/qc/{sample}_R1_fastqc.html",
        html_r2 = OUTDIR + "/{sample}/qc/{sample}_R2_fastqc.html"
    threads: THREADS
    shell:
        """
        mkdir -p {OUTDIR}/{wildcards.sample}/qc
        fastqc -o {OUTDIR}/{wildcards.sample}/qc/ -t {threads} {input.r1} {input.r2}
        """

# Trimmomatic
rule trimmomatic:
    input:
        r1 = "fastq/{sample}_R1.fastq.gz",
        r2 = "fastq/{sample}_R2.fastq.gz"
    output:
        r1_paired = temp(OUTDIR + "/{sample}/trim/{sample}_R1_paired.fastq.gz"),
        r1_unpaired = temp(OUTDIR + "/{sample}/trim/{sample}_R1_unpaired.fastq.gz"),
        r2_paired = temp(OUTDIR + "/{sample}/trim/{sample}_R2_paired.fastq.gz"),
        r2_unpaired = temp(OUTDIR + "/{sample}/trim/{sample}_R2_unpaired.fastq.gz")
    threads: THREADS
    shell:
        """
        mkdir -p {OUTDIR}/{wildcards.sample}/trim
        java -jar trimmomatic-0.39.jar PE -threads {threads} {input.r1} {input.r2} {output.r1_paired} {output.r1_unpaired} {output.r2_paired} {output.r2_unpaired} ILLUMINACLIP:{ADAPTERS}:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
        """

# ：BWA  + GATK
if VARIANT == "dna":
    rule align_bwa:
        input:
            r1 = rules.trimmomatic.output.r1_paired,
            r2 = rules.trimmomatic.output.r2_paired
        output:
            bam = OUTDIR + "/{sample}/align/{sample}.bam"
        threads: THREADS
        shell:
            """
            mkdir -p {OUTDIR}/{wildcards.sample}/align
            bwa mem -t {threads} {REF} {input.r1} {input.r2} | samtools sort -@ {threads} -o {output.bam} -
            samtools index {output.bam}
            samtools markdup {output.bam} {output.bam}.dedup && mv {output.bam}.dedup {output.bam} && samtools index {output.bam}
            """

    rule gatk_haplotypecaller:
        input:
            bam = rules.align_bwa.output.bam
        output:
            vcf = OUTDIR + "/{sample}/variants/{sample}.vcf"
        threads: 1  # GATK
        shell:
            """
            mkdir -p {OUTDIR}/{wildcards.sample}/variants
            gatk HaplotypeCaller -R {REF} -I {input.bam} -O {output.vcf} --standard-min-confidence-threshold-for-calling 20 -ERC GVCF
            """

    rule gatk_filter:
        input:
            vcf = rules.gatk_haplotypecaller.output.vcf
        output:
            filtered_vcf = OUTDIR + "/{sample}/variants/{sample}_filtered.vcf"
        shell:
            """
            gatk VariantFiltration -R {REF} -V {input.vcf} -O {output.filtered_vcf} --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0" --filter-name "low_quality"
            """

    rule dna_report:
        input:
            filtered_vcf = rules.gatk_filter.output.filtered_vcf
        output:
            report = OUTDIR + "/{sample}/final_report.txt"
        shell:
            """
            bcftools stats {input.filtered_vcf} > {output.report}
            echo "DNA-Seq OK: {wildcards.sample}" >> {output.report}
            """

# RNA-Seq ：STAR  + featureCounts
else:  # VARIANT == "rna"
    # STAR index
    rule star_index:
        input:
            ref = REF,
            gtf = GTF
        output:
            index = directory(OUTDIR + "/star_index/")
        threads: THREADS
        shell:
            """
            mkdir -p {output.index}
            STAR --runThreadN {threads} --runMode genomeGenerate --genomeDir {output.index} --genomeFastaFiles {input.ref} --sjdbGTFfile {input.gtf} --sjdbOverhang 99
            """

    rule align_star:
        input:
            index = rules.star_index.output.index,
            r1 = rules.trimmomatic.output.r1_paired,
            r2 = rules.trimmomatic.output.r2_paired
        output:
            bam = OUTDIR + "/{sample}/align/{sample}.bam"
        threads: THREADS
        shell:
            """
            mkdir -p {OUTDIR}/{wildcards.sample}/align
            STAR --genomeDir {input.index} --readFilesIn {input.r1} {input.r2} --runThreadN {threads} --outFileNamePrefix {OUTDIR}/{wildcards.sample}/align/{wildcards.sample}_ --outSAMtype BAM SortedByCoordinate --outSAMattributes All
            mv {OUTDIR}/{wildcards.sample}/align/{wildcards.sample}_Aligned.sortedByCoord.out.bam {output.bam}
            samtools index {output.bam}
            """

    rule featurecounts:
        input:
            bam = rules.align_star.output.bam,
            gtf = GTF
        output:
            counts = OUTDIR + "/{sample}/counts/{sample}_counts.txt"
        threads: THREADS
        shell:
            """
            mkdir -p {OUTDIR}/{wildcards.sample}/counts
            featureCounts -a {input.gtf} -o {output.counts} -T {threads} -p -B -C -M -O {input.bam}
            """

    rule rna_report:
        input:
            counts = rules.featurecounts.output.counts
        output:
            report = OUTDIR + "/{sample}/final_report.txt"
        shell:
            """
            echo "RNA-Seq OK: {wildcards.sample}" > {output.report}
            echo "gene count: {input.counts}" >> {output.report}
            
            """

#FASTQ under fastq/ 
