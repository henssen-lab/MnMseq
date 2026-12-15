#Snakemake workflow for trimming and mapping single micronucleus seq data. Aligns to hg38.

#snakemake --snakefile mapping.smk --profile=cubi-v1 -j 18 -k -p -n

#please specify with trailing "/"
LOGDIR = ''
INPUT_FASTQ_DIR = ''
OUT_DIR = ''

REFERENCE = 'GRCh38.primary_assembly.canonical.EBV.fa'




SAMPLES = []
for root, dirs, files in os.walk(INPUT_FASTQ_DIR, topdown=False):
    for name in files:
        if os.path.join(root, name).endswith('_L001_R1_001.fastq.gz'):
            SAMPLES.append(os.path.join(root, name).removesuffix('_L001_R1_001.fastq.gz').removeprefix(INPUT_FASTQ_DIR))

print(SAMPLES)



rule all:
    input:
        expand(OUT_DIR + '{sample}/{sample}_L001_R1_001_val_1.fq.gz', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/{sample}_L001_R2_001_val_2.fq.gz', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}.bam', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}.bam.bai', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_rg.bam', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_rg.bam.bai', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_dedup.bam', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_dedup_metrics.txt', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_dedup.bam.bai', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_dedup.bam.bw', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_dedup.500000.cn', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_dedup.haplotagged.bam', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_dedup.haplotagged.bam.bai', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_dedup.2mb.phasing', sample=SAMPLES),
        expand(OUT_DIR + '{sample}/sorted_{sample}_dedup.500kb.phasing', sample=SAMPLES)

rule trim:
    threads: 8
    resources:
        mem='64G',
        time='4:00:00',
    input:
        read1= INPUT_FASTQ_DIR + '{sample}_L001_R1_001.fastq.gz',
        read2= INPUT_FASTQ_DIR + '{sample}_L001_R2_001.fastq.gz',
    params:
        out_dir=OUT_DIR + '{sample}/'
    output:
        read1=OUT_DIR + '{sample}/{sample}_L001_R1_001_val_1.fq.gz',
        read2=OUT_DIR + '{sample}/{sample}_L001_R2_001_val_2.fq.gz'
    shell:
        'trim_galore --nextseq 20 --phred33 --illumina --paired -j 8 -o {params.out_dir} {input.read1} {input.read2}'

rule bwa:
    input:
        read1=OUT_DIR + '{sample}/{sample}_L001_R1_001_val_1.fq.gz',
        read2=OUT_DIR + '{sample}/{sample}_L001_R2_001_val_2.fq.gz',
        genome= REFERENCE
    output:
        sam=temp(OUT_DIR + '{sample}/{sample}.sam')
    resources:
        mem="64G",
        time="4:00:00",
    threads: 16
    log: LOGDIR + "{sample}_bwamem.log"
    shell:
        'bwa mem -q -t {threads} {input.genome} {input.read1} {input.read2} > {output.sam} 2>{log}'

rule coordinate_sort:
    input:
        sam=OUT_DIR + '{sample}/{sample}.sam'
    output:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}.bam'
    resources:
        mem="32G",
        time="4:00:00",
    threads: 8
    log: LOGDIR + "{sample}_sort.log"
    shell:
        'samtools sort -@ {threads} -o  {output.sorted_bam} {input.sam} 2>{log}'

rule index_sorted_bam:
    input:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}.bam'
    output:
        sorted_bam_idx=OUT_DIR + '{sample}/sorted_{sample}.bam.bai'
    log: LOGDIR + "{sample}_idx_sorted.log"
    resources:
        mem="32G",
        time="04:00:00",
    threads: 3
    shell:
        'samtools index {input.sorted_bam} 2>{log}'

rule add_rg:
    input:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}.bam'
    output:
        sorted_bam_rg=OUT_DIR + '{sample}/sorted_{sample}_rg.bam'
    params:
        name="{sample}"
    log: LOGDIR + "{sample}_addrg_sorted.log"
    resources:
        mem="32G",
        time="04:00:00",
    threads: 3
    shell:
        'samtools addreplacerg -r "@RG\tID:RG1\tSM:{params.name}\tPL:Illumina" -o {output.sorted_bam_rg} {input.sorted_bam} 2>{log}'


rule index_sorted_bam_rg:
    input:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}_rg.bam'
    output:
        sorted_bam_idx=OUT_DIR + '{sample}/sorted_{sample}_rg.bam.bai'
    log: LOGDIR + "{sample}_idx_sorted_rg.log"
    resources:
        mem="32G",
        time="04:00:00",
    threads: 3
    shell:
        'samtools index {input.sorted_bam} 2>{log}'

rule mark_dup:
    input:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}_rg.bam',
        sorted_bam_idx=OUT_DIR + '{sample}/sorted_{sample}_rg.bam.bai'
    output:
        deduped_bam=OUT_DIR + '{sample}/sorted_{sample}_dedup.bam',
        dup_metrics=OUT_DIR + '{sample}/sorted_{sample}_dedup_metrics.txt'
    log: LOGDIR + "{sample}_dedup.log"
    resources:
        mem="64G",
        time="4:00:00",
    threads: 8
    shell:
        'picard MarkDuplicates VALIDATION_STRINGENCY=SILENT INPUT={input.sorted_bam} OUTPUT={output.deduped_bam} ASSUME_SORTED=TRUE METRICS_FILE={output.dup_metrics} REMOVE_DUPLICATES=TRUE 2>{log}'

rule index_sorted_bam_dedup:
    input:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}_dedup.bam'
    output:
        sorted_bam_idx=OUT_DIR + '{sample}/sorted_{sample}_dedup.bam.bai'
    log: LOGDIR + "{sample}_idx_sorted_dedup.log"
    resources:
        mem="32G",
        time="04:00:00",
    threads: 3
    shell:
        'samtools index {input.sorted_bam} 2>{log}'


rule coverage:
    input:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}_dedup.bam',
        sorted_bam_idx=OUT_DIR + '{sample}/sorted_{sample}_dedup.bam.bai'
    output:
        sorted_bam_covearge=OUT_DIR + '{sample}/sorted_{sample}_dedup.bam.bw'
    log: LOGDIR + "{sample}_idx_sorted_dedup.log"
    resources:
        mem="32G",
        time="04:00:00",
    threads: 3
    shell:
        'bamCoverage -b {input.sorted_bam} -o {output.sorted_bam_covearge}  2>{log}'


rule copynumber:
    input:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}_dedup.bam',
        sorted_bam_idx=OUT_DIR + '{sample}/sorted_{sample}_dedup.bam.bai'
    output:
        OUT_DIR + '{sample}/sorted_{sample}_dedup.500000.cn'
    log: LOGDIR + "{sample}_copynumber.log"
    resources:
        mem="32G",
        time="012:00:00",
    threads: 3
    shell:
        'python MNMseq_WGS_cnv.py --file {input.sorted_bam} --binsize 500000 --output {output} 2>{log}'



rule haplotag:
    input:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}_dedup.bam',
        sorted_bai=OUT_DIR + '{sample}/sorted_{sample}_dedup.bam.bai'
    output:
        OUT_DIR + '{sample}/sorted_{sample}_dedup.haplotagged.bam'
    log: LOGDIR + "{sample}_haplotag.log"
    resources:
        mem="32G",
        time="012:00:00",
    threads: 3
    shell:
        'whatshap haplotag -o {output} --reference GRCh38.primary_assembly.canonical.EBV.fa RPE-1.finalHaplotype.vcf.gz {input.sorted_bam} --ignore-read-groups --skip-missing-contigs 2>{log}'



rule index_haplotag:
    input:
        OUT_DIR + '{sample}/sorted_{sample}_dedup.haplotagged.bam'
    output:
        OUT_DIR + '{sample}/sorted_{sample}_dedup.haplotagged.bam.bai'
    log: LOGDIR + "{sample}_haplotag_index.log"
    resources:
        mem="32G",
        time="012:00:00",
    threads: 3
    shell:
        'samtools index {input}'


rule phasing_2mb:
    input:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}_dedup.haplotagged.bam',
        sorted_bai=OUT_DIR + '{sample}/sorted_{sample}_dedup.haplotagged.bam.bai'
    output:
        OUT_DIR + '{sample}/sorted_{sample}_dedup.2mb.phasing'
    log: LOGDIR + "{sample}_phasing_2mb.log"
    resources:
        mem="32G",
        time="012:00:00",
    threads: 3
    shell:
        'python phasing.py --file {input.sorted_bam} --binsize 2000000 --output {output} 2>{log}'


rule phasing_500kb:
    input:
        sorted_bam=OUT_DIR + '{sample}/sorted_{sample}_dedup.haplotagged.bam',
        sorted_bai=OUT_DIR + '{sample}/sorted_{sample}_dedup.haplotagged.bam.bai'
    output:
        OUT_DIR + '{sample}/sorted_{sample}_dedup.500kb.phasing'
    log: LOGDIR + "{sample}_phasing_500kb.log"
    resources:
        mem="32G",
        time="012:00:00",
    threads: 3
    shell:
        'python phasing.py --file {input.sorted_bam} --binsize 500000 --output {output} 2>{log}'


