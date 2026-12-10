__author__ = "Jonas Almlöf"
__copyright__ = "Copyright 2026, Jonas Almlöf"
__email__ = "jonas.almlof@scilifelab.uu.se"
__license__ = "GPL-3"


rule jumblecnv_run:
    input:
        bam="alignment/samtools_merge_bam/{sample}_{type}.bam",
        bai="alignment/samtools_merge_bam/{sample}_{type}.bam.bai",
        vcf="snv_indels/bcbio_variation_recall_ensemble/{sample}_{type}.germline.vcf",
    output:
        cnv_png=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.png"),
        cnvkit_bins=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.cnr"),
        cnvkit_segments=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.cns"),
        cn_variability=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.cn_variability.csv"),
        hrd_csv=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.jumble_hrd.csv"),
        hrd_png=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.jumble_hrd.png"),
        jumble_bins=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.jumble.csv"),
        manifest=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.manifest.tsv"),
        qc_csv=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.qc.csv"),
        seg=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.seg"),
        snps=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.jumble_snps.csv"),
    params:
        extra=config.get("jumblecnv_run", {}).get("extra", ""),
        reference=config.get("jumblecnv_run", {}).get("normal_reference", ""),
    log:
        "cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.output.log",
    benchmark:
        repeat(
            "cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.output.benchmark.tsv",
            config.get("jumblecnv_run", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("jumblecnv_run", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("jumblecnv_run", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("jumblecnv_run", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("jumblecnv_run", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("jumblecnv_run", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("jumblecnv_run", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("jumblecnv_run", {}).get("container", config["default_container"])
    message:
        "{rule}: Call CNVs and score HRD with JumbleCNV on {input.bam}"
    shell:
        "(OMP_NUM_THREADS={threads} "
        "MKL_NUM_THREADS={threads} "
        "Rscript /JumbleCNV/jumble-run.R "
        "-r {params.reference} "
        "-b {input.bam} "
        "-v {input.vcf} "
        "-p {wildcards.sample}_{wildcards.type} "
        "-o $(dirname {output.hrd_csv}) "
        "{params.extra}) &> {log}"
