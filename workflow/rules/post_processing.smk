# =============================================================================
# Read Orientation Bias Modeling & Mutect2 Filtering (post_processing.smk)
# =============================================================================
# Both rules join the `merge_and_filter` group alongside `GatherVCFFiles` and
# `MergeMutectStats`, executing all three scatter-merge/F1R2 steps in parallel
# followed immediately by `FilterMutectCalls` in a single SLURM job.
#
# Downstream annotation, deTiN rescue, MAF conversion, and BLAT filtering live
# in `halos-mutational-postprocessing-pipeline`.
# =============================================================================


rule learnReadOrientationModel:
    input:
        f1r2=expand(
            wrkdir / "tmp" / "f1r2_{scatter}.tar.gz",
            scatter=scatter_ids,
        ),
    output:
        table=wrkdir / "read-orientation-model.tar.gz",
    params:
        f1r2=lambda wc, input: " ".join("-I {}".format(f) for f in input.f1r2),
        java_mem=java_mem_mb,
    conda:
        "../envs/gatk.yaml"
    group:
        rule_group("merge_and_filter")
    threads: 1
    log:
        logdir / "gatk/readorientation.log",
    resources:
        mem_mb=orientation_mem_mb,
        runtime=12 * 60 if is_wgs_full else 4 * 60,
    shell:
        "gatk --java-options '-Xmx{params.java_mem}m' LearnReadOrientationModel "
        "{params.f1r2} -O {output.table} &> {log}"


rule filter_vcf:
    input:
        vcf=wrkdir / "unfiltered.vcf",
        stats=wrkdir / "unfiltered.vcf.stats",
        idx=wrkdir / "unfiltered.vcf.idx",
        contamination_table=wrkdir / "contamination.table",
        tumour_segments=wrkdir / "tumour.segments",
        read_orientation_model=wrkdir / "read-orientation-model.tar.gz",
        genome=genome,
    output:
        vcf=wrkdir / "{}_filtered.vcf".format(output_prefix),
        idx=wrkdir / "{}_filtered.vcf.idx".format(output_prefix),
        stats=wrkdir / "{}_filtered.vcf.filteringStats.tsv".format(output_prefix),
    params:
        filter_mutect_extra=filter_mutect_extra,
        java_mem=java_mem_mb,
    conda:
        "../envs/gatk.yaml"
    group:
        rule_group("merge_and_filter")
    threads: 1
    log:
        logdir / "gatk/filter_vcf.log",
    resources:
        mem_mb=8000,
        runtime=12 * 60 if is_wgs_full else 4 * 60,
    shell:
        "gatk --java-options '-Xmx{params.java_mem}m' FilterMutectCalls "
        "-V {input.vcf} "
        "-O {output.vcf} "
        "-R {input.genome} "
        "--contamination-table {input.contamination_table} "
        "--tumor-segmentation {input.tumour_segments} "
        "--ob-priors {input.read_orientation_model} "
        "{params.filter_mutect_extra} &> {log}"
