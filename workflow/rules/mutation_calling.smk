# =============================================================================
# Interval Splitting, Scattered Mutect2 Calling & Merging (mutation_calling.smk)
# =============================================================================
# Groups:
#   - `intervals`: `SplitIntervals` (used for WES/panel, WGS coding-only, or
#     full WGS without a pre-built `interval_folder`). Kept separate from
#     `mutect` so scatter jobs remain independently parallelizable.
#   - `mutect`: scattered Mutect2 jobs (`scatter_count` >= 2; default 2 for
#     WES/coding-only, 80 for full WGS). Pack multiple intervals per cluster
#     job via `--group-components mutect=4` (or in `profile/config.yaml`).
#   - `merge_and_filter`: `GatherVCFFiles` and `MergeMutectStats` execute in
#     parallel with `learnReadOrientationModel` followed immediately by
#     `filter_vcf` inside one cluster job.
# =============================================================================


rule SplitIntervals:
    input:
        genome=genome,
        target_file=(
            calling_intervals_bed
            if calling_intervals_bed
            else (wgs_interval_bed if wgs_interval_bed else [])
        ),
    params:
        target_file=(
            "-L {}".format(calling_intervals_bed)
            if calling_intervals_bed
            else ("-L {}".format(wgs_interval_bed) if wgs_interval_bed else "")
        ),
        interval_padding=(
            "--interval-padding {} --interval-merging-rule ALL".format(
                    interval_padding
                )
                if calling_intervals_bed and interval_padding > 0
            else ""
        ),
        scatter_count=scatter_count,
        subdivision_mode=(
            "BALANCING_WITHOUT_INTERVAL_SUBDIVISION"
            if calling_intervals_bed
            else "INTERVAL_SUBDIVISION"
        ),
        intervals_dir=str(wrkdir / "intervals"),
        java_mem=java_mem_mb,
    output:
        interval_files=temp(
            expand(
                wrkdir / "intervals" / "{scatter}-scattered.interval_list",
                scatter=scatter_ids,
            )
        ),
    conda:
        "../envs/gatk.yaml"
    group:
        rule_group("intervals")
    threads: 1
    log:
        logdir / "gatk/splitintervals.log",
    resources:
        mem_mb=4000,
        runtime=60,
    shell:
        "mkdir -p {params.intervals_dir} && "
        "gatk --java-options '-Xmx{params.java_mem}m' SplitIntervals "
        "-R {input.genome} "
        "{params.target_file} "
        "{params.interval_padding} "
        "--subdivision-mode {params.subdivision_mode} "
        "--scatter-count {params.scatter_count} "
        "-O {params.intervals_dir} &> {log}"


def getIntervalFile(wildcards):
    """Resolve pre-built Broad scatter-N interval_list path inside `interval_folder`."""
    idx = str(int(wildcards.scatter) + 1).zfill(2)
    return (
        interval_folder
        / "{}_of_{}".format(idx, scatter_count)
        / "scattered.interval_list"
    )


rule mutect:
    input:
        normal=normal_bam_path if normal else [],
        tumour=tumour_bam_path,
        genome=genome,
        germline=germline,
        interval=(
            getIntervalFile
            if interval_folder
            else wrkdir / "intervals" / "{scatter}-scattered.interval_list"
        ),
        pon=pon if pon else [],
    params:
        normal="-I {}".format(normal_bam_path) if normal else "",
        rg_normal="-normal {}".format(rg_normal) if normal else "",
        pon="-pon {} --genotype-pon-sites true".format(pon) if pon else "",
        add_mutect_params=add_mutect_params,
        java_mem=java_mem_mb,
    output:
        vcf=temp(wrkdir / "tmp" / "unfiltered_{scatter}.vcf"),
        stats=temp(wrkdir / "tmp" / "unfiltered_{scatter}.vcf.stats"),
        f1r2=temp(wrkdir / "tmp" / "f1r2_{scatter}.tar.gz"),
        idx=temp(wrkdir / "tmp" / "unfiltered_{scatter}.vcf.idx"),
    conda:
        "../envs/gatk.yaml"
    group:
        rule_group("mutect")
    threads: mutect_threads
    log:
        logdir / "gatk/mutect_{scatter}.log",
    resources:
        mem_mb=mutect_mem_mb,
        runtime=72 * 60 if is_wgs_full else 48 * 60,
    shell:
        "gatk --java-options '-Xmx{params.java_mem}m' Mutect2 "
        "-R {input.genome} "
        "-I {input.tumour} "
        "{params.normal} "
        "{params.rg_normal} "
        "--germline-resource {input.germline} "
        "--native-pair-hmm-threads {threads} "
        "--genotype-germline-sites true "
        "--f1r2-tar-gz {output.f1r2} "
        "{params.add_mutect_params} "
        "{params.pon} "
        "-L {input.interval} "
        "-O {output.vcf} &> {log}"


rule GatherVCFFiles:
    input:
        idx=expand(
            wrkdir / "tmp" / "unfiltered_{scatter}.vcf.idx",
            scatter=scatter_ids,
        ),
        vcf=expand(
            wrkdir / "tmp" / "unfiltered_{scatter}.vcf",
            scatter=scatter_ids,
        ),
    output:
        vcf=wrkdir / "unfiltered.vcf",
        idx=wrkdir / "unfiltered.vcf.idx",
    params:
        vcf=lambda wc, input: " ".join("-I {}".format(f) for f in input.vcf),
        java_mem=java_mem_mb,
    conda:
        "../envs/gatk.yaml"
    group:
        rule_group("merge_and_filter")
    threads: 1
    log:
        logdir / "gatk/gather_vcf.log",
    resources:
        mem_mb=4000,
        runtime=4 * 60 if is_wgs_full else 2 * 60,
    shell:
        "gatk --java-options '-Xmx{params.java_mem}m' GatherVcfs "
        "{params.vcf} -O {output.vcf} &> {log}"


rule MergeMutectStats:
    input:
        stats=expand(
            wrkdir / "tmp" / "unfiltered_{scatter}.vcf.stats",
            scatter=scatter_ids,
        ),
    output:
        stats=wrkdir / "unfiltered.vcf.stats",
    params:
        stats=lambda wc, input: " ".join("-stats {}".format(f) for f in input.stats),
        java_mem=java_mem_mb,
    conda:
        "../envs/gatk.yaml"
    group:
        rule_group("merge_and_filter")
    threads: 1
    log:
        logdir / "gatk/merge_stats.log",
    resources:
        mem_mb=2000,
        runtime=60,
    shell:
        "gatk --java-options '-Xmx{params.java_mem}m' MergeMutectStats "
        "{params.stats} -O {output.stats} &> {log}"
