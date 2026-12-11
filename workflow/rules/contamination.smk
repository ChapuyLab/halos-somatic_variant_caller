# =============================================================================
# Contamination Estimation & Sample Fingerprint QC Rules (contamination.smk)
# =============================================================================
# Groups:
#   - `contamination`: `pileupSummaries` (tumor + optional matched normal in
#     parallel) -> `CalculateContamination` inside a single SLURM allocation.
#   - `fingerprint`: `CrossCheckFingerprint` for matched tumor-normal pairs only
#     (automatically bypassed in tumor-only and fake-normal modes).
# =============================================================================


def getBAM(wildcards):
    """Resolve `{sample}` wildcard to the configured normal or tumour BAM/CRAM path."""
    if normal and wildcards.sample == normal:
        return normal_bam_path
    if wildcards.sample == tumour:
        return tumour_bam_path
    raise ValueError(
        "Unexpected sample wildcard '{}' (expected tumour='{}' or normal='{}').".format(
            wildcards.sample, tumour, normal
        )
    )


rule pileupSummaries:
    input:
        bam=getBAM,
        genome=genome,
        variant=common_biallelic,
    output:
        table=wrkdir / "{sample}.pileup.table",
    params:
        java_mem=java_mem_mb,
    conda:
        "../envs/gatk.yaml"
    group:
        rule_group("contamination")
    threads: 1
    log:
        logdir / "gatk/{sample}_pileup.log",
    resources:
        mem_mb=4000,
        runtime=12 * 60 if is_wgs_full else 6 * 60,
    shell:
        "gatk --java-options '-Xmx{params.java_mem}m' GetPileupSummaries "
        "-R {input.genome} "
        "-I {input.bam} "
        "-V {input.variant} "
        "-L {input.variant} "
        "-O {output.table} &> {log}"


rule CalculateContamination:
    input:
        tumour=wrkdir / "{}.pileup.table".format(tumour),
        normal=(
            wrkdir / "{}.pileup.table".format(normal)
            if normal and not fake_normal
            else []
        ),
    output:
        table=wrkdir / "contamination.table",
        tumour_segments=wrkdir / "tumour.segments",
    params:
        matched=(
            "-matched {}".format(wrkdir / "{}.pileup.table".format(normal))
            if normal and not fake_normal
            else ""
        ),
        java_mem=java_mem_mb,
    conda:
        "../envs/gatk.yaml"
    group:
        rule_group("contamination")
    threads: 1
    log:
        logdir / "gatk/calculatecontamination.log",
    resources:
        mem_mb=4000,
        runtime=2 * 60,
    shell:
        "gatk --java-options '-Xmx{params.java_mem}m' CalculateContamination "
        "-I {input.tumour} "
        "{params.matched} "
        "-O {output.table} "
        "--tumor-segmentation {output.tumour_segments} &> {log}"


rule CrossCheckFingerprint:
    input:
        normal=normal_bam_path if normal else [],
        tumour=tumour_bam_path,
        haplotypemap=haplotypemap if haplotypemap else [],
        genome=genome,
    params:
        LOD=LOD,
        expect_all_groups_to_match=expect_all_groups_to_match,
        java_mem=java_mem_mb,
    output:
        crosscheckmetricsfile=wrkdir / "{}.crosscheck_metrics".format(output_prefix),
    conda:
        "../envs/gatk.yaml"
    group:
        rule_group("fingerprint")
    threads: 1
    log:
        logdir / "gatk/crosscheckfingerprint.log",
    resources:
        mem_mb=4000,
        runtime=8 * 60 if is_wgs_full else 4 * 60,
    shell:
        "gatk --java-options '-Xmx{params.java_mem}m' CrosscheckFingerprints "
        "-I {input.tumour} "
        "-I {input.normal} "
        "-O {output.crosscheckmetricsfile} "
        "-H {input.haplotypemap} "
        "--LOD {params.LOD} "
        "--EXPECT_ALL_GROUPS_TO_MATCH {params.expect_all_groups_to_match} "
        "--EXIT_CODE_WHEN_MISMATCH 0 "
        "--EXIT_CODE_WHEN_NO_VALID_CHECKS 0 "
        "--CROSSCHECK_BY SAMPLE "
        "-R {input.genome} &> {log}"
