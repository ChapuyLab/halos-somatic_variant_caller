# =============================================================================
# Shared Configuration Parsing, Mode Resolution & Helpers (common.smk)
# =============================================================================
# Loaded first by Snakefile; parses and validates configuration keys, resolves
# calling mode (WES/panel, WGS coding-only via GENCODE v19, or full WGS),
# scales resources accordingly, and provides cluster job-grouping helpers.
# =============================================================================

from pathlib import Path


# -----------------------------------------------------------------------------
# Config Coercion Helpers
# -----------------------------------------------------------------------------


def cfg_bool(key, default=False):
    """Safely interpret a config key as a boolean (handles YAML bools and strings)."""
    val = config.get(key, default)
    if val is None:
        return default
    if isinstance(val, bool):
        return val
    if isinstance(val, str):
        s = val.strip().lower()
        if s == "":
            return default
        if s in ("1", "true", "yes", "on"):
            return True
        if s in ("0", "false", "no", "off"):
            return False
        raise ValueError("Invalid boolean value for '{}': {!r}".format(key, val))
    return bool(val)


def cfg_str(key, default=""):
    """Safely interpret a config key as a stripped string, returning default if empty/None."""
    val = config.get(key, None)
    if val is None or val is False:
        return default
    s = str(val).strip()
    return s if s else default


def cfg_int(key, default=None):
    """Safely interpret a config key as an integer, returning default if empty/None."""
    val = config.get(key, None)
    if val is None or val == "":
        return default
    return int(val)


def resolve_repo_path(raw_path):
    """Resolve relative paths against the repository root if present there."""
    p = Path(raw_path)
    if not p.is_absolute():
        repo_p = Path(workflow.basedir).parent / p
        if repo_p.exists():
            return str(repo_p)
    return str(p)


# -----------------------------------------------------------------------------
# Working & Logging Directories
# -----------------------------------------------------------------------------

_raw_workdir = cfg_str("workdir")
if not _raw_workdir:
    raise ValueError("Please define a non-empty 'workdir' in config.")
wrkdir = Path(_raw_workdir)

_raw_logdir = cfg_str("logdir")
if _raw_logdir:
    _ld = Path(_raw_logdir)
    logdir = _ld if _ld.is_absolute() else (wrkdir / _ld)
else:
    logdir = wrkdir / "logs"


# -----------------------------------------------------------------------------
# Sample Information & BAM/CRAM Path Resolution
# -----------------------------------------------------------------------------

pid = cfg_str("pid")
if not pid:
    raise ValueError("Please define a non-empty 'pid' in config.")

tumour = cfg_str("tumour_sample")
if not tumour:
    raise ValueError("Please define a non-empty 'tumour_sample' in config.")

normal = cfg_str("normal_sample") or None
fake_normal = cfg_bool("fake_normal", False)

if fake_normal:
    if not normal:
        raise ValueError(
            "'fake_normal: true' requires 'normal_sample' (and 'rg_normal') to be defined."
        )
    print("Running with a fake normal")
elif normal is None:
    print("Using tumour-only mode")

tumour_bam_file = cfg_str("tumour_bam_file") or False
normal_bam_file = cfg_str("normal_bam_file") or False

tumour_bam_path = (
    Path(tumour_bam_file)
    if tumour_bam_file
    else (wrkdir / "alignments" / "{}.bam".format(tumour))
)
normal_bam_path = (
    (
        Path(normal_bam_file)
        if normal_bam_file
        else (wrkdir / "alignments" / "{}.bam".format(normal))
    )
    if normal
    else None
)

rg_tumour = cfg_str("rg_tumour") or None
rg_normal = cfg_str("rg_normal") or None

if normal and not rg_normal:
    raise ValueError(
        "Config requires 'rg_normal' (normal BAM @RG SM tag) when 'normal_sample' is set."
    )

output_prefix = (
    "{}_{}_{}".format(pid, tumour, normal) if normal else "{}_{}".format(pid, tumour)
)


# -----------------------------------------------------------------------------
# Reference Genome & Mutect2 Resource Databases
# -----------------------------------------------------------------------------

genome = cfg_str("genome")
if not genome:
    raise ValueError("Please provide a 'genome' FASTA file in config.")

germline = cfg_str("germline")
if not germline:
    raise ValueError("Please define a 'germline' (gnomAD) VCF file in config.")

common_biallelic = cfg_str("common_biallelic")
if not common_biallelic:
    raise ValueError("Please define a 'common_biallelic' VCF file in config.")

pon = cfg_str("pon") or False
if not pon:
    if normal is None:
        print(
            "WARNING: Running tumour-only mode without a Panel of Normals ('pon'). "
            "A PoN is strongly recommended to suppress technical/FFPE artifacts."
        )
    else:
        print("Pipeline will be run without a panel of normals")

add_mutect_params = cfg_str("add_mutect_params")
filter_mutect_extra = cfg_str("filter_mutect_extra")


# -----------------------------------------------------------------------------
# Calling Mode & Scatter Interval Configuration
# -----------------------------------------------------------------------------
# Mutect2 ALWAYS runs in split/scatter mode:
#   - Targeted / WES (`target_file`): default 2 scatters (min 2), default 100 bp padding.
#   - WGS Coding-Only (`wgs_coding_only: true` + `gencode19_coding_bed`): restricts WGS
#     calling to GENCODE v19 coding regions for fast turnaround; default 2 scatters
#     (min 2), default 100 bp padding, and relaxed WES memory for LearnReadOrientationModel.
#   - Full WGS (no `target_file`, `wgs_coding_only: false`): default 80 scatters (min 2),
#     using Broad's pre-built `interval_folder` (scatter-80) when provided, or
#     `SplitIntervals` (with optional `wgs_interval_bed`) otherwise.

target_file = cfg_str("target_file") or False
wgs_coding_only = cfg_bool("wgs_coding_only", False)
wgs_interval_bed = cfg_str("wgs_interval_bed")

_default_gencode19_bed = (
    Path(workflow.basedir).parent / "referenceFiles" / "gencode_v19_coding.bed"
)
_raw_gencode19_bed = cfg_str("gencode19_coding_bed")
if _raw_gencode19_bed:
    gencode19_coding_bed = resolve_repo_path(_raw_gencode19_bed)
elif _default_gencode19_bed.exists():
    gencode19_coding_bed = str(_default_gencode19_bed)
else:
    gencode19_coding_bed = False

if target_file and wgs_coding_only:
    raise ValueError(
        "Cannot set both 'target_file' and 'wgs_coding_only: true'. "
        "Omit 'target_file' when restricting WGS to GENCODE v19 coding regions."
    )

if target_file:
    calling_mode = "wes"
    is_wgs_full = False
    calling_intervals_bed = target_file
    interval_folder = False
    scatter_count = cfg_int("scatter_count", 2)
    if scatter_count < 2:
        raise ValueError(
            "scatter_count must be >= 2 for WES/targeted split mode, got {}".format(
                scatter_count
            )
        )
    interval_padding = cfg_int("interval_padding", 100)
    if interval_padding < 0:
        raise ValueError(
            "interval_padding must be >= 0, got {}".format(interval_padding)
        )
    print(
        "Using Targeted/WES mode (scatter_count={}, "
        "interval_padding={} bp; set interval_padding: 0 for pre-padded BEDs)".format(
            scatter_count, interval_padding
        )
    )
elif wgs_coding_only:
    if not gencode19_coding_bed:
        raise ValueError(
            "'wgs_coding_only: true' requires 'gencode19_coding_bed' "
            "(path to GENCODE v19 coding regions BED or interval_list) in config."
        )
    calling_mode = "wgs_coding"
    is_wgs_full = False
    calling_intervals_bed = gencode19_coding_bed
    interval_folder = False
    scatter_count = cfg_int("scatter_count", 2)
    if scatter_count < 2:
        raise ValueError(
            "scatter_count must be >= 2 for WGS coding-only split mode, got {}".format(
                scatter_count
            )
        )
    interval_padding = cfg_int("interval_padding", 100)
    if interval_padding < 0:
        raise ValueError(
            "interval_padding must be >= 0, got {}".format(interval_padding)
        )
    print(
        "Using WGS Coding-Only (GENCODE v19) mode (bed={}, "
        "scatter_count={}, interval_padding={} bp)".format(
            gencode19_coding_bed, scatter_count, interval_padding
        )
    )
else:
    calling_mode = "wgs"
    is_wgs_full = True
    calling_intervals_bed = False
    interval_padding = 0
    _raw_interval_folder = cfg_str("interval_folder")
    interval_folder = Path(_raw_interval_folder) if _raw_interval_folder else False
    scatter_count = cfg_int("scatter_count", 80)
    if scatter_count < 2:
        raise ValueError(
            "scatter_count must be >= 2 for WGS split mode, got {}".format(
                scatter_count
            )
        )
    if scatter_count < 80:
        print(
            "NOTE: Full WGS mode running with scatter_count={} "
            "(recommended default is 80).".format(scatter_count)
        )
    _interval_source = "interval_folder" if interval_folder else "SplitIntervals"
    print(
        "Using Full WGS mode (scatter_count={}, interval_source={})".format(
            scatter_count, _interval_source
        )
    )

# Centralized zero-padded scatter interval IDs used across calling & merge rules
scatter_ids = [str(i).zfill(4) for i in range(scatter_count)]


# -----------------------------------------------------------------------------
# Sample Swap / Fingerprint Cross-Check (Matched Tumor-Normal Only)
# -----------------------------------------------------------------------------

LOD = config.get("LOD", -5)
if LOD is None or LOD == "":
    LOD = -5

expect_all_groups_to_match = str(cfg_bool("EXPECT_ALL_GROUPS_TO_MATCH", True)).lower()

haplotypemap = cfg_str("haplotypemap") or False
if normal and not fake_normal and not haplotypemap:
    raise ValueError(
        "Matched tumor-normal mode requires 'haplotypemap' in config for CrossCheckFingerprint."
    )


# -----------------------------------------------------------------------------
# Resource Scaling & Cluster Job Grouping Helpers
# -----------------------------------------------------------------------------

# LearnReadOrientationModel needs ~20 GB for full WGS, but WES and WGS coding-only
# runs have ~50-100x smaller F1R2 tables and run comfortably with 8 GB (overridable).
orientation_mem_mb = cfg_int("orientation_mem_mb", 20000 if is_wgs_full else 8000)
mutect_mem_mb = cfg_int("mutect_mem_mb", 10000)
mutect_threads = cfg_int("mutect_threads", 1)

# Cluster job grouping toggle (default: True). Set `enable_job_grouping: false`
# in config to submit each rule as an independent cluster job, or override
# individual groups via Snakemake `--groups` / `--group-components` CLI flags.
enable_job_grouping = cfg_bool("enable_job_grouping", True)


def rule_group(name):
    """Return Snakemake group name when job grouping is enabled, else None."""
    return name if enable_job_grouping else None


def java_mem_mb(wildcards, resources):
    """Compute safe JVM heap size (80% of allocated mem_mb) to avoid cgroup OOM kills."""
    return max(1024, int(resources.mem_mb * 0.8))
