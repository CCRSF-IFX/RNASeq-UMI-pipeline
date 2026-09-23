"""Runtime configuration for the CCRSF RNASeq UMI pipeline.

The launcher may replace this file for a production analysis.  Defaults are
deliberately non-runnable until the library's UMI layout is reviewed and the
analysis/input paths are supplied.
"""

import os


def env_bool(name, default=False):
    value = os.environ.get(name)
    if value is None:
        return default
    return value.strip().lower() in {"1", "true", "yes", "y", "on"}


# Existing CCRSF RNASeq settings.
analysis = os.environ.get("RNASEQ_UMI_ANALYSIS", "/path/to/analysis")
unaligned = os.environ.get("RNASEQ_UMI_UNALIGNED", "/path/to/Unaligned/project")
ref = os.environ.get("RNASEQ_UMI_REFERENCE", "hg38")
paired = os.environ.get("RNASEQ_UMI_PAIRED", "2")
forcestrand = os.environ.get("RNASEQ_UMI_FORCE_STRAND", "")
flowcell = os.environ.get("RNASEQ_UMI_FLOWCELL", "")

# Safety gates. Delivery/report-archive writes and notification email remain
# off while this pipeline is developed and validated.
enable_delivery = env_bool("RNASEQ_UMI_ENABLE_DELIVERY", False)
send_notifications = env_bool("RNASEQ_UMI_SEND_NOTIFICATIONS", False)

# UMI layout. These defaults describe the EVscope/SMARTer-inspired layout but
# are not considered approved for a real library until this flag is true.
umi_layout_confirmed = env_bool("RNASEQ_UMI_LAYOUT_CONFIRMED", False)
umi_source_read = os.environ.get("RNASEQ_UMI_SOURCE_READ", "R2")
umi_extract_method = os.environ.get("RNASEQ_UMI_EXTRACT_METHOD", "string")
umi_bc_pattern2 = os.environ.get("RNASEQ_UMI_BC_PATTERN2", "N" * 14)
umi_full_length = int(os.environ.get("RNASEQ_UMI_FULL_LENGTH", "14"))
umi_dedup_length = int(os.environ.get("RNASEQ_UMI_DEDUP_LENGTH", "8"))
umi_separator = os.environ.get("RNASEQ_UMI_SEPARATOR", "_")

# Optional EVscope-inspired R1 read-through handling. Six bases is safer than
# EVscope's three-base default for avoiding chance suffix matches.
umi_trim_readthrough = env_bool("RNASEQ_UMI_TRIM_READTHROUGH", False)
umi_readthrough_min_overlap = int(
    os.environ.get("RNASEQ_UMI_READTHROUGH_MIN_OVERLAP", "6")
)
umi_readthrough_error_rate = float(
    os.environ.get("RNASEQ_UMI_READTHROUGH_ERROR_RATE", "0.10")
)
umi_min_length = int(os.environ.get("RNASEQ_UMI_MIN_LENGTH", "35"))
umi_expected_motif = os.environ.get("RNASEQ_UMI_EXPECTED_MOTIF", "ACC")
umi_expected_motif_start = int(
    os.environ.get("RNASEQ_UMI_EXPECTED_MOTIF_START", "9")
)

# UMI-tools dedup parameters are explicit for reproducibility.
umi_dedup_method = os.environ.get("RNASEQ_UMI_DEDUP_METHOD", "directional")
umi_edit_distance_threshold = int(
    os.environ.get("RNASEQ_UMI_EDIT_DISTANCE_THRESHOLD", "1")
)
umi_spliced_is_unique = env_bool("RNASEQ_UMI_SPLICED_IS_UNIQUE", True)
umi_multimapping_detection_method = os.environ.get(
    "RNASEQ_UMI_MULTIMAPPING_METHOD", "NH"
)
umi_random_seed = int(os.environ.get("RNASEQ_UMI_RANDOM_SEED", "1"))
umi_unmapped_reads = os.environ.get("RNASEQ_UMI_UNMAPPED_READS", "discard")
umi_chimeric_pairs = os.environ.get("RNASEQ_UMI_CHIMERIC_PAIRS", "discard")
umi_unpaired_reads = os.environ.get("RNASEQ_UMI_UNPAIRED_READS", "discard")
