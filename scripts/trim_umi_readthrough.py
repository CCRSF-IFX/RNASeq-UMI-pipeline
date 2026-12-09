#!/usr/bin/env python3
"""Normalize UMI read names and optionally trim UMI-derived R1 read-through.

The script expects paired FASTQs whose read identifiers already contain the
full inline tag appended by ``umi_tools extract``.  For the EVscope-inspired
layout, the first 8 bases are the molecular UMI and all 14 extracted bases are
used to detect reverse-complement read-through at the 3-prime end of R1.

Only the read-name UMI is shortened; biological sequence after extraction is
otherwise preserved unless read-through trimming is enabled.
"""

from __future__ import annotations

import argparse
import gzip
import os
import sys
from contextlib import ExitStack
from pathlib import Path
from typing import Iterator, TextIO, Tuple


FastqRecord = Tuple[str, str, str, str]


def open_text(path: str, mode: str) -> TextIO:
    if path.endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8", newline="")
    return open(path, mode, encoding="utf-8", newline="")


def read_fastq(handle: TextIO, label: str) -> Iterator[FastqRecord]:
    record_number = 0
    while True:
        header = handle.readline()
        if not header:
            return
        sequence = handle.readline()
        plus = handle.readline()
        quality = handle.readline()
        record_number += 1
        if not sequence or not plus or not quality:
            raise ValueError(f"{label}: truncated FASTQ record {record_number}")
        header = header.rstrip("\r\n")
        sequence = sequence.rstrip("\r\n")
        plus = plus.rstrip("\r\n")
        quality = quality.rstrip("\r\n")
        if not header.startswith("@"):
            raise ValueError(f"{label}: record {record_number} header does not start with @")
        if not plus.startswith("+"):
            raise ValueError(f"{label}: record {record_number} separator does not start with +")
        if len(sequence) != len(quality):
            raise ValueError(f"{label}: sequence/quality length mismatch at record {record_number}")
        yield header, sequence, plus, quality


def split_header_umi(header: str, separator: str, full_length: int) -> Tuple[str, str, str]:
    token, spacing, description = header.partition(" ")
    if separator not in token:
        raise ValueError(f"read identifier has no UMI separator {separator!r}: {token}")
    prefix, umi = token.rsplit(separator, 1)
    if len(umi) != full_length:
        raise ValueError(
            f"expected a {full_length}-nt extracted tag, found {len(umi)} nt in {token}"
        )
    suffix = f"{spacing}{description}" if spacing else ""
    return prefix, umi.upper(), suffix


def normalize_pair_id(prefix: str) -> str:
    return prefix[:-2] if prefix.endswith(("/1", "/2")) else prefix


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def suffix_trim_length(sequence: str, adapter: str, min_overlap: int, error_rate: float) -> int:
    max_overlap = min(len(sequence), len(adapter))
    for overlap in range(max_overlap, min_overlap - 1, -1):
        observed = sequence[-overlap:].upper()
        expected = adapter[:overlap].upper()
        mismatches = sum(left != right for left, right in zip(observed, expected))
        if mismatches <= int(overlap * error_rate):
            return overlap
    return 0


def write_record(handle: TextIO, record: FastqRecord) -> None:
    handle.write("\n".join(record))
    handle.write("\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-r1", required=True)
    parser.add_argument("--input-r2", required=True)
    parser.add_argument("--output-r1", required=True)
    parser.add_argument("--output-r2", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--full-length", type=int, required=True)
    parser.add_argument("--dedup-length", type=int, required=True)
    parser.add_argument("--separator", default="_")
    parser.add_argument("--trim-readthrough", action="store_true")
    parser.add_argument("--min-overlap", type=int, default=3)
    parser.add_argument("--error-rate", type=float, default=0.1)
    parser.add_argument("--min-length", type=int, default=35)
    parser.add_argument("--motif", default="")
    parser.add_argument(
        "--motif-start",
        type=int,
        default=1,
        help="One-based start within the full extracted tag (default: 1)",
    )
    args = parser.parse_args()
    if args.full_length <= 0:
        parser.error("--full-length must be positive")
    if not 0 < args.dedup_length <= args.full_length:
        parser.error("--dedup-length must be between 1 and --full-length")
    if args.min_overlap <= 0:
        parser.error("--min-overlap must be positive")
    if not 0 <= args.error_rate <= 1:
        parser.error("--error-rate must be between 0 and 1")
    if args.min_length <= 0:
        parser.error("--min-length must be positive")
    motif_end = args.motif_start - 1 + len(args.motif)
    if args.motif and (args.motif_start < 1 or motif_end > args.full_length):
        parser.error("motif coordinates fall outside the full extracted tag")
    return args


def main() -> int:
    args = parse_args()
    inputs = [Path(args.input_r1), Path(args.input_r2)]
    outputs = [Path(args.output_r1), Path(args.output_r2), Path(args.summary)]
    seen = []
    for path in inputs + outputs:
        for previous in seen:
            if path.resolve() == previous.resolve() or (
                path.exists() and previous.exists() and path.samefile(previous)
            ):
                raise ValueError("input mates and output files must use distinct paths")
        seen.append(path)
    Path(args.output_r1).parent.mkdir(parents=True, exist_ok=True)
    Path(args.output_r2).parent.mkdir(parents=True, exist_ok=True)
    Path(args.summary).parent.mkdir(parents=True, exist_ok=True)

    metrics = {
        "input_pairs": 0,
        "output_pairs": 0,
        "discarded_short_pairs": 0,
        "r1_readthrough_trimmed_pairs": 0,
        "motif_match_pairs": 0,
        "motif_mismatch_pairs": 0,
    }
    motif_start = args.motif_start - 1
    def temporary_path(destination: str) -> str:
        gzip_suffix = ".gz" if destination.endswith(".gz") else ""
        return f"{destination}.tmp.{os.getpid()}{gzip_suffix}"

    staged_r1 = temporary_path(args.output_r1)
    staged_r2 = temporary_path(args.output_r2)
    staged_summary = temporary_path(args.summary)
    staged_paths = (staged_r1, staged_r2, staged_summary)

    try:
        with ExitStack() as stack:
            r1_in = stack.enter_context(open_text(args.input_r1, "rt"))
            r2_in = stack.enter_context(open_text(args.input_r2, "rt"))
            r1_out = stack.enter_context(open_text(staged_r1, "wt"))
            r2_out = stack.enter_context(open_text(staged_r2, "wt"))
            r1_iter = read_fastq(r1_in, "R1")
            r2_iter = read_fastq(r2_in, "R2")

            while True:
                try:
                    r1 = next(r1_iter)
                except StopIteration:
                    r1 = None
                try:
                    r2 = next(r2_iter)
                except StopIteration:
                    r2 = None
                if r1 is None and r2 is None:
                    break
                if r1 is None or r2 is None:
                    raise ValueError("R1 and R2 contain different numbers of FASTQ records")

                metrics["input_pairs"] += 1
                r1_prefix, r1_tag, r1_suffix = split_header_umi(
                    r1[0], args.separator, args.full_length
                )
                r2_prefix, r2_tag, r2_suffix = split_header_umi(
                    r2[0], args.separator, args.full_length
                )
                if normalize_pair_id(r1_prefix) != normalize_pair_id(r2_prefix):
                    raise ValueError(
                        f"R1/R2 identifiers are not paired: {r1_prefix} versus {r2_prefix}"
                    )
                if r1_tag != r2_tag:
                    raise ValueError(f"R1/R2 extracted tags differ for {r1_prefix}")

                if args.motif:
                    observed_motif = r1_tag[motif_start : motif_start + len(args.motif)]
                    key = "motif_match_pairs" if observed_motif == args.motif.upper() else "motif_mismatch_pairs"
                    metrics[key] += 1

                r1_sequence = r1[1]
                r1_quality = r1[3]
                if args.trim_readthrough:
                    adapter = reverse_complement(r1_tag)
                    trim_length = suffix_trim_length(
                        r1_sequence, adapter, args.min_overlap, args.error_rate
                    )
                    if trim_length:
                        r1_sequence = r1_sequence[:-trim_length]
                        r1_quality = r1_quality[:-trim_length]
                        metrics["r1_readthrough_trimmed_pairs"] += 1

                if len(r1_sequence) < args.min_length or len(r2[1]) < args.min_length:
                    metrics["discarded_short_pairs"] += 1
                    continue

                dedup_umi = r1_tag[: args.dedup_length]
                r1_header = f"{r1_prefix}{args.separator}{dedup_umi}{r1_suffix}"
                r2_header = f"{r2_prefix}{args.separator}{dedup_umi}{r2_suffix}"
                write_record(r1_out, (r1_header, r1_sequence, "+", r1_quality))
                write_record(r2_out, (r2_header, r2[1], "+", r2[3]))
                metrics["output_pairs"] += 1

        with open(staged_summary, "w", encoding="utf-8", newline="") as summary:
            summary.write("metric\tvalue\n")
            for key, value in metrics.items():
                summary.write(f"{key}\t{value}\n")

        os.replace(staged_r1, args.output_r1)
        os.replace(staged_r2, args.output_r2)
        os.replace(staged_summary, args.summary)
    finally:
        for staged_path in staged_paths:
            try:
                os.remove(staged_path)
            except FileNotFoundError:
                pass

    print(
        "UMI read-through normalization complete: "
        f"input={metrics['input_pairs']} output={metrics['output_pairs']} "
        f"trimmed={metrics['r1_readthrough_trimmed_pairs']} "
        f"discarded={metrics['discarded_short_pairs']}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(2)
