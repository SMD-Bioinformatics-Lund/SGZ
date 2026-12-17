#!/usr/local/bin/python

"""
Description:
    Based on post_annotation_filtering.py from the SPP, this script
    filters the VEP-annotated final.filtered.vcf (output from
    SNV_ANNOTATE and uploaded to Coyote) according to gnomAD allele
    frequency and user-defined VCF FILTER criteria.

Filtering rules:
    - Exclude variants with a gnomAD allele frequency greater than
      or equal to --max_freq (default: 0.001, i.e. 0.1%).
    - Check both gnomAD exome (gnomAD_AF) and genome (gnomADg_AF)
      frequencies, using the highest available value.
    - Handle multiple frequency values separated by '&' by taking
      the maximum.
    - Retain variants without a usable gnomAD frequency annotation,
      provided they do not match any specified FILTER pattern.
    - Exclude variants whose FILTER field matches any of the
      comma-separated patterns provided via --filters.
    - Preserve the original VCF header and retained variant records.

Arguments:
    -f, --vcf:
        Input VCF file (required).

    -o, --output:
        Output VCF file (required).

    --max_freq:
        Maximum allowed gnomAD allele frequency.
        Default: 0.001 (0.1%).

    --filters:
        Optional, comma-separated FILTER patterns to exclude.
        Wildcards are supported (e.g. LowQual,VQSR*).

Usage:
    python filter_VCF_preTMB.py \
        -f input.vcf \
        -o filtered.vcf \
        --max_freq 0.001 \
        --filters "LowQual,VQSR*,StrandBias"

    To use default parameters:
        python filter_VCF_preTMB.py -f input.vcf -o filtered.vcf

"""

import argparse
import fnmatch
import itertools
import re
import sys


def get_max_gnomad_frequency(value):
    """Return the maximum numeric value from a '&'-separated annotation."""

    if not value or value == ".":
        return None

    try:
        frequencies = [
            float(item)
            for item in value.split("&")
            if item and item != "."
        ]
        return max(frequencies) if frequencies else None

    except (ValueError, TypeError):
        return None


def get_vep_csq_fields(header_lines):
    """Extract VEP CSQ field names from the VCF header."""

    for line in header_lines:
        if line.startswith("##INFO=<ID=CSQ,"):
            match = re.search(r'Format:\s*([^"]+)', line)

            if match:
                return match.group(1).rstrip(">").split("|")

    return []


def get_vep_annotations(info_field, vep_csq_fields):
    """Parse VEP CSQ annotations from the INFO column."""

    csq_value = None

    for info_item in info_field.split(";"):
        if info_item.startswith("CSQ="):
            csq_value = info_item[4:]
            break

    if not csq_value or not vep_csq_fields:
        return []

    annotations = []

    for annotation_entry in csq_value.split(","):
        annotation_values = annotation_entry.split("|")

        transcript_annotation = {
            field: annotation_values[index]
            if index < len(annotation_values) else ""
            for index, field in enumerate(vep_csq_fields)
        }

        annotations.append(transcript_annotation)

    return annotations


def passes_gnomad_filter(annotations, max_allele_frequency):
    """Return False if any available gnomAD AF reaches the cutoff."""

    for transcript_annotation in annotations:

        frequencies = [
            get_max_gnomad_frequency(
                transcript_annotation.get("gnomAD_AF")
            ),
            get_max_gnomad_frequency(
                transcript_annotation.get("gnomADg_AF")
            ),
        ]

        available_frequencies = [
            frequency for frequency in frequencies
            if frequency is not None
        ]

        if (
            available_frequencies
            and max(available_frequencies) >= max_allele_frequency
        ):
            return False

    return True


def passes_filter_field(filter_field, excluded_filter_patterns):
    """Return False if a FILTER value matches an exclusion pattern."""

    if not excluded_filter_patterns:
        return True

    filter_values = filter_field.split(";")

    return not any(
        fnmatch.fnmatch(filter_value, pattern)
        for filter_value in filter_values
        for pattern in excluded_filter_patterns
    )


def read_and_filter_vcf(
    input_vcf,
    output_vcf,
    excluded_filter_patterns,
    max_allele_frequency,
):
    """Filter a VEP-annotated VCF using text-based I/O."""

    total_variants = 0
    excluded_by_filter = 0
    excluded_by_gnomad = 0
    retained_variants = 0

    with open(input_vcf, "r") as source, open(output_vcf, "w") as output:

        # Read and preserve the complete original header.
        header_lines = []
        first_variant_record = None

        for line in source:
            if line.startswith("#"):
                header_lines.append(line)
            else:
                first_variant_record = line
                break

        output.writelines(header_lines)

        vep_csq_fields = get_vep_csq_fields(header_lines)

        if not vep_csq_fields:
            print(
                "WARNING: Could not identify VEP CSQ fields in the header. "
                "Variants will be retained based on FILTER only.",
                file=sys.stderr,
            )

        elif not any(
            field in vep_csq_fields
            for field in ("gnomAD_AF", "gnomADg_AF")
        ):
            print(
                "WARNING: Neither gnomAD_AF nor gnomADg_AF was found "
                "in the CSQ header. gnomAD filtering cannot be applied.",
                file=sys.stderr,
            )

        # FIX: Include the first variant record in the processing loop.
        # itertools.chain() combines the saved first record with the
        # remaining file iterator without loading the entire VCF into memory.

        variant_records = itertools.chain(
            [first_variant_record] if first_variant_record else [],
            source,
        )

        # Process all variant records.
        for line in variant_records:

            if not line.strip():
                continue

            total_variants += 1
            variant_fields = line.rstrip("\r\n").split("\t")

            if len(variant_fields) < 8:
                print(
                    f"WARNING: Skipping malformed record: {line[:100]}",
                    file=sys.stderr,
                )
                continue

            # Apply FILTER exclusions first.
            if not passes_filter_field(
                variant_fields[6],
                excluded_filter_patterns,
            ):
                excluded_by_filter += 1
                continue

            # Parse and apply gnomAD filtering.
            annotations = get_vep_annotations(
                variant_fields[7],
                vep_csq_fields,
            )

            if not passes_gnomad_filter(
                annotations,
                max_allele_frequency,
            ):
                excluded_by_gnomad += 1
                continue

            # Preserve the original variant record unchanged.
            output.write(line)
            retained_variants += 1

    # Print filtering statistics.
    print(f"Total input variants:       {total_variants}", file=sys.stderr)
    print(f"Excluded by FILTER:         {excluded_by_filter}", file=sys.stderr)
    print(f"Excluded by gnomAD:         {excluded_by_gnomad}", file=sys.stderr)
    print(f"Retained variants:          {retained_variants}", file=sys.stderr)
    print(f"Output written to:          {output_vcf}", file=sys.stderr)


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Filter a VEP-annotated VCF by gnomAD frequency "
            "and FILTER strings."
        )
    )

    parser.add_argument(
        "--vcf", "-f",
        required=True,
        help="Input VCF file",
    )

    parser.add_argument(
        "--output", "-o",
        required=True,
        help="Output VCF file",
    )

    parser.add_argument(
        "--max_freq",
        type=float,
        default=0.001,
        help="Maximum gnomAD frequency (default: 0.001 = 0.1%%)",
    )

    parser.add_argument(
        "--filters",
        default="",
        help="Comma-separated FILTER patterns to exclude, e.g. FAIL*,*PON*,Q10",
    )

    args = parser.parse_args()

    if not 0 <= args.max_freq <= 1:
        parser.error("--max_freq must be between 0 and 1")

    excluded_filter_patterns = [
        pattern.strip()
        for pattern in args.filters.split(",")
        if pattern.strip()
    ]

    read_and_filter_vcf(
        args.vcf,
        args.output,
        excluded_filter_patterns,
        args.max_freq,
    )


if __name__ == "__main__":
    main()