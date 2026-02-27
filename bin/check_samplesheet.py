#!/usr/bin/env python3
"""
Validate a CSV samplesheet for nf-core/contaminantfinder.

Expected columns: sample, fastq_1, fastq_2
- sample   : unique sample name (alphanumeric, underscores, hyphens)
- fastq_1  : path to R1 FASTQ (must end in .fastq.gz or .fq.gz)
- fastq_2  : path to R2 FASTQ (optional; if absent → single-end)
"""

import argparse
import csv
import os
import re
import sys

VALID_EXTENSIONS = ('.fastq.gz', '.fq.gz', '.fastq', '.fq')
SAMPLE_REGEX     = re.compile(r'^[a-zA-Z0-9_\-\.]+$')


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('samplesheet', help='Input CSV samplesheet')
    parser.add_argument('output',      help='Output validated CSV path')
    return parser.parse_args()


def check_sample_name(name, row_num):
    if not name:
        sys.exit(f'ERROR (row {row_num}): sample name is empty.')
    if not SAMPLE_REGEX.match(name):
        sys.exit(
            f'ERROR (row {row_num}): sample name "{name}" contains invalid characters. '
            'Use only alphanumerics, underscores, hyphens, or dots.'
        )


def check_fastq_path(path, label, row_num, required=True):
    if not path:
        if required:
            sys.exit(f'ERROR (row {row_num}): "{label}" column is empty.')
        return None
    if not any(path.endswith(ext) for ext in VALID_EXTENSIONS):
        sys.exit(
            f'ERROR (row {row_num}): "{label}" does not have a recognised FASTQ extension '
            f'({", ".join(VALID_EXTENSIONS)}). Got: {path}'
        )
    return path


def main():
    args = parse_args()

    if not os.path.exists(args.samplesheet):
        sys.exit(f'ERROR: Samplesheet not found: {args.samplesheet}')

    seen_samples = set()
    output_rows  = []

    with open(args.samplesheet, newline='') as fh:
        reader = csv.DictReader(fh)

        # Check required columns
        required_cols = {'sample', 'fastq_1'}
        if reader.fieldnames is None:
            sys.exit('ERROR: Samplesheet appears to be empty.')
        missing = required_cols - set(f.strip() for f in reader.fieldnames)
        if missing:
            sys.exit(f'ERROR: Missing required column(s) in samplesheet: {", ".join(missing)}')

        for row_num, row in enumerate(reader, start=2):
            row = {k.strip(): v.strip() for k, v in row.items()}

            sample  = row.get('sample', '')
            fastq_1 = row.get('fastq_1', '')
            fastq_2 = row.get('fastq_2', '')

            # Validate sample name
            check_sample_name(sample, row_num)
            if sample in seen_samples:
                sys.exit(
                    f'ERROR (row {row_num}): Duplicate sample name "{sample}". '
                    'Each row must have a unique sample name.'
                )
            seen_samples.add(sample)

            # Validate FASTQ paths
            fastq_1 = check_fastq_path(fastq_1, 'fastq_1', row_num, required=True)
            fastq_2 = check_fastq_path(fastq_2, 'fastq_2', row_num, required=False) or ''

            # Warn if paired FASTQs look like they might be swapped
            if fastq_2:
                r1_base = os.path.basename(fastq_1)
                r2_base = os.path.basename(fastq_2)
                if 'R2' in r1_base or '_2' in r1_base:
                    print(
                        f'WARNING (row {row_num}): fastq_1 filename contains "R2" or "_2" '
                        f'— are R1 and R2 columns swapped? ({r1_base})',
                        file=sys.stderr
                    )

            output_rows.append({'sample': sample, 'fastq_1': fastq_1, 'fastq_2': fastq_2})

    if not output_rows:
        sys.exit('ERROR: Samplesheet contains no data rows.')

    print(f'Samplesheet validated: {len(output_rows)} sample(s) found.', file=sys.stderr)

    with open(args.output, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=['sample', 'fastq_1', 'fastq_2'])
        writer.writeheader()
        writer.writerows(output_rows)


if __name__ == '__main__':
    main()
