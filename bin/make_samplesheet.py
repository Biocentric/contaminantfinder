#!/usr/bin/env python3
"""
make_samplesheet.py — Build an nf-core/contaminantfinder samplesheet from a folder.

Scans a directory for paired-end FASTQ files and writes a CSV samplesheet.

Supported R1/R2 naming conventions (all with .fastq.gz or .fq.gz):
  sample_R1.fastq.gz     / sample_R2.fastq.gz
  sample_R1_001.fastq.gz / sample_R2_001.fastq.gz
  sample_1.fastq.gz      / sample_2.fastq.gz
  sample_1.fq.gz         / sample_2.fq.gz
  sample.R1.fastq.gz     / sample.R2.fastq.gz
  sample.1.fastq.gz      / sample.2.fastq.gz

Usage:
  python make_samplesheet.py /path/to/fastq/dir
  python make_samplesheet.py /path/to/fastq/dir -o my_samplesheet.csv
  python make_samplesheet.py /path/to/fastq/dir --recursive
"""

import argparse
import csv
import re
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Strategy
# ---------------------------------------------------------------------------
# 1. Strip the .fastq.gz / .fq.gz extension to get the bare base name.
# 2. Match the read indicator against the END of that base name ($-anchored).
#    This prevents an internal _1 (e.g. "RNA_1_ctrl") from being mistaken
#    for the pair indicator — only the very last token matters.
# 3. Each pattern captures BOTH read 1 and read 2 in group(2), so R2 files
#    are matched just as reliably as R1 files.
# ---------------------------------------------------------------------------

FASTQ_EXTENSIONS = ('.fastq.gz', '.fq.gz')

# Each pattern matches the bare base name (extension already stripped).
# group(1) = sample stem   group(2) = read indicator ('R1','R2','1','2', etc.)
# Patterns are tried in order; first match wins.
READ_PATTERNS = [
    # _R1_001 / _R2_001  — Illumina BCL2FASTQ default
    re.compile(r'^(.+?)_(R[12])_001$', re.I),
    # _R1 / _R2
    re.compile(r'^(.+?)_(R[12])$', re.I),
    # .R1 / .R2
    re.compile(r'^(.+?)\.(R[12])$', re.I),
    # _1 / _2
    re.compile(r'^(.+?)_(1|2)$'),
    # .1 / .2
    re.compile(r'^(.+?)\.(1|2)$'),
]

FASTQ_GLOB_PATTERNS = ('*.fastq.gz', '*.fq.gz')


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument('fastq_dir',
                   help='Directory containing paired FASTQ files')
    p.add_argument('-o', '--output', default='samplesheet.csv',
                   help='Output CSV path (default: samplesheet.csv)')
    p.add_argument('-r', '--recursive', action='store_true',
                   help='Search sub-directories recursively')
    p.add_argument('--sanitise', action='store_true',
                   help='Replace spaces/special characters in sample names with underscores')
    p.add_argument('--allow-singletons', action='store_true',
                   help='Include R1-only files as single-end entries (fastq_2 left blank)')
    return p.parse_args()


def sanitise_name(name: str) -> str:
    return re.sub(r'[^a-zA-Z0-9_\-\.]', '_', name)


def strip_fastq_ext(filename: str):
    """Return (bare_base, ext) or (None, None) if not a recognised FASTQ file."""
    lower = filename.lower()
    for ext in FASTQ_EXTENSIONS:
        if lower.endswith(ext):
            return filename[: -len(ext)], ext
    return None, None


def parse_read_info(filepath: Path):
    """
    Parse a FASTQ filename into (stem, read_num, pat_idx).

    read_num is the string '1' or '2'.
    Returns None if the filename doesn't match any known pattern.
    """
    bare, _ = strip_fastq_ext(filepath.name)
    if bare is None:
        return None

    for pat_idx, regex in enumerate(READ_PATTERNS):
        m = regex.match(bare)
        if m:
            stem     = m.group(1)
            read_tag = m.group(2)          # e.g. 'R1', 'R2', '1', '2'
            read_num = read_tag[-1]        # always '1' or '2'
            return stem, read_num, pat_idx

    return None


def collect_fastq_files(directory: str, recursive: bool):
    root = Path(directory)
    if not root.is_dir():
        sys.exit(f'ERROR: "{directory}" is not a directory.')
    files = []
    for pattern in FASTQ_GLOB_PATTERNS:
        if recursive:
            files.extend(root.rglob(pattern))
        else:
            files.extend(root.glob(pattern))
    return sorted(set(files))


# ---------------------------------------------------------------------------
# Pairing logic
# ---------------------------------------------------------------------------

def pair_files(fastq_files):
    """
    Group files into pairs using the parsed stem + pattern index as the key.

    Returns:
      paired     : list of (sample_name, r1_path, r2_path)
      singletons : list of (sample_name, r1_path)
      unmatched  : list of Path — files with no recognisable read indicator
    """
    # key: (parent_dir, stem, pattern_index) → {'1': path, '2': path}
    groups: dict = {}
    unmatched = []

    for fp in fastq_files:
        info = parse_read_info(fp)
        if info is None:
            unmatched.append(fp)
            continue

        stem, read_num, pat_idx = info
        key = (fp.parent, stem, pat_idx)
        groups.setdefault(key, {})

        if read_num in groups[key]:
            # Collision — two files with the same stem and read number
            print(
                f'WARNING: duplicate read{read_num} for stem "{stem}": '
                f'{groups[key][read_num].name} and {fp.name}. Keeping first.',
                file=sys.stderr,
            )
        else:
            groups[key][read_num] = fp

    paired     = []
    singletons = []

    for (_, stem, _pat), reads in sorted(groups.items(), key=lambda x: x[0][1]):
        r1 = reads.get('1')
        r2 = reads.get('2')
        if r1 and r2:
            paired.append((stem, r1, r2))
        elif r1:
            singletons.append((stem, r1))
        else:
            # R2 without R1
            print(
                f'WARNING: R2 file found without a matching R1: {r2}',
                file=sys.stderr,
            )
            singletons.append((stem, r2))

    return paired, singletons, unmatched


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def write_samplesheet(output_path, rows):
    fieldnames = ('sample', 'fastq_1', 'fastq_2')
    with open(output_path, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()

    print(f'Scanning: {args.fastq_dir}  (recursive={args.recursive})', file=sys.stderr)
    fastq_files = collect_fastq_files(args.fastq_dir, args.recursive)

    if not fastq_files:
        sys.exit(f'ERROR: No .fastq.gz / .fq.gz files found in "{args.fastq_dir}".')

    print(f'Found {len(fastq_files)} FASTQ file(s).', file=sys.stderr)

    paired, singletons, unmatched = pair_files(fastq_files)

    rows = []

    for stem, r1, r2 in paired:
        name = sanitise_name(stem) if args.sanitise else stem
        rows.append({'sample': name, 'fastq_1': str(r1), 'fastq_2': str(r2)})

    if args.allow_singletons and singletons:
        for stem, r1 in singletons:
            name = sanitise_name(stem) if args.sanitise else stem
            rows.append({'sample': name, 'fastq_1': str(r1), 'fastq_2': ''})
        print(f'  → {len(singletons)} singleton(s) included (--allow-singletons).',
              file=sys.stderr)
    elif singletons:
        print(
            f'\nWARNING: {len(singletons)} file(s) had no paired partner and were skipped '
            f'(use --allow-singletons to include as single-end):',
            file=sys.stderr,
        )
        for stem, r1 in singletons:
            print(f'  {r1.name}', file=sys.stderr)

    if unmatched:
        print(
            f'\nWARNING: {len(unmatched)} file(s) did not match any known R1/R2 naming '
            f'convention and were skipped:',
            file=sys.stderr,
        )
        for fp in unmatched:
            print(f'  {fp.name}', file=sys.stderr)

    if not rows:
        sys.exit(
            'ERROR: No pairs could be assembled. '
            'Check filenames match a supported R1/R2 convention.'
        )

    # Warn about duplicate sample names
    seen: dict = {}
    for row in rows:
        seen[row['sample']] = seen.get(row['sample'], 0) + 1
    for s, n in seen.items():
        if n > 1:
            print(
                f'WARNING: Sample name "{s}" appears {n} times. '
                'Consider renaming files or using --sanitise.',
                file=sys.stderr,
            )

    write_samplesheet(args.output, rows)

    print(f'\nSamplesheet written to: {args.output}', file=sys.stderr)
    print(f'  Paired samples : {len(paired)}', file=sys.stderr)
    if args.allow_singletons:
        print(f'  Single-end     : {len(singletons)}', file=sys.stderr)

    # Preview
    print('\nPreview (first 5 rows):', file=sys.stderr)
    print(f'  {"sample":<35} {"fastq_1":<45} fastq_2', file=sys.stderr)
    for row in rows[:5]:
        r1_short = Path(row['fastq_1']).name
        r2_short = Path(row['fastq_2']).name if row['fastq_2'] else '(none)'
        print(f'  {row["sample"]:<35} {r1_short:<45} {r2_short}', file=sys.stderr)
    if len(rows) > 5:
        print(f'  ... and {len(rows) - 5} more.', file=sys.stderr)


if __name__ == '__main__':
    main()
