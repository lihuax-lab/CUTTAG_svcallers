#!/usr/bin/env python3

import argparse
import sys

import pysam


def parse_args():
    parser = argparse.ArgumentParser(description="Group BAM/SAM records by read name.")
    parser.add_argument("-i", "--input", default="-", help="input SAM/BAM")
    parser.add_argument("-r", "--readgroup", default=None, help="comma-separated read groups")
    parser.add_argument("-d", "--reset_dups", action="store_true", help="reset duplicate flags")
    parser.add_argument("-f", "--fix_flags", action="store_true", help="fix mate flags")
    parser.add_argument("-S", dest="is_sam", action="store_true", help="input is SAM")
    parser.add_argument("-b", dest="bam_out", action="store_true", help="output BAM")
    parser.add_argument(
        "-u",
        dest="uncompressed_out",
        action="store_true",
        help="output uncompressed BAM",
    )
    parser.add_argument(
        "-M",
        dest="legacy",
        action="store_true",
        help="split reads are flagged as secondary rather than supplementary",
    )
    return parser.parse_args()


def output_mode(args):
    if args.uncompressed_out:
        return "wbu"
    if args.bam_out:
        return "wb"
    return "w"


def is_counted_primary(alignment, legacy):
    if legacy:
        return not alignment.is_secondary
    return not (alignment.is_secondary or alignment.flag & 2048 == 2048)


class NameGroup:
    def __init__(self, alignment, legacy):
        self.alignments = []
        self.sa = 0
        self.num_primary = 0
        self.legacy = legacy
        self.add(alignment)

    def add(self, alignment):
        self.alignments.append(alignment)
        if is_counted_primary(alignment, self.legacy):
            self.num_primary += 1
            try:
                self.sa += len(alignment.get_tag("SA").rstrip(";").split(";"))
            except KeyError:
                pass

    def is_complete(self):
        return self.num_primary == 2 and len(self.alignments) == self.sa + 2


def read_group_matches(alignment, read_groups):
    if read_groups is None:
        return True
    try:
        return alignment.get_tag("RG") in read_groups
    except KeyError:
        return False


def apply_flag_fixes(group):
    proper_pair = any(alignment.is_proper_pair for alignment in group.alignments)
    duplicate = any(alignment.is_duplicate for alignment in group.alignments)
    read1_unmapped = False
    read2_unmapped = False

    for alignment in group.alignments:
        if not is_counted_primary(alignment, group.legacy):
            continue
        if alignment.is_read1:
            read1_unmapped = alignment.is_unmapped
        elif alignment.is_read2:
            read2_unmapped = alignment.is_unmapped

    for alignment in group.alignments:
        if alignment.is_read1:
            alignment.mate_is_unmapped = read2_unmapped
        elif alignment.is_read2:
            alignment.mate_is_unmapped = read1_unmapped
        alignment.is_proper_pair = proper_pair
        alignment.is_duplicate = duplicate


def main():
    args = parse_args()
    input_mode = "r" if args.is_sam else "rb"
    read_groups = set(args.readgroup.split(",")) if args.readgroup else None
    pending = {}

    with pysam.AlignmentFile(args.input, input_mode, check_sq=False) as in_bam:
        with pysam.AlignmentFile("-", output_mode(args), template=in_bam) as out_bam:
            for alignment in in_bam:
                if not read_group_matches(alignment, read_groups):
                    continue

                key = alignment.query_name
                if key not in pending:
                    pending[key] = NameGroup(alignment, args.legacy)
                    continue

                group = pending[key]
                group.add(alignment)
                if not group.is_complete():
                    continue

                if args.fix_flags:
                    apply_flag_fixes(group)

                for grouped_alignment in group.alignments:
                    if args.reset_dups:
                        grouped_alignment.is_duplicate = False
                    out_bam.write(grouped_alignment)
                del pending[key]

    if pending:
        sys.stderr.write(f"Warning: {len(pending)} unmatched name groups\n")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:
        sys.exit(0)
