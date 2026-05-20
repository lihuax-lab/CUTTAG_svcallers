#!/usr/bin/env python3

import argparse
import sys

import pysam


def parse_args():
    parser = argparse.ArgumentParser(
        description="Filter alignments by read group, preserving the input header."
    )
    parser.add_argument("-i", "--input", default="-", help="input SAM/BAM")
    parser.add_argument("-r", "--readgroup", default=None, help="comma-separated read groups")
    parser.add_argument("-n", type=int, default=None, help="maximum alignments to emit")
    parser.add_argument("-S", dest="is_sam", action="store_true", help="input is SAM")
    parser.add_argument("-b", dest="bam_out", action="store_true", help="output BAM")
    parser.add_argument(
        "-u",
        dest="uncompressed_out",
        action="store_true",
        help="output uncompressed BAM",
    )
    return parser.parse_args()


def output_mode(args):
    if args.uncompressed_out:
        return "wbu"
    if args.bam_out:
        return "wb"
    return "w"


def main():
    args = parse_args()
    input_mode = "r" if args.is_sam else "rb"
    read_groups = set(args.readgroup.split(",")) if args.readgroup else None
    emitted = 0

    with pysam.AlignmentFile(args.input, input_mode, check_sq=False) as in_bam:
        with pysam.AlignmentFile("-", output_mode(args), template=in_bam) as out_bam:
            for alignment in in_bam:
                if read_groups is not None:
                    try:
                        if alignment.get_tag("RG") not in read_groups:
                            continue
                    except KeyError:
                        continue

                out_bam.write(alignment)
                emitted += 1

                if args.n is not None and emitted >= args.n:
                    break


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:
        sys.exit(0)
