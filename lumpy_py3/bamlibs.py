#!/usr/bin/env python3

import argparse
import sys
from collections import OrderedDict

import pysam


def parse_args():
    parser = argparse.ArgumentParser(
        description="Output comma-delimited read group IDs grouped by library."
    )
    parser.add_argument("-S", "--is_sam", action="store_true", help="input is SAM")
    parser.add_argument("input", nargs="?", default="-", help="input SAM/BAM")
    return parser.parse_args()


def main():
    args = parse_args()
    mode = "r" if args.is_sam else "rb"
    libraries = OrderedDict()

    with pysam.AlignmentFile(args.input, mode, check_sq=False) as bam:
        for read_group in bam.header.to_dict().get("RG", []):
            read_group_id = read_group.get("ID")
            if not read_group_id:
                continue
            library = read_group.get("LB", "")
            libraries.setdefault(library, []).append(read_group_id)

    for read_group_ids in libraries.values():
        print(",".join(read_group_ids))


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:
        sys.exit(0)
