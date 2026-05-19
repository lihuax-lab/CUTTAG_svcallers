#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import gzip
import html
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple


BND_RE = re.compile(r"[\[\]]([^:\[\]]+):([0-9]+)[\[\]]")
MISSING = {"", ".", "NA"}


@dataclass(frozen=True)
class Call:
    uid: str
    caller: str
    source: str
    chrom: str
    pos: int
    end: int
    svtype: str
    svlen: Optional[int]
    chr2: str
    pos2: Optional[int]
    vcf_id: str
    ref: str
    alt: str
    qual: str
    filt: str
    support_total: int
    support_control: int
    support_treated: int
    info: Dict[str, str]


@dataclass(frozen=True)
class Match:
    a_uid: str
    b_uid: str
    caller_a: str
    caller_b: str
    match_type: str
    pos_distance: int
    end_distance: int
    reciprocal_overlap: float


class UnionFind:
    def __init__(self, items: Iterable[str]) -> None:
        self.parent = {item: item for item in items}

    def find(self, item: str) -> str:
        parent = self.parent[item]
        if parent != item:
            self.parent[item] = self.find(parent)
        return self.parent[item]

    def union(self, a: str, b: str) -> None:
        root_a = self.find(a)
        root_b = self.find(b)
        if root_a != root_b:
            self.parent[root_b] = root_a


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("r")


def parse_info(value: str) -> Dict[str, str]:
    info: Dict[str, str] = {}
    if value in MISSING:
        return info
    for item in value.split(";"):
        if not item:
            continue
        if "=" in item:
            key, val = item.split("=", 1)
            info[key] = val
        else:
            info[item] = "1"
    return info


def first_int(value: Optional[str]) -> Optional[int]:
    if value is None or value in MISSING:
        return None
    first = value.split(",")[0]
    try:
        return int(float(first))
    except ValueError:
        return None


def infer_caller(path: Path) -> str:
    name = path.name.lower()
    for caller in ("delly", "lumpy", "manta"):
        if caller in name:
            return caller
    return path.stem.split(".")[0]


def normalize_svtype(info: Dict[str, str], alt: str) -> str:
    svtype = info.get("SVTYPE", "")
    if not svtype:
        if "[" in alt or "]" in alt:
            svtype = "BND"
        elif alt.startswith("<") and alt.endswith(">"):
            svtype = alt.strip("<>")
    svtype = svtype.upper()
    if svtype.startswith("DUP"):
        return "DUP"
    return svtype or "UNK"


def parse_remote_breakend(alt: str) -> Tuple[str, Optional[int]]:
    match = BND_RE.search(alt)
    if not match:
        return "", None
    return match.group(1), int(match.group(2))


def sample_support(format_keys: Sequence[str], sample_value: str) -> int:
    if not format_keys or sample_value in MISSING:
        return 0
    values = sample_value.split(":")
    fields = dict(zip(format_keys, values))
    total = 0
    for key in ("SU", "PE", "SR", "DV", "RV"):
        value = fields.get(key)
        if value in MISSING or value is None:
            continue
        try:
            total += sum(int(float(x)) for x in value.split(",") if x not in MISSING)
        except ValueError:
            continue
    return total


def info_support(info: Dict[str, str]) -> int:
    total = 0
    for key in (
        "SU",
        "PE",
        "SR",
        "PAIR_COUNT",
        "BND_PAIR_COUNT",
        "UPSTREAM_PAIR_COUNT",
        "DOWNSTREAM_PAIR_COUNT",
    ):
        value = info.get(key)
        if value in MISSING or value is None:
            continue
        try:
            total += sum(int(float(x)) for x in value.split(",") if x not in MISSING)
        except ValueError:
            continue
    return total


def parse_vcf(path: Path, include_secondary_bnd: bool) -> List[Call]:
    caller = infer_caller(path)
    calls: List[Call] = []
    samples: List[str] = []
    with open_text(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                columns = line.lstrip("#").split("\t")
                samples = columns[9:]
                continue
            if line.startswith("#"):
                continue

            fields = line.split("\t")
            if len(fields) < 8:
                continue

            chrom, pos_raw, vcf_id, ref, alt, qual, filt, info_raw = fields[:8]
            pos = int(pos_raw)
            info = parse_info(info_raw)
            svtype = normalize_svtype(info, alt)

            if (
                svtype == "BND"
                and not include_secondary_bnd
                and "SECONDARY" in info
            ):
                continue

            chr2 = info.get("CHR2", "")
            pos2 = first_int(info.get("POS2"))
            if svtype == "BND" and (not chr2 or pos2 is None):
                chr2, pos2 = parse_remote_breakend(alt)

            svlen = first_int(info.get("SVLEN"))
            end = first_int(info.get("END"))
            if end is None:
                if svtype == "INS":
                    end = pos
                elif svlen is not None:
                    end = pos + abs(svlen)
                else:
                    end = pos

            format_keys: Sequence[str] = []
            sample_values: Sequence[str] = []
            if len(fields) > 8:
                format_keys = fields[8].split(":")
                sample_values = fields[9:]

            per_sample_support = [
                sample_support(format_keys, sample_value)
                for sample_value in sample_values
            ]
            control_support = per_sample_support[0] if per_sample_support else 0
            treated_support = per_sample_support[1] if len(per_sample_support) > 1 else 0
            support_total = sum(per_sample_support) or info_support(info)

            uid = f"{caller}_{len(calls) + 1:06d}"
            calls.append(
                Call(
                    uid=uid,
                    caller=caller,
                    source=str(path),
                    chrom=chrom,
                    pos=pos,
                    end=end,
                    svtype=svtype,
                    svlen=svlen,
                    chr2=chr2,
                    pos2=pos2,
                    vcf_id=vcf_id,
                    ref=ref,
                    alt=alt,
                    qual=qual,
                    filt=filt,
                    support_total=support_total,
                    support_control=control_support,
                    support_treated=treated_support,
                    info=info,
                )
            )
    return calls


def interval_len(call: Call) -> int:
    return max(1, call.end - call.pos + 1)


def reciprocal_overlap(a: Call, b: Call) -> float:
    if a.chrom != b.chrom:
        return 0.0
    start = max(a.pos, b.pos)
    end = min(a.end, b.end)
    overlap = max(0, end - start + 1)
    if overlap == 0:
        return 0.0
    return min(overlap / interval_len(a), overlap / interval_len(b))


def bnd_distance(a: Call, b: Call) -> Optional[Tuple[int, int]]:
    if not a.chr2 or a.pos2 is None or not b.chr2 or b.pos2 is None:
        return None
    if a.chrom == b.chrom and a.chr2 == b.chr2:
        return abs(a.pos - b.pos), abs(a.pos2 - b.pos2)
    if a.chrom == b.chr2 and a.chr2 == b.chrom:
        return abs(a.pos - b.pos2), abs(a.pos2 - b.pos)
    return None


def compare_calls(
    a: Call,
    b: Call,
    distance: int,
    min_reciprocal_overlap: float,
    length_ratio: float,
) -> Optional[Match]:
    if a.svtype != b.svtype:
        return None

    if a.svtype == "BND":
        distances = bnd_distance(a, b)
        if distances is None:
            return None
        pos_dist, end_dist = distances
        if pos_dist <= distance and end_dist <= distance:
            return Match(
                a.uid,
                b.uid,
                a.caller,
                b.caller,
                "breakend",
                pos_dist,
                end_dist,
                1.0,
            )
        return None

    if a.chrom != b.chrom:
        return None

    pos_dist = abs(a.pos - b.pos)
    end_dist = abs(a.end - b.end)
    overlap = reciprocal_overlap(a, b)

    if a.svtype == "INS":
        if pos_dist > distance:
            return None
        if a.svlen is not None and b.svlen is not None:
            small = max(1, min(abs(a.svlen), abs(b.svlen)))
            large = max(abs(a.svlen), abs(b.svlen))
            if small / large < length_ratio:
                return None
        return Match(
            a.uid,
            b.uid,
            a.caller,
            b.caller,
            "position",
            pos_dist,
            end_dist,
            overlap,
        )

    if (pos_dist <= distance and end_dist <= distance) or (
        overlap >= min_reciprocal_overlap
    ):
        return Match(
            a.uid,
            b.uid,
            a.caller,
            b.caller,
            "interval",
            pos_dist,
            end_dist,
            overlap,
        )
    return None


def pairwise_matches(
    calls_a: Sequence[Call],
    calls_b: Sequence[Call],
    distance: int,
    min_reciprocal_overlap: float,
    length_ratio: float,
) -> List[Match]:
    candidates: List[Tuple[Tuple[int, int, float], Match]] = []
    for a in calls_a:
        for b in calls_b:
            match = compare_calls(a, b, distance, min_reciprocal_overlap, length_ratio)
            if match is None:
                continue
            score = (
                match.pos_distance + match.end_distance,
                0 if match.match_type == "breakend" else 1,
                -match.reciprocal_overlap,
            )
            candidates.append((score, match))

    used_a = set()
    used_b = set()
    selected: List[Match] = []
    for _, match in sorted(candidates, key=lambda x: x[0]):
        if match.a_uid in used_a or match.b_uid in used_b:
            continue
        used_a.add(match.a_uid)
        used_b.add(match.b_uid)
        selected.append(match)
    return selected


def write_tsv(path: Path, rows: Iterable[Dict[str, object]], fieldnames: Sequence[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def build_venn_counts(
    callers: Sequence[str],
    cluster_summary: Sequence[Dict[str, object]],
) -> List[Dict[str, object]]:
    if len(callers) != 3:
        return []

    caller_set = set(callers)
    counts = {
        (callers[0],): 0,
        (callers[1],): 0,
        (callers[2],): 0,
        (callers[0], callers[1]): 0,
        (callers[0], callers[2]): 0,
        (callers[1], callers[2]): 0,
        (callers[0], callers[1], callers[2]): 0,
    }
    for row in cluster_summary:
        row_callers = tuple(
            caller for caller in callers if caller in set(str(row["callers"]).split(","))
        )
        if set(row_callers).issubset(caller_set) and row_callers in counts:
            counts[row_callers] += 1

    rows = []
    for members, count in counts.items():
        rows.append({"region": "&".join(members), "callers": ",".join(members), "count": count})
    return rows


def svg_text(
    x: int,
    y: int,
    text: object,
    size: int = 22,
    weight: str = "500",
    fill: str = "#1f2937",
    anchor: str = "middle",
) -> str:
    return (
        f'<text x="{x}" y="{y}" text-anchor="{anchor}" '
        f'font-size="{size}" font-weight="{weight}" fill="{fill}">'
        f"{html.escape(str(text))}</text>"
    )


def write_venn_svg(
    path: Path,
    callers: Sequence[str],
    venn_counts: Sequence[Dict[str, object]],
) -> None:
    if len(callers) != 3 or not venn_counts:
        return

    count_by_region = {str(row["region"]): int(row["count"]) for row in venn_counts}
    a, b, c = callers
    ab = f"{a}&{b}"
    ac = f"{a}&{c}"
    bc = f"{b}&{c}"
    abc = f"{a}&{b}&{c}"

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="620" viewBox="0 0 900 620">',
        "<style>",
        "text { font-family: Arial, Helvetica, sans-serif; }",
        ".small { font-size: 16px; fill: #4b5563; }",
        "</style>",
        '<rect width="900" height="620" fill="#ffffff"/>',
        svg_text(450, 48, "SV caller overlap", size=30, weight="700"),
        svg_text(
            450,
            78,
            "Cluster counts after breakpoint-tolerant matching",
            size=15,
            weight="400",
            fill="#6b7280",
        ),
        '<circle cx="350" cy="265" r="185" fill="#4f83cc" fill-opacity="0.32" '
        'stroke="#2f5f9f" stroke-width="3"/>',
        '<circle cx="550" cy="265" r="185" fill="#f59f3a" fill-opacity="0.32" '
        'stroke="#b66d13" stroke-width="3"/>',
        '<circle cx="450" cy="395" r="185" fill="#5abf8a" fill-opacity="0.32" '
        'stroke="#2f855a" stroke-width="3"/>',
        svg_text(245, 120, a, size=26, weight="700", fill="#1f4f8f"),
        svg_text(655, 120, b, size=26, weight="700", fill="#9a570d"),
        svg_text(450, 590, c, size=26, weight="700", fill="#24734b"),
        svg_text(255, 260, count_by_region.get(a, 0), size=34, weight="700"),
        svg_text(645, 260, count_by_region.get(b, 0), size=34, weight="700"),
        svg_text(450, 500, count_by_region.get(c, 0), size=34, weight="700"),
        svg_text(450, 220, count_by_region.get(ab, 0), size=34, weight="700"),
        svg_text(360, 390, count_by_region.get(ac, 0), size=34, weight="700"),
        svg_text(540, 390, count_by_region.get(bc, 0), size=34, weight="700"),
        svg_text(450, 330, count_by_region.get(abc, 0), size=34, weight="700"),
        svg_text(255, 288, f"{a} only", size=14, weight="400", fill="#374151"),
        svg_text(645, 288, f"{b} only", size=14, weight="400", fill="#374151"),
        svg_text(450, 528, f"{c} only", size=14, weight="400", fill="#374151"),
        svg_text(450, 248, f"{a} & {b}", size=14, weight="400", fill="#374151"),
        svg_text(360, 418, f"{a} & {c}", size=14, weight="400", fill="#374151"),
        svg_text(540, 418, f"{b} & {c}", size=14, weight="400", fill="#374151"),
        svg_text(450, 358, "all three", size=14, weight="400", fill="#374151"),
        svg_text(
            450,
            610,
            "Circle geometry is illustrative; numbers are exact cluster counts.",
            size=13,
            weight="400",
            fill="#6b7280",
        ),
        "</svg>",
    ]
    path.write_text("\n".join(svg) + "\n")


def call_row(call: Call) -> Dict[str, object]:
    return {
        "call_uid": call.uid,
        "caller": call.caller,
        "chrom": call.chrom,
        "pos": call.pos,
        "end": call.end,
        "svtype": call.svtype,
        "svlen": "" if call.svlen is None else call.svlen,
        "chr2": call.chr2,
        "pos2": "" if call.pos2 is None else call.pos2,
        "filter": call.filt,
        "qual": call.qual,
        "support_total": call.support_total,
        "support_control": call.support_control,
        "support_treated": call.support_treated,
        "vcf_id": call.vcf_id,
        "source": call.source,
    }


def cluster_calls(calls: Sequence[Call], matches: Sequence[Match]) -> Dict[str, str]:
    uf = UnionFind(call.uid for call in calls)
    for match in matches:
        uf.union(match.a_uid, match.b_uid)

    roots = sorted({uf.find(call.uid) for call in calls})
    root_to_cluster = {root: f"cluster_{i + 1:06d}" for i, root in enumerate(roots)}
    return {call.uid: root_to_cluster[uf.find(call.uid)] for call in calls}


def write_report(
    path: Path,
    callers: Sequence[str],
    calls_by_caller: Dict[str, List[Call]],
    pairwise_summary: List[Dict[str, object]],
    cluster_summary: List[Dict[str, object]],
    venn_counts: Sequence[Dict[str, object]],
    args: argparse.Namespace,
) -> None:
    total_clusters = len(cluster_summary)
    shared_all = sum(1 for row in cluster_summary if row["n_callers"] == len(callers))
    with path.open("w") as handle:
        handle.write("# SV caller comparison report\n\n")
        handle.write(f"- Input directory: `{args.input_dir}`\n")
        handle.write(f"- Output directory: `{args.output_dir}`\n")
        handle.write(f"- Breakpoint distance tolerance: {args.distance} bp\n")
        handle.write(
            f"- Minimum reciprocal overlap for intervals: {args.min_reciprocal_overlap}\n"
        )
        handle.write(f"- Total merged event clusters: {total_clusters}\n")
        handle.write(f"- Clusters shared by all callers: {shared_all}\n\n")

        handle.write("## Calls by caller\n\n")
        handle.write("| caller | calls |\n|---|---:|\n")
        for caller in callers:
            handle.write(f"| {caller} | {len(calls_by_caller[caller])} |\n")

        handle.write("\n## Pairwise similarity\n\n")
        handle.write(
            "| caller A | caller B | matches | unique A | unique B | Jaccard |\n"
            "|---|---|---:|---:|---:|---:|\n"
        )
        for row in pairwise_summary:
            handle.write(
                f"| {row['caller_a']} | {row['caller_b']} | {row['matches']} | "
                f"{row['unique_a']} | {row['unique_b']} | {row['jaccard']} |\n"
            )

        if len(callers) == 3 and venn_counts:
            handle.write("\n## Venn diagram\n\n")
            handle.write("![SV caller overlap](venn_diagram.svg)\n\n")
            handle.write("| region | count |\n|---|---:|\n")
            for row in venn_counts:
                handle.write(f"| {row['callers']} | {row['count']} |\n")

        handle.write("\n## Output files\n\n")
        for filename in (
            "normalized_calls.tsv",
            "pairwise_matches.tsv",
            "pairwise_summary.tsv",
            "cluster_summary.tsv",
            "cluster_calls.tsv",
            "unique_calls.tsv",
            "shared_by_all_callers.tsv",
            "venn_counts.tsv",
            "venn_diagram.svg",
        ):
            handle.write(f"- `{filename}`\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compare SV VCF calls across callers with breakpoint tolerance."
    )
    parser.add_argument("--input-dir", default="data/sv/summary")
    parser.add_argument("--output-dir", default="data/sv/summary/comparison")
    parser.add_argument("--vcf", action="append", default=[])
    parser.add_argument("--distance", type=int, default=500)
    parser.add_argument("--min-reciprocal-overlap", type=float, default=0.5)
    parser.add_argument("--min-ins-length-ratio", type=float, default=0.5)
    parser.add_argument("--include-secondary-bnd", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if args.vcf:
        vcf_paths = [Path(path) for path in args.vcf]
    else:
        vcf_paths = sorted(input_dir.glob("*.vcf")) + sorted(input_dir.glob("*.vcf.gz"))

    if len(vcf_paths) < 2:
        raise SystemExit("Need at least two VCF files to compare.")

    calls: List[Call] = []
    for path in vcf_paths:
        calls.extend(parse_vcf(path, args.include_secondary_bnd))

    callers = sorted({call.caller for call in calls})
    calls_by_caller = {
        caller: [call for call in calls if call.caller == caller]
        for caller in callers
    }

    all_matches: List[Match] = []
    pairwise_summary: List[Dict[str, object]] = []
    for i, caller_a in enumerate(callers):
        for caller_b in callers[i + 1 :]:
            matches = pairwise_matches(
                calls_by_caller[caller_a],
                calls_by_caller[caller_b],
                args.distance,
                args.min_reciprocal_overlap,
                args.min_ins_length_ratio,
            )
            all_matches.extend(matches)
            n_a = len(calls_by_caller[caller_a])
            n_b = len(calls_by_caller[caller_b])
            n_match = len(matches)
            union = n_a + n_b - n_match
            pairwise_summary.append(
                {
                    "caller_a": caller_a,
                    "caller_b": caller_b,
                    "calls_a": n_a,
                    "calls_b": n_b,
                    "matches": n_match,
                    "unique_a": n_a - n_match,
                    "unique_b": n_b - n_match,
                    "jaccard": round(n_match / union, 6) if union else 0,
                    "overlap_coefficient": round(n_match / min(n_a, n_b), 6)
                    if min(n_a, n_b)
                    else 0,
                }
            )

    uid_to_cluster = cluster_calls(calls, all_matches)
    uid_to_call = {call.uid: call for call in calls}
    cluster_to_calls: Dict[str, List[Call]] = {}
    for call in calls:
        cluster_to_calls.setdefault(uid_to_cluster[call.uid], []).append(call)

    cluster_summary: List[Dict[str, object]] = []
    cluster_call_rows: List[Dict[str, object]] = []
    unique_rows: List[Dict[str, object]] = []
    shared_rows: List[Dict[str, object]] = []
    for cluster_id, cluster_members in sorted(cluster_to_calls.items()):
        member_callers = sorted({call.caller for call in cluster_members})
        representative = min(
            cluster_members,
            key=lambda call: (
                call.chrom,
                call.pos,
                call.end,
                call.svtype,
                call.uid,
            ),
        )
        row = {
            "cluster_id": cluster_id,
            "n_calls": len(cluster_members),
            "n_callers": len(member_callers),
            "callers": ",".join(member_callers),
            "representative_svtype": representative.svtype,
            "representative_chrom": representative.chrom,
            "representative_pos": representative.pos,
            "representative_end": representative.end,
            "representative_chr2": representative.chr2,
            "representative_pos2": ""
            if representative.pos2 is None
            else representative.pos2,
        }
        cluster_summary.append(row)

        for call in cluster_members:
            call_data = call_row(call)
            call_data["cluster_id"] = cluster_id
            call_data["cluster_callers"] = ",".join(member_callers)
            cluster_call_rows.append(call_data)
            if len(member_callers) == 1:
                unique_rows.append(call_data)
            if len(member_callers) == len(callers):
                shared_rows.append(call_data)

    venn_counts = build_venn_counts(callers, cluster_summary)

    write_tsv(
        output_dir / "normalized_calls.tsv",
        (call_row(call) for call in calls),
        [
            "call_uid",
            "caller",
            "chrom",
            "pos",
            "end",
            "svtype",
            "svlen",
            "chr2",
            "pos2",
            "filter",
            "qual",
            "support_total",
            "support_control",
            "support_treated",
            "vcf_id",
            "source",
        ],
    )

    write_tsv(
        output_dir / "pairwise_matches.tsv",
        (
            {
                "caller_a": match.caller_a,
                "call_a": match.a_uid,
                "caller_b": match.caller_b,
                "call_b": match.b_uid,
                "match_type": match.match_type,
                "pos_distance": match.pos_distance,
                "end_distance": match.end_distance,
                "reciprocal_overlap": round(match.reciprocal_overlap, 6),
                "call_a_locus": f"{uid_to_call[match.a_uid].chrom}:"
                f"{uid_to_call[match.a_uid].pos}-{uid_to_call[match.a_uid].end}",
                "call_b_locus": f"{uid_to_call[match.b_uid].chrom}:"
                f"{uid_to_call[match.b_uid].pos}-{uid_to_call[match.b_uid].end}",
            }
            for match in all_matches
        ),
        [
            "caller_a",
            "call_a",
            "caller_b",
            "call_b",
            "match_type",
            "pos_distance",
            "end_distance",
            "reciprocal_overlap",
            "call_a_locus",
            "call_b_locus",
        ],
    )

    write_tsv(
        output_dir / "pairwise_summary.tsv",
        pairwise_summary,
        [
            "caller_a",
            "caller_b",
            "calls_a",
            "calls_b",
            "matches",
            "unique_a",
            "unique_b",
            "jaccard",
            "overlap_coefficient",
        ],
    )

    write_tsv(
        output_dir / "cluster_summary.tsv",
        cluster_summary,
        [
            "cluster_id",
            "n_calls",
            "n_callers",
            "callers",
            "representative_svtype",
            "representative_chrom",
            "representative_pos",
            "representative_end",
            "representative_chr2",
            "representative_pos2",
        ],
    )

    cluster_call_fields = [
        "cluster_id",
        "cluster_callers",
        "call_uid",
        "caller",
        "chrom",
        "pos",
        "end",
        "svtype",
        "svlen",
        "chr2",
        "pos2",
        "filter",
        "qual",
        "support_total",
        "support_control",
        "support_treated",
        "vcf_id",
        "source",
    ]
    write_tsv(output_dir / "cluster_calls.tsv", cluster_call_rows, cluster_call_fields)
    write_tsv(output_dir / "unique_calls.tsv", unique_rows, cluster_call_fields)
    write_tsv(
        output_dir / "shared_by_all_callers.tsv",
        shared_rows,
        cluster_call_fields,
    )
    if venn_counts:
        write_tsv(
            output_dir / "venn_counts.tsv",
            venn_counts,
            ["region", "callers", "count"],
        )
        write_venn_svg(output_dir / "venn_diagram.svg", callers, venn_counts)

    write_report(
        output_dir / "summary_report.md",
        callers,
        calls_by_caller,
        pairwise_summary,
        cluster_summary,
        venn_counts,
        args,
    )

    print(f"[INFO] Parsed {len(calls)} calls from {len(vcf_paths)} VCF files.")
    print(f"[INFO] Wrote comparison outputs to {output_dir}")


if __name__ == "__main__":
    main()
