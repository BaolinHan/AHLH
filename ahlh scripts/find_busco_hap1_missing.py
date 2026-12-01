#!/usr/bin/env python3
"""Locate BUSCO genes complete in hap2 but missing/fragmented in hap1."""

import argparse
import csv
import os
import sys
from collections import defaultdict

PRESENT = {"Complete", "Duplicated"}
STATUSES = PRESENT | {"Fragmented", "Missing"}


def require_file(path, label):
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        raise FileNotFoundError(f"{label} does not exist or is empty: {path}")


def read_busco_table(path):
    """Return BUSCO ID -> all status/locus records from full_table.tsv."""
    records = defaultdict(list)
    with open(path, encoding="utf-8-sig") as fh:
        for lineno, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 2 or fields[1] not in STATUSES:
                continue
            records[fields[0]].append({
                "status": fields[1],
                "contig": fields[2].strip() if len(fields) > 2 else "",
                "start": fields[3].strip() if len(fields) > 3 else "",
                "end": fields[4].strip() if len(fields) > 4 else "",
                "line": lineno,
            })
    if not records:
        raise ValueError(f"No BUSCO records found in {path}; use genome-mode full_table.tsv")
    return records


def best_status(records):
    statuses = {record["status"] for record in records}
    for status in ("Duplicated", "Complete", "Fragmented", "Missing"):
        if status in statuses:
            return status
    return "Not_found"


def read_agp(path):
    """Return component ID -> AGP placements."""
    placements = defaultdict(list)
    if not path:
        return placements
    with open(path, encoding="utf-8") as fh:
        for lineno, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 9:
                raise ValueError(f"{path}:{lineno}: invalid AGP row")
            if fields[4] not in {"W", "D", "F", "P", "O"}:
                continue
            try:
                obj_start, obj_end = int(fields[1]), int(fields[2])
                component_start, component_end = int(fields[6]), int(fields[7])
            except ValueError as exc:
                raise ValueError(f"{path}:{lineno}: invalid AGP coordinate") from exc
            placements[fields[5]].append({
                "scaffold": fields[0],
                "obj_start": obj_start,
                "obj_end": obj_end,
                "component_start": component_start,
                "component_end": component_end,
                "orientation": fields[8],
            })
    return placements


def map_to_agp(contig, start, end, placements):
    """Map a BUSCO contig interval to AGP scaffold coordinates."""
    try:
        start, end = sorted((int(start), int(end)))
    except (TypeError, ValueError):
        return [{"scaffold": "", "start": "", "end": "", "orientation": ""}]

    result = []
    for place in placements.get(contig, []):
        cstart = place["component_start"]
        cend = place["component_end"]
        if not (cstart <= start <= end <= cend):
            continue
        if place["orientation"] == "+":
            mapped_start = place["obj_start"] + start - cstart
            mapped_end = place["obj_start"] + end - cstart
        else:
            mapped_start = place["obj_start"] + cend - end
            mapped_end = place["obj_start"] + cend - start
        result.append({
            "scaffold": place["scaffold"],
            "start": str(mapped_start),
            "end": str(mapped_end),
            "orientation": place["orientation"],
        })
    return result or [{"scaffold": "", "start": "", "end": "", "orientation": ""}]


def main():
    parser = argparse.ArgumentParser(
        description=("Find BUSCO IDs that are Complete/Duplicated in hap2 but "
                     "Missing/Fragmented in hap1, and report hap2 contigs."))
    parser.add_argument("--hap1-table", required=True,
                        help="BUSCO full_table.tsv for ML-27.hap1.addCollapsed.fa")
    parser.add_argument("--hap2-table", required=True,
                        help="BUSCO full_table.tsv for ML-27.hap2.addCollapsed.fa")
    parser.add_argument("--hap1-agp", help="optional hap1 RagTag ragtag.scaffold.agp")
    parser.add_argument("--hap2-agp", help="optional hap2 RagTag ragtag.scaffold.agp")
    parser.add_argument("--out", default="ML-27.hap1_incomplete_hap2_complete.tsv",
                        help="output TSV path")
    args = parser.parse_args()

    try:
        require_file(args.hap1_table, "hap1 BUSCO table")
        require_file(args.hap2_table, "hap2 BUSCO table")
        if args.hap1_agp:
            require_file(args.hap1_agp, "hap1 AGP")
        if args.hap2_agp:
            require_file(args.hap2_agp, "hap2 AGP")
        hap1 = read_busco_table(args.hap1_table)
        hap2 = read_busco_table(args.hap2_table)
        if set(hap1) != set(hap2):
            only1 = len(set(hap1) - set(hap2))
            only2 = len(set(hap2) - set(hap1))
            raise ValueError(
                f"BUSCO ID sets differ: hap1-only={only1}, hap2-only={only2}. "
                "Check that the same lineage and BUSCO version were used.")
        hap1_agp = read_agp(args.hap1_agp)
        hap2_agp = read_agp(args.hap2_agp)

        header = [
            "busco_id", "hap1_status", "hap2_status", "hap2_contig",
            "hap2_start", "hap2_end", "hap2_scaffold", "hap2_scaffold_start",
            "hap2_scaffold_end", "hap2_orientation", "hap1_fragment_contig",
            "hap1_fragment_start", "hap1_fragment_end", "hap1_fragment_scaffold",
        ]
        rows = []
        selected = []
        for busco_id in sorted(hap2):
            status1 = best_status(hap1[busco_id])
            status2 = best_status(hap2[busco_id])
            if status1 in PRESENT or status2 not in PRESENT:
                continue
            selected.append(busco_id)
            hap1_fragments = [r for r in hap1[busco_id] if r["status"] == "Fragmented"]
            fragment_contigs = ";".join(r["contig"] for r in hap1_fragments)
            fragment_starts = ";".join(r["start"] for r in hap1_fragments)
            fragment_ends = ";".join(r["end"] for r in hap1_fragments)
            fragment_scaffolds = ";".join(sorted({
                hit["scaffold"]
                for r in hap1_fragments
                for hit in map_to_agp(r["contig"], r["start"], r["end"], hap1_agp)
                if hit["scaffold"]
            }))
            for locus in hap2[busco_id]:
                if locus["status"] not in PRESENT:
                    continue
                for mapped in map_to_agp(locus["contig"], locus["start"], locus["end"], hap2_agp):
                    rows.append([
                        busco_id, status1, status2, locus["contig"], locus["start"],
                        locus["end"], mapped["scaffold"], mapped["start"],
                        mapped["end"], mapped["orientation"], fragment_contigs,
                        fragment_starts, fragment_ends, fragment_scaffolds,
                    ])

        parent = os.path.dirname(os.path.abspath(args.out))
        os.makedirs(parent, exist_ok=True)
        with open(args.out, "w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)

        print(f"Compared {len(hap1)} shared BUSCO IDs.")
        print(f"Selected {len(selected)} BUSCO IDs; wrote {len(rows)} locus rows.")
        print(f"Report: {args.out}")
        if selected:
            print("BUSCO IDs: " + ", ".join(selected))
        else:
            print("No BUSCO is Complete/Duplicated in hap2 and Missing/Fragmented in hap1.")
        if not args.hap2_agp:
            print("Tip: add --hap2-agp to locate each hap2 contig on a RagTag scaffold.", file=sys.stderr)
        print("Warning: BUSCO absence alone does not prove a deletion; verify coverage and hap1-vs-hap2 alignment.")
        return 0
    except (FileNotFoundError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
