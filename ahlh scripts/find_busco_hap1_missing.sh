#!/usr/bin/env bash
# Identify BUSCO genes complete in hap2 but not complete in hap1.
# Usage: bash find_busco_hap1_missing.sh --hap1-table H1/full_table.tsv \
#          --hap2-table H2/full_table.tsv [--hap2-agp ragtag.scaffold.agp] \
#          [--hap1-agp ragtag.scaffold.agp] [--out ML-27.busco_diff.tsv]
# BUSCO full_table.tsv must come from the SAME lineage dataset and version.
set -euo pipefail
python3 - "$@" <<'PY'
import argparse
import csv
import os
import re
import sys
from collections import defaultdict

p = argparse.ArgumentParser(description='Locate BUSCO genes present in hap2 but incomplete in hap1; no assembly files are modified.')
p.add_argument('--hap1-table', required=True, help='BUSCO full_table.tsv for ML-27.hap1.addCollapsed.fa')
p.add_argument('--hap2-table', required=True, help='BUSCO full_table.tsv for ML-27.hap2.addCollapsed.fa')
p.add_argument('--hap1-agp', help='optional ragtag.scaffold.agp for hap1')
p.add_argument('--hap2-agp', help='optional ragtag.scaffold.agp for hap2; reports reference chromosome/scaffold')
p.add_argument('--out', default='ML-27.hap1_incomplete_hap2_complete.tsv')
a = p.parse_args()
for path in (a.hap1_table, a.hap2_table, a.hap1_agp, a.hap2_agp):
    if path and (not os.path.isfile(path) or not os.path.getsize(path)):
        p.error(f'missing or empty input: {path}')

PRESENT = {'Complete', 'Duplicated'}
STATUSES = PRESENT | {'Fragmented', 'Missing'}

def read_busco(path):
    data = defaultdict(list)
    with open(path, encoding='utf-8-sig') as fh:
        for lineno, line in enumerate(fh, 1):
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\r\n').split('\t')
            if len(f) < 2 or f[1] not in STATUSES:
                continue
            # Standard BUSCO genome-mode full_table columns: BUSCO, status,
            # sequence, start, end, score, length. Duplicated IDs may have
            # multiple lines; retain ALL loci, not just the first row.
            chrom = f[2].strip() if len(f) > 2 else ''
            start = f[3].strip() if len(f) > 3 else ''
            end = f[4].strip() if len(f) > 4 else ''
            data[f[0]].append((f[1], chrom, start, end, lineno))
    if not data:
        p.error(f'no BUSCO records found in {path}; use genome-mode full_table.tsv')
    return data

def rank_status(records):
    statuses = {r[0] for r in records}
    if 'Duplicated' in statuses: return 'Duplicated'
    if 'Complete' in statuses: return 'Complete'
    if 'Fragmented' in statuses: return 'Fragmented'
    return 'Missing'

def read_agp(path):
    groups = defaultdict(list)
    if not path:
        return groups
    with open(path, encoding='utf-8') as fh:
        for lineno, line in enumerate(fh, 1):
            if not line.strip() or line.startswith('#'):
                continue
            f = line.split()
            if len(f) < 9:
                p.error(f'{path}:{lineno}: invalid AGP row')
            if f[4] not in ('W', 'D', 'F', 'P', 'O'):
                continue
            try:
                obj_begin, obj_end = int(f[1]), int(f[2])
                ctg_begin, ctg_end = int(f[6]), int(f[7])
            except ValueError:
                p.error(f'{path}:{lineno}: non-integer AGP coordinate')
            groups[f[5]].append((f[0], obj_begin, obj_end, ctg_begin, ctg_end, f[8]))
    return groups

def placement(contig, start, end, agp):
    hits = agp.get(contig, ())
    if not hits:
        return [('', '', '', '')]
    result = []
    for obj, ob, oe, cb, ce, strand in hits:
        left = right = ''
        try:
            s, e = sorted((int(start), int(end)))
            if cb <= s <= e <= ce and strand in ('+', '-'):
                if strand == '+':
                    left, right = ob + s - cb, ob + e - cb
                else:
                    left, right = ob + ce - e, ob + ce - s
        except (TypeError, ValueError):
            pass
        result.append((obj, str(left), str(right), strand))
    return result

h1 = read_busco(a.hap1_table)
h2 = read_busco(a.hap2_table)
if set(h1) != set(h2):
    only1 = len(set(h1) - set(h2))
    only2 = len(set(h2) - set(h1))
    p.error(f'BUSCO ID sets differ (hap1-only={only1}, hap2-only={only2}); check lineage/version before comparing')
agp1 = read_agp(a.hap1_agp)
agp2 = read_agp(a.hap2_agp)
headers = ['busco_id','hap1_status','hap2_status','hap2_contig','hap2_start','hap2_end',
           'hap2_scaffold','hap2_scaffold_start','hap2_scaffold_end','hap2_orientation',
           'hap1_fragment_contig','hap1_fragment_start','hap1_fragment_end','hap1_fragment_scaffold']
ids = []
rows = []
for busco in sorted(h2):
    s1, s2 = rank_status(h1[busco]), rank_status(h2[busco])
    if s1 in PRESENT or s2 not in PRESENT:
        continue
    ids.append(busco)
    # Keep all hap2 Complete/Duplicated hits; BUSCO Duplicated has >1 locus.
    loci2 = [r for r in h2[busco] if r[0] in PRESENT]
    fragments = [r for r in h1[busco] if r[0] == 'Fragmented']
    frag_text = (';'.join(r[1] for r in fragments),
                 ';'.join(r[2] for r in fragments),
                 ';'.join(r[3] for r in fragments),
                 ';'.join(sorted({hit[0] for r in fragments for hit in placement(r[1],r[2],r[3],agp1) if hit[0]})))
    for _, contig, start, end, _ in loci2:
        for obj, ob, oe, strand in placement(contig, start, end, agp2):
            rows.append([busco, s1, s2, contig, start, end, obj, ob, oe, strand, *frag_text])
if not rows:
    print('No BUSCO IDs satisfy: hap2 Complete/Duplicated AND hap1 Missing/Fragmented.', file=sys.stderr)
with open(a.out, 'w', newline='', encoding='utf-8') as out:
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    writer.writerow(headers)
    writer.writerows(rows)
print(f'Compared {len(h1)} shared BUSCO IDs; {len(ids)} BUSCO genes are complete/duplicated in hap2 but not hap1.')
print(f'Report: {a.out} ({len(rows)} rows; duplicated BUSCOs may have multiple loci).')
if ids:
    print('BUSCO IDs: ' + ', '.join(ids))
if not a.hap2_agp:
    print('TIP: pass --hap2-agp to identify whether these contigs are placed on chr1.', file=sys.stderr)
print('NOTE: BUSCO non-completeness is not proof of sequence deletion; verify the region with read coverage and hap1-vs-hap2 alignment.')
PY
