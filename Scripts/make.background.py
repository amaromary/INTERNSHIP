#!/usr/bin/env python3
"""
Build a chimera-free background transcriptome for 

"""
import argparse
import random
import re
from collections import defaultdict


GNM = re.compile(r'gene_name "([^"]+)"')
TID = re.compile(r'transcript_id "([^"]+)"')


def load_l1_bed(bed_path):
    """Load L1 intervals per chromosome, sorted by start.
    """
    iv = defaultdict(list)
    n = 0
    with open(bed_path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            try:
                s, e = int(p[1]), int(p[2])
            except ValueError:
                continue
            iv[p[0]].append((s, e))
            n += 1
    for c in iv:
        iv[c].sort()
    print(f"loaded {n} L1 elements across {len(iv)} chromosomes")
    return iv


def overlaps_l1(iv, chrom, s, e):
    """Does interval [s, e] on `chrom` overlap any L1?
    """
    arr = iv.get(chrom, [])
    for (ts, te) in arr:
        # standard overlap: intervals touch if ts <= e AND s <= te
        if ts <= e and s <= te:
            return True
        # early exit: L1 starts past our exon's end, no further overlaps possible
        if ts > e:
            break
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True,
                    help="Input GTF (must use chr1/chr2/... naming to match L1 BED)")
    ap.add_argument("--l1-bed", required=True,
                    help="L1 elements in BED format")
    ap.add_argument("--out-gtf", required=True,
                    help="Output filtered GTF")
    ap.add_argument("--n-bg", type=int, default=20000,
                    help="Number of transcripts to subsample (default: 20000)")
    ap.add_argument("--buffer", type=int, default=200,
                    help="bp to extend each exon on both sides before checking "
                         "overlap (default: 200)")
    ap.add_argument("--seed", type=int, default=42,
                    help="Random seed for subsampling (default: 42)")
    args = ap.parse_args()

    iv = load_l1_bed(args.l1_bed)

   
    print("reading GTF...")
    tx_lines = defaultdict(list)     # tid -> [full GTF lines to write out]
    tx_exons = defaultdict(list)     # tid -> [(start, end), ...]
    tx_meta = {}                     # tid -> (chrom, strand)
    n_lines = 0
    with open(args.gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] not in ("transcript", "exon"):
                continue
            ti = TID.search(p[8])
            if not ti:
                continue
            tid = ti.group(1)

  
            chrom = p[0]
            is_standard = chrom.startswith("chr") and (chrom[3:].isdigit() or chrom[3:] in ("X", "Y", "M", "MT"))
            if not is_standard:
                continue

            tx_lines[tid].append(line)
            if p[2] == "exon":
                try:
                    tx_exons[tid].append((int(p[3]), int(p[4])))
                    tx_meta[tid] = (chrom, p[6])
                except ValueError:
                    continue
            n_lines += 1

    print(f"parsed {n_lines} transcript/exon lines across {len(tx_exons)} transcripts")

   
    eligible = []
    n_single = 0
    n_l1_hit = 0
    for tid, exons in tx_exons.items():
        if len(exons) < 2:
            n_single += 1
            continue
        chrom, strand = tx_meta[tid]
        
        hit = False
        for (s, e) in exons:
            if overlaps_l1(iv, chrom, s - args.buffer, e + args.buffer):
                hit = True
                break
        if hit:
            n_l1_hit += 1
        else:
            eligible.append(tid)

    print(f"filter results:")
    print(f"  single-exon transcripts (excluded):    {n_single}")
    print(f"  multi-exon with L1 near an exon:       {n_l1_hit}")
    print(f"  ELIGIBLE (chimera-free background):    {len(eligible)}")

    if len(eligible) < args.n_bg:
        print(f"WARNING: only {len(eligible)} eligible transcripts, "
              f"less than requested {args.n_bg}. Keeping all eligible.")
        pick = set(eligible)
    else:
        random.seed(args.seed)
        pick = set(random.sample(eligible, args.n_bg))
        print(f"subsampled {len(pick)} transcripts (seed={args.seed})")

    # Write filtered GTF
    n_written = 0
    with open(args.out_gtf, "w") as out:
        for tid in pick:
            for line in tx_lines[tid]:
                out.write(line)
                n_written += 1
    print(f"wrote {n_written} lines to {args.out_gtf}")
    print(f"background contains {len(pick)} transcripts")


if __name__ == "__main__":
    main()
