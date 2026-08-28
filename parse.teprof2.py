#!/usr/bin/env python3
import argparse, os, sys, csv, re
from statistics import mean

def load_final(path):
    with open(path) as fh:
        return set(l.strip().strip("\r") for l in fh if l.strip())

def load_expr(path):
    expr = {}
    with open(path) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3: continue
            try: tpm = float(p[2])
            except ValueError: continue
            expr.setdefault(p[1], []).append(tpm)
    return {t: mean(v) for t, v in expr.items()}

def load_te(path, final):
    te = {}
    rows = 0; matched = 0
    tcons_re = re.compile(r'\b(TCONS_\d+)\b')
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").rstrip("\r").split("\t")
            if len(p) < 35: continue
            rows += 1
            m = tcons_re.search(line)
            if not m: continue
            tid = m.group(1)
            if tid in final:
                matched += 1
                if tid not in te:
                    te[tid] = p[34].strip()
    sys.stderr.write(
        f"[load_te] rows>=35col: {rows}; rows with a final-set TCONS: {matched}; "
        f"unique TEs mapped: {len(te)}\n")
    if te:
        sys.stderr.write(f"[load_te] examples: {list(te.items())[:3]}\n")
    return te

ATTR = re.compile(r'(\w+) "([^"]*)"')
def gtf_attrs(field):
    return dict(ATTR.findall(field))

def first_junctions(gtf_path, final):
    exons = {}
    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#"): continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "exon": continue
            a = gtf_attrs(p[8])
            tid = a.get("transcript_id")
            if tid not in final: continue
            try: en = int(a.get("exon_number", "0"))
            except ValueError: continue
            exons.setdefault(tid, []).append(
                (en, int(p[3]), int(p[4]), p[0], p[6], a.get("gene_name", "NA")))
    out = {}
    for tid, exl in exons.items():
        if len(exl) < 2: continue
        exl.sort()
        e1, e2 = exl[0], exl[1]
        chrom, strand, gene = e1[3], e1[4], e1[5]
        if strand == "+":
            j1, j2 = e1[2], e2[1]
        else:
            j1, j2 = e1[1], e2[2]
        out[tid] = (chrom, strand, min(j1, j2), max(j1, j2), gene)
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--teprof2-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = a.teprof2_dir
    final = load_final(os.path.join(d, "candidate_names.txt"))
    expr = load_expr(os.path.join(d, "allCandidateStatistics.tsv"))
    cands = [f for f in os.listdir(d) if f.endswith("_annotated_filtered_test_all")]
    pref = [f for f in cands if f.startswith("reference_merged_candidates")]
    chosen = (pref or cands)
    if not chosen:
        sys.exit("no *_annotated_filtered_test_all in " + d)
    ann = os.path.join(d, chosen[0])
    sys.stderr.write(f"[ann] using annotation file: {chosen[0]}\n")
    te = load_te(ann, final)
    junc = first_junctions(os.path.join(d, "reference_merged_candidates.gtf"), final)

    rows, seen = [], set()
    for tid in final:
        if tid not in junc: continue
        chrom, strand, js, je, gene = junc[tid]
        key = (chrom, js, je)
        if key in seen: continue
        seen.add(key)
        rows.append({
            "transcript_id": tid, "chrom": chrom, "strand": strand,
            "junction_start": js, "junction_end": je,
            "te_subfamily": te.get(tid, "NA"), "host_gene": gene,
            "expression": round(expr.get(tid, float("nan")), 3)
                          if expr.get(tid) == expr.get(tid) else "NA",
        })
    if not rows: sys.exit("no final calls resolved to junctions")
    with open(a.out, "w") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print(f"parsed {len(rows)} unique TEProf2 chimera calls -> {a.out}")
    withte = sum(1 for r in rows if r["te_subfamily"] != "NA")
    print(f"  with TE subfamily: {withte}/{len(rows)}")

if __name__ == "__main__":
    main()
