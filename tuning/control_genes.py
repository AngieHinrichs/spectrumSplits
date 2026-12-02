#!/usr/bin/env python3
"""Draw a length-matched random control gene list for gene_hit_contrasts.py.

Step 12's synonymous control shows the comparison itself is unbiased.  It
cannot show that a nonsynonymous excess belongs to the genes tested rather
than to nonsynonymous changes anywhere.  This draws ordinary genes to run the
same test on: if they show the same excess, the candidate list's signal is
weaker than it looks; if they stay flat, the candidates stand out against
them as well as against chance.

For each gene in --match, --per_gene protein-coding genes whose CDS length is
within --tolerance of it are drawn at random (the closest ones if too few
qualify), never the same gene twice.  A gene is not eligible if:

  - it is named in --match or any --exclude list (any name or locus tag);
  - more than --max_masked of its CDS lies in the --mask BED intervals,
    since a masked site cannot carry a hit;
  - its product matches --exclude_product, a regular expression for
    functions that should not be in a control (DNA metabolism, say).

The output is a gene list in the usual format, one locus tag per line, each
with a comment naming the gene it was matched to; give it to
gene_hit_contrasts.py --genes.  --seed makes the draw reproducible.

Usage:
  control_genes.py --annotation NC_012345.1.gff3.gz \\
      --match repair_genes.txt --exclude resistance_genes.txt \\
      --mask selection_loci.bed,alignment_loci.bed \\
      --exclude_product '(?i)(DNA|repair|replicat)' \\
      --output control_genes.txt

  control_genes.py --selftest
"""

import argparse
import bisect
import random
import re
import sys

from annotate_sites import (MATURE_TYPES, load_annotation,
                            merge_intervals, resolve_region_names)


def read_names(path):
    names = []
    with open(path) as fh:
        for line in fh:
            line = line.split("#", 1)[0].strip()
            if line:
                names.append(line.split()[0])
    return names


def read_bed(paths):
    """Merged 1-based inclusive intervals, all chromosomes pooled."""
    ivs = []
    for path in paths:
        with open(path) as fh:
            for line in fh:
                f = line.split("\t")
                if len(f) >= 3 and not line.startswith(("#", "track")):
                    ivs.append((int(f[1]) + 1, int(f[2])))
    ivs.sort()
    out = []
    for s, e in ivs:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def masked_bases(ivs, starts, s, e):
    n = 0
    i = max(bisect.bisect_right(starts, s) - 1, 0)
    while i < len(ivs) and ivs[i][0] <= e:
        a, b = ivs[i]
        n += max(0, min(b, e) - max(a, s) + 1)
        i += 1
    return n


def locus_key(f):
    """The key a control is listed under: a CDS's locus, or a mature
    peptide's name (nsp3), which resolve_region_names finds again."""
    if f.ftype in MATURE_TYPES:
        return f.gene or f"{f.seqid}:{f.start}-{f.end}"
    return f.locus_tag or f.gene or f"{f.seqid}:{f.start}-{f.end}"


def is_coding(f):
    return f.ftype == "CDS" or (f.ftype in MATURE_TYPES and f.cds is not None)


def cds_loci(features):
    """locus key -> (first feature, protein length in bp, intervals).

    Protein-coding loci and mature peptides.  A locus with several CDSs
    (SARS-CoV-2 ORF1ab: pp1ab in two rows, plus pp1a) is as long as its
    longest protein, not its first row.
    """
    rows = {}
    for f in features:
        if is_coding(f):
            rows.setdefault(locus_key(f), []).append(f)
    out = {}
    for key, fs in rows.items():
        if fs[0].ftype in MATURE_TYPES:
            length = sum(f.end - f.start + 1 for f in fs)
        else:
            prots = {}
            for f in fs:
                segs = f.segments or (f,)
                prots[id(segs)] = segs
            length = max(sum(x.end - x.start + 1 for x in segs)
                         for segs in prots.values())
        out[key] = (fs[0], length,
                    merge_intervals([(f.start, f.end) for f in fs]))
    return out


def mostly_overlap(a, b):
    """True if two interval lists share over half of the shorter one.

    Neighbouring bacterial genes often overlap by a few bases, which keeps
    them both eligible; a gene and a peptide inside it (ORF1ab and nsp12)
    are the same sequence, and cannot be control and target at once.
    """
    shared = sum(max(0, min(e1, e2) - max(s1, s2) + 1)
                 for s1, e1 in a for s2, e2 in b)
    la = sum(e - s + 1 for s, e in a)
    lb = sum(e - s + 1 for s, e in b)
    return shared * 2 > min(la, lb)


def draw(features, match, exclude, mask, exclude_product, per_gene,
         tolerance, max_masked, seed):
    """([(control locus, its length, product, matched name, matched length)],
    pool size, warnings)"""
    loci = cds_loci(features)
    starts = [s for s, _e in mask]
    pattern = re.compile(exclude_product) if exclude_product else None
    notes = []

    def keys_for(names, what):
        matched, missing = resolve_region_names(features, names)
        out = {}
        for name, feats in matched.items():
            for f in feats:
                if is_coding(f):
                    out.setdefault(name, set()).add(locus_key(f))
        for name in missing:
            notes.append(f"{name} ({what}): not found in the annotation")
        for name in matched:
            if name not in out:
                notes.append(f"{name} ({what}): found, but not protein-coding")
        return out

    targets = keys_for(match, "--match")
    barred = set()
    for ks in targets.values():
        barred |= ks
    for ks in keys_for(exclude, "--exclude").values():
        barred |= ks
    barred_ivs = [loci[k][2] for k in barred if k in loci]
    pool = []
    for key, (f, length, ivs) in loci.items():
        if key in barred or any(mostly_overlap(ivs, b) for b in barred_ivs):
            continue
        if pattern and f.product and pattern.search(f.product):
            continue
        if mask and sum(masked_bases(mask, starts, s, e) for s, e in ivs) \
                > max_masked * length:
            continue
        pool.append((key, length, f.product or ""))
    pool.sort()
    if pool and len(pool) < per_gene * len(targets):
        notes.append(f"only {len(pool)} eligible genes for {len(targets)} "
                     f"genes x --per_gene {per_gene}: some genes get fewer "
                     f"controls, or none")
    rng = random.Random(seed)
    used = []
    out = []
    for name in match:
        if name not in targets:
            continue
        key = sorted(targets[name])[0]
        tlen = loci[key][1]
        free = [p for p in pool if p[0] not in used
                and not any(mostly_overlap(loci[p[0]][2], loci[u][2])
                            for u in used)]
        near = [p for p in free if abs(p[1] - tlen) <= tolerance * tlen]
        if len(near) >= per_gene:
            chosen = rng.sample(near, per_gene)
        else:
            chosen = []
            for p in sorted(free, key=lambda p: (abs(p[1] - tlen), p[0])):
                if len(chosen) == per_gene:
                    break
                if not any(mostly_overlap(loci[p[0]][2], loci[c[0]][2])
                           for c in chosen):
                    chosen.append(p)
        if len(chosen) < per_gene:
            notes.append(f"{name}: {len(chosen)} of {per_gene} controls "
                         f"(the pool ran out)")
        far = sum(1 for c in chosen if abs(c[1] - tlen) > tolerance * tlen)
        if far:
            notes.append(f"{name} ({tlen:,} bp): {far} control(s) outside "
                         f"the {tolerance:.0%} length tolerance")
        for key_c, length, product in chosen:
            used.append(key_c)
            out.append((key_c, length, product, name, tlen))
    return out, len(pool), notes


def write_list(rows, args, n_pool, fh, notes=()):
    fh.write(f"# Length-matched random control genes, drawn by "
             f"control_genes.py --seed {args.seed}\n")
    fh.write(f"# {args.per_gene} per gene of {args.match}, CDS length within "
             f"{args.tolerance:.0%}, from {n_pool:,} eligible genes\n")
    for note in notes:
        fh.write(f"# WARNING: {note}\n")
    for key, length, product, name, tlen in rows:
        fh.write(f"{key}\t# for {name} ({tlen:,} bp): {length:,} bp, "
                 f"{product}\n")


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Draw length-matched random control genes.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--annotation", help="GFF3 or GenBank, as for "
                   "annotate_sites.py")
    p.add_argument("--seqid", default=None)
    p.add_argument("--match", help="gene list to match lengths to")
    p.add_argument("--exclude", default="",
                   help="Comma-separated further gene lists to keep out")
    p.add_argument("--mask", default="",
                   help="Comma-separated BED files of masked intervals")
    p.add_argument("--max_masked", type=float, default=0.1,
                   help="Largest masked fraction of a CDS (default 0.1)")
    p.add_argument("--exclude_product", default=None,
                   help="Regular expression; genes whose product matches are "
                        "not eligible")
    p.add_argument("--per_gene", type=int, default=3)
    p.add_argument("--tolerance", type=float, default=0.2,
                   help="Largest relative CDS length difference (default "
                        "0.2)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--output", default=None, help="default stdout")
    p.add_argument("--selftest", action="store_true")
    args = p.parse_args(argv)
    if not args.selftest and not (args.annotation and args.match):
        p.error("--annotation and --match are required")
    return args


def main():
    args = parse_args()
    if args.selftest:
        return selftest()
    features = load_annotation(args.annotation, args.seqid)
    exclude = []
    for path in [x for x in args.exclude.split(",") if x]:
        exclude += read_names(path)
    mask = read_bed([x for x in args.mask.split(",") if x])
    match = read_names(args.match)
    rows, n_pool, notes = draw(features, match, exclude, mask,
                               args.exclude_product, args.per_gene,
                               args.tolerance, args.max_masked, args.seed)
    if args.output:
        with open(args.output, "w") as fh:
            write_list(rows, args, n_pool, fh, notes)
    else:
        write_list(rows, args, n_pool, sys.stdout, notes)
    far = [r for r in rows if abs(r[1] - r[4]) > args.tolerance * r[4]]
    print(f"{len(rows)} control genes for {len(set(r[3] for r in rows))} "
          f"of {len(match)} genes, from {n_pool:,} eligible"
          + (f"; {len(far)} outside the length tolerance" if far else ""),
          file=sys.stderr)
    for note in notes:
        print(f"  WARNING: {note}", file=sys.stderr)
    if not rows:
        print("  No controls drawn: gene_hit_contrasts.py has nothing to "
              "compare the list with.", file=sys.stderr)
        return 1
    return 0


def selftest():
    from annotate_sites import Feature
    ok = True

    def check(cond, label):
        nonlocal ok
        print(("ok   " if cond else "FAIL ") + label)
        ok = ok and cond

    feats = [Feature("c", "region", 1, 100000, 1, None, None, None)]
    ### Target T1 of 1,000 bp; candidates of assorted lengths.
    spec = [("T1", 1000, "target"), ("A", 1050, "kinase"),
            ("B", 950, "transporter"), ("C", 1100, "DNA helicase"),
            ("D", 990, "hypothetical"), ("E", 3000, "synthase"),
            ("F", 1010, "masked one"), ("X", 1000, "excluded")]
    pos = 1
    for tag, length, product in spec:
        feats.append(Feature("c", "gene", pos, pos + length - 1, 1, tag, tag,
                             None))
        feats.append(Feature("c", "CDS", pos, pos + length - 1, 1, tag, tag,
                             product))
        if tag == "F":
            fstart = pos
        pos += length + 100
    mask = [(fstart, fstart + 500)]
    rows, n_pool, _ = draw(feats, ["T1"], ["X"], mask, "(?i)DNA", 2, 0.2,
                           0.1, 1)
    chosen = {r[0] for r in rows}
    check(n_pool == 4, f"T1, X, the DNA product and the masked gene are not "
                       f"eligible: pool {n_pool}")
    check(len(rows) == 2 and chosen <= {"A", "B", "D"},
          f"two drawn within 20% of 1,000 bp: {sorted(chosen)}")
    again, _, _ = draw(feats, ["T1"], ["X"], mask, "(?i)DNA", 2, 0.2, 0.1, 1)
    check(rows == again, "the same seed gives the same draw")
    rows, _, notes = draw(feats, ["T1"], ["X"], mask, "(?i)DNA", 4, 0.2,
                          0.1, 1)
    check(len(rows) == 4 and "E" in {r[0] for r in rows},
          "too few within tolerance: the closest fill in")
    check(any("outside" in n for n in notes),
          "a control outside the tolerance is reported")
    _r, _n, notes = draw(feats, ["T1", "nosuch"], [], [], None, 2, 0.2, 0.1, 1)
    check(any(n.startswith("nosuch") for n in notes),
          "a name not in the annotation is reported")
    print("selftest " + ("passed" if ok else "FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
