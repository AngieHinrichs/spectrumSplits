#!/usr/bin/env python3
"""Compare internal-branch and terminal-branch spectra within each split.

This is step 9 of parameter tuning: a check on whether a spectrum split is
biology or sequencing quality.

The problem it addresses.  On a sparsely sampled tree most mutations sit on
terminal branches -- 63% on the MTBC tree this was written for -- and a
terminal branch carries everything wrong with one genome: mapping error in
repeats, deamination damage, contamination, assembly artifacts.  Those have
their own spectrum, usually enriched for C>T and G>A.  So a clade whose
genomes are individually worse will show a shifted spectrum for reasons that
have nothing to do with its mutational processes, and spectrumSplits.py will
happily split on it.

Internal branches cannot carry per-genome error: a mutation is placed on an
internal branch only because it is shared by the samples below it, so an
artifact of one genome cannot reach there.  (Shared artifacts can -- a repeat
that misaligns the same way in every genome of a lineage -- which is why
masking comes first, not instead.)

The test.  If a split's spectrum difference is real, it holds when only
internal branches are counted.  If it is a quality gradient, it collapses.

What to look at, in order:

  1. Does the BETWEEN-SPLIT ordering survive on internal branches alone?
     This is the test.  Correlations of each class against the divergence
     ratio are printed for both branch classes; if the lineage structure is
     real, the internal-only numbers keep it.  The report applies the rules
     itself and prints a verdict, because the raw table invites two mistakes:
     reading a difference between the columns for a class that is a fraction
     of a percent of the mutations (a few dozen events per split, so the two
     columns differ by chance), and reading any difference at all as a
     failure when the failure is one-sided -- a class stronger on internal
     branches is not sequencing error.  A correlation is also ignored unless
     it reaches 2/sqrt(n-1), which with the dozen or so splits a search
     returns is around 0.5.

  2. How large is the WITHIN-SPLIT internal-vs-terminal difference?  A large
     chi-squared here is expected on any real tree -- terminal branches
     genuinely differ -- and is not itself evidence of a problem.  It matters
     when it varies wildly between splits, which says the quality gradient is
     uneven across clades.

Usage:
    branch_class_spectra.py --input_tree tree.pb.gz \
        --spectra spectra.tsv --fold --max_branch_length 250
"""

import argparse
import math
import os
import sys
from textwrap import wrap
from array import array
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
### Imported rather than reimplemented so the folding, the parse rules and the
### statistic cannot drift from the tool this is meant to check.
from permutation_null import (MUT_TYPES, chi2_2xk, extract, folded_index,
                              parse_mutation)


def parse_args():
    p = argparse.ArgumentParser(
        description="Compare internal-branch and terminal-branch spectra "
                    "within each split.")
    p.add_argument("--input_tree", type=str, default=None,
                   help="Input tree file (protobuf format)")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--spectra", type=str, default=None,
                   help="spectrumSplits.py --output_spectrum TSV; split roots "
                        "are read from its Node_ID column")
    g.add_argument("--splits", type=str, default=None,
                   help="File of split root node IDs, one per line")
    p.add_argument("--output", type=str, default=None,
                   help="Output TSV of per-split, per-branch-class spectra")
    p.add_argument("--fold", action="store_true",
                   help="Score the strand-folded 6-type spectrum instead of 12")
    p.add_argument("--max_branch_length", type=int, default=None,
                   help="Match the --max_branch_length used for the search; "
                        "branches above it contribute nothing")
    p.add_argument("--min_share", type=float, default=0.03,
                   help="Smallest share of mutations a class needs before "
                        "its correlations are read (default 0.03)")
    p.add_argument("--min_z", type=float, default=2.0,
                   help="Standard errors between a class's internal and "
                        "terminal correlation before it counts as fading "
                        "(default 2.0)")
    p.add_argument("--selftest", action="store_true",
                   help="Check group assignment and partitioning, then exit")
    return p.parse_args()


def read_split_roots(args):
    if args.splits:
        with open(args.splits) as fh:
            return [l.strip() for l in fh if l.strip() and not l.startswith("#")]
    with open(args.spectra) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        try:
            col = hdr.index("Node_ID")
        except ValueError:
            raise SystemExit("error: --spectra file has no Node_ID column")
        out = []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > col and f[col]:
                out.append(f[col])
        return out


def residual_groups(tree, split_roots):
    """Nearest ancestor-or-self split root for every node.

    This reproduces how spectrumSplits.py reports spectra: once a child split
    is carved out, its parent's row describes only what is left.  Parent
    indices are strictly less than child indices, so one forward pass
    suffices.
    """
    index = {nid: i for i, nid in enumerate(tree.node_ids)}
    missing = [s for s in split_roots if s not in index]
    roots = set(index[s] for s in split_roots if s in index)
    group = array("i", [-1] * len(tree.node_ids))
    for i in range(len(tree.node_ids)):
        if i in roots:
            group[i] = i
        else:
            p = tree.parent[i]
            group[i] = group[p] if p >= 0 else -1
    return group, roots, missing


def tabulate(tree, group, roots, ncat, fold_map, cap):
    """Per group, per branch class, counts of each mutation category.

    Returns counts[(group, is_terminal)] -> list of ncat ints, plus tip counts
    per group and the number of branches skipped by the cap.
    """
    counts = {}
    tips = Counter()
    skipped_branches = 0
    skipped_muts = 0
    for i in range(len(tree.node_ids)):
        g = group[i]
        terminal = not tree.children[i]
        if terminal and g >= 0:
            tips[g] += 1
        if g < 0:
            continue
        if cap is not None and tree.raw_len[i] > cap:
            skipped_branches += 1
            skipped_muts += len(tree.types[i])
            continue
        key = (g, terminal)
        row = counts.get(key)
        if row is None:
            row = [0] * ncat
            counts[key] = row
        for t in tree.types[i]:
            row[fold_map[t] if fold_map else t] += 1
    return counts, tips, skipped_branches, skipped_muts


def props(row):
    n = sum(row)
    return [v / n for v in row] if n else [0.0] * len(row)


def rank(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0] * len(v)
    for pos, i in enumerate(order):
        r[i] = pos + 1
    return r


def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx = sum(x) / n
    my = sum(y) / n
    sx = sum((a - mx) ** 2 for a in x) ** 0.5
    sy = sum((b - my) ** 2 for b in y) ** 0.5
    if sx == 0 or sy == 0:
        return float("nan")
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy)


def spearman(x, y):
    return pearson(rank(x), rank(y))


def fisher_z(r):
    """Fisher's transform, clamped so a perfect correlation stays finite."""
    r = max(-0.999999, min(0.999999, r))
    return 0.5 * math.log((1 + r) / (1 - r))


def r_floor(n):
    """Roughly the |r| that reaches p = 0.05 with n points.

    2/sqrt(n-1) is the usual rule of thumb; with the handful of splits a
    search returns it is large, which is the point.  Correlations below it
    are not evidence of anything, in either column.
    """
    return 2.0 / math.sqrt(n - 1) if n > 2 else float("inf")


def assess(rows, cats, tot_i, tot_t, min_share, min_z):
    """Apply the step 9 rules to the per-class correlations.

    Three things decide whether a class can say anything:

      share -- a class that is a fraction of a percent of the mutations has
        a handful of events per split, so its correlation is noise.  Only
        classes at or above --min_share are read.

      size  -- with a dozen or so splits, |r| has to be large before it
        means anything at all.  A class whose terminal correlation is below
        the floor cannot fade, because there is nothing there to fade.

      direction -- the failure this step screens for is one-sided: strong on
        terminal branches, weaker on internal ones.  A class that is
        stronger internally is not a quality signal.

    Returns (verdict, lines, per_class) where per_class holds, for each
    category, share, the two Pearson correlations, the Fisher-z gap in
    standard errors, whether it is readable, and whether it fades.
    """
    n = len(rows)
    total = sum(tot_i) + sum(tot_t)
    se = math.sqrt(2.0 / (n - 3)) if n > 3 else float("inf")
    floor = r_floor(n)
    mt = [r["mt"] for r in rows]
    per = []
    for j, c in enumerate(cats):
        share = (tot_i[j] + tot_t[j]) / total if total else 0.0
        vi = [props(r["internal"])[j] for r in rows]
        vt = [props(r["terminal"])[j] for r in rows]
        ri, rt = pearson(mt, vi), pearson(mt, vt)
        if ri != ri or rt != rt:          ### nan: a class absent somewhere
            z = float("nan")
        else:
            z = abs(fisher_z(ri) - fisher_z(rt)) / se
        readable = share >= min_share
        fades = (readable and rt == rt and ri == ri
                 and abs(rt) >= floor and abs(ri) < abs(rt)
                 and z == z and z >= min_z)
        per.append({"class": c, "share": share, "ri": ri, "rt": rt, "z": z,
                    "readable": readable, "fades": fades})

    lines = []
    readable = [p for p in per if p["readable"]]
    tracking = [p for p in readable
                if p["rt"] == p["rt"] and abs(p["rt"]) >= floor]
    failing = [p for p in readable if p["fades"]]
    rare = [p for p in per if not p["readable"]]

    if n < 5:
        verdict = "too few splits to test"
        lines.append(f"{n} split(s) is too few to correlate anything "
                     f"across; this test needs at least 5.")
    elif not readable:
        verdict = "nothing readable"
        lines.append(f"No mutation class reaches --min_share "
                     f"{100 * min_share:.1f}% of mutations, so every "
                     f"correlation above is on counts too small to read.")
    elif not tracking:
        verdict = "no ordering to test"
        lines.append(
            f"No class big enough to read correlates with divergence even on "
            f"terminal branches (none reaches |r| >= {floor:.2f}, the floor "
            f"for {n} splits). There is no quality gradient visible here, but "
            f"there is also no ordering for the internal branches to confirm: "
            f"this test neither supports nor undermines the splits.")
    elif failing:
        verdict = "quality gradient"
        names = ", ".join(f"{p['class']} ({p['rt']:+.2f} terminal, "
                          f"{p['ri']:+.2f} internal, {p['z']:.1f} SE apart)"
                          for p in failing)
        lines.append(
            f"{len(failing)} of {len(tracking)} classes that track "
            f"divergence lose it on internal branches: {names}.")
        lines.append(
            "That is the shape of a sequencing-quality gradient: the "
            "ordering comes from errors carried by single genomes, which "
            "cannot reach an internal branch. Find the clades whose genomes "
            "are worse before reading these splits as biology.")
    else:
        verdict = "lineage signal"
        names = ", ".join(f"{p['class']} ({p['rt']:+.2f})" for p in tracking)
        ### Over every readable class, not just the tracking ones: a reader
        ### comparing this line against the table should find the same
        ### number as the largest gap in it that is marked read.
        worst = max(readable, key=lambda p: p["z"] if p["z"] == p["z"] else -1)
        one = len(tracking) == 1
        lines.append(
            f"{len(tracking)} of {len(readable)} classes big enough to read "
            f"{'tracks' if one else 'track'} divergence on terminal branches: "
            f"{names}; {'it keeps' if one else 'all of them keep'} it on "
            f"internal branches.")
        if one:
            lines.append(
                "One class is carrying the whole test, so it is thin "
                "evidence on its own: this says quality is not driving the "
                "ordering, not that the ordering is strong.")
        lines.append(
            f"No class big enough to read fades: over all "
            f"{len(readable)} of them the largest internal-terminal gap is "
            f"{worst['z']:.1f} SE ({worst['class']}), under the "
            f"--min_z {min_z:.1f} that would count as fading.")
        lines.append(
            "Internal branches cannot carry one genome's errors, so the "
            "splits are not explained by sequencing quality.")

    if verdict != "too few splits to test":
        lines.insert(0, f"With {n} splits a correlation needs |r| >= "
                        f"{floor:.2f} before it means anything (p ~ 0.05), "
                        f"and one standard error between the two columns is "
                        f"{se:.2f} in Fisher's z.")

    if rare and verdict not in ("too few splits to test", "nothing readable"):
        lines.append(
            f"Not read, under {100 * min_share:.1f}% of mutations: "
            + ", ".join(f"{p['class']} ({100 * p['share']:.2f}%)"
                        for p in rare)
            + ". Their correlations move with a few dozen events and the "
              "two columns can differ widely by chance.")
    return verdict, lines, per


def selftest():
    """Synthetic tree: group assignment and the internal/terminal partition."""
    class N(object):
        def __init__(self, i, muts, kids=()):
            self.id = i
            self.mutations = list(muts)
            self.children = list(kids)

    ### root -> a -> (leaf1, leaf2);  root -> b(leaf)
    leaf1 = N("leaf1", ["C100T"])
    leaf2 = N("leaf2", ["C101T"])
    a = N("a", ["A200G", "A201G"], [leaf1, leaf2])
    b = N("b", ["C300A"])
    root = N("root", ["G400A"], [a, b])

    tree = extract(root)
    fold_map, labels = folded_index()

    group, roots, missing = residual_groups(tree, ["root", "a"])
    assert not missing, missing
    index = {nid: i for i, nid in enumerate(tree.node_ids)}
    ### a and its leaves belong to a; root and b belong to root.
    for nid, owner in (("root", "root"), ("b", "root"),
                       ("a", "a"), ("leaf1", "a"), ("leaf2", "a")):
        assert tree.node_ids[group[index[nid]]] == owner, nid
    print("ok: residual group assignment follows the nearest split ancestor")

    counts, tips, skipped, skipped_m = tabulate(
        tree, group, roots, 6, fold_map, None)
    assert skipped == 0 and skipped_m == 0
    ### leaf1 + leaf2 are terminal and in group a: two C>T.
    ct = labels.index("CT|GA")
    assert counts[(index["a"], True)][ct] == 2, counts[(index["a"], True)]
    ### a's own branch is internal: two A>G, which folds onto TC|AG.
    tc = labels.index("TC|AG")
    assert counts[(index["a"], False)][tc] == 2, counts[(index["a"], False)]
    ### b is a leaf in group root: one C>A.  root's branch is internal: G>A.
    ca = labels.index("CA|GT")
    assert counts[(index["root"], True)][ca] == 1
    assert counts[(index["root"], False)][ct] == 1
    assert tips[index["a"]] == 2 and tips[index["root"]] == 1
    print("ok: internal and terminal branches partition without overlap")

    ### The cap drops whole branches, mutations and all.
    counts2, _, sk2, skm2 = tabulate(tree, group, roots, 6, fold_map, 1)
    assert sk2 == 1 and skm2 == 2, (sk2, skm2)
    ### A branch dropped by the cap contributes nothing, so no row is created.
    assert counts2.get((index["a"], False), [0] * 6)[tc] == 0
    print("ok: --max_branch_length drops a whole branch, not part of one")

    ### A tree whose root is not a split root leaves those mutations ungrouped.
    group2, _, _ = residual_groups(tree, ["a"])
    assert group2[index["root"]] == -1 and group2[index["b"]] == -1
    print("ok: mutations above the shallowest split root are reported, not "
          "silently assigned")

    assert abs(chi2_2xk([10, 10], [10, 10])) < 1e-12
    print("ok: imported chi-squared agrees with itself on a null table")

    ### The verdict rules, on 17 synthetic splits with three classes:
    ### a big one that may or may not track divergence, a big filler, and a
    ### rare one that must never decide anything.
    import random

    def make(n_splits, int_slope, term_slope, rare_term_slope=0.0, seed=7):
        """Splits whose 'big' class tracks divergence with the given slope.

        The noise is what makes this a test: without it every correlation
        would be exactly 1 and the floor and the gap could never fire.
        """
        rng = random.Random(seed)
        made = []
        for k in range(n_splits):
            x = k / (n_splits - 1.0)
            out = {}
            for key, slope, rare_slope in (("internal", int_slope, 0.0),
                                           ("terminal", term_slope,
                                            rare_term_slope)):
                a = round(4000 + 2000 * slope * x + rng.gauss(0, 500))
                c = round(40 + 40 * rare_slope * x + rng.gauss(0, 6))
                out[key] = [a, 10000 - a - c, max(1, c)]
            made.append({"internal": out["internal"],
                         "terminal": out["terminal"], "mt": 1.0 + x})
        return made

    cats3 = ["big", "filler", "rare"]

    def verdict_of(made, **kw):
        ti = [sum(r["internal"][j] for r in made) for j in range(3)]
        tt = [sum(r["terminal"][j] for r in made) for j in range(3)]
        return assess(made, cats3, ti, tt, kw.get("min_share", 0.03),
                      kw.get("min_z", 2.0))

    v, _, per = verdict_of(make(17, 1.0, 1.0))
    assert v == "lineage signal", v
    assert not per[2]["readable"], "the rare class should not be read"
    print("ok: an ordering that holds on internal branches reads as lineage")

    v, _, per = verdict_of(make(17, 0.0, 1.5))
    assert v == "quality gradient", v
    ### 'filler' is the complement of 'big', so it fades with it.
    assert per[0]["fades"] and not per[2]["fades"]
    print("ok: an ordering only on terminal branches reads as quality")

    v, _, _ = verdict_of(make(17, 0.0, 0.0))
    assert v == "no ordering to test", v
    print("ok: no ordering anywhere is reported as untestable, not as proof")

    ### A rare class ordered on terminal branches alone must not raise the
    ### alarm, because a fraction of a percent of the mutations cannot.
    v, _, per = verdict_of(make(17, 1.0, 1.0, rare_term_slope=4.0))
    assert v == "lineage signal", v
    assert not per[2]["fades"]
    print("ok: a class under --min_share cannot decide the verdict")

    ### The direction is one-sided: stronger internally is not a failure.
    v, _, per = verdict_of(make(17, 1.0, 0.4))
    assert v == "lineage signal", v
    assert per[0]["z"] > 1.0, per[0]["z"]
    print("ok: a class stronger on internal branches is not called quality")

    v, _, _ = verdict_of(make(4, 0.0, 1.0))
    assert v == "too few splits to test", v
    print("ok: too few splits is said outright")
    print("all self-tests passed")
    return 0


def main():
    args = parse_args()
    if args.selftest:
        return selftest()
    if not args.input_tree:
        print("error: --input_tree is required (or pass --selftest)",
              file=sys.stderr)
        return 2
    if not (args.spectra or args.splits):
        print("error: pass --spectra or --splits to name the split roots",
              file=sys.stderr)
        return 2

    fold_map, fold_labels = folded_index()
    if args.fold:
        ncat, cats = 6, fold_labels
    else:
        ncat, cats, fold_map = 12, MUT_TYPES, None

    split_roots = read_split_roots(args)
    print(f"{len(split_roots)} split roots requested", file=sys.stderr)

    try:
        import bte
    except ImportError:
        print("error: could not import bte; run this in the environment you "
              "use for spectrumSplits.py", file=sys.stderr)
        return 1
    print(f"Reading {args.input_tree} ...", file=sys.stderr)
    mat = bte.MATree(args.input_tree)
    tree = extract(mat.root)
    del mat

    group, roots, missing = residual_groups(tree, split_roots)
    if missing:
        print(f"  WARNING: {len(missing)} split root(s) not in this tree: "
              f"{', '.join(missing[:10])}"
              f"{' ...' if len(missing) > 10 else ''}", file=sys.stderr)
        print("  Node IDs are assigned at read time, so a list from a "
              "differently masked or pruned tree will not match.",
              file=sys.stderr)
    ungrouped = sum(1 for g in group if g < 0)
    if ungrouped:
        print(f"  note: {ungrouped} nodes sit above every split root; their "
              f"mutations are excluded", file=sys.stderr)

    counts, tips, skipped, skipped_m = tabulate(
        tree, group, roots, ncat, fold_map, args.max_branch_length)
    if args.max_branch_length is not None:
        print(f"  --max_branch_length {args.max_branch_length} dropped "
              f"{skipped} branches and {skipped_m} mutations", file=sys.stderr)

    ordered = sorted(roots, key=lambda g: tree.node_ids[g])
    rows = []
    for g in ordered:
        internal = counts.get((g, False), [0] * ncat)
        terminal = counts.get((g, True), [0] * ncat)
        ni, nt = sum(internal), sum(terminal)
        rows.append({
            "node": tree.node_ids[g],
            "tips": tips[g],
            "internal": internal, "terminal": terminal,
            "ni": ni, "nt": nt,
            "chi2": chi2_2xk(internal, terminal),
            "mt": (ni + nt) / tips[g] if tips[g] else 0.0,
            "term_frac": nt / (ni + nt) if (ni + nt) else 0.0,
        })

    out = sys.stdout
    print("\n" + "=" * 72, file=out)
    print("INTERNAL vs TERMINAL BRANCH SPECTRA, PER SPLIT", file=out)
    print("=" * 72, file=out)
    tot_i = [sum(r["internal"][j] for r in rows) for j in range(ncat)]
    tot_t = [sum(r["terminal"][j] for r in rows) for j in range(ncat)]
    print(f"  mutations on internal branches: {sum(tot_i):,}", file=out)
    print(f"  mutations on terminal branches: {sum(tot_t):,} "
          f"({100 * sum(tot_t) / max(1, sum(tot_i) + sum(tot_t)):.1f}%)",
          file=out)
    print(f"\n  whole-tree spectrum by branch class:", file=out)
    print(f"    {'class':8s} {'internal':>10s} {'terminal':>10s} {'ratio':>7s}",
          file=out)
    pi, pt = props(tot_i), props(tot_t)
    for j, c in enumerate(cats):
        ratio = pt[j] / pi[j] if pi[j] else float("nan")
        print(f"    {c:8s} {pi[j]:10.4f} {pt[j]:10.4f} {ratio:7.2f}", file=out)
    print(f"    internal vs terminal chi-squared: "
          f"{chi2_2xk(tot_i, tot_t):,.1f} on {ncat - 1} df", file=out)

    print(f"\n  THE TEST: does the between-split ordering survive on internal "
          f"branches?", file=out)
    mt = [r["mt"] for r in rows]
    print(f"    correlation of each class with the divergence ratio "
          f"(mutations:tips)", file=out)
    verdict, lines, per = assess(rows, cats, tot_i, tot_t,
                                 args.min_share, args.min_z)
    print(f"    {'class':8s} {'share':>7s} {'internal r':>11s} "
          f"{'internal rho':>13s} {'terminal r':>11s} {'terminal rho':>13s} "
          f"{'gap':>6s}  read", file=out)
    for j, c in enumerate(cats):
        vi = [props(r["internal"])[j] for r in rows]
        vt = [props(r["terminal"])[j] for r in rows]
        p = per[j]
        gap = f"{p['z']:5.1f}SE" if p["z"] == p["z"] else "     -"
        print(f"    {c:8s} {100 * p['share']:6.2f}% "
              f"{pearson(mt, vi):11.3f} {spearman(mt, vi):13.3f} "
              f"{pearson(mt, vt):11.3f} {spearman(mt, vt):13.3f} "
              f"{gap:>6s}  {'yes' if p['readable'] else 'too rare'}", file=out)
    print("    A lineage signal keeps its internal-only correlations; a "
          "quality gradient", file=out)
    print("    shows up in the terminal column and fades in the internal one.",
          file=out)
    print(f"    'gap' is the distance between the two Pearson columns in "
          f"standard errors.", file=out)
    print(f"\n    VERDICT: {verdict}.", file=out)
    for line in lines:
        for chunk in wrap(line, 68):
            print(f"      {chunk}", file=out)

    print(f"\n  per split, sorted by divergence ratio:", file=out)
    print(f"    {'node':12s} {'tips':>7s} {'M:T':>6s} {'%term':>6s} "
          f"{'internal_n':>11s} {'terminal_n':>11s} {'i_vs_t_chi2':>12s}",
          file=out)
    for r in sorted(rows, key=lambda r: r["mt"]):
        print(f"    {r['node']:12s} {r['tips']:7d} {r['mt']:6.1f} "
              f"{100 * r['term_frac']:6.1f} {r['ni']:11,d} {r['nt']:11,d} "
              f"{r['chi2']:12,.1f}", file=out)

    if args.output:
        with open(args.output, "w") as fh:
            fh.write("\t".join(["Node_ID", "Branch_Class", "Tips",
                                "Mutations"] + list(cats)) + "\n")
            for r in sorted(rows, key=lambda r: r["node"]):
                for label, key, n in (("internal", "internal", r["ni"]),
                                      ("terminal", "terminal", r["nt"])):
                    p = props(r[key])
                    fh.write("\t".join([r["node"], label, str(r["tips"]),
                                        str(n)]
                                       + [f"{v:.6f}" for v in p]) + "\n")
        print(f"\nPer-split spectra written to {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
