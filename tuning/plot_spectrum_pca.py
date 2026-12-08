#!/usr/bin/env python3
"""Principal components of the splits' mutation spectra, with a noise cloud.

Reads the spectra.tsv a spectrumSplits.py run writes and draws two figures:

  PREFIX_scores     PC1 against PC2, one point per split, sized by its
                    mutations and coloured by --groups.  Behind them is a
                    grey cloud: where the same splits would land if every
                    one of them had the tree's average spectrum and only
                    its own counts.  A point inside that cloud is a split
                    whose spectrum is not resolved from the average, however
                    far it sits from the other splits.

  PREFIX_loadings   what the axes mean.  Each component's loading on each
                    class, with the share of variance it carries.  A class
                    loading positive on PC1 rises, relative to the other
                    five, as a split moves right in the scores figure.

Three choices this makes, and why.

  Compositional, not raw.  A spectrum is six proportions summing to 1, so
  the six are not free: one class can only rise if others fall, and PCA on
  the raw proportions reports that constraint as structure.  The default
  --transform clr takes the centred log-ratio first (Aitchison), the
  standard treatment for compositional data: each class against the
  geometric mean of all six.  A loading then reads the way step 12 reads a
  shift -- this class up, those down -- rather than as an artifact of
  closure.  --transform proportions skips it, for comparison.

  Weighted by counts.  The splits' mutation totals span two orders of
  magnitude, so an unweighted PCA lets the noisiest rows set the axes.
  --weight mutations (the default) weights each split by its own total, so
  the components follow the splits that are measured well.

  A null to read it against.  Any 60 points in two dimensions look
  structured.  --null draws, for each split, spectra of its own size from
  the weighted mean of all of them, and projects those into the same space.
  The cloud is what counting noise alone produces.  This is the same check
  step 11 draws against random clades and step 8 subtracts as tvd_null.

What it cannot do.  PCA describes; it does not test.  The components are
chosen to spread these splits apart, so a figure that separates them is not
evidence that they differ -- the grey cloud is what carries that.  And a
component is a direction, not a mechanism: two unrelated processes that
move the same classes land on the same axis.

Usage:
  plot_spectrum_pca.py --spectra spectra.tsv --groups lineages.tsv \\
      --output spectrum_pca

  plot_spectrum_pca.py --selftest

--groups is optional and organism-neutral: a node<TAB>group file, one line
per split, naming whatever grouping is worth colouring by.  Splits it does
not name are drawn in grey and called "unlabelled".
"""

import argparse
import csv
import math
import os
import sys

### Reference palette (light mode), as plot_split_contexts.py.
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
NULL_GREY = "#d6d5cd"
CLASS_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4",
                "#008300"]
GROUP_SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4",
               "#008300", "#8c62d6", "#b2762a"]


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="PCA of the splits' spectra: scores and loadings.")
    p.add_argument("--spectra", default="spectra.tsv",
                   help="spectra.tsv from the search (default spectra.tsv)")
    p.add_argument("--groups", default=None,
                   help="Optional node<TAB>group file to colour by")
    p.add_argument("--transform", choices=["clr", "proportions"],
                   default="clr",
                   help="clr (default) or the raw proportions")
    p.add_argument("--weight", choices=["mutations", "none"],
                   default="mutations",
                   help="Weight each split by its mutations (default) or "
                        "equally")
    p.add_argument("--null", type=int, default=20,
                   help="Null draws per split for the grey cloud "
                        "(default 20; 0 draws none)")
    p.add_argument("--seed", type=int, default=0,
                   help="Seed for the null draws (default 0)")
    p.add_argument("--label", type=int, default=8,
                   help="Label this many splits furthest from the origin "
                        "(default 8)")
    p.add_argument("--exclude", default="",
                   help="Comma-separated nodes to leave out, such as the "
                        "root row")
    p.add_argument("--output", default="spectrum_pca",
                   help="Prefix for the figures and the scores TSV")
    p.add_argument("--format", default="pdf", help="pdf (default), png, svg")
    p.add_argument("--selftest", action="store_true",
                   help="Run the self-test and exit")
    return p.parse_args(argv)


# --------------------------------------------------------------------------
# reading
# --------------------------------------------------------------------------

def read_spectra(handle):
    """(classes, [node], {node: [counts]}, {node: total}).

    Counts are rebuilt from proportion x Total_Mutations, so a --fold run's
    six folded columns are used when it has them and the twelve otherwise.
    """
    rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError("no rows in --spectra")
    classes = [h for h in rows[0] if h and "|" in h]
    if not classes:
        known = ("AC", "AG", "AT", "CA", "CG", "CT",
                 "GA", "GC", "GT", "TA", "TC", "TG")
        classes = [h for h in rows[0] if h in known]
    if len(classes) < 3:
        raise ValueError("fewer than three spectrum columns in --spectra")
    order, counts, totals = [], {}, {}
    for r in rows:
        node = r["Node_ID"]
        total = float(r["Total_Mutations"])
        order.append(node)
        totals[node] = total
        counts[node] = [float(r[c]) * total for c in classes]
    return classes, order, counts, totals


def read_groups(handle):
    """{node: group} from a node<TAB>group file, comments and blanks skipped."""
    out = {}
    for line in handle:
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        f = line.split("\t") if "\t" in line else line.split(None, 1)
        if len(f) >= 2:
            out[f[0].strip()] = f[1].strip()
    return out


# --------------------------------------------------------------------------
# the analysis
# --------------------------------------------------------------------------

def clr(counts, pseudo=0.5):
    """Centred log-ratio of one row of counts.

    Each class against the geometric mean of all of them.  The pseudocount
    keeps a class seen zero times finite; 0.5 is the Jeffreys prior's.
    """
    adj = [c + pseudo for c in counts]
    total = sum(adj)
    logs = [math.log(a / total) for a in adj]
    mean = sum(logs) / len(logs)
    return [x - mean for x in logs]


def shares(counts, pseudo=0.5):
    adj = [c + pseudo for c in counts]
    total = sum(adj)
    return [a / total for a in adj]


def transform_rows(order, counts, how):
    f = clr if how == "clr" else shares
    return [f(counts[n]) for n in order]


def weighted_pca(np, rows, weights):
    """(scores, loadings, variance_explained, centre).

    Rows are centred on their weighted mean, then scaled by sqrt(weight) so
    that a split counts in proportion to how well it is measured, and the
    scaled matrix is decomposed.  Scores are the unscaled centred rows on
    the resulting axes, so a point's position does not depend on its weight.
    """
    X = np.asarray(rows, dtype=float)
    w = np.asarray(weights, dtype=float)
    w = w / w.sum()
    centre = (w[:, None] * X).sum(0)
    Xc = X - centre
    _u, s, vt = np.linalg.svd(np.sqrt(w)[:, None] * Xc, full_matrices=False)
    var = s ** 2
    keep = var > var.max() * 1e-12 if var.max() > 0 else var > 0
    var, vt = var[keep], vt[keep]
    # Sign convention: the largest-magnitude loading of each axis is positive,
    # so a rerun does not flip the figure.
    for i in range(vt.shape[0]):
        if vt[i][np.argmax(np.abs(vt[i]))] < 0:
            vt[i] = -vt[i]
    return Xc @ vt.T, vt, var / var.sum(), centre


def centre_composition(centre, how):
    """The spectrum whose transform is the data's centre.

    The centre is a mean of transformed rows, and for clr that is not the
    transform of the mean counts: exp() and close it, which gives the
    weighted geometric mean.  Drawing the null from this, rather than from
    the mean counts, puts the cloud on the origin, where the data's own
    centre sits, so a split's distance from it means what it looks like.
    """
    v = [float(x) for x in centre]
    if how == "clr":
        e = [math.exp(x) for x in v]
    else:
        e = [max(x, 0.0) for x in v]
    total = sum(e)
    if total <= 0:
        return [1.0 / len(v)] * len(v)
    return [x / total for x in e]


def null_cloud(np, order, totals, how, draws, seed, loadings, centre):
    """Scores of spectra drawn at each split's own size from one spectrum.

    What the figure would look like if the splits differed only by how many
    mutations each one has.
    """
    if draws <= 0:
        return np.zeros((0, loadings.shape[0]))
    rng = np.random.default_rng(seed)
    p = np.asarray(centre_composition(centre, how), dtype=float)
    p = p / p.sum()
    out = []
    for node in order:
        n = int(round(totals[node]))
        if n <= 0:
            continue
        for row in rng.multinomial(n, p, draws):
            vec = clr(list(row)) if how == "clr" else shares(list(row))
            out.append(vec)
    if not out:
        return np.zeros((0, loadings.shape[0]))
    return (np.asarray(out) - centre) @ loadings.T


def radius(np, points, q=0.95):
    """The distance from the origin that holds q of the points."""
    if len(points) == 0:
        return 0.0
    d = np.hypot(points[:, 0], points[:, 1])
    return float(np.quantile(d, q))


# --------------------------------------------------------------------------
# the reading
# --------------------------------------------------------------------------

def describe_axis(classes, loading, top=3):
    """'CT|GA and TC|AG up, CG|GC down' for one component's loadings."""
    pairs = sorted(zip(classes, loading), key=lambda cl: -abs(cl[1]))[:top]
    up = [c for c, v in pairs if v > 0]
    down = [c for c, v in pairs if v < 0]
    parts = []
    if up:
        parts.append(", ".join(up) + " up")
    if down:
        parts.append(", ".join(down) + " down")
    return "; ".join(parts) if parts else "flat"


def report(np, classes, order, scores, loadings, var, null, args, totals,
           groups, out):
    print("SPECTRUM PCA", file=out)
    print(f"  {len(order)} splits, {len(classes)} classes, "
          f"--transform {args.transform}, --weight {args.weight}", file=out)
    print(file=out)
    shown = min(len(var), 5)
    print("  Variance carried by each component:", file=out)
    run = 0.0
    for i in range(shown):
        run += var[i]
        print(f"    PC{i + 1}  {var[i]:6.1%}   running {run:6.1%}   "
              f"{describe_axis(classes, loadings[i])}", file=out)
    print(file=out)
    pc12 = var[0] + (var[1] if len(var) > 1 else 0.0)
    if pc12 >= 0.8:
        print(f"  PC1 and PC2 carry {pc12:.0%} of the variance, so the "
              "scores figure is most of", file=out)
        print("  what these spectra do.", file=out)
    else:
        print(f"  PC1 and PC2 carry only {pc12:.0%} of the variance, so the "
              "scores figure leaves", file=out)
        print(f"  {1 - pc12:.0%} out. Read the loadings for PC3 before "
              "treating the plane as the whole picture.", file=out)
    print(file=out)
    if len(null) == 0:
        print("  No null drawn (--null 0): nothing says how much of the "
              "spread is counting noise.", file=out)
        return
    r95 = radius(np, null)
    d = np.hypot(scores[:, 0], scores[:, 1])
    inside = [order[i] for i in range(len(order)) if d[i] <= r95]
    print(f"  The grey cloud is {len(null):,} draws at the splits' own "
          f"sizes from the mean", file=out)
    print(f"  spectrum; 95% of it lies within {r95:.3f} of the origin.",
          file=out)
    if inside:
        print(f"  {len(inside)} of {len(order)} splits fall inside it, so "
              "their spectra are not resolved", file=out)
        print("  from the average by this plane: "
              + " ".join(inside), file=out)
    else:
        print(f"  All {len(order)} splits fall outside it: every one is "
              "resolved from the average,", file=out)
        print("  and the spread between them is not counting noise.",
              file=out)
    far = sorted(range(len(order)), key=lambda i: -d[i])[:3]
    print(file=out)
    print("  Furthest from the average: "
          + ", ".join(f"{order[i]} ({d[i] / r95:.0f}x the null radius)"
                      for i in far), file=out)


def write_scores(path, classes, order, scores, loadings, var, totals, groups):
    ncomp = scores.shape[1]
    with open(path, "w") as fh:
        head = (["node", "group", "mutations"]
                + [f"PC{i + 1}" for i in range(ncomp)])
        fh.write("\t".join(head) + "\n")
        for i, node in enumerate(order):
            row = [node, groups.get(node, ""), f"{totals[node]:.0f}"]
            row += [f"{scores[i][j]:.6f}" for j in range(ncomp)]
            fh.write("\t".join(row) + "\n")
        fh.write("\n")
        fh.write("\t".join(["loading"] + classes + ["variance"]) + "\n")
        for i in range(ncomp):
            fh.write("\t".join([f"PC{i + 1}"]
                               + [f"{v:.6f}" for v in loadings[i]]
                               + [f"{var[i]:.6f}"]) + "\n")


# --------------------------------------------------------------------------
# figures
# --------------------------------------------------------------------------

def style_axes(ax):
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=INK2, labelsize=8, length=3, width=0.8)
    ax.grid(True, color=GRID, linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)


def group_colours(groups, order):
    names = []
    for n in order:
        g = groups.get(n)
        if g and g not in names:
            names.append(g)
    out = {g: GROUP_SLOTS[i % len(GROUP_SLOTS)] for i, g in enumerate(names)}
    return names, out


def scores_figure(np, plt, path, order, scores, var, null, totals, groups,
                  args):
    fig, ax = plt.subplots(figsize=(7.2, 6.0))
    fig.patch.set_facecolor(SURFACE)
    style_axes(ax)
    if len(null):
        ax.scatter(null[:, 0], null[:, 1], s=5, color=NULL_GREY,
                   linewidths=0, zorder=1,
                   label="same counts, mean spectrum")
    names, cmap = group_colours(groups, order)
    tot = [totals[n] for n in order]
    lo, hi = min(tot), max(tot)
    def size(n):
        if hi <= lo:
            return 60.0
        return 18.0 + 100.0 * (math.log(n) - math.log(lo)) / \
            (math.log(hi) - math.log(lo))
    drawn = set()
    for i, node in enumerate(order):
        g = groups.get(node)
        col = cmap.get(g, MUTED)
        ax.scatter(scores[i, 0], scores[i, 1], s=size(totals[node]),
                   color=col, edgecolors=SURFACE, linewidths=0.8, zorder=3,
                   label=(g or "unlabelled") if (g or "unlabelled")
                   not in drawn else None)
        drawn.add(g or "unlabelled")
    d = np.hypot(scores[:, 0], scores[:, 1])
    label_outward(ax, order, scores, d, args.label)
    ax.axhline(0, color=AXIS, linewidth=0.8, zorder=2)
    ax.axvline(0, color=AXIS, linewidth=0.8, zorder=2)
    ax.set_xlabel(f"PC1  ({var[0]:.0%} of variance)", fontsize=9, color=INK)
    v2 = var[1] if len(var) > 1 else 0.0
    ax.set_ylabel(f"PC2  ({v2:.0%} of variance)", fontsize=9, color=INK)
    ax.set_title("Where each split's spectrum sits", fontsize=11, color=INK,
                 loc="left", pad=10)
    ax.set_aspect("equal", adjustable="datalim")
    ax.margins(0.11)
    leg = ax.legend(frameon=False, fontsize=7.5, loc="best",
                    labelcolor=INK2, markerscale=0.9)
    if leg:
        leg.set_zorder(5)
    fig.text(0.01, 0.015, "point size: mutations in the split    "
             "grey: what counting noise alone gives",
             fontsize=7, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, facecolor=SURFACE)
    plt.close(fig)


def label_outward(ax, order, scores, d, want, min_px=26.0):
    """Label the points furthest from the origin, offset away from it.

    Two splits close together would otherwise print their names on top of
    each other, so a candidate within min_px of one already labelled is
    skipped and the next-furthest tried instead.
    """
    ax.figure.canvas.draw()
    placed, n = [], 0
    for i in sorted(range(len(order)), key=lambda i: -d[i]):
        if n >= want:
            break
        x, y = float(scores[i, 0]), float(scores[i, 1])
        px, py = ax.transData.transform((x, y))
        if any((px - qx) ** 2 + (py - qy) ** 2 < min_px ** 2
               for qx, qy in placed):
            continue
        dx = 6 if x >= 0 else -6
        dy = 5 if y >= 0 else -9
        ax.annotate(order[i], (x, y), textcoords="offset points",
                    xytext=(dx, dy), fontsize=6.5, color=INK2,
                    ha="left" if x >= 0 else "right",
                    annotation_clip=False)
        placed.append((px, py))
        n += 1
    return n


def loadings_figure(plt, path, classes, loadings, var, ncomp=2):
    ncomp = min(ncomp, loadings.shape[0])
    fig, axes = plt.subplots(ncomp, 1, figsize=(7.2, 2.3 * ncomp + 0.8),
                             sharex=True)
    if ncomp == 1:
        axes = [axes]
    fig.patch.set_facecolor(SURFACE)
    x = range(len(classes))
    for i in range(ncomp):
        ax = axes[i]
        style_axes(ax)
        ax.grid(True, axis="y", color=GRID, linewidth=0.6)
        ax.grid(False, axis="x")
        for j, cls in enumerate(classes):
            ax.bar(j, loadings[i][j], width=0.62,
                   color=CLASS_COLORS[j % len(CLASS_COLORS)],
                   edgecolor=SURFACE, linewidth=0.8, zorder=3)
        ax.axhline(0, color=AXIS, linewidth=0.9, zorder=2)
        ax.set_ylabel(f"PC{i + 1} loading", fontsize=9, color=INK)
        ax.set_title(f"PC{i + 1}  -  {var[i]:.0%} of variance", fontsize=10,
                     color=INK, loc="left", pad=6)
        top = max(abs(v) for v in loadings[i]) or 1.0
        ax.set_ylim(-1.35 * top, 1.35 * top)
        for j, v in enumerate(loadings[i]):
            ax.annotate(f"{v:+.2f}", (j, v), textcoords="offset points",
                        xytext=(0, 4 if v >= 0 else -11), ha="center",
                        fontsize=6.5, color=INK2)
    axes[-1].set_xticks(list(x))
    axes[-1].set_xticklabels(classes, fontsize=8.5, color=INK)
    axes[-1].set_xlabel("mutation class", fontsize=9, color=INK)
    fig.tight_layout()
    fig.savefig(path, facecolor=SURFACE)
    plt.close(fig)


# --------------------------------------------------------------------------

def run(args, out=sys.stdout):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    with open(args.spectra) as fh:
        classes, order, counts, totals = read_spectra(fh)
    drop = {s.strip() for s in args.exclude.split(",") if s.strip()}
    order = [n for n in order if n not in drop and totals[n] > 0]
    if len(order) < 3:
        print("error: fewer than three splits to decompose", file=sys.stderr)
        return 1
    groups = {}
    if args.groups:
        with open(args.groups) as fh:
            groups = read_groups(fh)
        named = sum(1 for n in order if n in groups)
        print(f"{args.groups}: names {named} of {len(order)} splits",
              file=sys.stderr)

    rows = transform_rows(order, counts, args.transform)
    weights = ([totals[n] for n in order] if args.weight == "mutations"
               else [1.0] * len(order))
    scores, loadings, var, centre = weighted_pca(np, rows, weights)

    null = null_cloud(np, order, totals, args.transform,
                      args.null, args.seed, loadings, centre)

    report(np, classes, order, scores, loadings, var, null, args, totals,
           groups, out)

    base = args.output
    tsv = f"{base}.tsv"
    write_scores(tsv, classes, order, scores, loadings, var, totals, groups)
    s_path = f"{base}_scores.{args.format}"
    l_path = f"{base}_loadings.{args.format}"
    scores_figure(np, plt, s_path, order, scores, var, null, totals, groups,
                  args)
    loadings_figure(plt, l_path, classes, loadings, var)
    print(file=out)
    print(f"  wrote {tsv}, {s_path}, {l_path}", file=out)
    return 0


def selftest():
    import numpy as np
    ok = True

    def check(cond, label):
        nonlocal ok
        print(("ok   " if cond else "FAIL ") + label)
        ok = ok and cond

    ### clr of an even composition is zero, and it ignores scale.
    even = clr([100, 100, 100, 100])
    check(max(abs(v) for v in even) < 1e-9, "clr of an even row is all zeros")
    a, b = clr([10, 20, 30], 0.0), clr([100, 200, 300], 0.0)
    check(max(abs(x - y) for x, y in zip(a, b)) < 1e-12,
          "clr ignores scale when nothing is added")
    near = clr([1000, 2000, 3000])
    check(max(abs(x - y) for x, y in zip(near, b)) < 1e-3,
          "the pseudocount washes out as the counts grow")
    check(max(abs(x - y) for x, y in zip(clr([1, 2, 3]), b)) > 1e-2,
          "and it still moves a row of single counts")
    check(abs(sum(clr([1, 5, 90, 4]))) < 1e-9, "clr sums to zero")
    check(all(math.isfinite(v) for v in clr([0, 0, 50])),
          "a class seen zero times stays finite")

    ### A known one-dimensional structure comes back on PC1.
    rows, weights = [], []
    for i in range(9):
        t = (i - 4) / 10.0
        rows.append([t, -t, 0.0, 0.0])
        weights.append(1.0)
    scores, loadings, var, _c = weighted_pca(np, rows, weights)
    check(var[0] > 0.999, f"one-dimensional data gives PC1 {var[0]:.3f}")
    check(abs(abs(loadings[0][0]) - 1 / math.sqrt(2)) < 1e-6,
          "PC1 loads evenly on the two classes that move")
    check(abs(loadings[0][2]) < 1e-9, "a class that never moves loads 0")

    ### The sign convention does not flip when the rows are negated.
    s2, l2, _v, _c = weighted_pca(np, [[-r for r in row] for row in rows],
                                  weights)
    check(l2[0][np.argmax(np.abs(l2[0]))] > 0, "the largest loading is positive")

    ### Weighting: a heavy outlier pulls the centre toward itself.
    base = [[0.0, 0.0], [0.0, 0.0], [1.0, 1.0]]
    _s, _l, _v, c_even = weighted_pca(np, base, [1, 1, 1])
    _s, _l, _v, c_heavy = weighted_pca(np, base, [1, 1, 50])
    check(c_heavy[0] > c_even[0] > 0,
          f"a weighted split pulls the centre ({c_even[0]:.2f} -> "
          f"{c_heavy[0]:.2f})")

    ### The null cloud shrinks as the counts grow.
    cls = ["CA|GT", "CG|GC", "CT|GA"]
    _s, load, _v, cen = weighted_pca(
        np, [clr([120, 90, 290]), clr([90, 110, 300]), clr([100, 100, 300])],
        [1, 1, 1])
    small = null_cloud(np, ["a"], {"a": 500}, "clr", 400, 1, load, cen)
    big = null_cloud(np, ["a"], {"a": 50000}, "clr", 400, 1, load, cen)
    rs, rb = radius(np, small), radius(np, big)
    check(8.0 < rs / rb < 12.0, f"100x the counts shrinks the null radius "
                                f"10x ({rs:.3f} -> {rb:.3f}, "
                                f"{rs / rb:.1f}x)")
    check(radius(np, big, 0.5) / rb < 0.6,
          f"the cloud sits on the origin, not offset from it "
          f"(median/p95 {radius(np, big, 0.5) / rb:.2f}, 0.48 when centred, "
          f"1 when offset)")
    check(len(null_cloud(np, ["a"], {"a": 10}, "clr", 0, 1, load,
                         cen)) == 0, "--null 0 draws nothing")
    check(max(abs(x - y) for x, y in
              zip(centre_composition(clr([1, 2, 7], 0.0), "clr"),
                  [0.1, 0.2, 0.7])) < 1e-9,
          "centre_composition inverts clr")

    ### describe_axis reads a loading vector.
    txt = describe_axis(cls, [0.7, -0.6, 0.1])
    check(txt == "CA|GT, CT|GA up; CG|GC down", f"axis reads '{txt}'")
    check(describe_axis(cls, [-0.7, -0.6, -0.1]).endswith("down"),
          "an all-negative axis reads as down")

    ### Reading spectra.tsv, folded columns preferred.
    import io
    text = ("Node_ID\tTotal_Mutations\tNumber_Tips\tCA\tCT\t"
            "CA|GT\tCG|GC\tCT|GA\n"
            "node_1\t1000\t10\t0.1\t0.4\t0.2\t0.3\t0.5\n"
            "node_2\t200\t5\t0.2\t0.3\t0.4\t0.1\t0.5\n")
    cl, order, counts, totals = read_spectra(io.StringIO(text))
    check(cl == ["CA|GT", "CG|GC", "CT|GA"], f"folded classes used: {cl}")
    check(abs(counts["node_1"][0] - 200.0) < 1e-9,
          "counts rebuilt from proportion x total")
    check(totals["node_2"] == 200.0, "totals read")
    g = read_groups(io.StringIO("node_1\tL1\n# comment\n\nnode_2\tL2\n"))
    check(g == {"node_1": "L1", "node_2": "L2"}, "groups read")

    ### End to end, into a temporary directory.
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        sp = os.path.join(d, "spectra.tsv")
        with open(sp, "w") as fh:
            fh.write("Node_ID\tTotal_Mutations\tNumber_Tips\t"
                     "CA|GT\tCG|GC\tCT|GA\n")
            for i in range(6):
                t = 0.02 * i
                fh.write(f"node_{i}\t{5000 + 100 * i}\t50\t"
                         f"{0.2 + t:.4f}\t{0.3 - t:.4f}\t0.5\n")
        args = parse_args(["--spectra", sp, "--output",
                           os.path.join(d, "pca"), "--null", "5",
                           "--format", "png"])
        buf = io.StringIO()
        rc = run(args, buf)
        text = buf.getvalue()
        check(rc == 0, "end to end returns 0")
        check("SPECTRUM PCA" in text and "PC1" in text, "report renders")
        check(os.path.exists(os.path.join(d, "pca_scores.png")),
              "scores figure written")
        check(os.path.exists(os.path.join(d, "pca_loadings.png")),
              "loadings figure written")
        check(os.path.exists(os.path.join(d, "pca.tsv")), "scores TSV written")
        with open(os.path.join(d, "pca.tsv")) as fh:
            head = fh.readline().rstrip("\n").split("\t")
        check(head[:3] == ["node", "group", "mutations"],
              f"TSV header {head[:3]}")

    print("selftest " + ("passed" if ok else "FAILED"))
    return 0 if ok else 1


def main():
    args = parse_args()
    if args.selftest:
        return selftest()
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
