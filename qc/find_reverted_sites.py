#!/usr/bin/env python3
"""Find sites and samples where an UShER tree has too many reversions to the
reference allele: the signature of reference backfilling.

When a pipeline writes the reference base where a sample has no confident
call (low depth, a homopolymer, an amplicon dropout) instead of N, the
sample looks as if it has reverted to the reference there.  Placed on a
tree whose nodes carry another allele, that "reversion" becomes a mutation
on the sample's own branch, or, when placement groups several samples that
share the no-call, on an internal branch above them all.  Backfilled calls
recur at the same hard-to-call sites.

The test.  A reversion is a mutation whose to-allele is the reference base.
A site can revert only where the tree carries another allele there, so each
site's reversions are compared with its opportunity to revert:

  opportunity of allele X at a site, on internal (or tip) branches
      = total length of the internal (tip) branches whose parent carries X
  rate of X>Y per unit opportunity
      = forward X>Y mutations at sites whose reference is X, divided by the
        opportunity of X at those sites
  expected reversions at a site
      = sum over non-reference X of rate(X>ref) * opportunity(X)

Branch length is the branch's mutation count.  Internal branches and tips
are judged separately, each against its own rates, so false reversions
shared by a clade cannot raise the expectation and hide themselves.  Per
sample, the expected share of its mutations that are reversions follows
from the alleles its parent carries.

Re-mutations mark false reversions: when a reversion is backfill, samples
that really carry the other allele can be placed below it and need the
forward mutation again.  They are counted per site, and left out of the
forward rates.  A site that mutates fast in every direction can revert fast
for real; hot_fwd, the site's own forward rate against the baseline, shows
that, and the verdict takes it into account.

Output:
  stdout            a report: overall verdict, how concentrated the excess
                    is, the top sites and samples with a verdict for each,
                    and what to do.
  --output          per-site TSV, every site with a reversion, ranked by
                    excess reversions.  Its flagged rows are the --sites
                    input of remove_false_reversions.py.
  --sample_output   per-sample TSV, every sample with a tip reversion.
  --pairs_output    sample, position and mutation for every tip reversion at
                    a flagged site: the input for sample-specific masking.

The --reference FASTA must be the sequence the samples' calls were made
against (and backfilled from), not the root of a rerooted tree.
"""

import argparse
import gzip
import math
import re
import sys
from array import array
from collections import defaultdict

import bte
from scipy.stats import binom, poisson

BASES = 'ACGT'
MUT_RE = re.compile(r'^([ACGT])(\d+)([ACGT])$')


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--input_tree', required=True,
                   help='UShER MAT protobuf (.pb or .pb.gz)')
    p.add_argument('--reference', required=True,
                   help='FASTA of the reference the sample calls were made '
                        'against (plain or .gz)')
    p.add_argument('--chrom', default=None,
                   help='sequence name to use if --reference holds more than '
                        'one sequence')
    p.add_argument('--top', type=int, default=20,
                   help='sites and samples to show in the report (default 20)')
    p.add_argument('--alpha', type=float, default=0.01,
                   help='family-wise significance level for flagging a site '
                        'or sample, Bonferroni-corrected over all tested '
                        '(default 0.01)')
    p.add_argument('--min_reversions', type=int, default=3,
                   help='minimum reversions (internal or tip) for a site, or '
                        'tip reversions for a sample, to be flagged '
                        '(default 3)')
    p.add_argument('--min_fold', type=float, default=5.0,
                   help='a site is flagged only if its reversions are at '
                        'least this many times what opportunity predicts '
                        '(default 5)')
    p.add_argument('--homopolymer_window', type=int, default=15,
                   help='report the longest homopolymer within this many '
                        'bases of each site (default 15)')
    p.add_argument('--output', default=None, help='per-site TSV')
    p.add_argument('--sample_output', default=None, help='per-sample TSV')
    p.add_argument('--pairs_output', default=None,
                   help='TSV of sample, position, mutation for each tip '
                        'reversion at a flagged site')
    return p.parse_args()


def read_reference(path, chrom):
    opener = gzip.open if path.endswith('.gz') else open
    seqs, name, buf = {}, None, []
    with opener(path, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    seqs[name] = ''.join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = ''.join(buf)
    if not seqs:
        sys.exit(f'No sequences in {path}')
    if chrom:
        if chrom not in seqs:
            sys.exit(f'--chrom {chrom} not in {path} (has: {", ".join(seqs)})')
        return chrom, seqs[chrom].upper()
    if len(seqs) > 1:
        sys.exit(f'{path} has {len(seqs)} sequences; choose one with --chrom')
    name = next(iter(seqs))
    return name, seqs[name].upper()


def longest_homopolymer(ref, pos, window):
    """Longest single-base run within [pos-window, pos+window] (1-based)."""
    lo, hi = max(0, pos - 1 - window), min(len(ref), pos + window)
    best = run = 0
    prev = ''
    for b in ref[lo:hi]:
        run = run + 1 if b == prev else 1
        prev = b
        best = max(best, run)
    return best


def homopolymer_background(ref, min_run, window):
    """Fraction of positions within `window` of a run of >= min_run."""
    cover = bytearray(len(ref))
    i, n = 0, len(ref)
    while i < n:
        j = i
        while j < n and ref[j] == ref[i]:
            j += 1
        if j - i >= min_run:
            cover[max(0, i - window):min(n, j + window)] = \
                b'\x01' * (min(n, j + window) - max(0, i - window))
        i = j
    return sum(cover) / n


def binom_sf(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p)."""
    if k <= 0:
        return 1.0
    if n <= 0 or k > n:
        return 0.0
    return float(binom.sf(k - 1, n, p))


def pct(a, b):
    return f'{100.0 * a / b:.1f}%' if b else 'n/a'


def poisson_sf(k, mu):
    """P(X >= k) for X ~ Poisson(mu)."""
    if k <= 0:
        return 1.0
    if mu <= 0:
        return 0.0
    return float(poisson.sf(k - 1, mu))


class Site:
    __slots__ = ('int_rev', 'tip_rev', 'int_fwd', 'tip_fwd', 'remut',
                 'fresh_int_fwd', 'types', 'opp')

    def __init__(self, root_index, root_int, root_tip):
        self.int_rev = self.tip_rev = self.int_fwd = self.tip_fwd = 0
        self.remut = 0           # forward mutations straight below a reversion
        self.fresh_int_fwd = 0   # internal forward mutations from the reference,
                                 # re-mutations left out
        self.types = defaultdict(int)
        # opportunity: [internal A, C, G, T, tip A, C, G, T]
        self.opp = [0] * 8
        self.opp[root_index] = root_int
        self.opp[4 + root_index] = root_tip

    @property
    def total(self):
        return self.int_rev + self.tip_rev + self.int_fwd + self.tip_fwd


def flatten(tree, ref):
    """The tree in preorder: node i's subtree is i .. end[i]-1.  Returns
    parent, leaf, length (all mutations on the branch), muts (per node a
    list of (pos, from, to) for ACGT substitutions inside the reference, or
    None), end, ids of tips that carry a reversion, and skip counts."""
    parent, leaf, length = array('i'), bytearray(), array('i')
    muts, ids = [], {}
    skipped = out_of_range = 0
    stack = [(tree.root, -1)]
    while stack:
        node, p = stack.pop()
        i = len(parent)
        parent.append(p)
        kids = node.children
        leaf.append(0 if kids else 1)
        raw = node.mutations
        length.append(len(raw))
        ms = None
        has_rev = False
        for m in raw:
            mm = MUT_RE.match(m)
            if not mm:
                skipped += 1
                continue
            pos = int(mm.group(2))
            if pos < 1 or pos > len(ref):
                out_of_range += 1
                continue
            r = ref[pos - 1]
            if r not in BASES:
                skipped += 1
                continue
            a, b = mm.group(1), mm.group(3)
            if a == b:
                continue
            if ms is None:
                ms = []
            ms.append((pos, a, b))
            if b == r:
                has_rev = True
        muts.append(ms)
        if has_rev and not kids:
            ids[i] = node.id
        for c in reversed(kids):
            stack.append((c, i))
    n = len(parent)
    end = array('i', range(1, n + 1))
    for i in range(n - 1, 0, -1):
        if end[i] > end[parent[i]]:
            end[parent[i]] = end[i]
    return parent, leaf, length, muts, end, ids, skipped, out_of_range


def main():
    args = parse_args()
    chrom, ref = read_reference(args.reference, args.chrom)
    tree = bte.MATree(args.input_tree)
    n_tips = tree.count_leaves()
    print('flattening the tree ...', file=sys.stderr)
    parent, leaf, length, muts, end, ids, skipped, out_of_range = \
        flatten(tree, ref)
    del tree
    n = len(parent)

    # ---- branch length strictly below each node, internal and tip --------
    d_int = array('q', bytes(8 * n))
    d_tip = array('q', bytes(8 * n))
    tot_int_muts = tot_tip_muts = 0
    for i in range(n - 1, -1, -1):
        if leaf[i]:
            tot_tip_muts += length[i]
        else:
            tot_int_muts += length[i]
        if i == 0:
            break
        p = parent[i]
        if leaf[i]:
            d_tip[p] += length[i]
        else:
            d_int[p] += length[i] + d_int[i]
            d_tip[p] += d_tip[i]
    root_int, root_tip = d_int[0], d_tip[0]

    # ---- one preorder pass: counts, opportunity, re-mutations -------------
    sites = {}
    stacks = {}
    root_differs = 0
    fwd_n = {'int': defaultdict(int), 'tip': defaultdict(int)}
    tip_rev_events = defaultdict(list)
    for i in range(n):
        ms = muts[i]
        if not ms:
            continue
        is_leaf = leaf[i]
        for pos, a, b in ms:
            r = ref[pos - 1]
            s = sites.get(pos)
            if s is None:
                # the first mutation at a site in preorder has none above
                # it, so its from-allele is the root's base there
                s = sites[pos] = Site(BASES.index(a), root_int, root_tip)
                if a != r:
                    root_differs += 1
            o = s.opp
            ka, kb = BASES.index(a), BASES.index(b)
            o[ka] -= d_int[i]
            o[kb] += d_int[i]
            o[4 + ka] -= d_tip[i]
            o[4 + kb] += d_tip[i]
            s.types[a + '>' + b] += 1
            st = stacks.get(pos)
            if st is None:
                st = stacks[pos] = []
            while st and st[-1][0] <= i:
                st.pop()
            up = st[-1] if st else None
            rev = b == r
            if rev:
                if is_leaf:
                    s.tip_rev += 1
                    tip_rev_events[pos].append((ids[i], f'{a}{pos}{b}'))
                else:
                    s.int_rev += 1
            else:
                if is_leaf:
                    s.tip_fwd += 1
                else:
                    s.int_fwd += 1
                # straight back to the allele a reversion above removed
                if up is not None and up[3] == r and up[2] == b:
                    s.remut += 1
                elif a == r:
                    fwd_n['tip' if is_leaf else 'int'][a + b] += 1
                    if not is_leaf:
                        s.fresh_int_fwd += 1
            if not is_leaf:
                st.append((end[i], i, a, b))
    del stacks

    # ---- baseline forward rates per unit opportunity -----------------------
    ref_opp = {'int': defaultdict(int), 'tip': defaultdict(int)}
    for pos in range(1, len(ref) + 1):
        r = ref[pos - 1]
        if r not in BASES:
            continue
        s = sites.get(pos)
        k = BASES.index(r)
        ref_opp['int'][r] += s.opp[k] if s else root_int
        ref_opp['tip'][r] += s.opp[4 + k] if s else root_tip
    rate = {t: {a + b: (fwd_n[t][a + b] / ref_opp[t][a]
                        if ref_opp[t][a] else 0.0)
                for a in BASES for b in BASES if a != b}
            for t in ('int', 'tip')}
    fwd_from = {t: {a: sum(rate[t][a + b] for b in BASES if b != a)
                    for a in BASES} for t in ('int', 'tip')}

    # ---- per site ------------------------------------------------------------
    site_rows = []
    for pos, s in sites.items():
        if s.int_rev + s.tip_rev == 0:
            continue
        r = ref[pos - 1]
        o = s.opp
        int_exp = sum(rate['int'][x + r] * max(o[BASES.index(x)], 0)
                      for x in BASES if x != r)
        tip_exp = sum(rate['tip'][x + r] * max(o[4 + BASES.index(x)], 0)
                      for x in BASES if x != r)
        fwd_exp = fwd_from['int'][r] * max(o[BASES.index(r)], 0)
        site_rows.append({'pos': pos, 'c': s, 'int_exp': int_exp,
                          'tip_exp': tip_exp,
                          'hot': (s.fresh_int_fwd / fwd_exp if fwd_exp >= 5
                                  else math.nan)})
    tested = len(site_rows)
    lim = args.alpha / max(tested, 1)
    for row in site_rows:
        s = row['c']
        for kind, obs in (('int', s.int_rev), ('tip', s.tip_rev)):
            exp = row[kind + '_exp']
            row[kind + '_p'] = poisson_sf(obs, exp)
            row[kind + '_fold'] = (obs / exp if exp > 0
                                   else (math.inf if obs else 0.0))
            row[kind + '_flag'] = (obs >= args.min_reversions
                                   and row[kind + '_p'] < lim
                                   and row[kind + '_fold'] >= args.min_fold)
        row['flag'] = row['int_flag'] or row['tip_flag']
        row['excess'] = (s.int_rev + s.tip_rev) - (row['int_exp']
                                                   + row['tip_exp'])
        if not row['flag']:
            row['verdict'] = 'not significant'
        else:
            fold = max(row['int_fold'] if row['int_flag'] else 0.0,
                       row['tip_fold'] if row['tip_flag'] else 0.0)
            hot = 1.0 if math.isnan(row['hot']) else max(row['hot'], 1.0)
            row['verdict'] = ('BACKFILL-LIKE' if fold / hot >= args.min_fold
                              else 'excess, fast site')
    site_rows.sort(key=lambda r: (-r['excess'], r['pos']))
    flagged_sites = [r for r in site_rows if r['flag']]
    tot_int_rev = sum(r['c'].int_rev for r in site_rows)
    tot_tip_rev = sum(r['c'].tip_rev for r in site_rows)
    tot_int_exp = sum(r['int_exp'] for r in site_rows)
    tot_tip_exp = sum(r['tip_exp'] for r in site_rows)

    # ---- per sample: expected reversion share from the parent's alleles ----
    # A site in state c (reference r) adds to a tip branch's reversion rate
    # and forward rate:
    contrib = {}
    for r in BASES:
        for c in BASES:
            if c == r:
                contrib[c, r] = (0.0, fwd_from['tip'][r])
            else:
                contrib[c, r] = (rate['tip'][c + r],
                                 sum(rate['tip'][c + y] for y in BASES
                                     if y not in (c, r)))
    rev_s = array('d', bytes(8 * n))
    fwd_s = array('d', bytes(8 * n))
    fwd_s[0] = sum(ref.count(r) * fwd_from['tip'][r] for r in BASES)
    sample_rows = []
    tested_s = 0
    for i in range(n):
        p = parent[i]
        if p >= 0:
            rev_s[i], fwd_s[i] = rev_s[p], fwd_s[p]
        ms = muts[i]
        if leaf[i]:
            if length[i] > 0:
                tested_s += 1
            if i in ids:
                k = sum(1 for pos, a, b in ms if b == ref[pos - 1])
                tot = rev_s[i] + fwd_s[i]
                share = rev_s[i] / tot if tot else 0.0
                sample_rows.append([ids[i], length[i], k, share])
            continue
        if ms:
            for pos, a, b in ms:
                r = ref[pos - 1]
                ra, fa = contrib[a, r]
                rb, fb = contrib[b, r]
                rev_s[i] += rb - ra
                fwd_s[i] += fb - fa
    del rev_s, fwd_s, muts
    for row in sample_rows:
        sid, m, k, share = row
        exp = m * share
        pval = binom_sf(k, m, share)
        flag = (k >= args.min_reversions
                and pval * max(tested_s, 1) < args.alpha)
        row[:] = [sid, m, k, exp, k - exp, pval, flag, share]
    sample_rows.sort(key=lambda r: (-r[4], r[0]))
    flagged_samples = [r for r in sample_rows if r[6]]

    hp = {r['pos']: longest_homopolymer(ref, r['pos'], args.homopolymer_window)
          for r in site_rows}

    # ---------------- report ----------------
    w = sys.stdout.write
    w('REFERENCE-REVERSION CHECK\n')
    w(f'  tree: {args.input_tree}\n  reference: {args.reference} ({chrom}, '
      f'{len(ref):,} bp)\n')
    w(f'  {n_tips:,} tips; {tot_tip_muts:,} tip mutations, '
      f'{tot_int_muts:,} internal-branch mutations\n')
    if skipped or out_of_range:
        w(f'  skipped {skipped:,} non-ACGT mutations and {out_of_range:,} '
          f'outside the reference\n')
    if root_differs:
        w(f'  the tree\'s root differs from --reference at {root_differs:,} of '
          f'{len(sites):,} mutated sites;\n  opportunity starts from the root\'s '
          f'allele there\n')
        if root_differs > 0.5 * len(sites):
            w('  WARNING: at most mutated sites the root carries something other '
              'than\n  --reference.  Is --reference the root sequence rather '
              'than the\n  reference the calls were made against?\n')
    w('\n')

    def ratio(a, b):
        return f'{a / b:.1f}x' if b else 'n/a'

    w('OVERALL\n')
    w('  A reversion is a mutation to the reference base.  A site can revert\n'
      '  only where the tree carries another allele there; the tree\'s own\n'
      '  forward mutation rates, applied to that opportunity, give the\n'
      '  reversions expected if all were real.  Internal branches and tips\n'
      '  are judged separately.\n\n')
    w(f'  internal branches: {tot_int_rev:>10,} reversions, '
      f'{tot_int_exp:>10,.0f} expected ({ratio(tot_int_rev, tot_int_exp)})\n')
    w(f'  tips:              {tot_tip_rev:>10,} reversions, '
      f'{tot_tip_exp:>10,.0f} expected ({ratio(tot_tip_rev, tot_tip_exp)})\n')
    exc_int = max(tot_int_rev - tot_int_exp, 0)
    exc_tip = max(tot_tip_rev - tot_tip_exp, 0)
    w(f'  excess reversions: {exc_int:,.0f} internal '
      f'({pct(exc_int, tot_int_muts)} of internal-branch mutations), '
      f'{exc_tip:,.0f} on tips ({pct(exc_tip, tot_tip_muts)} of tip '
      f'mutations)\n\n')
    all_muts = tot_int_muts + tot_tip_muts
    exc_share = (exc_int + exc_tip) / all_muts if all_muts else 0.0
    if exc_share >= 0.10:
        verdict = ('STRONG SIGN OF REFERENCE BACKFILLING.  More than a tenth '
                   'of all mutations are excess reversions to the reference.  '
                   'Check how no-calls are encoded upstream (they should be N, '
                   'not the reference base).')
    elif exc_share >= 0.02:
        verdict = ('SOME SIGN OF REFERENCE BACKFILLING.  A few percent of all '
                   'mutations are excess reversions.  Check the pipeline at a '
                   'few flagged sites, and remove or mask what is flagged.')
    else:
        verdict = ('NO CLEAR SIGN OF REFERENCE BACKFILLING.  Excess reversions '
                   'are under 2% of all mutations.  Any flagged sites below '
                   'are individual problem sites.')
    w('  VERDICT: ' + verdict + '\n')
    w('  (Strong: excess >= 10% of all mutations; some: >= 2%.)\n')
    if exc_share >= 0.02 and exc_int >= 0.2 * (exc_int + exc_tip):
        w('  -> Much of the excess is on internal branches: false reversions\n'
          '     shared by clades.  Masking samples will not remove those; see\n'
          '     remove_false_reversions.py.\n')
    w('\n')

    if site_rows and exc_int + exc_tip > 0:
        w('HOW CONCENTRATED IS IT?\n')
        pos_exc = [max(r['excess'], 0) for r in site_rows]
        tot_pos = sum(pos_exc) or 1
        for k in (20, 100, 1000, 10000):
            if len(pos_exc) >= k:
                w(f'  top {k:>6,} sites hold {pct(sum(pos_exc[:k]), tot_pos)} '
                  f'of the excess\n')
        w(f'  flagged sites: {len(flagged_sites):,} '
          f'({sum(1 for r in flagged_sites if r["int_flag"]):,} for internal '
          f'reversions, {sum(1 for r in flagged_sites if r["tip_flag"]):,} '
          f'for tip reversions), holding '
          f'{pct(sum(max(r["excess"], 0) for r in flagged_sites), tot_pos)} '
          f'of the excess\n')
        spos = [max(r[4], 0) for r in sample_rows]
        stot = sum(spos) or 1
        for k in (10, 100, 1000):
            if len(spos) >= k:
                w(f'  worst {k:>5,} samples hold {pct(sum(spos[:k]), stot)} '
                  f'of the tip excess\n')
        w(f'  flagged samples: {len(flagged_samples):,} of {n_tips:,}\n')
        if exc_share >= 0.02:
            if sum(pos_exc[:20]) < 0.5 * tot_pos:
                w('  -> Spread over many sites: masking the top sites will not '
                  'remove most\n     of it.\n')
            top_tenth = max(1, len(spos) // 10)
            if spos and sum(spos[:top_tenth]) < 0.5 * stot:
                w('  -> Spread over most samples, not a few bad ones: pruning '
                  'samples will\n     not remove most of it.  This points at '
                  'how the calls were made.\n')
        if flagged_sites:
            near = sum(1 for r in flagged_sites if hp[r['pos']] >= 8)
            bg = homopolymer_background(ref, 8, args.homopolymer_window)
            w(f'  flagged sites within {args.homopolymer_window} bp of a run '
              f'of 8+ identical bases: {near:,} of {len(flagged_sites):,} '
              f'({pct(near, len(flagged_sites))}), against {100 * bg:.1f}% '
              f'of all positions\n')
            if len(flagged_sites) >= 10 and near / len(flagged_sites) > 2 * bg:
                w('  -> Homopolymers are over-represented: the no-calls are '
                  'likely where\n     reads lose confidence.\n')
        w('\n')

    w(f'TOP {min(args.top, len(site_rows))} SITES BY EXCESS REVERSIONS\n')
    w('  pos       ref   int_rev  int_exp   tip_rev  tip_exp  remut  hot_fwd  '
      'homopol  main_changes              verdict\n')
    for r in site_rows[:args.top]:
        c = r['c']
        main = ', '.join(f'{k} {v}' for k, v in
                         sorted(c.types.items(), key=lambda kv: -kv[1])[:2])
        hot = '-' if math.isnan(r['hot']) else f'{r["hot"]:.1f}'
        w(f'  {r["pos"]:<9} {ref[r["pos"] - 1]:<3} {c.int_rev:>9,}  '
          f'{r["int_exp"]:>7.1f}  {c.tip_rev:>8,}  {r["tip_exp"]:>7.1f}  '
          f'{c.remut:>5,}  {hot:>7}  {hp[r["pos"]]:>7}  {main:<24}  '
          f'{r["verdict"]}\n')
    w('\n  int_rev, tip_rev: reversions on internal branches and tips.  '
      'int_exp,\n  tip_exp: expected from opportunity.  remut: forward '
      'mutations straight\n  back to the allele a reversion above removed '
      '(samples that carry it,\n  placed below a false reversion).  hot_fwd: '
      'the site\'s own internal\n  forward rate (re-mutations left out) '
      'against the baseline; "-" when\n  too few are expected to say.  '
      'homopol: longest single-base run within\n'
      f'  {args.homopolymer_window} bp.  BACKFILL-LIKE: reversions at least '
      f'{args.min_fold:g}x opportunity\n  (Bonferroni p < {args.alpha:g}), '
      'even allowing for hot_fwd.  excess, fast site:\n  significant, but '
      'the site\'s forward mutations are fast too; re-mutations\n  (remut) '
      'still point at backfill.\n\n')

    w(f'TOP {min(args.top, len(sample_rows))} SAMPLES BY EXCESS TIP REVERSIONS\n')
    w('  (expected share: from the alleles the sample\'s parent carries)\n')
    w('  sample                      mutations  reversions  expected  '
      'rev_share  verdict\n')
    for sid, m, k, exp, exc, pval, flag, share in sample_rows[:args.top]:
        obs_share = k / m if m else 0.0
        if flag and obs_share >= 0.8:
            v = 'MOSTLY REVERSIONS: likely low coverage; consider pruning'
        elif flag:
            v = 'excess reversions'
        else:
            v = 'not significant'
        w(f'  {sid:<27} {m:>9,}  {k:>10,}  {exp:>8.1f}  '
          f'{100 * obs_share:>8.1f}%  {v}\n')
    w('\n')

    w('WHAT TO DO\n')
    w('  - Look at a few top sites in the per-sample calls (VCF/GVCF) of '
      'samples\n    that revert there (--pairs_output lists them).  If those '
      'samples have\n    no confident call at the site, the reference base was '
      'backfilled.\n'
      '  - Fix upstream if you can: encode no-calls as N so placement imputes\n'
      '    them, and rebuild.\n'
      '  - Otherwise remove the false reversions: remove_false_reversions.py\n'
      '    --sites with this --output takes out the flagged sites\' reversions,\n'
      '    internal and tip, with the re-mutations below them.  Run it with\n'
      '    --dry_run first, and keep sites whose reversions look real.\n'
      '  - Samples flagged MOSTLY REVERSIONS are candidates for pruning.\n')

    # ---------------- files ----------------
    if args.output:
        with open(args.output, 'w') as f:
            f.write('position\tref\tinternal_reversions\t'
                    'expected_internal_reversions\tinternal_p_value\t'
                    'internal_flagged\ttip_reversions\texpected_tip_reversions\t'
                    'tip_p_value\ttip_flagged\texcess\tflagged\tverdict\t'
                    'remutations\thot_forward\tinternal_forward\ttip_forward\t'
                    'reversion_share\tlongest_homopolymer\tchanges\n')
            for r in site_rows:
                c = r['c']
                ch = ','.join(f'{k}:{v}' for k, v in
                              sorted(c.types.items(), key=lambda kv: -kv[1]))
                hot = '' if math.isnan(r['hot']) else f'{r["hot"]:.3g}'
                f.write(f'{r["pos"]}\t{ref[r["pos"] - 1]}\t{c.int_rev}\t'
                        f'{r["int_exp"]:.3f}\t{r["int_p"]:.3g}\t'
                        f'{int(r["int_flag"])}\t{c.tip_rev}\t'
                        f'{r["tip_exp"]:.3f}\t{r["tip_p"]:.3g}\t'
                        f'{int(r["tip_flag"])}\t{r["excess"]:.2f}\t'
                        f'{int(r["flag"])}\t{r["verdict"]}\t{c.remut}\t{hot}\t'
                        f'{c.int_fwd}\t{c.tip_fwd}\t'
                        f'{(c.int_rev + c.tip_rev) / c.total:.3f}\t'
                        f'{hp[r["pos"]]}\t{ch}\n')
    if args.sample_output:
        with open(args.sample_output, 'w') as f:
            f.write('sample\ttip_mutations\treversions\texpected\texcess\t'
                    'p_value\tflagged\texpected_share\treversion_share\n')
            for sid, m, k, exp, exc, pval, flag, share in sample_rows:
                f.write(f'{sid}\t{m}\t{k}\t{exp:.2f}\t{exc:.2f}\t{pval:.3g}\t'
                        f'{int(flag)}\t{share:.4f}\t'
                        f'{k / m if m else 0:.3f}\n')
    if args.pairs_output:
        with open(args.pairs_output, 'w') as f:
            f.write('sample\tposition\tmutation\n')
            for r in flagged_sites:
                for sid, m in sorted(tip_rev_events[r['pos']]):
                    f.write(f'{sid}\t{r["pos"]}\t{m}\n')


if __name__ == '__main__':
    main()
