#!/usr/bin/env python3
"""Remove false reversions to the reference from an UShER tree, together
with the re-mutations they forced below them.

A false reversion comes from reference backfilling: samples with no call at
a site get the reference base instead of N, and placement groups them on a
branch that "reverts" to the reference.  Samples that really carry the
non-reference allele can still land below that branch, and each needs the
forward mutation again: a re-mutation, the telltale of a false reversion.

For every reversion at the given sites, removing it means the samples below
it inherit the non-reference allele again (in effect, their backfilled call
is masked).  The re-mutations directly below it become unnecessary and are
removed with it.  A reversion is kept when:
  - its site is listed in --keep_sites (reversions there look real);
  - its node is listed in --protect_nodes;
  - its node carries a clade annotation matching --protect_clades (for
    example recombinants, whose reversions record alleles not inherited
    from the branch they were placed on);
  - a different allele arises below it (matUtils mask cannot rewrite that
    mutation to start from the restored allele);
  - it is inherited by more than --max_sample_share of all samples: a
    reversion over a large part of the tree is more likely the tree's
    resolution of a lineage backbone than backfill, and removing it would
    rewrite that many samples' calls;
  - with --keep_clean, nothing below it re-mutates and at least
    --clean_min_samples samples inherit it;
  - with --internal_only, it is on a tip;
  - it is internal, at a site find_reverted_sites.py flagged for tip
    reversions only, and the site's own forward rate explains its internal
    reversions (no more than expected times hot_forward): a site that gains
    its other allele often can lose it often (--no_spare_fast to remove
    these too).

The edits are made by matUtils mask -m, the same mechanism a SARS-CoV-2
daily build uses to mask reversions on specific branches; it keeps each
mutation's reference base and chromosome, and collapses branches left
empty.  Each line of the mask file removes one mutation from one node: the
next mutations at that site further down are listed as excluded.

Removal does not move samples that were drawn onto a false-reversion
branch from sibling branches (the "mini-lineage" pattern); run matOptimize
on the edited tree for that.

Output:
  stdout          a report: what is removed and kept and why, per site, and
                  the removals that look most like real reversions.
  --plan_output   TSV, one row per reversion at the given sites, with its
                  evidence and action.  Edit the action column (remove or
                  keep) and pass the file back with --apply to apply only
                  the rows you choose.
  --mask_output   the matUtils mask -m file for the removals.
  --output_tree   the edited tree (not written with --dry_run).

Node ids belong to this exact --input_tree file: internal node ids are
assigned when a tree is loaded, so a plan or mask file made from one tree
file cannot be applied to another.
"""

import argparse
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile
from array import array
from collections import defaultdict

BASES = 'ACGT'
MUT_RE = re.compile(r'^([ACGT])(\d+)([ACGT])$')


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--input_tree', help='UShER MAT protobuf (.pb or .pb.gz)')
    p.add_argument('--reference',
                   help='FASTA of the reference the sample calls were made '
                        'against (plain or .gz)')
    p.add_argument('--chrom', default=None,
                   help='sequence name to use if --reference holds more than '
                        'one sequence')
    p.add_argument('--sites',
                   help='sites to clean: a TSV with a position (or pos) '
                        'column, using only rows whose int_flag or flagged '
                        'column is 1 if it has one; or one position per line')
    p.add_argument('--keep_sites', default='',
                   help='comma-separated positions whose reversions are kept')
    p.add_argument('--protect_nodes', default=None,
                   help='file of node ids, one per line, whose reversions '
                        'are kept')
    p.add_argument('--protect_clades', default=None,
                   help='regular expression: reversions on the branch of a '
                        'node whose clade annotation matches it are kept '
                        '(for example ^X for recombinant Pango lineages)')
    p.add_argument('--max_sample_share', type=float, default=0.001,
                   help='keep reversions inherited by more than this share '
                        'of all samples (default 0.001; 1 turns it off)')
    p.add_argument('--keep_clean', action='store_true',
                   help='keep internal reversions with no re-mutation below '
                        'that at least --clean_min_samples samples inherit')
    p.add_argument('--clean_min_samples', type=int, default=20,
                   help='samples a reversion with no re-mutation below must '
                        'have to be reported (and, with --keep_clean, kept) '
                        'as looking real (default 20)')
    p.add_argument('--no_spare_fast', action='store_true',
                   help='also remove internal reversions at sites flagged '
                        'for tips only whose own forward rate explains them '
                        '(by default those are kept)')
    p.add_argument('--internal_only', action='store_true',
                   help='leave reversions on tips alone')
    p.add_argument('--apply', default=None,
                   help='a --plan_output file: remove exactly the rows whose '
                        'action is remove, instead of deciding')
    p.add_argument('--plan_output', default=None, help='plan TSV')
    p.add_argument('--mask_output', default=None,
                   help='matUtils mask -m file (default: a temporary file)')
    p.add_argument('--output_tree', default=None, help='edited tree')
    p.add_argument('--dry_run', action='store_true',
                   help='report and write the plan and mask file, but do not '
                        'edit the tree')
    p.add_argument('--matutils', default='matUtils',
                   help='matUtils executable (default: matUtils on PATH)')
    p.add_argument('--threads', type=int, default=None,
                   help='threads for matUtils (default: its own default)')
    p.add_argument('--top', type=int, default=30,
                   help='rows in each table of the report (default 30)')
    p.add_argument('--self_test', action='store_true',
                   help='run the built-in test and exit')
    args = p.parse_args(argv)
    if args.self_test:
        return args
    for need in ('input_tree', 'reference', 'sites'):
        if not getattr(args, need):
            p.error(f'--{need} is required')
    if not args.dry_run and not args.output_tree:
        p.error('give --output_tree, or --dry_run to only report')
    return args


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
        return seqs[chrom].upper()
    if len(seqs) > 1:
        sys.exit(f'{path} has {len(seqs)} sequences; choose one with --chrom')
    return next(iter(seqs.values())).upper()


def read_sites(path):
    """Positions from a TSV with a position column (flagged rows only, if it
    has a flag column) or from one position per line."""
    with open(path) as f:
        lines = [l.rstrip('\n') for l in f
                 if l.strip() and not l.startswith('#')]
    if not lines:
        sys.exit(f'No sites in {path}')
    first = lines[0].split('\t')
    if first[0].strip().isdigit():
        return {int(l.split()[0]) for l in lines}, None
    hdr = first
    pcol = next((c for c in ('position', 'pos') if c in hdr), None)
    if pcol is None:
        sys.exit(f'{path}: no position or pos column in the header')
    fcol = next((c for c in ('int_flag', 'flagged') if c in hdr), None)
    out = set()
    for l in lines[1:]:
        v = dict(zip(hdr, l.split('\t')))
        if fcol is None or v.get(fcol) in ('1', 'True', 'true'):
            out.add(int(v[pcol]))
    return out, fcol


def fast_tip_only_sites(path):
    """From a find_reverted_sites.py --output TSV: sites flagged for tip
    reversions but not internal ones, whose internal reversions are no more
    than expected allowing for the site's own forward rate (expected
    internal reversions times hot_forward).  {position: (internal
    reversions, expected times hot_forward)}; empty for other files."""
    need = ('position', 'internal_flagged', 'tip_flagged',
            'internal_reversions', 'expected_internal_reversions',
            'hot_forward')
    with open(path) as f:
        hdr = f.readline().rstrip('\n').split('\t')
        if not all(c in hdr for c in need):
            return {}
        out = {}
        for l in f:
            v = dict(zip(hdr, l.rstrip('\n').split('\t')))
            if v['tip_flagged'] != '1' or v['internal_flagged'] != '0':
                continue
            obs = int(v['internal_reversions'])
            hot = float(v['hot_forward']) if v['hot_forward'] else 1.0
            allowed = float(v['expected_internal_reversions']) * max(hot, 1.0)
            if obs and obs <= allowed:
                out[int(v['position'])] = (obs, allowed)
    return out


# ---------------------------------------------------------------------------
# The tree, flattened in preorder
# ---------------------------------------------------------------------------

class Flat:
    """Node i's subtree is the index range i .. end[i]-1.  muts and ids hold
    only nodes with a mutation at one of the chosen sites."""


def flatten(tree, sites, annotations=True):
    f = Flat()
    parent, leaf = array('i'), bytearray()
    muts, ids, ann = {}, {}, {}
    stack = [(tree.root, -1)]
    while stack:
        node, p = stack.pop()
        i = len(parent)
        parent.append(p)
        kids = node.children
        leaf.append(0 if kids else 1)
        ms = None
        for m in node.mutations:
            mm = MUT_RE.match(m)
            if not mm:
                continue
            pos = int(mm.group(2))
            if pos in sites and mm.group(1) != mm.group(3):
                if ms is None:
                    ms = []
                ms.append((pos, mm.group(1), mm.group(3)))
        if ms:
            muts[i] = ms
            ids[i] = node.id
        if annotations:
            a = [x for x in node.annotations if x]
            if a:
                ann[i] = a
        for c in reversed(kids):
            stack.append((c, i))
    n = len(parent)
    end = array('i', range(1, n + 1))
    leaves = array('i', list(leaf))
    for i in range(n - 1, 0, -1):
        p = parent[i]
        if end[i] > end[p]:
            end[p] = end[i]
        leaves[p] += leaves[i]
    f.n, f.parent, f.leaf, f.end, f.leaves = n, parent, leaf, end, leaves
    f.muts, f.ids, f.ann = muts, ids, ann
    return f


def event_children(flat):
    """For every mutation at the chosen sites, the next mutations at the same
    site below it.  Returns ({(node, pos): (a, b)},
    {(node, pos): [(child, a, b)]})."""
    events, below = {}, defaultdict(list)
    stacks = {}
    for i in sorted(flat.muts):
        for pos, a, b in flat.muts[i]:
            st = stacks.setdefault(pos, [])
            while st and st[-1][0] <= i:
                st.pop()
            if st:
                below[st[-1][1], pos].append((i, a, b))
            events[i, pos] = (a, b)
            st.append((flat.end[i], i))
    return events, below


def clade_of(flat, i):
    while i >= 0:
        if i in flat.ann:
            return flat.ann[i]
        i = flat.parent[i]
    return []


# ---------------------------------------------------------------------------
# Planning
# ---------------------------------------------------------------------------

def plan(flat, ref, opts, apply_set=None):
    """One row per reversion at the chosen sites, with an action and a
    reason, and the mask lines for the removals."""
    events, below = event_children(flat)
    keep_sites = opts['keep_sites']
    protect_nodes = opts['protect_nodes']
    clade_re = opts['protect_clades']
    if 'max_samples' not in opts:
        opts = dict(opts, max_samples=opts.get('max_sample_share', 1.0)
                    * flat.leaves[0])
    rows = []
    for (i, pos), (a, b) in sorted(events.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        r = ref[pos - 1]
        if b != r:
            continue
        kids = below.get((i, pos), [])
        remut = [c for c, ca, cb in kids if cb == a]
        other = [c for c, ca, cb in kids if cb != a]
        inherit = flat.leaves[i] - sum(flat.leaves[c] for c, _, _ in kids)
        nid = flat.ids[i]
        mut = f'{a}{pos}{b}'
        tip = bool(flat.leaf[i])
        own = flat.ann.get(i, [])
        row = {'i': i, 'node': nid, 'tip': tip, 'pos': pos, 'mutation': mut,
               'inherit': inherit, 'remut': remut, 'other': other,
               'clade': ','.join(clade_of(flat, i)), 'kids': kids}
        clean = (not tip and not remut
                 and inherit >= opts['clean_min_samples'])
        row['clean'] = clean
        if other:
            act, why = 'keep', 'another allele arises below it'
        elif apply_set is not None:
            if (nid, mut) in apply_set:
                act, why = 'remove', 'marked remove in --apply plan'
            else:
                act, why = 'keep', 'not marked remove in --apply plan'
        elif pos in keep_sites:
            act, why = 'keep', 'site in --keep_sites'
        elif not tip and pos in opts.get('spare_internal', ()):
            act, why = 'keep', ("site flagged for tips only, and fast enough "
                                "to explain its internal reversions")
        elif tip and opts['internal_only']:
            act, why = 'keep', 'tip (--internal_only)'
        elif nid in protect_nodes:
            act, why = 'keep', 'node in --protect_nodes'
        elif clade_re is not None and any(clade_re.search(x) for x in own):
            act, why = 'keep', 'clade matches --protect_clades'
        elif inherit > opts['max_samples']:
            act, why = 'keep', 'inherited by too many samples (--max_sample_share)'
        elif clean and opts['keep_clean']:
            act, why = 'keep', 'no re-mutation below (--keep_clean)'
        elif remut:
            act, why = 'remove', 're-mutated below'
        else:
            act, why = 'remove', 'site flagged'
        row['action'], row['reason'] = act, why
        rows.append(row)

    mask = []
    for row in rows:
        if row['action'] != 'remove':
            continue
        i, pos = row['i'], row['pos']
        excl = [flat.ids[c] for c, _, _ in row['kids']]
        mask.append((row['mutation'], row['node'], excl))
        for c in row['remut']:
            ca, cb = events[c, pos]
            cexcl = [flat.ids[g] for g, _, _ in below.get((c, pos), [])]
            mask.append((f'{ca}{pos}{cb}', flat.ids[c], cexcl))
    return rows, mask


def write_mask(mask, path):
    with open(path, 'w') as f:
        for mut, nid, excl in mask:
            f.write(f'{mut}\t{nid}' + (f'\t{";".join(excl)}' if excl else '')
                    + '\n')


def write_plan(rows, path):
    with open(path, 'w') as f:
        f.write('node\ttip\tposition\tmutation\tsamples_inheriting\t'
                'remutations\tother_alleles_below\tclade\taction\treason\n')
        for r in rows:
            f.write(f'{r["node"]}\t{int(r["tip"])}\t{r["pos"]}\t'
                    f'{r["mutation"]}\t{r["inherit"]}\t{len(r["remut"])}\t'
                    f'{len(r["other"])}\t{r["clade"]}\t{r["action"]}\t'
                    f'{r["reason"]}\n')


def read_plan(path):
    out = set()
    with open(path) as f:
        hdr = f.readline().rstrip('\n').split('\t')
        for k in ('node', 'mutation', 'action'):
            if k not in hdr:
                sys.exit(f'{path}: no {k} column; is this a --plan_output file?')
        for line in f:
            v = dict(zip(hdr, line.rstrip('\n').split('\t')))
            if v['action'].strip().lower() == 'remove':
                out.add((v['node'], v['mutation']))
    return out


def run_matutils(args, mask_path):
    exe = shutil.which(args.matutils) or (args.matutils if os.path.exists(args.matutils) else None)
    if exe is None:
        sys.exit(f'{args.matutils} not found; the plan and mask file are '
                 'written, apply them with matUtils mask -m yourself')
    cmd = [exe, 'mask', '-i', args.input_tree, '-o', args.output_tree,
           '-m', mask_path]
    if args.threads:
        cmd += ['-T', str(args.threads)]
    print('running: ' + ' '.join(cmd), file=sys.stderr)
    res = subprocess.run(cmd)
    if res.returncode:
        sys.exit(f'matUtils mask failed (exit {res.returncode})')


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------

def report(rows, mask, args, sites, fcol, apply_set, w=sys.stdout.write,
           spare=None):
    rem = [r for r in rows if r['action'] == 'remove']
    kept = [r for r in rows if r['action'] == 'keep']
    w('FALSE-REVERSION REMOVAL ' + ('PLAN (dry run: tree not changed)\n'
                                    if args.dry_run else '\n'))
    w(f'  tree: {args.input_tree}\n')
    w(f'  sites: {len(sites):,} from {args.sites}'
      + (f' (rows with {fcol} = 1)' if fcol else '') + '\n')
    if spare:
        w(f'  {len(spare)} sites are flagged for tip reversions only and mutate '
          'fast enough to\n  explain their internal reversions (no more than '
          'expected times\n  hot_forward); their internal reversions are kept, '
          'their tips removed:\n')
        w('    ' + ', '.join(f'{p} ({o} <= {a:.0f})'
                            for p, (o, a) in sorted(spare.items())) + '\n')
        w('  (--no_spare_fast removes them too.)\n')
    if apply_set is not None:
        w(f'  applying the remove rows of {args.apply} '
          f'({len(apply_set):,} rows)\n')
        found = {(r['node'], r['mutation']) for r in rows}
        missing = apply_set - found
        if missing:
            w(f'  WARNING: {len(missing):,} of them are not reversions at these '
              'sites in this tree (wrong tree file, or sites missing from '
              '--sites); they are skipped\n')
    w('\n')
    for kind, tipflag in (('internal', False), ('tip', True)):
        rs = [r for r in rows if r['tip'] == tipflag]
        rr = [r for r in rs if r['action'] == 'remove']
        w(f'  {kind} reversions at these sites: {len(rs):,}; remove '
          f'{len(rr):,}, keep {len(rs) - len(rr):,}\n')
        if not tipflag and rs:
            withr = sum(1 for r in rs if r['remut'])
            w(f'    {withr:,} of them ({100 * withr / len(rs):.0f}%) have a '
              're-mutation below\n')
    reasons = defaultdict(int)
    for r in kept:
        reasons[r['reason']] += 1
    if reasons:
        w('  kept because:\n')
        for k, v in sorted(reasons.items(), key=lambda kv: -kv[1]):
            w(f'    {v:>9,}  {k}\n')
    nremut = sum(len(r['remut']) for r in rem)
    nsamp = sum(r['inherit'] for r in rem)
    w(f'  re-mutations removed with them: {nremut:,}\n')
    w(f'  mutations removed in all: {len(mask):,}\n')
    w(f'  samples whose call at a site changes: {nsamp:,} sample-site pairs\n'
      '    (they inherited the reference allele through a removed reversion;\n'
      '    afterwards they inherit the allele above it, as if their call there\n'
      '    had been masked)\n\n')

    if not rows:
        w('  No reversions at these sites.\n')
        return

    per = defaultdict(lambda: defaultdict(int))
    for r in rows:
        d = per[r['pos']]
        d['int' if not r['tip'] else 'tip'] += 1
        if r['action'] == 'remove':
            d['int_rm' if not r['tip'] else 'tip_rm'] += 1
            d['remut'] += len(r['remut'])
            d['samples'] += r['inherit']
        if not r['tip'] and r['remut']:
            d['int_remut'] += 1
        if r['clean']:
            d['clean'] += 1
    order = sorted(per, key=lambda p: (-(per[p]['int_rm'] + per[p]['tip_rm']), p))
    w(f'PER SITE (top {min(args.top, len(order))} by reversions removed)\n')
    w('  pos       internal  removed  re-mutated   tips  removed  '
      're-mutations removed   samples  clean\n')
    for p in order[:args.top]:
        d = per[p]
        w(f'  {p:<9} {d["int"]:>8,}  {d["int_rm"]:>7,}  {d["int_remut"]:>10,}  '
          f'{d["tip"]:>5,}  {d["tip_rm"]:>7,}  {d["remut"]:>20,}  '
          f'{d["samples"]:>8,}  {d["clean"]:>5,}\n')
    w('  re-mutated: internal reversions with a re-mutation below.  samples:\n'
      '  sample-site pairs whose call changes.  clean: internal reversions with\n'
      f'  no re-mutation below and at least {args.clean_min_samples} samples, '
      'which look most like\n  real reversions.\n\n')

    big = sorted((r for r in rows if r['action'] == 'remove' and not r['tip']),
                 key=lambda r: (-r['inherit'], r['pos']))
    w(f'LARGEST REMOVALS (top {min(args.top, len(big))} by samples affected)\n')
    w('  node                 mutation   samples  re-mutations  clade\n')
    for r in big[:args.top]:
        w(f'  {r["node"]:<20} {r["mutation"]:<9} {r["inherit"]:>8,}  '
          f'{len(r["remut"]):>12,}  {r["clade"][:30]}\n')
    w('  Each of these rewrites the call of every sample listed.  A reversion\n'
      '  that several co-occurring mutations share, or one on a lineage\n'
      '  backbone, may be real; spare it in the plan if so.\n\n')

    clean = sorted((r for r in rows if r['clean']),
                   key=lambda r: (-r['inherit'], r['pos']))
    w(f'REVERSIONS THAT LOOK REAL ({len(clean):,}: internal, no re-mutation '
      f'below, >= {args.clean_min_samples} samples)\n')
    if not clean:
        w('  none\n\n')
    else:
        w('  node                 mutation   samples  clade                 '
          'action  reason\n')
        for r in clean[:args.top]:
            w(f'  {r["node"]:<20} {r["mutation"]:<9} {r["inherit"]:>8,}  '
              f'{r["clade"][:20]:<20}  {r["action"]:<6}  {r["reason"]}\n')
        sites_clean = defaultdict(int)
        for r in clean:
            sites_clean[r['pos']] += 1
        w('  sites with the most: ' + ', '.join(
            f'{p} ({c})' for p, c in sorted(sites_clean.items(),
                                            key=lambda kv: -kv[1])[:10]) + '\n')
        w('  A backfilled clade whose samples all came from one pipeline has no\n'
          '  re-mutations either, so this is a list to check, not a verdict.\n'
          '  Keep real ones with --keep_sites, --protect_nodes or --keep_clean,\n'
          '  or edit their action in the plan and use --apply.\n\n')

    w('WHAT NEXT\n')
    if args.dry_run:
        w('  - Read the plan (--plan_output); change action to keep on rows to\n'
          '    spare, then rerun with --apply PLAN --output_tree OUT.  Or apply\n'
          '    the mask file (or a subset of its lines) with\n'
          '    matUtils mask -i TREE -m MASKFILE -o OUT.\n')
    else:
        w(f'  - The edited tree is {args.output_tree}.\n')
    w('  - Samples drawn onto a false-reversion branch from sibling branches\n'
      '    stay there until the tree is optimized: run matOptimize on the\n'
      '    edited tree before using it.\n'
      '  - Rerun the reversion check on the result to see what is left.\n')


# ---------------------------------------------------------------------------

def self_test():
    import bte
    ref = 'GACGACGAAC'   # site 1 G, site 5 A, site 9 A
    nwk = ('(((s1:1,s2:1,(s3:1,s4:1)n3:1)n2:1,s5:1,(s7:1,s8:1)n4:1,'
           '(s9:1,s11:1)n5:1,s10:1,(s12:1,s13:1)n6:1)n1:1,s6:1);')
    t = bte.MATree(nwk_string=nwk)
    # bte names internal nodes itself; find them from their tips
    up = lambda s: t.get_node(s).parent.id
    name = {'n1': up('s5'), 'n2': up('s1'), 'n3': up('s3'), 'n4': up('s7'),
            'n5': up('s9'), 'n6': up('s12')}
    muts = {'n1': ['G1A', 'A5T', 'A9C'],
            'n2': ['A1G'],              # false reversion
            's2': ['G1A'],              # re-mutation on a tip
            'n3': ['G1A'],              # re-mutation on an internal node
            'n4': ['T5A'],              # reversion at a kept site
            'n5': ['C9A'],              # reversion with a third allele below
            's9': ['A9T'],
            's10': ['A1G'],             # tip reversion
            'n6': ['A1G']}              # reversion with no re-mutation
    t.apply_mutations({name.get(k, k): v for k, v in muts.items()})
    tmp = tempfile.mkdtemp()
    pb = os.path.join(tmp, 't.pb')
    t.save_pb(pb)
    t = bte.MATree(pb)
    sites = {1, 5, 9}
    fl = flatten(t, sites)
    opts = {'keep_sites': {5}, 'protect_nodes': set(), 'protect_clades': None,
            'internal_only': False, 'keep_clean': False,
            'clean_min_samples': 2, 'max_sample_share': 1.0}
    rows, mask = plan(fl, ref, opts)
    acts = sorted((r['mutation'], r['tip'], r['action'], r['reason'],
                   r['inherit'], len(r['remut'])) for r in rows)
    expect = sorted([
        ('A1G', False, 'remove', 're-mutated below', 1, 2),   # n2: s1 only
        ('A1G', True, 'remove', 'site flagged', 1, 0),        # s10
        ('A1G', False, 'remove', 'site flagged', 2, 0),       # n6
        ('T5A', False, 'keep', 'site in --keep_sites', 2, 0),
        ('C9A', False, 'keep', 'another allele arises below it', 1, 0)])
    assert acts == expect, acts
    assert [r for r in rows if r['inherit'] == 2 and r['pos'] == 1][0]['clean']
    assert len(mask) == 5, mask       # 3 reversions + 2 re-mutations
    # each mask line names exactly one node; n2's line excludes its children
    n2 = [m for m in mask if m[0] == 'A1G' and m[2]]
    assert len(n2) == 1 and len(n2[0][2]) == 2, mask
    # --apply: only the selected row
    nid6 = [r for r in rows if r['clean']][0]['node']
    rows2, mask2 = plan(fl, ref, opts, apply_set={(nid6, 'A1G')})
    assert [r['action'] for r in rows2].count('remove') == 1
    assert mask2 == [('A1G', nid6, [])], mask2
    # a site flagged for tips only, fast enough: internal kept, tips removed
    rows5, mask5 = plan(fl, ref, dict(opts, spare_internal={1}))
    r5 = sorted((r['tip'], r['action']) for r in rows5 if r['pos'] == 1)
    assert r5 == [(False, 'keep'), (False, 'keep'), (True, 'remove')], r5
    assert mask5 == [('A1G', [r for r in rows5 if r['tip'] and r['pos'] == 1][0]
                      ['node'], [])], mask5
    # protect_clades and keep_clean
    opts3 = dict(opts, keep_clean=True)
    rows3, _ = plan(fl, ref, opts3)
    assert any(r['reason'] == 'no re-mutation below (--keep_clean)' for r in rows3)
    # a tiny share keeps everything with more than one sample
    rows4, _ = plan(fl, ref, dict(opts, max_sample_share=0.1))
    assert sum(r['reason'].startswith('inherited by too many') for r in rows4) == 1, \
        [(r['mutation'], r['inherit'], r['reason']) for r in rows4]
    # end to end with matUtils, if present
    if shutil.which('matUtils'):
        mp = os.path.join(tmp, 'mask.tsv')
        out = os.path.join(tmp, 'out.pb')
        write_mask(mask, mp)
        subprocess.run(['matUtils', 'mask', '-i', pb, '-o', out, '-m', mp],
                       check=True, capture_output=True)
        t2 = bte.MATree(out)
        at = defaultdict(list)
        for nd in t2.depth_first_expansion():
            for m in nd.mutations:
                at[int(m[1:-1])].append(m)
        assert sorted(at[1]) == ['G1A'], at[1]
        assert sorted(at[5]) == ['A5T', 'T5A'], at[5]
        assert sorted(at[9]) == ['A9C', 'A9T', 'C9A'], at[9]
        print('self-test passed (including matUtils mask)')
    else:
        print('self-test passed (matUtils not found: mask not applied)')
    shutil.rmtree(tmp)


def main():
    args = parse_args()
    if args.self_test:
        self_test()
        return
    ref = read_reference(args.reference, args.chrom)
    sites, fcol = read_sites(args.sites)
    spare = {} if args.no_spare_fast else fast_tip_only_sites(args.sites)
    bad = [p for p in sites if p < 1 or p > len(ref)]
    if bad:
        sys.exit(f'{len(bad)} sites are outside the reference, e.g. {bad[0]}')
    keep = {int(x) for x in args.keep_sites.replace(' ', '').split(',') if x}
    protect = set()
    if args.protect_nodes:
        with open(args.protect_nodes) as f:
            protect = {l.split()[0] for l in f if l.strip() and not l.startswith('#')}
    opts = {'keep_sites': keep, 'protect_nodes': protect,
            'spare_internal': set(spare),
            'protect_clades': re.compile(args.protect_clades) if args.protect_clades else None,
            'internal_only': args.internal_only, 'keep_clean': args.keep_clean,
            'clean_min_samples': args.clean_min_samples,
            'max_sample_share': args.max_sample_share}
    apply_set = read_plan(args.apply) if args.apply else None

    import bte
    print('loading the tree ...', file=sys.stderr)
    tree = bte.MATree(args.input_tree)
    print('flattening ...', file=sys.stderr)
    fl = flatten(tree, sites)
    del tree
    rows, mask = plan(fl, ref, opts, apply_set)

    if args.plan_output:
        write_plan(rows, args.plan_output)
    mask_path = args.mask_output
    tmpdir = None
    if mask_path is None and not args.dry_run:
        tmpdir = tempfile.mkdtemp()
        mask_path = os.path.join(tmpdir, 'mask.tsv')
    if mask_path:
        write_mask(mask, mask_path)
    report(rows, mask, args, sites, fcol, apply_set, spare=spare)
    sys.stdout.flush()
    if not args.dry_run:
        if mask:
            run_matutils(args, mask_path)
        else:
            print('nothing to remove; the tree is copied unchanged',
                  file=sys.stderr)
            shutil.copyfile(args.input_tree, args.output_tree)
    if tmpdir:
        shutil.rmtree(tmpdir)


if __name__ == '__main__':
    main()
