# Automated qc tools
These scripts provide automated QC for reducing the impacts of potentially spurious mutations and samples. 

## prune_mutation_sample_ratio.py usage:
```usage: prune_mutation_sample_ratio.py [-h] [--input_tree INPUT_TREE] [--output_tree OUTPUT_TREE] [--threshold THRESHOLD]

Process a phylogenetic tree for changepoint detection in mutation/descendant ratios.

options:
  -h, --help            show this help message and exit
  --input_tree INPUT_TREE
                        Input tree file (protobuf format)
  --output_tree OUTPUT_TREE
                        Output tree file (protobuf format)
  --threshold THRESHOLD
                        Mutation:Leaf Ratio to prune
```

## mask_site_splits.py usage:
```usage: mask_site_splits.py [-h] [--input_tree INPUT_TREE] [--output_tree OUTPUT_TREE] [--min_total MIN_TOTAL] [--min_count MIN_COUNT] [--nthreads NTHREADS] [--mask_chi MASK_CHI]

Process a phylogenetic tree to mask highly imbalanced mutations.

options:
  -h, --help            show this help message and exit
  --input_tree INPUT_TREE
                        Input tree file (protobuf format)
  --output_tree OUTPUT_TREE
                        Output tree file (protobuf format)
  --min_total MIN_TOTAL
                        Minimum mutation count to accept a split
  --min_count MIN_COUNT
                        Minimum mutation count to accept a split
  --nthreads NTHREADS   Number of concurrent threads for processing
  --mask_chi MASK_CHI   Minimum chi2 value for masking mutation below a node (defaults to off)
```

## find_reverted_sites.py usage:
Finds the signature of reference backfilling (no-calls written as the
reference base instead of N): more reversions to the reference than the
tree's own mutation rates predict.  A site can revert only where the tree
carries another allele, so each site's reversions are compared with its
opportunity to revert (the length of the branches whose parent carries a
non-reference allele there) times the tree's forward rate for that change.
Internal branches and tips are judged separately, so false reversions shared
by a clade can't hide themselves; re-mutations (forward mutations straight
back below a reversion, the mark of a false one) are counted per site.
Prints a report with an overall verdict, how concentrated the excess is
across sites and samples, the top sites and samples with a verdict for each,
and what to do.  Needs `bte` and `scipy`.  `--reference` must be the
sequence the sample calls were made against, not the root of a rerooted
tree; where the root differs from it, opportunity starts from the root's
allele, and the report warns if it differs at most sites.

```
find_reverted_sites.py --input_tree tree.pb.gz --reference ref.fa \
    --output reverted_sites.tsv --sample_output reverted_samples.tsv \
    --pairs_output reverted_pairs.tsv > reverted_report.txt
```

`--output` ranks every site with a reversion by excess reversions, with
observed and expected internal and tip reversions, a flag for each, a
`flagged` column (either), a verdict (BACKFILL-LIKE, or "excess, fast site"
when the site's own forward rate explains much of it), and its
re-mutations.  Its flagged rows are the `--sites` input of
remove_false_reversions.py.  `--sample_output` compares each sample's tip
reversions with the share expected from the alleles its parent carries;
`--pairs_output` lists the sample, position and mutation of every tip
reversion at a flagged site.  Options: `--top` (rows in the report, default
20), `--alpha` (Bonferroni family-wise level, default 0.01),
`--min_reversions` (default 3), `--min_fold` (default 5),
`--homopolymer_window` (default 15), `--chrom` (for a multi-sequence FASTA).

## remove_false_reversions.py usage:
Removes false reversions to the reference (reference backfill shared by a
clade, or on single tips) at given sites, together with the re-mutations
below them: forward mutations straight back to the allele the reversion
removed, which is where samples that really carry that allele were placed
below a false reversion.  The samples below a removed reversion inherit the
allele above it again, as if their call at the site had been masked.  The
edits are made with `matUtils mask -m`, which keeps each mutation's
reference base and chromosome and collapses emptied branches.  Needs `bte`
and `matUtils`.

```
# see what it would do
remove_false_reversions.py --input_tree tree.pb.gz --reference ref.fa \
    --sites sites.tsv --keep_sites 23040,670 --protect_clades '^X' \
    --dry_run --plan_output plan.tsv --mask_output mask.tsv > plan_report.txt
# apply all of it
remove_false_reversions.py ... --output_tree edited.pb.gz
# or apply only the plan rows still marked remove after editing plan.tsv
remove_false_reversions.py --input_tree tree.pb.gz --reference ref.fa \
    --sites sites.tsv --apply plan.tsv --output_tree edited.pb.gz
```

`--sites` is a TSV with a `position` (or `pos`) column, using only rows whose
`int_flag` or `flagged` column is 1 (find_reverted_sites.py `--output`
works as is), or a file of one position per line.
A reversion is kept if its site is in `--keep_sites`, its node is in
`--protect_nodes` (a file of node ids), its node's clade annotation matches
`--protect_clades` (e.g. `^X` keeps the reversions on recombinant Pango
lineage roots, which record alleles not inherited from where the recombinant
was placed), a different allele arises below it, with `--internal_only` if
it is on a tip, or with `--keep_clean` if nothing below it re-mutates and at
least `--clean_min_samples` (default 20) samples inherit it.  With a
find_reverted_sites.py `--output` as `--sites`, the internal reversions at a
site flagged for tip reversions only are also kept when the site's own
forward rate explains them (no more than expected times `hot_forward`): a
site that gains its other allele often can lose it often.  Its tip
reversions are still removed; `--no_spare_fast` removes the internal ones
too.  The report
lists those clean reversions either way, as the ones that look most like
real reversions.

The plan is one row per reversion with its evidence (samples inheriting it,
re-mutations and other alleles below, clade) and action; the mask file can
also be filtered and applied directly with `matUtils mask -i tree -m mask -o
out`.  Node ids are only valid for the exact `--input_tree` file.  Removal
does not move samples that were drawn onto a false-reversion branch from its
siblings; run matOptimize on the edited tree.  `--self_test` runs a small
built-in test (end to end if `matUtils` is on the PATH).
