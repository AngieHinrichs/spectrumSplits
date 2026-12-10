#!/usr/bin/env python3
"""Expand internal node IDs in a TSV file into the tips (samples) below them.

The first column of the input TSV holds node IDs from an UShER tree; the
remaining columns are arbitrary and are carried along unchanged.  The first
line is a header and is copied to the output as is.  For each data row:
  - if the node ID is a tip, the row is written unchanged;
  - if the node ID is an internal node, one row is written per descendant
    tip, with the tip ID in place of the node ID and the other columns
    unchanged.  With --keep_internal, the internal node's own row is also
    written, just before its tip rows.
With --join_delimiter, output rows that share an ID (for example a tip that
falls under two listed nodes) are merged into one row: each extra column holds
that column's values from all of those rows, in input order, joined by the
delimiter.  Every value is kept, including repeats and empty values, so the
Nth item in one column goes with the Nth item in every other column.
A node ID that is not in the tree is an error.

Example:
  python3 misc/expand_node_metadata.py --input_tree tree.pb.gz \\
      --input_tsv nodes.tsv -o tips.tsv
"""

import argparse
import sys


def parse_args():
    parser = argparse.ArgumentParser(
        description="Replace internal node IDs in the first column of a TSV "
                    "file with one row per descendant tip; tip rows pass "
                    "through unchanged.  The first line is copied as a header.")
    parser.add_argument("--input_tree", "-t", required=True,
                        help="UShER tree (protobuf, optionally gzipped)")
    parser.add_argument("--input_tsv", "-i", required=True,
                        help="TSV file whose first column holds node IDs "
                             "(tips or internal nodes); first line is a header")
    parser.add_argument("--keep_internal", "-k", action="store_true",
                        help="Also write the original row for each internal "
                             "node, just before its descendant tip rows")
    parser.add_argument("--join_delimiter", "-j", default=None,
                        help="Merge output rows with the same ID into one row, "
                             "joining each column's values with this delimiter "
                             "(default: write duplicate rows separately)")
    parser.add_argument("--output", "-o", default=None,
                        help="Output TSV file (default: stdout)")
    return parser.parse_args()


def main():
    args = parse_args()
    try:
        import bte
    except ImportError:
        sys.exit("error: could not import bte; run this in an environment "
                 "that has BTE installed.")

    tree = bte.MATree(args.input_tree)
    with open(args.input_tsv) as f:
        header = f.readline()
        rows = expand_rows(tree, f, args)
        out = open(args.output, "w") if args.output else sys.stdout
        out.write(header)
        if args.join_delimiter is None:
            for row_id, rest in rows:
                out.write(row_id + rest + "\n")
        else:
            write_merged(rows, args.join_delimiter, out)
    if out is not sys.stdout:
        out.close()


def expand_rows(tree, f, args):
    """Yield (output ID, rest of line starting with its tab) for each output
    row: tip rows as they are, internal node rows expanded to their tips (and
    kept themselves if --keep_internal)."""
    for line_num, line in enumerate(f, start=2):
        line = line.rstrip("\r\n")
        if not line:
            continue
        node_id, sep, rest = line.partition("\t")
        rest = sep + rest
        try:
            node = tree.get_node(node_id)
        except ValueError:
            sys.exit(f"error: {args.input_tsv} line {line_num}: node ID "
                     f"'{node_id}' is not in the tree {args.input_tree}")
        if node.is_leaf() or args.keep_internal:
            yield node_id, rest
        if not node.is_leaf():
            for tip_id in tree.get_leaves_ids(node_id):
                yield tip_id, rest


def write_merged(rows, delimiter, out):
    """Merge rows that share an ID, joining each column's values with
    delimiter; IDs are written in order of first appearance."""
    merged = {}
    for row_id, rest in rows:
        merged.setdefault(row_id, []).append(rest[1:].split("\t") if rest else [])
    for row_id, value_lists in merged.items():
        if len(value_lists) == 1:
            columns = value_lists[0]
        else:
            n_cols = max(len(values) for values in value_lists)
            columns = [delimiter.join(values[i] if i < len(values) else ""
                                      for values in value_lists)
                       for i in range(n_cols)]
        out.write("\t".join([row_id] + columns) + "\n")


if __name__ == "__main__":
    main()
