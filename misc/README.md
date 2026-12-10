# Miscellaneous scripts

All of these except `expand_node_metadata.py` need `pandas`;
`annotate_nodes.py`, `process_bootstraps.py` and `expand_node_metadata.py`
need `bte`, and `PCA.py` needs `scikit-learn`, `numpy` and `matplotlib`.

## PCA
```
usage: PCA.py [-h] -i INPUT -o OUTPUT [-r RESULTS]
PCA.py: error: the following arguments are required: -i/--input, -o/--output
```
## Post-process bootstraps
```
usage: process_bootstraps.py [-h] [--bootstrap_directory BOOTSTRAP_DIRECTORY] [--spectrum_file SPECTRUM_FILE] [--input_tree INPUT_TREE]

Process bootstrap spectra output files.

options:
  -h, --help            show this help message and exit
  --bootstrap_directory BOOTSTRAP_DIRECTORY
                        Directory containing the bootstrap spectra output files.
  --spectrum_file SPECTRUM_FILE
                        Spectrum file computed from the tree.
  --input_tree INPUT_TREE
                        Input tree file (protobuf format)
```
## Annotate nodes
```
usage: annotate_nodes.py [-h] [--spectrum_file SPECTRUM_FILE] [--input_tree INPUT_TREE] [--annotate_nodes_output_file ANNOTATE_NODES_OUTPUT_FILE] [--metadata_output METADATA_OUTPUT] [--fold]

Annotate nodes with spectrum splits.

options:
  -h, --help            show this help message and exit
  --spectrum_file SPECTRUM_FILE
                        Spectrum file computed from the tree.
  --input_tree INPUT_TREE
                        Input tree file (protobuf format)
  --annotate_nodes_output_file ANNOTATE_NODES_OUTPUT_FILE
                        File to save annotated node data.
  --metadata_output METADATA_OUTPUT
                        File to save post-processed metadata.
  --fold                Also write the six strand-folded classes (CT|GA and so on) produced by spectrumSplits.py --fold, after the twelve unfolded columns. If the spectrum file has no folded columns, each is computed as the sum of its pair.
```

## Make Taxonium config
```
usage: make_taxonium_config.py [-h] metadata_file output_file

Process metadata file and generate JSON config.

positional arguments:
  metadata_file  Path to the input metadata file
  output_file    Path to save the output JSON config

options:
  -h, --help     show this help message and exit
```
Writes a `colorRamps` block for Taxonium, one ramp per spectrum column of
`annotate_nodes.py --metadata_output`, each scaled to that column's own
range across the tree.

## Expand node metadata
```
usage: expand_node_metadata.py [-h] --input_tree INPUT_TREE --input_tsv INPUT_TSV [--keep_internal] [--join_delimiter JOIN_DELIMITER] [--output OUTPUT]

Replace internal node IDs in the first column of a TSV file with one row per descendant tip; tip rows pass through unchanged. The first line is copied as a header.

options:
  -h, --help            show this help message and exit
  --input_tree, -t INPUT_TREE
                        UShER tree (protobuf, optionally gzipped)
  --input_tsv, -i INPUT_TSV
                        TSV file whose first column holds node IDs (tips or internal nodes); first line is a header
  --keep_internal, -k   Also write the original row for each internal node, just before its descendant tip rows
  --join_delimiter, -j JOIN_DELIMITER
                        Merge output rows with the same ID into one row, joining each column's values with this delimiter (default: write duplicate rows separately)
  --output, -o OUTPUT   Output TSV file (default: stdout)
```
Carries per-node values (for example a split's spectrum or label) down to
the samples below each node.  The extra columns are copied unchanged.  A
node ID that is not in the tree is an error.  With `--join_delimiter`, a
sample that falls under more than one listed node gets one row whose columns
hold all of its values in input order, repeats and empty values included, so
the Nth item lines up across columns.
