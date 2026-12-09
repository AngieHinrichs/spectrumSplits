# Miscellaneous scripts

All of these need `pandas`; `annotate_nodes.py` and
`process_bootstraps.py` also need `bte`, and `PCA.py` needs
`scikit-learn`, `numpy` and `matplotlib`.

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
