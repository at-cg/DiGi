# Graph construction

## System requirements

- Linux x86-64, glibc 2.25 or newer
- GCC 8 or newer
- Python 3.8 or newer, with the `venv` module (`make graph PYTHON=/path/to/python3`)

## Usage

From the DiGi root:

```bash
make graph
bash construct_graph/scripts/liftover.sh <ref.fa> <fasta_dir> <spacing_bp> <outdir>
```

- `<ref.fa>`: linear reference
- `<fasta_dir>`: folder of reference assemblies, one `<hap>.fa` per haplotype
- `<spacing_bp>`: junction spacing on the linear reference, in bp (e.g. `10000`)
- `<outdir>`: output folder, whose contents are listed as follows:
  - **`graph.gfa`: the graph in [GFA format](https://github.com/GFA-spec/GFA-spec), with node sequences; pass this file to `scripts/infer_haplotypes.sh -gfa`**
  - `intermediates/`: files and logs generated during the graph construction process
 <!--   - `bed/<hap>/<hap>_junctions.bed`: lifted junctions, with the position on `<hap>` in column 7
    - `junctions_ref.bed`: junctions on the linear reference
    - `lift_fails.txt`: one line per failed lift (junction name, haplotype)
    - `order_drops.txt`: junctions dropped by the order check, one per line
    - `liftover/<hap>/`: nf-LO files, raw CrossMap output and log -->

The make command installs the following dependencies: [nf-LO](https://github.com/evotools/nf-LO) 1.8.8, Nextflow 26.10.7, Java 17, minimap2 2.28, `maf-convert` from LAST, the UCSC Kent tools (v479) and CrossMap 0.7.4.

**Note:** Only the first sequence of each FASTA file is used.

<!-- If `make graph` fails to verify a certificate, install a newer certificate list with pip and pass it as `CA_BUNDLE`:

```bash
pip install --upgrade certifi
make graph CA_BUNDLE=$(python3 -m certifi)
``` -->

## Try it on small data

Build a graph of 18 haplotypes (about ten minutes):

```bash
# From the DiGi root
make graph
wget https://zenodo.org/records/24690644/files/panel_18_haps.tar.xz
tar -xJf panel_18_haps.tar.xz
bash construct_graph/scripts/liftover.sh panel_18_haps/GRCh38_MHC.chr6.fasta panel_18_haps/asms 10000 my_graph
```

The graph is written to `my_graph/graph.gfa`.
