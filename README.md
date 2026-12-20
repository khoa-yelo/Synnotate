# Synnotate

**[Read the paper](https://psb.stanford.edu/psb-online/proceedings/psb27/hoang_k.pdf)**

Genomic-context annotation of the prokaryotic and viral dark proteome.

`synnotate` predicts the function of uncharacterized proteins from the genes around them, rather
than from sequence or structural homology. A gene's neighbourhood is encoded as standardized
functional-annotation tokens, and a Transformer infers the central gene's function from its
neighbours. Each call carries a calibrated confidence, an exact per-neighbour attribution, and a
synteny score computed against retrieved reference neighbourhoods. Models, vocabulary, and the
retrieval index are distributed separately and installed with `synnotate setup`.

![Synnotate overview](https://raw.githubusercontent.com/khoa-yelo/Synnotate/main/docs/synnotate_overview.png)

> **(A) Training** — a masked-token Transformer predicts the central gene of a 21-gene window from
> its neighbours' standardized annotations plus strand, intergenic distance, and relative position.
> **(B) Inference** — for a hypothetical protein it returns a prediction with a calibrated
> confidence, per-neighbour attribution, and the *k* nearest reference neighbourhoods from a vector
> database.
> **(C) Post-hoc alignment** — a synteny score (target alignment × flank identity) corroborates each
> call.

## Install

Synnotate requires **Python 3.10–3.12**.

From PyPI:

```bash
pip install synnotate
```

From conda. Synnotate depends on PyTorch and FAISS; installing those as prebuilt conda binaries
avoids compiler-toolchain issues, so this is the recommended route on clusters and anywhere `pip`
tries to build numpy or torch from source:

```bash
conda env create -f environment.yml      # or: mamba env create -f environment.yml
conda activate synnotate
pip install --no-deps synnotate          # dependencies come from conda above
```

Into an existing conda environment:

```bash
conda install -c conda-forge -c bioconda python=3.11 numpy pandas pyarrow pytorch faiss-cpu \
    biopython pyrodigal pyrodigal-gv
pip install --no-deps synnotate
```

From source:

```bash
git clone https://github.com/khoa-yelo/Synnotate.git
cd Synnotate
pip install -e .[dev]
```

### Model bundle

The models, vocabulary, and retrieval index are downloaded once into a directory of your choice:

```bash
synnotate setup --type prokaryote --dir ./synnotate_db
```

Pass that directory as `--bundle ./synnotate_db` on every `annotate` run. Bundles installed without
`--dir` go to `$SYNNOTATE_HOME/bundle/<organism>` (default `~/.synnotate`) and are found without
`--bundle`. `synnotate setup --check` verifies an installed bundle against its per-file
manifest.

| Bundle | Download | On disk | Download time at ~2 MB/s |
| --- | ---: | ---: | ---: |
| `prokaryote` | 25.4 GB | 27 GB (plus ~25 GB free during setup) | ~3.7 h |
| `phage` | 0.5 GB | 0.6 GB | ~3 min |

The prokaryote bundle is large because it contains the full retrieval index used by `--interpret`.
Start `synnotate setup` early, on a machine that will stay up; it is idempotent and skips a bundle
that is already installed.

## Quick start

The repository includes a small example: a bacterial division/cell-wall (*dcw*) gene cluster of 13
CDS in which one gene, *ftsL*, has been blanked to `product=hypothetical protein`. Synnotate
recovers it from the neighbourhood alone.

```bash
synnotate annotate examples/demo.fna --type prokaryote --bundle ./synnotate_db \
    --gff examples/demo.gff --interpret --out demo
```

```
gene_id  annotation  prediction                  confidence  confidence_raw  synteny_support  trusted
dcw_03   UNKNOWN     cell division protein FtsL  0.77        0.91            0.65             0.95
```

Only the blanked gene is shown here; `demo.synnotate.tsv` has one row per gene. The remaining 12
genes carry real product strings, which Synnotate matches onto its vocabulary to build the context.

`examples/phage/` holds the same demonstration on a **real** phage genome (*Escherichia* phage Nova,
GenBank QB392030.1, deposited after the model's training corpus) with its endolysin blanked;
Synnotate recovers it at confidence 0.96 / trusted 0.99 from the two flanking holins. See
[examples/phage/README.md](examples/phage/README.md), which also reports how the model does on the
other 38 genes of that genome.

## Usage

```bash
# annotated genome (GFF with product= names, e.g. from NCBI, Prokka, or Bakta)
synnotate annotate genome.fna --type prokaryote --bundle ./synnotate_db \
    --gff annotations.gff --interpret --out result

# genome sequence only (genes are called and named with eggNOG-mapper)
synnotate annotate genome.fna --type prokaryote --bundle ./synnotate_db \
    --backend eggnog --out result

# phage genome (genes are called and named with Pharokka)
synnotate annotate phage.fna --type phage --bundle ./synnotate_db --interpret --out result
```

### Neighbour annotation

Synnotate reads the functions of a gene's neighbours, so the neighbours must be named before the
model can run. Four sources are supported:

| Input | Source of neighbour names | External tool |
| --- | --- | --- |
| GFF with `product=` names | string-matched onto the vocabulary (`--backend gff`) | none |
| `gene_id<TAB>function` table (`--annotations`) | your own names | none |
| Prokaryote genome sequence (`--backend eggnog`) | [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper) | eggnog-mapper + DB |
| Phage genome sequence (`--type phage`) | [Pharokka](https://github.com/gbouras13/pharokka) (PHROG families) | pharokka + DB |

`--backend auto` (the default for prokaryotes) uses the GFF products when the supplied GFF is
already annotated, and eggNOG-mapper otherwise. Phage mode uses Pharokka's own gene calls, so
`--gff` is ignored unless `--annotations` is also given.

### Checking how well your annotations map

Synnotate reads neighbours through a *standardized* vocabulary, so a product string only counts as
context if it matches a vocabulary label. Different annotation pipelines word the same function
differently, and an unmatched name is silently treated as `OTHER` (named, off-vocabulary) or
`UNKNOWN` (dark). `synnotate map-annotations` measures that before you annotate:

```bash
synnotate map-annotations annotations.gff --type prokaryote --bundle ./synnotate_db --out mapchk
```

It reports what fraction of genes the model will actually see, and writes `mapchk.mapping.tsv`
(feed back with `--annotations`) plus `mapchk.unmapped.tsv` (unmatched strings with ranked
suggestions to curate). The effect is large: on one phage genome, Pharokka's own wording mapped
38/66 genes (57.6%), while the same genome's GenBank wording mapped 24/66 (36.4%) — the rest being
synonyms such as `major capsid protein` for the vocabulary's `major head protein`.

Only the strict tiers (`exact`, `canonical`, `identifier`) are applied automatically, because they
are the rule the model was trained under; `gene_symbol` and `fuzzy` are reported as suggestions and
applied only with `--accept`. See [docs/mapping.md](docs/mapping.md) for the tiers and the
recommended measure → curate → re-run workflow.

Install eggNOG-mapper once, if you need the sequence-only prokaryote path:

```bash
mamba install -c bioconda eggnog-mapper
download_eggnog_data.py
```

Install Pharokka once, if you annotate phages (see the
[Pharokka docs](https://github.com/gbouras13/pharokka) for database options):

```bash
mamba install -c bioconda pharokka "mmseqs2=17.b804f"
pharokka install -o pharokka_db      # Pharokka < 1.10: install_databases.py -o pharokka_db
```

The MMseqs2 pin matters: Pharokka 1.10.1 recognizes MMseqs2 major versions 13–18 only, and bioconda
currently resolves to v20, which makes every Pharokka run abort with an `UnboundLocalError` on
`mmseqs_major_version`.

## Output

Each `annotate` run writes `<out>.synnotate.tsv`, one row per gene. `--gff-out FILE` additionally
writes an annotated GFF3 carrying the prediction, confidence, and trust tier as attributes.

| column | meaning |
| --- | --- |
| `gene_id`, `contig`, `start`, `end`, `strand` | gene coordinates, from the GFF or the gene-caller |
| `annotation` | the gene's input annotation (`UNKNOWN` when dark) |
| `prediction` | predicted function |
| `confidence` | calibrated expected accuracy (isotonic regression): 0.95 means ~95% of such calls are correct |
| `confidence_raw` | uncalibrated softmax score, for reference |
| `category` | broad functional category of the prediction |
| `top5` | the five highest-scoring functions, `;`-separated |

With `--interpret`, each row also carries the supporting evidence:

| column | meaning |
| --- | --- |
| `synteny_support` | `mean_flank_ident × target_slot_conserved`, from 0 to 1 — how strongly the *k* retrieved reference neighbourhoods back the call |
| `mean_flank_ident` | mean fraction of matching flank families across the *k* retrieved loci |
| `target_slot_conserved` | fraction of retrieved loci whose centre slot the query centre aligns to |
| `trusted` | strictest expected-accuracy tier the call clears from calibrated confidence × synteny: `0.99`, `0.95`, or blank — the trusted-region gate used in the paper |
| `driving_neighbours` | the neighbours that drove the prediction, as `offset:family(contribution)`; the additive attention head makes this decomposition exact |

For the example above, the three driving neighbours are `-1` RsmH, `+1` FtsI, and `-2` MraZ — the
conserved *dcw* context that identifies the blanked gene.

## Options

| Option | What it does |
| --- | --- |
| `--type {prokaryote,phage}` | organism type (required) |
| `--bundle DIR` | bundle directory (default `~/.synnotate/bundle/<organism>`) |
| `--gff FILE` | take gene coordinates and `product=` names from this GFF |
| `--annotations FILE` | supply neighbour names as a `gene_id<TAB>function` table |
| `--backend {auto,eggnog,gff}` | prokaryote neighbour-annotation source (default `auto`) |
| `--interpret` | add synteny support and the per-neighbour breakdown |
| `--k N` | reference neighbourhoods retrieved per gene (default 5) |
| `--out NAME` | output prefix (default `synnotate_out`) |
| `--gff-out FILE` | also write an annotated GFF |
| `--threads N` | threads for the external annotation backend (default 16) |
| `--device {auto,cpu,cuda}` | inference device (default `auto`) |
| `--pharokka-db DIR` | Pharokka database directory (phage); also `$PHAROKKA_DB` |
| `--eggnog-db DIR` | eggNOG-mapper data directory; also `$EGGNOG_DATA_DIR` |
| `--accept {strict,gene_symbol,fuzzy}` | also apply the relaxed matching tiers (default `strict`) |

`synnotate map-annotations <input> --type ... [--out PREFIX] [--accept ...] [--top-k N]` reports and
exports the annotation-to-vocabulary mapping; see [docs/mapping.md](docs/mapping.md).

## Hardware

Inference is light; `--interpret` is not, because it loads the full retrieval index. Measured on the
13-gene example with the prokaryote bundle (4 CPU threads, no GPU):

| Run | Wall time | Peak RSS |
| --- | ---: | ---: |
| `annotate` | 1.4 s | 0.35 GB |
| `annotate --interpret` | 33 s – 15 min (index load, disk-dependent) | 29 GB |

Loading the index dominates the `--interpret` run and is paid once per invocation, so annotate a
whole genome in one call rather than gene by gene. On a machine with less than 32 GB of RAM, omit
`--interpret`. The phage bundle needs under 2 GB either way. CUDA is used automatically when
available (`--device`).

## Citation & license

If you use Synnotate, please cite the paper (Pacific Symposium on Biocomputing, 2027), linked at the
top of this page. Released under the MIT license — see [LICENSE](LICENSE).
