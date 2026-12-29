# Synnotate

**[Read the paper](https://psb.stanford.edu/psb-online/proceedings/psb27/hoang_k.pdf)**

Genomic-context annotation of the prokaryotic and viral dark proteome.

`synnotate` predicts the function of uncharacterized proteins from the genes around them, rather
than from sequence or structural homology. A gene's neighbourhood is encoded as standardized
functional-annotation tokens, and a Transformer infers the central gene's function from its
neighbours. Each call carries a calibrated confidence, a per-neighbour attribution, and a synteny
score computed against retrieved reference neighbourhoods. Models, vocabulary, and the retrieval
index are distributed separately and installed with `synnotate setup`.

![Synnotate overview](https://raw.githubusercontent.com/khoa-yelo/Synnotate/main/docs/synnotate_overview.png)

## Install

Synnotate requires **Python 3.10–3.12**.

From PyPI:

```bash
pip install synnotate
```

From conda. Synnotate depends on PyTorch and FAISS; installing those as prebuilt conda binaries
avoids compiler-toolchain issues, so this is the recommended route on clusters:

```bash
conda env create -f environment.yml      # or: mamba env create -f environment.yml
conda activate synnotate
pip install --no-deps synnotate          # dependencies come from conda above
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
`--bundle`. `synnotate setup --check` verifies an installed bundle against its per-file manifest.

The `phage` bundle is 0.5 GB. The `prokaryote` bundle is **25 GB** (27 GB on disk, plus similar free
space during setup) because it carries the full retrieval index used by `--interpret`, and can take
several hours to download. Start it early, on a machine that will stay up; setup is idempotent and
skips a bundle that is already installed.

## Quick start

`examples/` holds a complete bacterial genome: the *Porticoccus* sp. Uisw_050_02 chromosome (RefSeq
GCF_047729555.1, 1,438,344 bp) with RefSeq's own annotation, gzipped exactly as NCBI serves it. It
has 1,363 CDS, of which **208 have no usable product name** — the dark genes Synnotate is for.

```bash
synnotate annotate examples/demo.fna.gz --type prokaryote --bundle ./synnotate_db \
    --gff examples/demo.gff.gz --backend gff --out demo
```

That annotates the whole genome in **4 seconds and 1.4 GB of RAM**. The most confident of the 208
dark genes is `cds-WP_415390934.1`, which RefSeq names only as a *glutathione S-transferase
N-terminal domain-containing protein* — a fold rather than a function:

```
gene_id             annotation  prediction                        confidence  confidence_raw
cds-WP_415390934.1  UNKNOWN     stringent starvation protein SspA  0.9992      1.00
```

Adding `--interpret` corroborates the call with synteny and says which neighbours carried it: the
gene immediately downstream is SspB (`ClpXP protease specificity-enhancing factor`), and *sspA* and
*sspB* lie in one operon. SspA itself has a glutathione-S-transferase fold, so the prediction fits
the context and agrees with the domain RefSeq detected. That run is much heavier — see
[Hardware](#hardware).

Only the target row is shown here; `demo.synnotate.tsv` has one row per gene, all 1,363 of them.

[`examples/README.md`](examples/README.md) walks through this and a phage example, where a gene with
no PHROG hit at all is called as a superinfection-exclusion protein.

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

### Checking how well your annotations map

Synnotate reads neighbours through a *standardized* vocabulary, so a product string only counts as
context if it matches a vocabulary label. Annotation pipelines word the same function differently,
and an unmatched name is treated as `OTHER` (named, off-vocabulary) or `UNKNOWN` (dark) — so the
wording of your input affects how much context the model sees. `synnotate map-annotations` measures
that before you annotate:

```bash
synnotate map-annotations annotations.gff --type prokaryote --bundle ./synnotate_db --out mapchk
```

It reports what fraction of genes the model will actually see, and writes `mapchk.mapping.tsv`
(feed back with `--annotations`) plus `mapchk.unmapped.tsv` (unmatched strings with ranked
suggestions to curate).

Only the strict tiers (`exact`, `canonical`, `identifier`) are applied automatically, because they
are the rule the model was trained under; `gene_symbol` and `fuzzy` are reported as suggestions and
applied only with `--accept`. See [docs/mapping.md](docs/mapping.md) for the tiers and the
recommended measure → curate → re-run workflow.

## Output

Each `annotate` run writes `<out>.synnotate.tsv`, one row per gene. `--gff-out FILE` additionally
writes an annotated GFF3 carrying the prediction, confidence, and trust tier as attributes.

| column | meaning |
| --- | --- |
| `gene_id`, `contig`, `start`, `end`, `strand` | gene coordinates, from the GFF or the gene-caller |
| `annotation` | the gene's input annotation (`UNKNOWN` when dark) |
| `prediction` | predicted function |
| `confidence` | calibrated expected accuracy: 0.95 means ~95% of such calls are correct |
| `confidence_raw` | uncalibrated softmax score, for reference |
| `category` | broad functional category of the prediction |
| `top5` | the five highest-scoring functions, `;`-separated |

With `--interpret`, each row also carries the supporting evidence:

| column | meaning |
| --- | --- |
| `synteny_support` | `mean_flank_ident × target_slot_conserved`, from 0 to 1 — how strongly the retrieved reference neighbourhoods back the call |
| `mean_flank_ident` | mean fraction of matching flank families across the retrieved loci |
| `target_slot_conserved` | fraction of retrieved loci whose centre slot the query centre aligns to |
| `trusted` | strictest expected-accuracy tier the call clears from confidence × synteny: `0.99`, `0.95`, or blank |
| `driving_neighbours` | the neighbours that drove the prediction, as `offset:family(contribution)` |

For the example above, `driving_neighbours` reads `+1:ClpXP protease specificity-enhancing
factor(3.63);-2:ubiquinol-cytochrome c reductase iron-sulfur subunit(3.50);-1:OTHER(3.32)`.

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

Plain `annotate` is light. The 1.4 Mb, 1,363-CDS bacterial genome in `examples/` takes **4 s and
1.4 GB of RAM**.

`--interpret` is a different proposition: it loads the full prokaryote retrieval index, then scores
synteny for every gene. On the same genome it takes **17 minutes and 28 GB of RAM**, against 4 seconds and
1.4 GB without it — so run the fast pass first and reach for `--interpret` when you want evidence
for particular genes. On a machine with less than 32 GB, omit `--interpret`. The
index load is paid once per invocation, so annotate a whole genome in one call rather than gene by
gene. The phage bundle is small and needs under 2 GB either way. CUDA is used automatically when
available (`--device`).

## Citation & license

If you use Synnotate, please cite the paper (Pacific Symposium on Biocomputing, 2027), linked at the
top of this page. Released under the MIT license — see [LICENSE](LICENSE).
