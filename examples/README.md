# Example data

Two worked examples, one bacterial and one phage. Both are **complete, unmodified genomes** — not
excerpts — and both run with **no external annotation tool**, because each ships an annotation file
so Synnotate only has to do the context inference. In both cases the target gene is one the source
annotation genuinely failed to name: nothing has been hidden or blanked to manufacture the result.

---

## Bacterial example — *Porticoccus* sp. Uisw_050_02

### Files

- **`demo.fna.gz`** — the complete chromosome of *Porticoccus* sp. Uisw_050_02, RefSeq assembly
  **GCF_047729555.1** (`NZ_CP159825.1`, 1,438,344 bp, circular).
- **`demo.gff.gz`** — RefSeq's own annotation of that chromosome, with their `product=` strings.

These are the two files NCBI serves, gzipped and otherwise byte-for-byte untouched — they
decompress to exactly the contents NCBI publishes md5sums for. Synnotate reads `.gz` directly, for
both the FASTA and the GFF, so there is nothing to unpack. To fetch them yourself:

```bash
datasets download genome accession GCF_047729555.1 --include genome,gff3
```

The GFF holds **1,363 CDS**. Of those, RefSeq names 1,100 with something Synnotate's vocabulary
recognizes, 55 with a name that is off-vocabulary (`OTHER`), and leaves **208 (15.3%) with no usable
function at all**. Those 208 are the genes Synnotate exists to call, and the run below predicts
every one of them.

The gene this walkthrough follows is **`cds-WP_415390934.1`**. RefSeq calls it a *glutathione
S-transferase N-terminal domain-containing protein* — a fold, not a function — so Synnotate treats
it as dark (`UNKNOWN`) and predicts it from its neighbours. It is not cherry-picked: of all 208 dark
genes on the chromosome it is the one the model is **most confident** about.

### Run

```bash
synnotate setup    --type prokaryote --dir ./synnotate_db          # once, 25 GB download
synnotate annotate examples/demo.fna.gz --type prokaryote --bundle ./synnotate_db \
    --gff examples/demo.gff.gz --backend gff --out demo
```

This is the fast path: **4 s and 1.4 GB of RAM** for the whole genome.

### Result

```
gene_id             annotation  prediction                        confidence  confidence_raw
cds-WP_415390934.1  UNKNOWN     stringent starvation protein SspA  0.9992      1.00
```

`demo.synnotate.tsv` has one row per gene — all 1,363, not just the dark ones — so you can see both
where Synnotate fills a gap and where it merely reproduces a name RefSeq already had.

### Adding the evidence: `--interpret`

`--interpret` adds the synteny score, the trust tier, and the per-neighbour attribution that explain
*why* a call was made:

```bash
synnotate annotate examples/demo.fna.gz --type prokaryote --bundle ./synnotate_db \
    --gff examples/demo.gff.gz --backend gff --interpret --out demo
```

This is the expensive pass: **17 minutes and 28 GB of RAM** for this genome, against 4 seconds and
1.4 GB without it. Almost all of it is loading the prokaryote retrieval index and scoring synteny
for all 1,363 genes.

```
gene_id             annotation  prediction                        confidence  synteny_support  trusted
cds-WP_415390934.1  UNKNOWN     stringent starvation protein SspA  0.9992      0.78             0.99
```

`driving_neighbours` shows what carried the call: `+1` ClpXP protease specificity-enhancing factor,
`-2` ubiquinol-cytochrome c reductase iron-sulfur subunit, `-1` OTHER. The strongest neighbour is
the gene immediately downstream — SspB — and *sspA* and *sspB* sit in one operon, so the context is
exactly the one SspA is normally found in. SspA also has a glutathione-S-transferase fold, which is
the domain RefSeq detected: the prediction sharpens a fold-level annotation into a function, and
agrees with it.

Across the whole chromosome, 3 of the 208 dark genes clear the `0.99` trusted tier and 16 more clear
`0.95`; the remaining 189 do not clear either, which is the honest shape of the result — context
annotates a minority of dark genes with confidence, not all of them.

---

## Phage example — *Escherichia* phage Nova

### Files

- **`phage/nova.fna`** — *Escherichia* phage Nova, GenBank **QB392030.1**, 44,286 bp, 66 CDS: a
  complete genome. Deposited 2026-11-30, after the January 2026 INPHARED corpus the shipped model
  was trained on, so it is not in the training data.
- **`phage/nova.gff`** — Pharokka's gene calls and PHROG product names for that genome, unmodified.
- **`phage/nova_annotations.tsv`** — the same annotations mapped onto the model's vocabulary
  (`gene_id<TAB>family`). Shipping this lets the example run with no external tool.

**27 of the 66 genes have no PHROG hit at all** and reach Synnotate as `UNKNOWN`; the example below
takes the most confident of them. The GFF and the TSV were produced by running Pharokka and mapping
its PHROG ids through the bundle's `family_map.json`, which is what `synnotate annotate --type
phage` does internally:

```bash
pharokka run -i nova.fna -o pharokka_out -d /path/to/pharokka_db -t 8 --fast
```

### Run

Using the shipped annotations:

```bash
synnotate setup    --type phage --dir ./synnotate_db        # once, 0.5 GB
synnotate annotate examples/phage/nova.fna --type phage --bundle ./synnotate_db \
    --gff examples/phage/nova.gff --annotations examples/phage/nova_annotations.tsv \
    --interpret --out nova
```

Or end-to-end from the genome alone, letting Synnotate call Pharokka itself (needs Pharokka and its
databases; see the main README):

```bash
synnotate annotate examples/phage/nova.fna --type phage --bundle ./synnotate_db \
    --pharokka-db /path/to/pharokka_db --interpret --out nova
```

### Result

The most confident of the 27 unnamed genes is `MPRFOYGM_CDS_0027`:

```
gene_id            annotation  prediction                            confidence  confidence_raw  synteny_support  trusted
MPRFOYGM_CDS_0027  UNKNOWN     Cor superinfection exclusion protein   0.9884      0.9988          0.71             0.95
```

Its drivers are `+1` tail fiber protein and `-1` membrane associated protein. Cor proteins are
membrane proteins encoded next to the tail fiber genes of lambdoid phages, so this is the
neighbourhood the prediction implies. The phage bundle is small, so `--interpret` costs nothing
here: 5 seconds and 1.4 GB of RAM. Going through Pharokka instead takes about 100 s on 8 CPU threads for this
genome, Pharokka dominating.

The other 26 unnamed genes are in `nova.synnotate.tsv`. Most are far less confident than this one —
context-only annotation of a single unseen genome is harder than one example suggests, and the
trusted tiers (`0.95`/`0.99`) were calibrated within the training corpus, so on novel lineages treat
them as a ranking rather than a guarantee.

---

## Checking an annotation of your own

Both examples feed Synnotate annotations that already match its vocabulary. For your own GFF, check
the coverage first:

```bash
synnotate map-annotations your.gff --type prokaryote --bundle ./synnotate_db --out mapchk
```

See [docs/mapping.md](../docs/mapping.md).
