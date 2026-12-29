# Example data

Two worked examples, one bacterial and one phage. Both run with **no external annotation tool**:
each ships an annotation file, so Synnotate only has to do the context inference. In both cases the
target gene is one that the source annotation genuinely failed to name — nothing has been hidden or
blanked to manufacture the result.

---

## Bacterial example — *Porticoccus* sp. Uisw_050_02

### Files

- **`demo.gff`** — a 21-gene window of the *Porticoccus* sp. Uisw_050_02 chromosome (RefSeq
  **GCF_047729555.1**, `NZ_CP159825.1`), with RefSeq's own `product=` strings. Coordinates are
  relative to the excerpt, which is why the contig is named `NZ_CP159825.1_excerpt`.
- **`demo.fna`** — the matching stretch of chromosome.

The target is **`cds-WP_415390934.1`**, in the middle of the window. RefSeq calls it a *glutathione
S-transferase N-terminal domain-containing protein* — a fold, not a function — so Synnotate treats
it as unnamed (`UNKNOWN`) and predicts it from its neighbours.

### Run

```bash
synnotate setup    --type prokaryote --dir ./synnotate_db          # once, 25 GB download
synnotate annotate examples/demo.fna --type prokaryote --bundle ./synnotate_db \
    --gff examples/demo.gff --backend gff --interpret --out demo
```

### Result

```
gene_id             annotation  prediction                        confidence  confidence_raw  synteny_support  trusted
cds-WP_415390934.1  UNKNOWN     stringent starvation protein SspA  0.9992      1.00            0.78             0.99
```

`driving_neighbours` shows what carried the call: `+1` ClpXP protease specificity-enhancing factor,
`-2` ubiquinol-cytochrome c reductase iron-sulfur subunit, `-1` OTHER. The strongest neighbour is
the gene immediately downstream — SspB — and *sspA* and *sspB* sit in one operon, so the context is
exactly the one SspA is normally found in. SspA also has a glutathione-S-transferase fold, which is
the domain RefSeq detected: the prediction sharpens a fold-level annotation into a function, and
agrees with it.

`demo.synnotate.tsv` has one row per gene, including the already-named ones — Synnotate predicts
every gene, so you can see where it agrees with the existing annotation and where it does not. In
this window it reproduces the ribosomal proteins, MraZ, RsmH, FtsL and ZapE at high confidence, and
most of its disagreements are low-confidence. Two are not. One is a sharpening rather than an error
(`S1C family serine protease` → `outer membrane-stress sensor serine endopeptidase DegS`, 0.92 —
DegS *is* an S1C peptidase). The other is simply wrong: `cds-WP_415390932.1`, annotated as a
ubiquinol-cytochrome c reductase iron-sulfur subunit, is also called SspA, at 0.83. A confident
prediction on a gene that already has a good name is a sign to trust the name, not the prediction —
the model is trained to fill gaps, not to audit annotations.

The `--interpret` run needs about 30 GB of RAM and a minute to load the retrieval index. Dropping
`--interpret` makes the same SspA call in about 2 seconds and 1 GB of RAM; it only omits the synteny
and neighbour columns.

---

## Phage example — *Escherichia* phage Nova

### Files

- **`phage/nova.fna`** — *Escherichia* phage Nova, GenBank **QB392030.1**, 44,286 bp, 66 CDS.
  Deposited 2026-11-30, after the January 2026 INPHARED corpus the shipped model was trained on, so
  this genome is not in the training data.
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
neighbourhood the prediction implies. The run takes seconds; going through Pharokka instead takes
about 100 s on 8 CPU threads for this genome, Pharokka dominating.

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
