# Example data

A tiny worked example that runs with **no external annotation tool** — it uses the
GFF-product-matching backend (`--backend gff`).

## Files

- **`demo.gff`** — a bacterial **division/cell-wall (`dcw`) gene cluster**: 13 CDS in operon order
  (MraZ, RsmH, FtsL, FtsI, MurF, MraY, FtsW, MurG, MurC, Ddl, FtsQ, FtsA, FtsZ), each with a
  `product=` string. The third gene, **`ftsL`**, has been deliberately blanked to
  `product=hypothetical protein` — it is *dark* to homology.
- **`demo.fna`** — a matching contig (synthetic sequence; the `--gff` path reads coordinates, not
  bases).

See [`phage/`](phage/README.md) for the equivalent example on a phage genome.

## Run

```bash
synnotate setup    --type prokaryote --dir ./synnotate_db          # once, 25 GB download
synnotate annotate examples/demo.fna --type prokaryote --bundle ./synnotate_db \
    --gff examples/demo.gff --backend gff --interpret --out demo
```

The `--interpret` run needs about 30 GB of RAM to load the retrieval index (see "Hardware" in the
main README). Dropping `--interpret` still recovers FtsL in about a second and under 1 GB of RAM; it
only omits the synteny and neighbour columns.

## Expected result

Synnotate recovers the blanked gene from its neighbourhood alone:

```
gene_id  annotation  prediction                   confidence  confidence_raw  synteny_support  trusted
dcw_03   UNKNOWN     cell division protein FtsL    0.77        0.91            0.65             0.95
```

`confidence` is the calibrated expected accuracy (raw softmax 0.91 → 0.77 after calibration), and
`trusted=0.95` means the call clears the 95%-expected-accuracy trusted region.

`driving_neighbours` shows why: `-1` RsmH, `+1` FtsI, `-2` MraZ — the conserved `dcw` context. This
is the core capability in miniature: a gene with **no usable product name** is annotated from
**where it sits**, corroborated by synteny, with an explicit per-neighbour attribution.

The other 12 genes carry product strings, which Synnotate matches onto its vocabulary to build the
context (`named->vocab 12`). The contig here is synthetic; on a genome of your own, give Synnotate
the assembly plus its GFF, or let it call genes itself.
