# Mapping your annotations onto the Synnotate vocabulary

Synnotate predicts a gene's function from its **neighbours' standardized labels**. Those labels
are a closed vocabulary (the one the model was trained on: `label_vocab.json` in the bundle), and
every neighbour whose annotation does not land in it becomes either

* `OTHER` — the annotation names *something*, but the vocabulary has no entry for it, or
* `UNKNOWN` — nothing usable at all (the dark token the model is designed to predict *for*).

A genome annotated by Prokka, Bakta, a custom pipeline or an old RefSeq release often phrases
products differently from the training vocabulary, or carries the function in `gene=` /
`db_xref=` / `eC_number=` instead of `product=`. Without checking, you cannot tell whether a
disappointing run means "this gene is genuinely novel" or "Synnotate never saw your context".

`synnotate map-annotations` answers that question and helps you fix it.

```bash
synnotate map-annotations my_genome.gff --type prokaryote --out cov
```

It prints a coverage report and writes two files:

| file | contents |
|---|---|
| `cov.mapping.tsv` | one row per gene: `gene_id, annotation, label, tier, score, suggested_label`. `label` is the family token the pipeline will actually use (a vocabulary label, `OTHER` or `UNKNOWN`). Feed it straight back: `synnotate annotate ... --annotations cov.mapping.tsv`. |
| `cov.unmapped.tsv` | one row per distinct unmatched string: `annotation, count, status, suggested_label, score, other_suggestions` — your curation worklist. |

The input may be a GFF3 (attributes are read, not just `product=`) or a
`gene_id<TAB>annotation` TSV; the type is sniffed from the file, or forced with `--gff` /
`--annotations`.

## The tiers

Matching is tried in this order and stops at the first hit.

| tier | rule | applied by default? |
|---|---|---|
| `exact` | the string is a key of the bundle's `refseq_map.json`, or **is** a vocabulary label | yes |
| `canonical` | `naming.canonical` token-set match — the rule that labelled the training corpus (`FtsL-like putative cell division protein` → `cell division protein FtsL`) | yes |
| `identifier` | a KO / Pfam / PHROG / EC / COG id taken from the GFF attributes and resolved through the bundle's `family_map.json` (`KO:K01990`, `PF:MFS_1`, `phrog_10`, `COG:L`) | yes |
| `gene_symbol` | a `gene=` / `Name=` symbol (`ftsL`, `recA_1`) matched against symbols that appear inside vocabulary labels | **no — suggestion only** |
| `fuzzy` | canonical-token Jaccard / containment similarity ≥ `--fuzzy-threshold` (default 0.8) | **no — suggestion only** |

The first three *are* the rule the model was trained under (or an identifier the corpus itself
keyed on), so they are safe to apply automatically. The last two are heuristics over your
wording: they are measured and reported, but never applied unless you ask for them with
`--accept gene_symbol` or `--accept fuzzy` (on `map-annotations`, and on `annotate` itself).
Running `map-annotations` therefore never changes what `synnotate annotate` would have done.

Genes that reach no tier are reported as `other` (named, off-vocabulary) or `unknown` (dark).
An identifier that resolves to a family whose label did not survive the corpus frequency gate is
reported as `other` too: the corpus knew that family and chose not to keep it, so guessing a
label from the wording would be worse than `OTHER`.

### What `fuzzy` will never do

There is **no edit distance anywhere** in Synnotate. `FtsL`, `FtsB` and `FtsQ` differ by one
character and are different proteins; `naming.py` is deliberately a token *set* rule for exactly
this reason, and `vocabmap` keeps that promise:

* similarity is computed over canonical token sets, never over characters;
* a candidate is rejected outright unless its **symbol-like tokens are identical** to the
  query's — gene symbols (`FtsL`), accessions (`K01234`, `IS110`, `PF00005`) and mixed-case
  acronyms (`ABC`, `MFS`, `HNH`). So `cell division protein FtsB` cannot become
  `cell division protein FtsL`, and the generic `cell division protein` cannot be promoted to
  either;
* containment ("all my tokens appear in that label") needs at least three shared tokens, so a
  two-word product cannot swallow a long, specific label;
* ties are dropped rather than resolved arbitrarily, exactly as
  `naming.build_canonical_index` does with ambiguous canonical forms.

A string that was written in another dialect (`tail fibre protein` vs `TAIL_FIBER_PROTEIN`) will
therefore stay unmatched and show up in `unmapped.tsv` with suggestions, which is the point: you
decide, not a similarity score.

## Recommended workflow

1. **Measure.** Run `map-annotations` and read the report. The line that matters is
   *"context the model will see: N/M genes carry a vocabulary label"*. If that number is low,
   Synnotate is being fed a mostly empty neighbourhood and its predictions will be weak.

   ```bash
   synnotate map-annotations my_genome.gff --type prokaryote --out cov
   ```

2. **Curate.** Open `cov.unmapped.tsv`, sorted by how many genes each string affects. Decide
   which suggestions are right. Then fix those strings in the `label` column of
   `cov.mapping.tsv` (one `sed`/`awk`/spreadsheet pass per distinct string — that is why the
   worklist is deduplicated). Only values that exist in the bundle's `label_vocab.json` count;
   anything else becomes `OTHER`.

   To see what the relaxed tiers would do first, re-run with `--accept fuzzy --top-k 5` and diff
   the mapping, or inspect the `suggested_label` column that the default run already wrote.

3. **Re-run.** Hand the curated mapping back to the annotator, which then skips its own
   annotation backend entirely:

   ```bash
   synnotate annotate my_genome.fasta --type prokaryote --gff my_genome.gff \
             --annotations cov.mapping.tsv --out run1
   ```

   (`--annotations` reads the `label` column by name, so the six-column mapping file needs no
   editing down to two columns.)

If you would rather not curate by hand, `synnotate annotate --accept fuzzy` applies the same
relaxed tiers in one step. It is a deliberate departure from the training rule: use it when
coverage is poor, and prefer the curated mapping when the result matters.

## Notes on real bundles

* The shipped prokaryote bundle keys `family_map.json` on Pfam **names** (`PF:MFS_1`), not
  accessions, so a `db_xref=Pfam:PF00005` can only be resolved if the bundle happens to carry the
  accession form. Both forms are looked up.
* The shipped phage bundle keys on `phrog_N`; a bare PHROG number is accepted as an alias.
* `EC:` keys are supported, but the shipped bundles do not key on EC — an `eC_number=` attribute
  usually falls through to the suggestion tiers. A trailing `(EC 1.2.3.4)` in a product string is
  ignored when computing suggestions (Prokka writes those), but never when applying a strict tier.
* The shipped **prokaryote** bundle carries a `refseq_map.json` (13,058 RefSeq product strings); the
  shipped **phage** bundle does not, so for phages the `exact` tier reduces to "the string is a
  vocabulary label". (Pre-v3 bundles have no `refseq_map.json` at all.)

## Measured impact

The same real phage genome (*Escherichia* phage Nova, GenBank QB392030.1, 66 CDS), annotated two
ways and mapped against the shipped phage vocabulary:

| Annotation source | Context the model sees | OTHER | dark |
| --- | ---: | ---: | ---: |
| Pharokka (PHROG wording, the vocabulary's own) | 38/66 (57.6%) | 0.0% | 42.4% |
| GenBank record for the same genome | 24/66 (36.4%) | 12.1% | 51.5% |

The 14-gene gap is wording, not biology. All eight distinct unmatched named strings are synonyms the
vocabulary holds under another name, and the top suggestion is usually the right one:

| GFF string | top suggestion | score |
| --- | --- | ---: |
| `major capsid protein` | `major head protein` | 0.33 |
| `tape measure protein H` | `tail length tape measure protein` | 0.40 |
| `DNA C-5-cytosine-methyltransferase` | `DNA methyltransferase` | 0.40 |
| `restriction endonuclease` | `endonuclease` | 0.50 |
| `tail tip host specificity protein J` | `tail fiber protein; host specificity` | 0.75 |

Every one of these scores below the default `--fuzzy-threshold 0.8`, so `--accept fuzzy` changes
nothing on this genome. That is deliberate: a threshold loose enough to catch them would also accept
wrong mappings (`ssDNA binding protein` → `Bet-like ssDNA annealing protein`, 0.25). Treat the
suggestions as a worklist, not an answer — review `<out>.unmapped.tsv`, edit the `label` column of
`<out>.mapping.tsv`, and re-run `synnotate annotate --annotations <that file>`. Lowering
`--fuzzy-threshold` applies them in bulk, unreviewed.
