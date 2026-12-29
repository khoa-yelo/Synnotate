# Changelog

## 0.2.1 (unreleased)

Fixes found by installing and running Synnotate from scratch as a new user.

- **`environment.yml` builds again.** The `--no-deps` entry in its `pip:` section is rejected by pip
  ("Invalid requirement: --no-deps"), so the environment never got Synnotate. It now holds only the
  dependencies, and Synnotate is installed with a separate `pip install --no-deps synnotate`.
- **Gene-callers are core dependencies.** `pyrodigal` (prokaryote) and `pyrodigal-gv` (phage) are now
  installed by a plain `pip install synnotate`. Before, FASTA-only input failed unless you had
  installed the `[genecall]` extra, and `pyrodigal-gv` was not listed anywhere. `[genecall]` is kept
  as an empty alias.
- **GFF parsing.** Reads `CDS` features only (falling back to `gene` when there are no CDS), so
  NCBI/RefSeq GFFs, which have a `gene` and a `CDS` line for each locus, no longer put every gene in
  the neighbourhood twice. Attribute values are URL-decoded (`%2C` → `,`), parsing stops at an
  embedded `##FASTA` section, and CDS are translated from the genome FASTA so eggNOG-mapper
  receives proteins when you pass `--gff`.
- **Phage mode.** No longer runs gene-calling that Pharokka then discards. Prints a note that `--gff`
  is ignored unless you also pass `--annotations`, and exits with installation instructions instead of
  a traceback when Pharokka is not installed.
- Silenced PyTorch's "nested tensors are in prototype stage" warning (same numbers).
- `pyproject.toml` uses the SPDX `license = "MIT"` form. The old table form is deprecated, and
  setuptools stops building it after 2027-02-18.
- **New: `synnotate map-annotations`.** Reports how much of a GFF or annotation table actually maps
  onto the model's standardized vocabulary, and writes a `mapping.tsv` (feed back with
  `--annotations`) plus an `unmapped.tsv` of unmatched strings with ranked suggestions. Matching is
  tiered — `exact`, `canonical` and `identifier` (KO/Pfam/PHROG/EC/COG from GFF attributes) are
  applied automatically because they are the rule the corpus was labelled under, while
  `gene_symbol` and `fuzzy` (canonical-token similarity, never edit distance) are suggestions unless
  `--accept` is given. Measured need: on one phage genome, Pharokka wording mapped 38/66 genes and
  the same genome's GenBank wording only 24/66. See `docs/mapping.md`.
- **A string that IS a vocabulary label now maps to that label.** `_product_matcher` lacked
  `naming.match_label`'s first step, so such a string was demoted to `OTHER` whenever its canonical
  form collides with another label (485/7,688 prokaryote and 14/573 phage labels, e.g.
  `2OG-Fe(II) oxygenase` vs `2OG-Fe(II) oxygenase family protein`).
- **`--pharokka-db` / `--eggnog-db`** (with `$PHAROKKA_DB` / `$EGGNOG_DATA_DIR` fallbacks). Neither
  shipped bundle sets a database path, so the phage path previously failed for anyone whose Pharokka
  databases were not in the default location, and a failing Pharokka now reports its own error
  instead of a traceback.
- `read_gff` now keeps all GFF attributes on `Gene.extra` (previously only `product=` survived), so
  `gene=`, `db_xref=`, `eC_number=` and `inference=` are available to the identifier tiers.
- **Examples rebuilt around genes the source annotation genuinely failed to name**, instead of a
  known gene blanked to manufacture a recovery, and **both examples are now complete genomes rather
  than excerpts**. The bacterial example is the whole *Porticoccus* sp. Uisw_050_02 chromosome
  (RefSeq GCF_047729555.1, `NZ_CP159825.1`, 1,438,344 bp, 1,363 CDS), shipped as `examples/demo.fna.gz`
  and `examples/demo.gff.gz` — the files NCBI serves, gzipped and otherwise unmodified (563 KB
  together; `genecall._open` already read `.gz` for both FASTA and GFF). It replaces a 21-gene window
  with shifted coordinates and a renamed contig. 208 of the 1,363 CDS (15.3%) reach the model as
  dark, and the walkthrough's target — annotated only as a "glutathione S-transferase N-terminal
  domain-containing protein" — is the most confident of all 208, called as stringent starvation
  protein SspA (0.9992 / synteny 0.78 / trusted 0.99). The phage example, *Escherichia* phage Nova (GenBank QB392030.1, 44.3 kb,
  66 CDS, deposited after the training corpus), was already a complete genome and is unchanged: of
  its genes 27 have no PHROG hit, and the most confident is called as a Cor superinfection exclusion
  protein (0.9884 / synteny 0.71 / trusted 0.95). Both ship annotations, so they run with no external
  tool, and both walkthroughs live in a single `examples/README.md`.
- Pharokka install documented with an `mmseqs2` pin: Pharokka 1.10.1 recognizes MMseqs2 13–18 and
  bioconda currently resolves to v20, which aborts every run with an `UnboundLocalError`.
- README rewritten in a standard reference layout (Install / Quick start / Usage / Output / Options /
  Hardware / Citation), with full output-column and option tables, bundle sizes, memory
  requirements, Pharokka install instructions, and documented driving neighbours that match what the
  tool actually prints.

## 0.2.0 (2026-08-02)

Calibrated, trusted-region release on the v3 dim-384 models.

- **Calibrated confidence.** `confidence` is now an isotonic-calibrated expected accuracy (a 0.95
  means ~95% of such calls are correct) instead of a raw softmax score. The uncalibrated value is
  still reported as `confidence_raw`. Calibration parameters ship in the bundle's `calibration.json`.
- **Trusted-region gate.** With `--interpret`, a `trusted` column reports the strictest
  expected-accuracy tier (`0.99`, `0.95`, or blank) the call meets from calibrated confidence ×
  synteny support — the same gate used in the paper. Replaces the previous geometric-mean
  `adjusted_confidence`.
- **Bundles rebuilt at dim-384** (v3) for both organisms, including the first **phage** bundle
  (no-unknown-function vocabulary, 582 labels). Each bundle is self-contained with a MANIFEST.json
  (per-file sha256) and passes `synnotate setup --check`.
- Synteny NW scorer aligned to the deployed scorer (mismatch −1, mask/edge 0) so the synteny score
  matches the trusted-region contours.
- Added `LICENSE` (MIT) and this changelog.

## 0.1.0

Initial standalone package: gene-calling, curated-context annotation, additive context transformer,
kNN+MSA synteny, and per-neighbour attribution.
