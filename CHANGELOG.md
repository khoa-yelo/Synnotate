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
- README rewritten in a standard reference layout (Install / Quick start / Usage / Output / Options /
  Hardware / Citation), with full output-column and option tables, measured bundle sizes, download
  times, runtime and memory, Pharokka install instructions, and the demo described correctly (the
  *dcw* cluster, not ribosomal proteins). The documented driving neighbours of the example now match
  what the tool prints (`-1` RsmH, `+1` FtsI, `-2` MraZ).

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
