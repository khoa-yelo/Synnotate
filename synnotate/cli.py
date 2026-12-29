"""`synnotate` command-line interface.

  synnotate annotate genome.fasta --type {phage|prokaryote} [--gff G] \
                     [--annotations A.tsv] [--interpret] [--k 5] [--out prefix]
  synnotate setup   --type {phage|prokaryote} [--dir DIR]     # fetch the interpretation bundle
  synnotate map-annotations in.gff --type {phage|prokaryote} [--out prefix]
                                                              # how well does my GFF map onto the
                                                              # label vocabulary, and what is lost?
  synnotate --version
"""
from __future__ import annotations
import argparse, os, sys, csv, json


def _default_bundle_dir(organism):
    root = os.environ.get("SYNNOTATE_HOME", os.path.expanduser("~/.synnotate"))
    return os.path.join(root, "bundle", organism)


def cmd_annotate(a):
    import torch
    from synnotate.bundle import Bundle
    from synnotate import pipeline
    organism = "phage" if a.type == "phage" else "prokaryote"
    bdir = a.bundle or _default_bundle_dir(organism)
    if not os.path.isdir(bdir):
        sys.exit(f"bundle not found at {bdir} — run `synnotate setup --type {a.type}` first")
    device = "cuda" if (a.device == "auto" and torch.cuda.is_available()) or a.device == "cuda" else "cpu"
    bundle = Bundle(bdir)
    genes, rows = pipeline.run(a.fasta, bundle, gff=a.gff, annotations=a.annotations,
                               interpret=a.interpret, k=a.k, device=device,
                               workdir=a.out + "_work", threads=a.threads,
                               phage=(organism == "phage"), backend=a.backend,
                               accept=a.accept, fuzzy_threshold=a.fuzzy_threshold,
                               pharokka_db=a.pharokka_db, eggnog_db=a.eggnog_db)
    tsv = a.out + ".synnotate.tsv"
    cols = ["gene_id", "contig", "start", "end", "strand", "annotation", "prediction",
            "confidence", "confidence_raw", "category", "top5"]
    if a.interpret:
        cols += ["synteny_support", "mean_flank_ident", "target_slot_conserved",
                 "trusted", "driving_neighbours"]
    with open(tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore", delimiter="\t")
        w.writeheader(); w.writerows(rows)
    n_dark = sum(1 for r in rows if r["annotation"] in ("UNKNOWN", "hypothetical protein", ""))
    print(f"[synnotate] {len(rows)} genes | {n_dark} hypothetical | -> {tsv}")
    if a.gff_out:
        _write_gff(rows, a.gff_out); print(f"[synnotate] annotated GFF -> {a.gff_out}")


def _annotation_records(a):
    """Collect (gene_id, annotation, attrs) records from the positional input and/or --gff /
    --annotations. When a gene appears in several sources they are merged (GFF attributes win,
    an empty product is filled from the TSV), so a bare TSV can top up an unannotated GFF."""
    from synnotate import vocabmap
    srcs = [(a.gff, "gff"), (a.annotations, "tsv")]
    srcs = [(p, k) for p, k in srcs if p]
    if a.input and all(a.input != p for p, _ in srcs):
        srcs.append((a.input, None))
    if not srcs:
        sys.exit("map-annotations: give a GFF/TSV as the argument, or --gff / --annotations")
    merged, order = {}, []
    for path, kind in srcs:
        if not os.path.exists(path):
            sys.exit(f"map-annotations: no such file: {path}")
        for r in vocabmap.read_records(path, kind):
            gid = r["gene_id"]
            if gid not in merged:
                merged[gid] = r; order.append(gid)
            else:
                m = merged[gid]
                m["annotation"] = m["annotation"] or r["annotation"]
                m["attrs"] = {**(r.get("attrs") or {}), **(m.get("attrs") or {})}
    return [merged[g] for g in order]


def _coverage_report(summary, index, organism, bdir):
    """Human-readable coverage report: where every gene landed, how much context the model will
    actually see, and exactly what --accept would change (nothing, by default)."""
    from synnotate import vocabmap
    n = max(summary["n_genes"], 1)
    applied = set(summary["applied_tiers"])
    out = [f"[synnotate] map-annotations: {summary['n_genes']:,} genes | {organism} bundle {bdir} "
           f"({len(index['labels']):,} labels)", "",
           "  tier         genes        %   applied", "  " + "-" * 44]
    note = {"exact": "refseq_map / is a label", "canonical": "naming.canonical token set",
            "identifier": "KO/Pfam/PHROG/EC/COG -> family_map",
            "gene_symbol": "gene=/Name= symbol", "fuzzy": f"token similarity >= {summary['fuzzy_threshold']}",
            "other": "named, off-vocabulary -> OTHER", "unknown": "no usable name -> UNKNOWN (dark)"}
    for t in vocabmap.TIERS + vocabmap.UNMATCHED_TIERS:
        c = summary["tiers"].get(t, 0)
        mark = ("yes" if t in applied else "no ") if t in vocabmap.TIERS else "-  "
        out.append(f"  {t:<11} {c:>7,} {100.0*c/n:>7.1f}%   {mark}  ({note[t]})")
    out += ["", f"  context the model will see: {summary['n_mapped']:,}/{summary['n_genes']:,} genes "
                f"({summary['pct_mapped']:.1f}%) carry a vocabulary label",
            f"  OTHER (named, off-vocabulary) {summary['pct_other']:.1f}%  |  "
            f"UNKNOWN (dark) {summary['pct_dark']:.1f}%", ""]
    out.append(f"  only the STRICT tiers ({', '.join(vocabmap.STRICT_TIERS)}) are applied by default —"
               " they are the\n  rule the model was trained under. gene_symbol and fuzzy are"
               " SUGGESTIONS, reported but not used.")
    for t in vocabmap.SUGGEST_TIERS:
        g = summary["would_add"].get(t, 0)
        if g:
            out.append(f"    --accept {t:<12} would add {g:,} gene{'s' if g != 1 else ''} "
                       f"(+{100.0*g/n:.1f}% context)")
    if summary["accept"] != "strict":
        out.append(f"  --accept {summary['accept']}: suggestion tiers up to '{summary['accept']}'"
                   " WERE applied in the files below.")
    # Named-but-unmatched strings that DO have a candidate below the threshold are the ones worth a
    # human eye: auto-apply will never touch them, but the suggestion is often right (a user GFF
    # saying "major capsid protein" against a vocabulary that says "major head protein" scores 0.33).
    near = sum(u["count"] for u in summary["unmapped"]
               if u["status"] == "other" and u.get("suggestions"))
    if near:
        out.append(f"  {near:,} named gene{'s' if near != 1 else ''} did not match but HAVE a"
                   f" candidate scoring below the {summary['fuzzy_threshold']:.2f} threshold.\n"
                   "  Review them in the .unmapped.tsv, edit the `label` column of the .mapping.tsv,"
                   " and re-run\n  `synnotate annotate ... --annotations <that file>`. Lowering"
                   " --fuzzy-threshold applies them in bulk,\n  which is faster but unreviewed.")
    return "\n".join(out)


def _write_mapping(path, assignments):
    cols = ["gene_id", "annotation", "label", "tier", "score", "suggested_label"]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore", delimiter="\t")
        w.writeheader(); w.writerows(assignments)


def _write_unmapped(path, summary, top_k):
    cols = ["annotation", "count", "status", "suggested_label", "score", "other_suggestions"]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(cols)
        for u in summary["unmapped"]:
            sug = u["suggestions"][:top_k]
            top = sug[0] if sug else ("", 0.0)
            w.writerow([u["annotation"], u["count"], u["status"], top[0],
                        f"{float(top[1]):.3f}" if sug else "",
                        ";".join(f"{l}|{s:.3f}" for l, s in sug[1:])])


def cmd_map_annotations(a):
    """Score a user's annotations against the bundle vocabulary and write a mapping the user can
    curate and feed back into `synnotate annotate --annotations`."""
    from synnotate.bundle import Bundle
    from synnotate import vocabmap
    organism = "phage" if a.type == "phage" else "prokaryote"
    bdir = a.bundle or _default_bundle_dir(organism)
    if not os.path.isdir(bdir):
        sys.exit(f"bundle not found at {bdir} — run `synnotate setup --type {a.type}` first")
    records = _annotation_records(a)
    if not records:
        sys.exit("map-annotations: no CDS/annotation records found in the input")
    index = vocabmap.build_index(Bundle(bdir))
    assignments, summary = vocabmap.map_records(records, index, accept=a.accept,
                                                fuzzy_threshold=a.fuzzy_threshold, top_k=a.top_k)
    print(_coverage_report(summary, index, organism, bdir))
    mapping, unmapped = a.out + ".mapping.tsv", a.out + ".unmapped.tsv"
    _write_mapping(mapping, assignments)
    _write_unmapped(unmapped, summary, a.top_k)
    print(f"\n[synnotate] wrote {mapping} ({len(assignments):,} genes; feed it back with "
          f"`synnotate annotate ... --annotations {mapping}`)")
    print(f"[synnotate] wrote {unmapped} ({len(summary['unmapped']):,} distinct unmatched strings "
          f"with up to {a.top_k} suggestions each — curate the `label` column of the mapping)")


def _write_gff(rows, path):
    with open(path, "w") as fh:
        fh.write("##gff-version 3\n")
        for r in rows:
            attrs = f"ID={r['gene_id']};product={r['prediction']};synnotate_confidence={r['confidence']}"
            if r.get("trusted"):
                attrs += f";synnotate_trusted={r['trusted']}"
            fh.write(f"{r['contig']}\tsynnotate\tCDS\t{r['start']}\t{r['end']}\t.\t{r['strand']}\t.\t{attrs}\n")


# Bundle registry — the download URL + md5 of each published bundle tarball. Fill `url`/`md5` at
# release time (e.g. a Zenodo record) or override per-run with $SYNNOTATE_BUNDLE_URL_<ORGANISM>.
BUNDLE_REGISTRY = {
    "prokaryote": {"version": "v1",
                   "url": os.environ.get("SYNNOTATE_BUNDLE_URL_PROKARYOTE",
                                         "https://zenodo.org/records/21821532/files/synnotate_prokaryote.tar.gz?download=1"),
                   "md5": os.environ.get("SYNNOTATE_BUNDLE_MD5_PROKARYOTE", "4905ef5d27b9b6d9f350eb44593d5dfa")},
    "phage":      {"version": "v1",
                   "url": os.environ.get("SYNNOTATE_BUNDLE_URL_PHAGE",
                                         "https://zenodo.org/records/21821532/files/synnotate_phage.tar.gz?download=1"),
                   "md5": os.environ.get("SYNNOTATE_BUNDLE_MD5_PHAGE", "94a7592108a96726e2d241aa579bf08f")},
}


def _md5(path, buf=1 << 20):
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for c in iter(lambda: fh.read(buf), b""):
            h.update(c)
    return h.hexdigest()


def _sha256(path, buf=1 << 20):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for c in iter(lambda: fh.read(buf), b""):
            h.update(c)
    return h.hexdigest()


# a handful of required files -> a CHEAP presence check for the idempotent skip: don't re-hash a
# multi-GB bundle on every run; full sha256 verification is reserved for `setup --check`.
_REQUIRED = ["config.json", "curated_context.pt", "vocab.json", "label_vocab.json",
             "index/ctx_cur.faiss", "index/meta.parquet"]


def _installed(bdir):
    return all(os.path.exists(os.path.join(bdir, f)) for f in _REQUIRED)


def _download(url, dest_path, ua):
    """Stream a URL to disk with a progress line and a User-Agent header (Zenodo prefers one)."""
    import urllib.request, sys as _sys
    req = urllib.request.Request(url, headers={"User-Agent": ua})
    with urllib.request.urlopen(req) as resp, open(dest_path, "wb") as out:
        total = int(resp.headers.get("Content-Length", 0)); done = 0
        while True:
            buf = resp.read(1 << 20)
            if not buf:
                break
            out.write(buf); done += len(buf)
            if total:
                _sys.stderr.write(f"\r[synnotate] downloading {done/1e6:7.0f}/{total/1e6:.0f} MB "
                                  f"({100*done/total:5.1f}%)")
            else:
                _sys.stderr.write(f"\r[synnotate] downloading {done/1e6:7.0f} MB")
            _sys.stderr.flush()
        _sys.stderr.write("\n")


def _verify_manifest(bdir):
    """Check every file listed in the bundle MANIFEST.json against its recorded sha256."""
    mp = os.path.join(bdir, "MANIFEST.json")
    if not os.path.exists(mp):
        print("[synnotate] no MANIFEST.json — skipping integrity check"); return True
    man = json.load(open(mp))
    bad = []
    for name, ent in man.items():
        want = ent.get("sha256") if isinstance(ent, dict) else None
        if not want:
            continue
        f = os.path.join(bdir, name)
        if not os.path.exists(f) or _sha256(f) != want:
            bad.append(name)
    if bad:
        print(f"[synnotate] MANIFEST verify FAILED for {len(bad)} file(s): {bad[:5]}"); return False
    print(f"[synnotate] MANIFEST verify OK ({len(man)} files)"); return True


def _extract_into(tar_path, dest):
    """Extract a bundle tarball into `dest`, flattening a single top-level wrapper dir if present."""
    import tarfile, tempfile, shutil
    os.makedirs(dest, exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        with tarfile.open(tar_path) as tf:
            try:
                tf.extractall(td, filter="data")     # py>=3.12: reject unsafe members
            except TypeError:
                tf.extractall(td)                    # py<3.12: no filter kwarg
        entries = os.listdir(td)
        src = os.path.join(td, entries[0]) if (len(entries) == 1 and
              os.path.isdir(os.path.join(td, entries[0]))) else td
        for name in os.listdir(src):
            s, d = os.path.join(src, name), os.path.join(dest, name)
            if os.path.isdir(s):
                shutil.copytree(s, d, dirs_exist_ok=True)
            else:
                shutil.copy2(s, d)


def cmd_setup(a):
    organism = "phage" if a.type == "phage" else "prokaryote"
    dest = a.dir or _default_bundle_dir(organism)
    reg = BUNDLE_REGISTRY.get(organism, {})

    # --check: just validate an already-installed bundle
    if a.check:
        if not os.path.isdir(dest):
            sys.exit(f"[synnotate] no bundle at {dest}")
        sys.exit(0 if _verify_manifest(dest) else 1)

    # already installed (cheap presence check), unless --force. Full sha256 is `setup --check`.
    if _installed(dest) and not a.force:
        print(f"[synnotate] {organism} bundle already at {dest} (use --force to reinstall, "
              f"--check to verify sha256)")
        return

    os.makedirs(dest, exist_ok=True)

    # (1) install from a local tarball or directory
    if a.from_path:
        src = a.from_path
        if os.path.isdir(src):
            import shutil
            for name in os.listdir(src):
                s, d = os.path.join(src, name), os.path.join(dest, name)
                shutil.copytree(s, d, dirs_exist_ok=True) if os.path.isdir(s) else shutil.copy2(s, d)
        else:
            _extract_into(src, dest)
        ok = _installed(dest)
        print(f"[synnotate] installed {organism} bundle from {src} -> {dest}"
              f"{'' if ok else '  [WARN: required files missing]'}")
        return

    # (2) download from the registry / an explicit --url
    from synnotate import __version__
    url = a.url or reg.get("url", "")
    md5 = reg.get("md5", "")
    if not url:
        sys.exit(
            f"[synnotate] no download URL for the {organism} bundle yet.\n"
            f"  Provide one with `--url <tarball>` or $SYNNOTATE_BUNDLE_URL_{organism.upper()},\n"
            f"  or install a local copy with `synnotate setup --type {a.type} --from <dir-or-tarball>`.")
    tar = os.path.join(dest, f"_{organism}_bundle.tar.gz")
    print(f"[synnotate] downloading {organism} bundle ({reg.get('version','?')}) from {url}")
    _download(url, tar, ua=f"synnotate/{__version__}")
    if md5:
        got = _md5(tar)
        if got != md5:
            os.remove(tar); sys.exit(f"[synnotate] md5 mismatch: got {got}, expected {md5}")
        print(f"[synnotate] md5 OK ({md5})")
    else:
        print("[synnotate] WARNING: no md5 in registry — skipping tarball integrity check")
    _extract_into(tar, dest)
    os.remove(tar)
    ok = _installed(dest)
    print(f"[synnotate] installed {organism} bundle -> {dest}"
          f"{'' if ok else '  [WARN: required files missing]'}")


def main(argv=None):
    from synnotate import __version__
    from synnotate.vocabmap import ACCEPT_LEVELS, DEFAULT_FUZZY_THRESHOLD
    ap = argparse.ArgumentParser(prog="synnotate", description="Synteny-transformer gene annotation")
    ap.add_argument("--version", action="version", version=f"synnotate {__version__}")
    sub = ap.add_subparsers(dest="cmd")

    an = sub.add_parser("annotate", help="annotate a genome FASTA")
    an.add_argument("fasta")
    an.add_argument("--type", required=True, choices=["phage", "prokaryote"])
    an.add_argument("--backend", choices=["auto", "eggnog", "gff"], default="auto",
                    help="prokaryote neighbour-annotation source: 'gff' string-matches the GFF "
                         "product= column, 'eggnog' runs eggNOG-mapper, 'auto' (default) uses the "
                         "GFF products when the input GFF is already annotated else eggNOG-mapper")
    an.add_argument("--gff", help="use CDS coordinates (and product= strings) from this GFF instead of gene-calling")
    an.add_argument("--annotations", help="precomputed gene_id<TAB>family TSV (skip the backend)")
    an.add_argument("--interpret", action="store_true", help="add kNN+MSA synteny + attributions")
    an.add_argument("--k", type=int, default=5)
    an.add_argument("--out", default="synnotate_out")
    an.add_argument("--gff-out", help="also write an annotated GFF here")
    an.add_argument("--bundle", help="bundle directory (default ~/.synnotate/bundle/<organism>)")
    an.add_argument("--threads", type=int, default=16)
    an.add_argument("--pharokka-db", help="Pharokka database directory (phage); the directory given "
                                          "to `pharokka install -o`. Default: $PHAROKKA_DB, else "
                                          "Pharokka's own default location")
    an.add_argument("--eggnog-db", help="eggNOG-mapper data directory. Default: $EGGNOG_DATA_DIR, "
                                        "else eggNOG-mapper's own default location")
    an.add_argument("--device", default="auto", choices=["auto", "cpu", "cuda"])
    an.add_argument("--accept", choices=list(ACCEPT_LEVELS), default="strict",
                    help="which `map-annotations` tiers may label a neighbour: 'strict' (default, "
                         "exact/canonical/identifier — the rule the model was trained under), "
                         "'gene_symbol' or 'fuzzy' also apply the relaxed tiers")
    an.add_argument("--fuzzy-threshold", type=float, default=DEFAULT_FUZZY_THRESHOLD,
                    help="token-set similarity required by the fuzzy tier (with --accept fuzzy)")
    an.set_defaults(func=cmd_annotate)

    mp = sub.add_parser("map-annotations",
                        help="report how well a GFF/TSV's annotations map onto the bundle "
                             "vocabulary and write a curatable mapping")
    mp.add_argument("input", nargs="?", help="GFF3 or gene_id<TAB>annotation TSV (type is sniffed)")
    mp.add_argument("--type", required=True, choices=["phage", "prokaryote"])
    mp.add_argument("--bundle", help="bundle directory (default ~/.synnotate/bundle/<organism>)")
    mp.add_argument("--gff", help="read annotations from this GFF3 (product=, gene=, db_xref=, ...)")
    mp.add_argument("--annotations", help="read annotations from this gene_id<TAB>annotation TSV")
    mp.add_argument("--out", default="synnotate_map", help="output prefix (default synnotate_map)")
    mp.add_argument("--fuzzy-threshold", type=float, default=DEFAULT_FUZZY_THRESHOLD,
                    help="token-set similarity required by the fuzzy tier (default %(default)s)")
    mp.add_argument("--accept", choices=list(ACCEPT_LEVELS), default="strict",
                    help="which tiers are APPLIED in the mapping; the relaxed ones are reported "
                         "either way (default: strict)")
    mp.add_argument("--top-k", type=int, default=3, help="suggestions per unmatched string")
    mp.set_defaults(func=cmd_map_annotations)

    st = sub.add_parser("setup", help="download/install the interpretation bundle (models+index)")
    st.add_argument("--type", required=True, choices=["phage", "prokaryote"])
    st.add_argument("--dir", help="install location (default ~/.synnotate/bundle/<organism>)")
    st.add_argument("--from", dest="from_path", help="install from a local bundle dir or .tar.gz instead of downloading")
    st.add_argument("--url", help="download the bundle tarball from this URL")
    st.add_argument("--force", action="store_true", help="reinstall even if a bundle is already present")
    st.add_argument("--check", action="store_true", help="only verify an installed bundle against its MANIFEST")
    st.set_defaults(func=cmd_setup)

    a = ap.parse_args(argv)
    if not getattr(a, "cmd", None):
        ap.print_help(); return
    a.func(a)


if __name__ == "__main__":
    main()
