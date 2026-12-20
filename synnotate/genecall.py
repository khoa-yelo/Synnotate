"""Gene calling + FASTA/GFF parsing (standalone). Uses pyrodigal (prokaryote) / pyrodigal-gv
(phage) when no GFF is supplied. Returns a per-contig-ordered list of genes with coordinates,
strand, and translated protein sequence — the input Synnotate needs to build genomic context."""
from __future__ import annotations
import gzip, os
from dataclasses import dataclass, field


@dataclass
class Gene:
    gene_id: str
    contig: str
    start: int          # 1-based inclusive
    end: int
    strand: str         # '+' / '-'
    protein: str = ""   # amino-acid sequence (may be empty if from a GFF without translation)
    product: str = ""   # annotation family/product (filled by the annotation step)
    extra: dict = field(default_factory=dict)


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_fasta(path):
    """Yield (name, sequence) records from a (optionally gzipped) FASTA."""
    name, seq = None, []
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line[0] == ">":
                if name is not None:
                    yield name, "".join(seq)
                name = line[1:].split()[0]; seq = []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def call_genes(fasta, phage=False):
    """Call genes with pyrodigal(-gv). Returns list[Gene] in (contig, start) order with proteins."""
    try:
        if phage:
            import pyrodigal_gv as _pg
            orf = _pg.ViralGeneFinder(meta=True)
        else:
            import pyrodigal as _pg
            orf = _pg.GeneFinder(meta=True)
    except ImportError as e:  # pragma: no cover
        raise SystemExit(f"gene-calling needs pyrodigal{'-gv' if phage else ''}: {e}")
    genes = []
    for contig, seq in read_fasta(fasta):
        for i, g in enumerate(orf.find_genes(seq.encode()), 1):
            genes.append(Gene(gene_id=f"{contig}_{i:05d}", contig=contig,
                              start=g.begin, end=g.end, strand="+" if g.strand == 1 else "-",
                              protein=g.translate().rstrip("*")))
    genes.sort(key=lambda x: (x.contig, x.start, x.end))
    return genes


def read_gff(gff, fasta=None):
    """Parse CDS features from a GFF3 (coordinates + strand + ID + product).

    * Uses `CDS` features when the file has any, and falls back to `gene` features only if it has
      none. NCBI/RefSeq GFFs carry a `gene` AND a `CDS` line for every locus; reading both
      put every gene into the neighbourhood twice (the unnamed `gene` copy counted as dark).
    * Attribute values are URL-decoded (NCBI writes `%2C` for ',' and `%3B` for ';').
    * Every attribute is kept on `Gene.extra`, so downstream code can use `gene=`, `db_xref=`,
      `eC_number=` and friends (see `vocabmap`) and not only `product=`.
    * If `fasta` is given, each CDS is translated from the genome (bacterial code 11) so that
      sequence-based backends (eggNOG-mapper) get real proteins; otherwise proteins stay empty.
    """
    from urllib.parse import unquote
    by_type = {"CDS": [], "gene": []}
    with _open(gff) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break                                   # embedded sequence section (Prokka/Bakta)
            if not line.strip() or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in by_type:
                continue
            attrs = {k: unquote(v) for k, v in
                     (kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)}
            gid = attrs.get("ID") or attrs.get("locus_tag") or f"{f[0]}_{f[3]}"
            by_type[f[2]].append(Gene(gene_id=gid, contig=f[0], start=int(f[3]), end=int(f[4]),
                                      strand=f[6] if f[6] in "+-" else "+",
                                      product=attrs.get("product", ""), extra=attrs))
    genes = by_type["CDS"] or by_type["gene"]
    genes.sort(key=lambda x: (x.contig, x.start, x.end))
    if fasta:
        _translate_from_fasta(genes, fasta)
    return genes


def _translate_from_fasta(genes, fasta):
    """Fill Gene.protein by translating each CDS from the genome FASTA (code 11, stop trimmed).
    Genes on contigs absent from the FASTA are left without a protein."""
    from Bio.Seq import Seq
    seqs = dict(read_fasta(fasta))
    for g in genes:
        s = seqs.get(g.contig)
        if s is None:
            continue
        nt = Seq(s[g.start - 1:g.end])
        if g.strand == "-":
            nt = nt.reverse_complement()
        nt = nt[:len(nt) - len(nt) % 3]
        g.protein = str(nt.translate(table=11)).rstrip("*")


def write_proteins(genes, path):
    """Write called proteins to a FASTA (for eggNOG-mapper / Pharokka input)."""
    with open(path, "w") as fh:
        for g in genes:
            if g.protein:
                fh.write(f">{g.gene_id}\n{g.protein}\n")
    return path
