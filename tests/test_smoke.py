"""Smoke tests: the package imports standalone (no training repo) and gene-calling + feature
binning work offline. The model-inference / interpretation paths need a bundle (tested separately)."""
from synnotate import genecall, features, __version__


def test_version():
    assert __version__


def test_genecall_and_fasta(tmp_path):
    fa = tmp_path / "g.fa"
    seq = "".join("ATG" + "GCA" * 200 + "TAA" for _ in range(3))
    fa.write_text(">c1\n" + seq + "\n")
    genes = genecall.call_genes(str(fa), phage=False)
    assert len(genes) >= 1
    assert genes[0].strand in "+-"
    assert genes[0].protein


def test_features_bins():
    assert features.distance_bin(120) == features.DIST_BIN_IDX["51_200"]
    assert features.distance_bin(None) == features.DIST_BIN_IDX["edge"]
    assert features.STRAND_IDX["+"] == 0


def test_standalone_imports():
    # importing the package must not require the training repo (cohyp)
    import sys
    import synnotate.model, synnotate.context, synnotate.interpret, synnotate.bundle, synnotate.pipeline  # noqa
    assert "cohyp" not in sys.modules


def test_phage_genecall(tmp_path):
    # pyrodigal-gv is a core dependency now: phage gene-calling must work out of the box
    fa = tmp_path / "p.fa"
    fa.write_text(">p1\n" + "".join("ATG" + "GCA" * 200 + "TAA" for _ in range(3)) + "\n")
    assert len(genecall.call_genes(str(fa), phage=True)) >= 1


def test_read_gff_ncbi_style(tmp_path):
    # NCBI/RefSeq GFFs have a `gene` AND a `CDS` line per locus, URL-encoded attributes, and
    # (Prokka/Bakta) an embedded ##FASTA section. Each locus must appear exactly once.
    seq = "ATG" + "GCA" * 30 + "TAA"                      # 32 codons incl. stop
    contig = "N" * 9 + seq + "N" * 20
    gff = tmp_path / "ncbi.gff"
    gff.write_text(
        "##gff-version 3\n"
        "c1\tRefSeq\tregion\t1\t200\t.\t+\t.\tID=c1:1..200\n"
        "c1\tRefSeq\tgene\t10\t105\t.\t+\t.\tID=gene-A;locus_tag=A\n"
        "c1\tProtein Homology\tCDS\t10\t105\t.\t+\t0\tID=cds-WP_1.1;Parent=gene-A;"
        "product=peptidoglycan D%2CD-transpeptidase FtsI\n"
        "##FASTA\n>c1\nACGT\n")
    fa = tmp_path / "g.fna"
    fa.write_text(">c1 test\n" + contig + "\n")
    genes = genecall.read_gff(str(gff), str(fa))
    assert [g.gene_id for g in genes] == ["cds-WP_1.1"]
    assert genes[0].product == "peptidoglycan D,D-transpeptidase FtsI"
    assert genes[0].protein == "M" + "A" * 30


def test_read_gff_gene_only_fallback(tmp_path):
    gff = tmp_path / "g.gff"
    gff.write_text("c1\tx\tgene\t1\t90\t.\t-\t.\tID=g1;product=thing\n")
    genes = genecall.read_gff(str(gff))
    assert [(g.gene_id, g.strand, g.protein) for g in genes] == [("g1", "-", "")]


def test_pharokka_missing_is_friendly(tmp_path):
    import pytest
    from synnotate import pipeline
    with pytest.raises(SystemExit, match="Pharokka"):
        pipeline.annotate_pharokka(str(tmp_path / "x.fa"), str(tmp_path),
                                   pharokka="definitely-not-installed-pharokka")
