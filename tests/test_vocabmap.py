"""Tier-by-tier tests for `synnotate.vocabmap` and the `map-annotations` CLI.

No network and no real bundle: a tiny fake bundle directory (vocab/label_vocab/refseq_map/
family_map) is enough, because every tier is pure string/identifier logic over those files.

The load-bearing test is `test_fuzzy_never_maps_ftsB_onto_ftsL`: FtsL/FtsB/FtsQ differ by one
character and are DIFFERENT proteins, which is why `naming.py` uses token sets and never edit
distance. Nothing here may regress that.
"""
import json
import pytest

from synnotate import vocabmap
from synnotate.bundle import Bundle

# deliberately NO "cell division protein FtsB": the fuzzy tier must not invent it from FtsL
LABELS = [
    "cell division protein FtsL",
    "ABC transporter ATP-binding protein",
    "MFS transporter",
    "DNA polymerase III subunit beta",
    "recombinase RecA",
    "chaperonin GroEL",
    "chaperonin GroEL family protein",   # shares a canonical form with the line above
    "MAJOR_HEAD_PROTEIN",
]
SPECIAL = ["PAD", "HYP_TARGET", "CONTIG_EDGE", "OTHER", "UNKNOWN"]


@pytest.fixture
def bundle_dir(tmp_path):
    d = tmp_path / "fake_bundle"
    d.mkdir()
    (d / "config.json").write_text(json.dumps({"organism": "prokaryote", "W": 10}))
    (d / "vocab.json").write_text(json.dumps({k: i for i, k in enumerate(SPECIAL + LABELS)}))
    (d / "label_vocab.json").write_text(json.dumps({k: i for i, k in enumerate(["OTHER"] + LABELS)}))
    (d / "refseq_map.json").write_text(json.dumps(
        {"septum formation initiator FtsL": "cell division protein FtsL"}))
    (d / "family_map.json").write_text(json.dumps({
        "KO:K01990": "ABC transporter ATP-binding protein",
        "PF:MFS_1": "MFS transporter",
        "PF:PF00005": "ABC transporter ATP-binding protein",
        "EC:5.6.2.2": "DNA polymerase III subunit beta",
        "COG:L": "recombinase RecA",
        "phrog_10": "MAJOR_HEAD_PROTEIN",
        "KO:K99999": "some rare family below the frequency gate",   # NOT in label_vocab
    }))
    return str(d)


@pytest.fixture
def index(bundle_dir):
    return vocabmap.build_index(Bundle(bundle_dir))


# ----------------------------------------------------------------------------- one tier each
def test_exact_tier_label_string(index):
    assert vocabmap.match_annotation(index, "cell division protein FtsL") == \
        ("cell division protein FtsL", "exact", 1.0)


def test_exact_tier_refseq_map(index):
    lab, tier, _ = vocabmap.match_annotation(index, "septum formation initiator FtsL")
    assert (lab, tier) == ("cell division protein FtsL", "exact")


def test_canonical_tier(index):
    # the naming.py example: a wording variant with the same canonical token set
    lab, tier, _ = vocabmap.match_annotation(index, "FtsL-like putative cell division protein")
    assert (lab, tier) == ("cell division protein FtsL", "canonical")


def test_identifier_tier_ko_from_db_xref(index):
    lab, tier, _ = vocabmap.match_annotation(
        index, "hypothetical protein", {"db_xref": "KEGG:K01990,Pfam:PF99999"})
    assert (lab, tier) == ("ABC transporter ATP-binding protein", "identifier")


def test_identifier_tier_pfam_name_and_ec(index):
    assert vocabmap.match_annotation(index, "", {"Dbxref": "Pfam:MFS_1"})[:2] == \
        ("MFS transporter", "identifier")
    assert vocabmap.match_annotation(index, "", {"eC_number": "5.6.2.2"})[:2] == \
        ("DNA polymerase III subunit beta", "identifier")


def test_identifier_tier_phrog_alias(index):
    # phage bundles key family_map on `phrog_N`; a bare number is the alias
    assert vocabmap.match_annotation(index, "", {"phrog": "10"})[:2] == \
        ("MAJOR_HEAD_PROTEIN", "identifier")
    assert vocabmap.match_annotation(index, "", {"inference": "similar to AA sequence:phrog_10"})[:2] \
        == ("MAJOR_HEAD_PROTEIN", "identifier")


def test_identifier_tier_cog_category(index):
    assert vocabmap.match_annotation(index, "", {"COG_category": "LK"})[:2] == \
        ("recombinase RecA", "identifier")           # _group_key keys on the FIRST letter only


def test_identifier_resolving_off_vocabulary_family_is_other_not_a_guess(index):
    # the corpus keyed on this family but its label did not survive the frequency gate
    assert vocabmap.match_annotation(index, "hypothetical protein", {"db_xref": "KEGG:K99999"}) == \
        (None, "other", 0.0)


def test_gene_symbol_tier(index):
    lab, tier, _ = vocabmap.match_annotation(index, "hypothetical protein", {"gene": "recA_1"})
    assert (lab, tier) == ("recombinase RecA", "gene_symbol")


def test_fuzzy_tier_drops_an_ec_decoration(index):
    lab, tier, score = vocabmap.match_annotation(
        index, "DNA polymerase III subunit beta (EC 2.7.7.7)")
    assert (lab, tier) == ("DNA polymerase III subunit beta", "fuzzy")
    assert score >= 0.8


def test_unmatched_named_is_other_and_nameless_is_unknown(index):
    assert vocabmap.match_annotation(index, "some wildly unrelated widget") == (None, "other", 0.0)
    assert vocabmap.match_annotation(index, "hypothetical protein") == (None, "unknown", 0.0)
    assert vocabmap.match_annotation(index, "") == (None, "unknown", 0.0)


# --------------------------------------------------------- the rule that must never regress
def test_fuzzy_never_maps_ftsB_onto_ftsL(index):
    """FtsL/FtsB/FtsQ differ by one character and are different proteins (naming.py). No tier,
    at any threshold, may map one onto the other."""
    for thr in (0.8, 0.5, 0.1):
        lab, tier, _ = vocabmap.match_annotation(index, "cell division protein FtsB",
                                                 fuzzy_threshold=thr)
        assert (lab, tier) == (None, "other"), f"FtsB was mapped at threshold {thr}"
    assert vocabmap.fuzzy_candidates(index, "cell division protein FtsB") == []


def test_fuzzy_does_not_promote_a_generic_string_to_a_named_protein(index):
    # "cell division protein" is a subset of the FtsL label: containment must not win here
    assert vocabmap.fuzzy_candidates(index, "cell division protein") == []
    assert vocabmap.match_annotation(index, "cell division protein")[1] == "other"


def test_symbolic_tokens_ignore_case_in_an_all_caps_vocabulary(index):
    # phage labels are upper snake case, so case cannot mark identity there
    assert vocabmap.symbolic_tokens("MAJOR_HEAD_PROTEIN") == frozenset()
    assert vocabmap.symbolic_tokens("cell division protein FtsL") == frozenset({"ftsl"})
    lab, tier, _ = vocabmap.match_annotation(index, "major head protein")
    assert (lab, tier) == ("MAJOR_HEAD_PROTEIN", "canonical")


# ------------------------------------------------------------------------- whole-file summary
RECORDS = [
    {"gene_id": "g1", "annotation": "cell division protein FtsL"},                   # exact
    {"gene_id": "g2", "annotation": "FtsL-like putative cell division protein"},     # canonical
    {"gene_id": "g3", "annotation": "hypothetical protein",
     "attrs": {"db_xref": "KEGG:K01990"}},                                           # identifier
    {"gene_id": "g4", "annotation": "hypothetical protein", "attrs": {"gene": "recA"}},  # symbol
    {"gene_id": "g5", "annotation": "DNA polymerase III subunit beta (EC 2.7.7.7)"},  # fuzzy
    {"gene_id": "g6", "annotation": "some wildly unrelated widget"},                  # other
    {"gene_id": "g7", "annotation": "hypothetical protein"},                          # unknown
    {"gene_id": "g8", "annotation": "cell division protein FtsB"},                    # other
]


def test_summary_counts_add_up(index):
    assigns, summary = vocabmap.map_records(RECORDS, index)
    assert summary["n_genes"] == len(RECORDS) == len(assigns)
    assert sum(summary["tiers"].values()) == len(RECORDS)
    assert summary["n_mapped"] + summary["n_other"] + summary["n_unknown"] == len(RECORDS)
    assert summary["tiers"] == {"exact": 1, "canonical": 1, "identifier": 1, "gene_symbol": 1,
                                "fuzzy": 1, "other": 2, "unknown": 1}
    # withheld suggestions fall back to the strict verdict: g4 (no product) -> dark,
    # g5 (named, fuzzy hit withheld) -> OTHER
    assert summary["pct_dark"] == pytest.approx(100 * 2 / 8)     # g7 + g4
    assert summary["pct_other"] == pytest.approx(100 * 3 / 8)    # g6, g8 + withheld g5


def test_suggestions_are_not_applied_by_default(index):
    assigns, summary = vocabmap.map_records(RECORDS, index)
    by_id = {a["gene_id"]: a for a in assigns}
    assert by_id["g4"]["label"] == "UNKNOWN"            # no product, symbol withheld -> still dark
    assert by_id["g4"]["suggested_label"] == "recombinase RecA"
    assert by_id["g5"]["label"] == "OTHER"              # named but the fuzzy hit is withheld
    assert by_id["g5"]["suggested_label"] == "DNA polymerase III subunit beta"
    assert summary["would_add"] == {"gene_symbol": 1, "fuzzy": 1}
    assert summary["n_mapped"] == 3                     # only the three strict tiers


def test_accept_applies_the_relaxed_tiers(index):
    _, strict = vocabmap.map_records(RECORDS, index)
    assigns, relaxed = vocabmap.map_records(RECORDS, index, accept="fuzzy")
    by_id = {a["gene_id"]: a for a in assigns}
    assert by_id["g4"]["label"] == "recombinase RecA"
    assert by_id["g5"]["label"] == "DNA polymerase III subunit beta"
    assert all(a["suggested_label"] == "" for a in assigns)
    assert relaxed["n_mapped"] == strict["n_mapped"] + 2
    assert relaxed["tiers"] == strict["tiers"]          # tiers are reported either way


def test_unmapped_lists_distinct_strings_with_top_k(index):
    _, summary = vocabmap.map_records(RECORDS, index, top_k=2)
    counts = {u["annotation"]: u["count"] for u in summary["unmapped"]}
    assert counts["cell division protein FtsB"] == 1
    assert all(len(u["suggestions"]) <= 2 for u in summary["unmapped"])
    assert summary["unmapped"][0]["count"] >= summary["unmapped"][-1]["count"]   # sorted


# ----------------------------------------------------------------------------------- readers
GFF = ("##gff-version 3\n"
       "c1\tProkka\tCDS\t10\t105\t.\t+\t0\tID=P_1;gene=recA;product=hypothetical protein\n"
       "c1\tProkka\tCDS\t200\t305\t.\t-\t0\tID=P_2;product=MFS transporter\n"
       "c1\tProkka\tCDS\t400\t505\t.\t+\t0\tID=P_3;product=cell division protein FtsB\n"
       "##FASTA\n>c1\nACGT\n")


def test_read_records_keeps_gff_attributes(tmp_path):
    p = tmp_path / "in.gff"
    p.write_text(GFF)
    recs = vocabmap.read_records(str(p))
    assert [r["gene_id"] for r in recs] == ["P_1", "P_2", "P_3"]
    assert recs[0]["attrs"]["gene"] == "recA"
    assert vocabmap.sniff(str(p)) == "gff"


def test_read_records_tsv(tmp_path):
    p = tmp_path / "ann.tsv"
    p.write_text("gene_id\tannotation\ng1\tMFS transporter\n")
    assert vocabmap.read_records(str(p)) == [{"gene_id": "g1", "annotation": "MFS transporter",
                                              "attrs": {}}]


# --------------------------------------------------------------------------------------- CLI
def test_cli_map_annotations_writes_both_files(tmp_path, bundle_dir, capsys):
    from synnotate import cli
    gff = tmp_path / "in.gff"
    gff.write_text(GFF)
    out = tmp_path / "cov"
    cli.main(["map-annotations", str(gff), "--type", "prokaryote", "--bundle", bundle_dir,
              "--out", str(out)])
    report = capsys.readouterr().out
    assert "map-annotations: 3 genes" in report
    assert "only the STRICT tiers" in report and "--accept gene_symbol" in report

    rows = [l.split("\t") for l in (out.parent / "cov.mapping.tsv").read_text().splitlines()]
    assert rows[0] == ["gene_id", "annotation", "label", "tier", "score", "suggested_label"]
    assert [r[2] for r in rows[1:]] == ["UNKNOWN", "MFS transporter", "OTHER"]
    assert rows[1][5] == "recombinase RecA"           # suggestion reported, not applied
    unmapped = (out.parent / "cov.unmapped.tsv").read_text().splitlines()
    assert unmapped[0].split("\t")[:3] == ["annotation", "count", "status"]
    assert any("cell division protein FtsB" in l for l in unmapped[1:])


def test_mapping_tsv_feeds_back_into_annotate(tmp_path, bundle_dir):
    """The promise of the workflow: `<out>.mapping.tsv` can be handed straight to
    `synnotate annotate --annotations` even though it has six columns."""
    from synnotate import cli, pipeline
    from synnotate.genecall import Gene
    gff = tmp_path / "in.gff"
    gff.write_text(GFF)
    out = tmp_path / "cov"
    cli.main(["map-annotations", str(gff), "--type", "prokaryote", "--bundle", bundle_dir,
              "--out", str(out), "--accept", "gene_symbol"])
    genes = [Gene(gene_id=g, contig="c1", start=1, end=9, strand="+") for g in ("P_1", "P_2", "P_3")]
    fams = pipeline.annotate_from_tsv(genes, str(out.parent / "cov.mapping.tsv"))
    assert fams == ["recombinase RecA", "MFS transporter", "OTHER"]


def test_annotate_default_rule_is_unchanged(bundle_dir, index):
    """The default `synnotate annotate` rule stays the strict one: the suggestion tiers
    (gene_symbol, fuzzy) are NEVER applied without --accept, and GFF attributes are ignored.

    The one deliberate change is that a string which IS a vocabulary label now maps to that label.
    `pipeline._product_matcher` used to lack `naming.match_label`'s first step, so such a string was
    demoted to OTHER whenever its canonical form is shared with another label and therefore absent
    from the canonical index (485/7,688 prokaryote and 14/573 phage labels). Exact string equality
    is unambiguous, so this only recovers context the documented rule already intended."""
    from synnotate import pipeline
    b = Bundle(bundle_dir)
    strict = pipeline._product_matcher(b)
    assert strict("chaperonin GroEL") == "chaperonin GroEL"            # exact label, was OTHER
    assert strict("hypothetical protein", {"gene": "recA"}) is None    # attrs ignored by default
    assert strict("cell division protein FtsL") == "cell division protein FtsL"
    assert strict("a protein nobody has ever named this way") == "OTHER"
    assert vocabmap.match_annotation(index, "chaperonin GroEL")[:2] == ("chaperonin GroEL", "exact")
    assert pipeline._product_matcher(b, accept="gene_symbol")("hypothetical protein",
                                                              {"gene": "recA"}) == "recombinase RecA"


def test_two_column_annotation_tsv_still_works(tmp_path):
    from synnotate import pipeline
    from synnotate.genecall import Gene
    p = tmp_path / "a.tsv"
    p.write_text("g1\tMFS transporter\ng2\tchaperonin GroEL\n")
    genes = [Gene(gene_id=g, contig="c", start=1, end=9, strand="+") for g in ("g1", "g2", "g3")]
    assert pipeline.annotate_from_tsv(genes, str(p)) == ["MFS transporter", "chaperonin GroEL",
                                                         "UNKNOWN"]
