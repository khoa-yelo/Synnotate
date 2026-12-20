"""Map a user's annotation strings onto the bundle's label vocabulary -- and say how much of a
genome actually lands in it.

WHY: Synnotate predicts a gene's function from its NEIGHBOURS' *standardized* labels, so a genome
whose products are phrased differently from the training vocabulary (Prokka, Bakta, a custom
pipeline, an old RefSeq release), or that carries the function in `gene=` / `db_xref=` rather than
`product=`, silently loses its context: every unmatched neighbour collapses to OTHER or UNKNOWN
and the user is never told. This module (a) measures that loss and (b) recovers what can be
recovered WITHOUT changing the strict rule the corpus was labelled under (`naming.py`).

Tiers, strictest first:
  exact       the string is a key of `refseq_map.json`, or IS a vocabulary label    [strict]
  canonical   `naming.canonical` token-set match -- the corpus rule itself          [strict]
  identifier  KO / Pfam / PHROG / EC / COG id taken from the GFF attributes and
              resolved through `family_map.json` (the corpus `group_key` convention)[strict]
  gene_symbol a `gene=` / `Name=` symbol (ftsL) vs symbols inside vocabulary labels [suggestion]
  fuzzy       canonical-token Jaccard / containment above a threshold               [suggestion]

The strict tiers are the rule the model was trained under (or an identifier the corpus itself
keyed on), so they are safe to apply automatically. The last two are heuristics over the user's
wording: they are reported but NEVER applied unless explicitly accepted (`--accept`), so the
default behaviour of `synnotate annotate` is unchanged.

NO EDIT DISTANCE, ANYWHERE. FtsL / FtsB / FtsQ differ by one character and are different proteins
(see naming.py). `fuzzy` is a token-SET similarity, and it additionally refuses any pair whose
symbol-like tokens (gene symbols, accessions, mixed-case acronyms) are not identical, so
"cell division protein FtsB" can never be matched onto "cell division protein FtsL". Ties are
dropped rather than resolved arbitrarily, exactly as `naming.build_canonical_index` does.
"""
from __future__ import annotations
import json, os, re
from collections import Counter

from synnotate import naming

STRICT_TIERS = ("exact", "canonical", "identifier")
SUGGEST_TIERS = ("gene_symbol", "fuzzy")
TIERS = STRICT_TIERS + SUGGEST_TIERS
#: --accept level -> tiers whose label is actually applied
ACCEPT_LEVELS = {"strict": STRICT_TIERS,
                 "gene_symbol": STRICT_TIERS + ("gene_symbol",),
                 "fuzzy": STRICT_TIERS + SUGGEST_TIERS}
#: tiers that mean "no label": named but off-vocabulary -> OTHER, nothing usable -> UNKNOWN (dark)
UNMATCHED_TIERS = ("other", "unknown")
DEFAULT_FUZZY_THRESHOLD = 0.8
_SPECIAL = frozenset({"PAD", "HYP_TARGET", "CONTIG_EDGE", "OTHER", "UNKNOWN"})

_WORD = re.compile(r"[A-Za-z0-9]+")
# a classic gene symbol: three lowercase letters + a capital (+ one char): ftsL, rpoB, dnaK, secDF
_GENE_SYMBOL = re.compile(r"^[A-Za-z][a-z]{2}[A-Z][A-Za-z0-9]?$")
# mixed-case identity token (FtsL, ClpX, ATPase-like); the first letter may be either case
_MIXEDCASE = re.compile(r"^[A-Za-z][a-z]{1,5}[A-Z][A-Za-z0-9]{0,4}$")
_ACRONYM = re.compile(r"^[A-Z]{2,6}$")                 # ABC, MFS, HNH, ATP (only in a cased string)
_PAREN_EC = re.compile(r"[\(\[]\s*EC[: ]\s*[0-9][0-9.\-]*\s*[\)\]]", re.I)
_TRAILING = re.compile(r",\s*(?:partial|truncated|fragment)\s*$", re.I)
_PROKKA_PARALOG = re.compile(r"_\d+$")


# ---------------------------------------------------------------- identifiers in GFF attributes
_RE_KO = re.compile(r"\b(?:ko:)?(K\d{5})\b")
_RE_PFAM_ACC = re.compile(r"\b(PF\d{5})\b")
_RE_PHROG = re.compile(r"\bphrog[_ :]?(\d+)\b", re.I)
_RE_EC = re.compile(r"\b(\d+\.[\d\-]+\.[\d\-]+\.[\d\-]+)\b")
_RE_COG_ACC = re.compile(r"\b(COG\d{4})\b")
_ID_ATTRS = ("db_xref", "dbxref", "ec_number", "inference", "note", "ko", "kegg", "kegg_ko",
             "pfam", "phrog", "cog", "cog_category", "eggnog", "ontology_term")


def _lower_attrs(attrs):
    """Attribute dict with lowercased keys (GFF writers disagree: Dbxref/db_xref, eC_number/ec_number)."""
    return {str(k).lower(): v for k, v in (attrs or {}).items()}


def extract_identifiers(text="", attrs=None):
    """Pull family identifiers out of a GFF attribute dict (and any free text) and return them as
    `family_map.json` group_keys, most specific first: KO -> Pfam -> PHROG -> EC -> COG.

    The order mirrors `pipeline._group_key` (KO -> Pfam -> COG), the cascade that built the corpus;
    PHROG (phage bundles) and EC are inserted where they are at least as specific.

    >>> extract_identifiers(attrs={"db_xref": "KEGG:K01234,Pfam:PF00005", "eC_number": "2.7.7.6"})
    ['KO:K01234', 'PF:PF00005', 'EC:2.7.7.6']
    """
    low = _lower_attrs(attrs)
    blob = " ".join([str(text or "")] + [str(low[k]) for k in _ID_ATTRS if low.get(k)])
    out = []

    def add(key):
        if key and key not in out:
            out.append(key)

    for m in _RE_KO.finditer(blob):
        add("KO:" + m.group(1))
    for m in _RE_PFAM_ACC.finditer(blob):
        add("PF:" + m.group(1))
    # `db_xref=Pfam:MFS_1` / `pfam=MFS_1`: the shipped prokaryote bundle keys on Pfam NAMES, not
    # accessions, so pass the value through verbatim as well.
    for raw in re.findall(r"\bPfam:([A-Za-z0-9_\-]+)", blob, re.I) + [low.get("pfam", "")]:
        for v in str(raw).split(","):
            v = v.strip()
            if v and not _RE_PFAM_ACC.fullmatch(v):
                add("PF:" + v)
    for m in _RE_PHROG.finditer(blob):
        add("phrog_" + m.group(1))        # phage family_map keys; the bare number is an alias
        add(m.group(1))
    for v in str(low.get("phrog", "")).split(","):
        v = v.strip()
        if v.isdigit():
            add("phrog_" + v); add(v)
    for m in _RE_EC.finditer(blob):
        add("EC:" + m.group(1))
    for m in _RE_COG_ACC.finditer(blob):
        add("COG:" + m.group(1))
    cat = str(low.get("cog_category", "") or low.get("cog", "")).strip()
    if cat and cat[0].isalpha() and not cat.upper().startswith("COG"):
        add("COG:" + cat[0].upper())      # `_group_key` keys on the FIRST category letter only
    return out


def gene_symbol(text="", attrs=None):
    """The gene symbol a GFF declares for a gene (`gene=ftsL`, `Name=ftsL_2`), lowercased; '' if
    none. A bare symbol given as the whole annotation string ("ftsL") counts too.

    >>> gene_symbol(attrs={"gene": "ftsL_2"})
    'ftsl'
    >>> gene_symbol("ftsL")
    'ftsl'
    >>> gene_symbol("cell division protein FtsL")
    ''
    """
    low = _lower_attrs(attrs)
    for k in ("gene", "name", "gene_symbol"):
        v = str(low.get(k, "") or "").strip()
        if v:
            v = _PROKKA_PARALOG.sub("", v)
            if _GENE_SYMBOL.match(v) or v.isalnum():
                return v.lower()
    t = str(text or "").strip()
    return t.lower() if _GENE_SYMBOL.match(t) else ""


# ------------------------------------------------------------------------------- token machinery
def _tokens(s):
    """Canonical token SET of a string (`naming.canonical` is the single source of truth)."""
    return frozenset(naming.canonical(s).split())


def symbolic_tokens(raw):
    """Canonical tokens of `raw` that carry IDENTITY rather than description: gene symbols (FtsL),
    accessions (K01234, IS110, PF00005) and acronyms (ABC, MFS, HNH). These must match exactly or
    not at all -- they are what distinguishes FtsL from FtsB.

    An ALL-CAPS string (the phage vocabulary is upper snake case) carries no case signal, so the
    acronym rule is only applied to strings that actually use mixed case.

    >>> sorted(symbolic_tokens("cell division protein FtsL"))
    ['ftsl']
    >>> sorted(symbolic_tokens("MAJOR_HEAD_PROTEIN"))
    []
    """
    s = str(raw)
    cased = any(c.islower() for c in s)
    keep = _tokens(s)
    out = set()
    for t in _WORD.findall(s):
        tl = t.lower()
        if tl not in keep:
            continue                                   # dropped by canonical() as noise
        if (any(c.isdigit() for c in t) and any(c.isalpha() for c in t)) \
           or _MIXEDCASE.match(t) or (cased and _ACRONYM.match(t)):
            out.add(tl)
    return frozenset(out)


def _similarity(a, b):
    """Token-set similarity: max(Jaccard, containment).

    Containment (one side's tokens all appear in the other) is what lets "<label> subunit" or a
    product carrying an extra qualifier match, but it is 1.0 for ANY subset, so a short query
    would otherwise swallow a long, more specific label ("tail fibre protein" ->
    "COLLAR_TAIL_PROTEIN_FOR_L_SHAPED_TAIL_FIBRE_ATTACHMENT"). It therefore needs >=3 shared
    tokens and >=3 tokens on the shorter side; below that only Jaccard counts.
    """
    inter = len(a & b)
    if not inter:
        return 0.0
    jaccard = inter / len(a | b)
    smaller = min(len(a), len(b))
    contain = inter / smaller if (smaller >= 3 and inter >= 3) else 0.0
    return max(jaccard, contain)


def _clean(s):
    """Drop decorations that are not part of the function name: a trailing `(EC 1.2.3.4)` (Prokka
    writes these; the EC itself is still used by the `identifier` tier) and `, partial`.
    Used ONLY by the suggestion tiers -- the strict tiers see the string verbatim."""
    return _TRAILING.sub("", _PAREN_EC.sub(" ", str(s or ""))).strip()


# --------------------------------------------------------------------------------- bundle index
def build_index(bundle):
    """Pre-compute every lookup table the tiers need from a bundle directory (cheap: JSON + sets).

    Returns a plain dict so the matcher stays a set of functions over data, like the rest of the
    package. Keys: labels, refseq, family, canon, tokens, symbols (gene symbol -> label),
    label_symbols, postings (token -> labels).
    """
    labels = frozenset(l for l in bundle.label_vocab if l not in _SPECIAL)
    refseq = {k: v for k, v in _maybe_json(bundle.path, "refseq_map.json").items() if v in labels}
    family = _maybe_json(bundle.path, "family_map.json")
    canon = naming.build_canonical_index(labels)
    tokens = {L: _tokens(L) for L in labels}
    label_symbols = {L: symbolic_tokens(L) for L in labels}

    postings = {}
    for L, ts in tokens.items():
        for t in ts:
            postings.setdefault(t, []).append(L)
    for t in postings:
        postings[t].sort()                              # determinism

    claimed = {}
    for L in labels:
        for t in _WORD.findall(L):
            if _GENE_SYMBOL.match(t):
                claimed.setdefault(t.lower(), set()).add(L)
    # a symbol claimed by >1 label is ambiguous -> dropped, not resolved arbitrarily
    symbols = {s: next(iter(v)) for s, v in claimed.items() if len(v) == 1}

    return {"labels": labels, "refseq": refseq, "family": family, "canon": canon,
            "tokens": tokens, "label_symbols": label_symbols, "postings": postings,
            "symbols": symbols, "path": bundle.path}


def _maybe_json(path, name):
    p = os.path.join(path, name)
    return json.load(open(p)) if os.path.exists(p) else {}


def _family_lookup(index, key):
    """`family_map.json` lookup honouring the phage bundle's `phrog_N` key form (a bare PHROG
    number is an alias for it). Returns (label_or_None, found_key_or_None)."""
    fam = index["family"]
    for k in (key, "phrog_" + key if key.isdigit() else None):
        if k and k in fam:
            return fam[k], k
    return None, None


# --------------------------------------------------------------------------------- the matcher
def fuzzy_candidates(index, text, limit=5):
    """Vocabulary labels ranked by canonical-token similarity to `text`, best first.

    Only labels whose symbol-like tokens are IDENTICAL to the query's are considered (see
    `symbolic_tokens`): that is what keeps "cell division protein FtsB" away from
    "cell division protein FtsL" without ever looking at character edit distance.
    """
    q = _clean(text)
    qt = _tokens(q)
    if not qt:
        return []
    qs = symbolic_tokens(q)
    seen, scored = set(), []
    for t in qt:
        for L in index["postings"].get(t, ()):
            if L in seen:
                continue
            seen.add(L)
            if index["label_symbols"][L] != qs:
                continue                                # identity tokens must match exactly
            s = _similarity(qt, index["tokens"][L])
            if s > 0:
                scored.append((L, s))
    scored.sort(key=lambda x: (-x[1], x[0]))
    return scored[:limit]


def match_annotation(index, annotation, attrs=None, fuzzy_threshold=DEFAULT_FUZZY_THRESHOLD):
    """Map one annotation onto the vocabulary. Returns `(label_or_None, tier, score)`.

    `tier` is one of TIERS when a label was found, else 'other' (the string names something but the
    vocabulary has no entry -> OTHER token) or 'unknown' (nothing usable -> dark). The caller
    decides whether a suggestion tier may be applied; this function never does.
    """
    prod = str(annotation or "").strip()
    informative = naming.is_informative(prod)

    if informative:
        hit = index["refseq"].get(prod)
        if hit:
            return hit, "exact", 1.0
        if prod in index["labels"]:
            # the string IS a label; `naming.match_label` calls this 'exact' too
            return prod, "exact", 1.0
        hit = index["canon"].get(naming.canonical(prod))
        if hit:
            return hit, "canonical", 1.0

    for key in extract_identifiers(prod, attrs):
        lab, found = _family_lookup(index, key)
        if found is not None:
            # the corpus keyed on this family: if its label did not survive the frequency gate the
            # honest answer is OTHER, not a guess from the wording.
            return (lab, "identifier", 1.0) if lab in index["labels"] else (None, "other", 0.0)

    sym = gene_symbol(prod, attrs)
    if sym and sym in index["symbols"]:
        return index["symbols"][sym], "gene_symbol", 1.0

    cands = fuzzy_candidates(index, prod, limit=2)
    if cands and cands[0][1] >= fuzzy_threshold:
        if len(cands) == 1 or cands[1][1] < cands[0][1]:
            return cands[0][0], "fuzzy", round(cands[0][1], 4)
        # tie -> ambiguous -> no match (same policy as naming.build_canonical_index)

    return None, ("other" if informative else "unknown"), 0.0


# ------------------------------------------------------------------- whole-file coverage scoring
def map_records(records, index, accept="strict", fuzzy_threshold=DEFAULT_FUZZY_THRESHOLD, top_k=3):
    """Score a whole annotation set. `records` are dicts with `gene_id`, `annotation` and optional
    `attrs` (the GFF attribute dict).

    Returns `(assignments, summary)`:
      assignments  one dict per gene: gene_id, annotation, label (the family token the pipeline
                   will actually use: a vocabulary label, OTHER or UNKNOWN), tier, score,
                   suggested_label (filled only when a suggestion tier fired and was NOT applied)
      summary      counts per tier, % dark / % OTHER, context coverage, what --accept would add,
                   and `unmapped`: distinct unmatched strings with counts and top-k suggestions
    """
    applied_tiers = ACCEPT_LEVELS[accept]
    assignments, tiers = [], Counter()
    gain = Counter()                               # suggestion tier -> genes it WOULD add
    unmapped = {}
    cache = {}

    for r in records:
        ann = str(r.get("annotation", "") or "")
        attrs = r.get("attrs") or {}
        key = (ann, gene_symbol(ann, attrs), tuple(extract_identifiers(ann, attrs)))
        if key not in cache:
            cache[key] = match_annotation(index, ann, attrs, fuzzy_threshold)
        label, tier, score = cache[key]
        tiers[tier] += 1

        suggested = ""
        if label is not None and tier not in applied_tiers:
            gain[tier] += 1
            suggested, label = label, None             # suggestion only: not applied
        if label is not None:
            token = label
        elif tier == "other":
            token = "OTHER"                            # named (string or id) but off-vocabulary
        elif tier == "unknown":
            token = "UNKNOWN"
        else:                                          # suggestion withheld -> the strict verdict
            token = "OTHER" if naming.is_informative(ann) else "UNKNOWN"
        assignments.append({"gene_id": r.get("gene_id", ""), "annotation": ann, "label": token,
                            "tier": tier, "score": round(float(score), 4),
                            "suggested_label": suggested})

        if label is None:
            # keyed on (string, withheld suggestion): the same product string can reach a
            # different suggestion through a different `gene=`, and both need curating.
            uk = (ann, suggested)
            u = unmapped.setdefault(uk, {"annotation": ann, "count": 0, "status": tier,
                                         "suggestions": ([(suggested, score)] if suggested else
                                                         fuzzy_candidates(index, _clean(ann),
                                                                          limit=top_k))})
            u["count"] += 1

    n = len(assignments)
    mapped = sum(tiers[t] for t in TIERS if t in applied_tiers)
    summary = {
        "n_genes": n,
        "tiers": {t: tiers.get(t, 0) for t in TIERS + UNMATCHED_TIERS},
        "applied_tiers": list(applied_tiers),
        "n_mapped": mapped,
        "n_other": sum(1 for a in assignments if a["label"] == "OTHER"),
        "n_unknown": sum(1 for a in assignments if a["label"] == "UNKNOWN"),
        "accept": accept,
        "fuzzy_threshold": fuzzy_threshold,
        "would_add": dict(gain),
        "unmapped": sorted((dict(u, suggestions=u["suggestions"] or []) for u in unmapped.values()),
                           key=lambda u: (-u["count"], u["annotation"], u["status"])),
    }
    summary["pct_mapped"] = 100.0 * mapped / n if n else 0.0
    summary["pct_other"] = 100.0 * summary["n_other"] / n if n else 0.0
    summary["pct_dark"] = 100.0 * summary["n_unknown"] / n if n else 0.0
    return assignments, summary


# ------------------------------------------------------------------------------- input readers
def read_records(path, kind=None):
    """Read `(gene_id, annotation, attrs)` records from a GFF3 (CDS features, attributes kept) or
    from a `gene_id<TAB>annotation` TSV. `kind` forces 'gff'/'tsv'; otherwise it is sniffed."""
    kind = kind or sniff(path)
    if kind == "gff":
        from synnotate import genecall
        return [{"gene_id": g.gene_id, "annotation": g.product, "attrs": g.extra}
                for g in genecall.read_gff(path)]
    recs = []
    from synnotate.genecall import _open
    with _open(path) as fh:
        for i, line in enumerate(fh):
            p = line.rstrip("\n").split("\t")
            if not p or not p[0] or p[0].startswith("#"):
                continue
            if i == 0 and p[0] in ("gene_id", "locus_tag", "id"):
                continue
            recs.append({"gene_id": p[0], "annotation": p[1] if len(p) > 1 else "", "attrs": {}})
    return recs


def sniff(path):
    """'gff' or 'tsv' from the extension, falling back to the first data line's shape."""
    low = str(path).lower()
    if low.endswith(".gz"):
        low = low[:-3]
    if low.endswith((".gff", ".gff3", ".gtf")):
        return "gff"
    if low.endswith((".tsv", ".txt", ".csv")):
        return "tsv"
    from synnotate.genecall import _open
    with _open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            return "gff" if (len(f) >= 9 and f[3].isdigit() and f[4].isdigit()) else "tsv"
    return "tsv"
