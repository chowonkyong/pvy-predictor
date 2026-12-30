"""PVY lineage predictor core. No dependencies beyond the standard library.
Model: canonical 6-mer centroid + multinomial logistic regression trained on
806 high-confidence complete ORF sequences (9,183 nt), labels O, N, C,
NTN-like recombinant, N-Wi-like recombinant.
"""
import csv, glob, gzip, json, math, os

MODEL = json.load(open(os.path.join(os.path.dirname(__file__), "model.json")))
IDX = {k: i for i, k in enumerate(MODEL["kmers"])}
COMP = str.maketrans("ACGT", "TGCA")


def clean(text):
    lines = [l for l in text.splitlines() if not l.startswith(">")]
    s = "".join(lines).upper().replace("U", "T")
    return "".join(c for c in s if c in "ACGTN")


def _canon(k):
    rc = k.translate(COMP)[::-1]
    return k if k < rc else rc


def feats(s):
    v = [0.0] * len(MODEL["kmers"])
    n = 0
    for i in range(len(s) - 5):
        k = s[i:i + 6]
        if "N" in k:
            continue
        j = IDX.get(_canon(k))
        if j is not None:
            v[j] += 1
            n += 1
    if n == 0:
        return v
    v = [math.sqrt(x / n) for x in v]
    norm = math.sqrt(sum(x * x for x in v)) or 1.0
    return [x / norm for x in v]


def centroid_scores(s, labels=None):
    v = feats(s)
    return {lab: sum(a * b for a, b in zip(v, MODEL["centroids"][lab]))
            for lab in (labels or MODEL["labels"])}


def logreg_probs(s):
    v = feats(s)
    z = []
    for li in range(len(MODEL["labels"])):
        w = MODEL["logreg"]["weights"][li]
        z.append(MODEL["logreg"]["bias"][li] + sum(a * b for a, b in zip(v, w)))
    m = max(z)
    e = [math.exp(x - m) for x in z]
    t = sum(e)
    return {lab: e[i] / t for i, lab in enumerate(MODEL["labels"])}


def ancestry_pattern(s, windows=15):
    w = len(s) // windows
    pat = []
    for i in range(windows):
        sc = centroid_scores(s[i * w:(i + 1) * w], ["O", "N", "C"])
        pat.append(max(sc, key=sc.get))
    return pat


def _revcomp(s):
    return s.translate(COMP)[::-1]


def primer_check(s, primer):
    best, pos = 99, -1
    for t in (s, _revcomp(s)):
        for i in range(len(t) - len(primer) + 1):
            mm = sum(1 for a, b in zip(t[i:i + len(primer)], primer) if a != b)
            if mm < best:
                best, pos = mm, i + 1
    return {"mismatches": best, "position": pos}

# --- Extended analyses (2026-12-31): nearest genomes, country similarity,
# amino-acid variants against a cohort reference, ORF completeness. ---
_REF_DIR = os.path.dirname(os.path.abspath(__file__))
REFERENCE_ACCESSION = "MH603861.1"  # NTN-like recombinant, South Korea, potato
ORF_LENGTH = 9183
GENES = [("P1", 1, 852), ("HC-Pro", 853, 2220), ("P3", 2221, 3315),
         ("6K1", 3316, 3471), ("CI", 3472, 5373), ("6K2", 5374, 5529),
         ("VPg", 5530, 6093), ("NIa-Pro", 6094, 6825), ("NIb", 6826, 8388),
         ("CP", 8389, 9183)]
_CODON = {}
for _i, _aa in enumerate(
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"):
    _b = "TCAG"
    _CODON[_b[_i // 16] + _b[(_i // 4) % 4] + _b[_i % 4]] = _aa
_REFERENCE = None


def _load_reference():
    """Load the 806-genome cohort (sequences + metadata) once, lazily."""
    global _REFERENCE
    if _REFERENCE is not None:
        return _REFERENCE
    # Cohort sequences ship as reference_orfs_1.fasta .. _8.fasta
    # (split for upload size limits). A single reference_orfs.fasta
    # or reference_orfs.fasta.gz is also accepted.
    seq_paths = sorted(glob.glob(os.path.join(_REF_DIR, "reference_orfs_*.fasta")))
    if not seq_paths:
        single = os.path.join(_REF_DIR, "reference_orfs.fasta")
        if not os.path.exists(single):
            single = os.path.join(_REF_DIR, "reference_orfs.fasta.gz")
        seq_paths = [single]
    meta_path = os.path.join(_REF_DIR, "reference_metadata.tsv")
    if not (all(os.path.exists(p) for p in seq_paths)
            and os.path.exists(meta_path)):
        _REFERENCE = []
        return _REFERENCE
    meta = {}
    with open(meta_path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            meta[row["accession"]] = row
    records = []
    for seq_path in seq_paths:
        name, buf = None, []
        opener = gzip.open if seq_path.endswith(".gz") else open
        with opener(seq_path, "rt", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    if name:
                        records.append((name, "".join(buf)))
                    name, buf = line[1:].split()[0], []
                elif line:
                    buf.append(line.upper())
        if name:
            records.append((name, "".join(buf)))
    out = []
    for accession, seq in records:
        m = meta.get(accession, {})
        country = (m.get("country") or "").strip()
        if country in ("Korea", "Republic of Korea"):
            country = "South Korea"
        out.append({"accession": accession, "sequence": seq,
                    "lineage": m.get("lineage", ""), "country": country,
                    "host": m.get("host", ""), "feats": feats(seq)})
    _REFERENCE = out
    return out


def _ungapped_identity(query, ref):
    """Identity over the overlapping prefix, assuming both sequences
    start at ORF position 1. Returns (identity, compared_nt)."""
    n = min(len(query), len(ref))
    if n == 0:
        return 0.0, 0
    matches = sum(1 for a, b in zip(query[:n], ref[:n])
                  if a == b and a in "ACGT")
    compared = sum(1 for a, b in zip(query[:n], ref[:n])
                   if a in "ACGT" and b in "ACGT")
    return (matches / compared if compared else 0.0), compared


def nearest_genomes(s, top=5):
    """Rank cohort genomes by k-mer cosine (position independent), then
    report ungapped prefix identity for the top hits."""
    refs = _load_reference()
    if not refs:
        return []
    v = feats(s)
    scored = sorted(refs, key=lambda r: -sum(a * b for a, b in zip(v, r["feats"])))
    out = []
    for r in scored[:top]:
        cosine = sum(a * b for a, b in zip(v, r["feats"]))
        identity, compared = _ungapped_identity(s, r["sequence"])
        out.append({"accession": r["accession"], "lineage": r["lineage"],
                    "country": r["country"] or "unknown", "host": r["host"],
                    "kmer_cosine": round(cosine, 4),
                    "identity_pct": round(identity * 100, 2),
                    "compared_nt": compared})
    return out


def country_similarity(s, top=5, min_n=3):
    """Cosine to the mean k-mer profile of each country group (n>=3).
    Similarity only; not an origin claim."""
    refs = _load_reference()
    if not refs:
        return []
    groups = {}
    for r in refs:
        if r["country"]:
            groups.setdefault(r["country"], []).append(r["feats"])
    v = feats(s)
    out = []
    for country, vecs in groups.items():
        if len(vecs) < min_n:
            continue
        centroid = [sum(vec[i] for vec in vecs) / len(vecs)
                    for i in range(len(v))]
        norm = math.sqrt(sum(x * x for x in centroid)) or 1.0
        cosine = sum(a * b for a, b in zip(v, centroid)) / norm
        out.append({"country": country, "n": len(vecs),
                    "centroid_cosine": round(cosine, 4)})
    return sorted(out, key=lambda x: -x["centroid_cosine"])[:top]


def _translate(s):
    return "".join(_CODON.get(s[i:i + 3], "X")
                   for i in range(0, len(s) - 2, 3))


def aa_variants(s):
    """Amino-acid differences from the cohort reference, by gene.
    Position-wise comparison without alignment; assumes the query
    starts at ORF position 1."""
    refs = _load_reference()
    ref = next((r for r in refs if r["accession"] == REFERENCE_ACCESSION), None)
    if ref is None:
        return None
    query_aa, ref_aa = _translate(s), _translate(ref["sequence"])
    genes = []
    total = 0
    for name, start, end in GENES:
        a0, a1 = (start - 1) // 3, end // 3
        variants = []
        for pos in range(a0, min(a1, len(query_aa), len(ref_aa))):
            if query_aa[pos] != ref_aa[pos] and "X" not in (query_aa[pos], ref_aa[pos]):
                variants.append(f"{ref_aa[pos]}{pos - a0 + 1}{query_aa[pos]}")
        genes.append({"gene": name, "variant_count": len(variants),
                      "variants": variants})
        total += len(variants)
    return {"reference_accession": REFERENCE_ACCESSION,
            "reference_lineage": ref["lineage"],
            "reference_country": ref["country"],
            "compared_aa": min(len(query_aa), len(ref_aa)),
            "total_variants": total, "genes": genes,
            "note": "Position-wise comparison without alignment; assumes "
                    "the query starts at ORF position 1. Indels shift "
                    "downstream positions and inflate counts."}


def completeness(s):
    """ORF completeness check in frame 1."""
    codons = [s[i:i + 3] for i in range(0, len(s) - 2, 3)]
    internal_stops = sum(1 for c in codons[:-1] if c in ("TAA", "TAG", "TGA"))
    start_ok = s[:3] == "ATG"
    stop_ok = bool(codons) and codons[-1] in ("TAA", "TAG", "TGA")
    if len(s) >= ORF_LENGTH - 30 and start_ok and internal_stops == 0:
        verdict = "complete ORF"
    elif len(s) >= 6000 and internal_stops == 0:
        verdict = "near-complete, check termini"
    elif internal_stops > 0:
        verdict = "internal stop codons in frame 1 (fragment, frameshift or non-ORF input)"
    else:
        verdict = "fragment"
    return {"length": len(s), "expected_orf_length": ORF_LENGTH,
            "length_pct_of_orf": round(len(s) / ORF_LENGTH * 100, 1),
            "start_codon": s[:3], "start_codon_ok": start_ok,
            "terminal_codon": codons[-1] if codons else "",
            "terminal_stop_ok": stop_ok,
            "internal_stop_codons": internal_stops, "verdict": verdict}


def predict(text):
    s = clean(text)
    if len(s) < 200:
        return {"error": "Sequence too short: at least 200 nt are required.", "length": len(s)}
    probs = logreg_probs(s)
    ranked = sorted(probs, key=probs.get, reverse=True)
    cs = centroid_scores(s)
    result = {
        "length": len(s),
        "prediction": ranked[0],
        "probabilities": probs,
        "centroid_cosine": cs,
        "margin": probs[ranked[0]] - probs[ranked[1]],
        "low_similarity_warning": cs[ranked[0]] < 0.55,
        "reliability": ("full-length range" if len(s) >= 6000 else
                        "fragment, provisional" if len(s) >= 700 else
                        "short fragment, provisional"),
        "primer_forward": primer_check(s, MODEL["primers"]["forward"]),
        "primer_reverse": primer_check(s, _revcomp(MODEL["primers"]["reverse"])),
    }
    if len(s) >= 6000:
        result["ancestry_pattern_15win"] = ancestry_pattern(s)
    result["completeness"] = completeness(s)
    result["nearest_genomes"] = nearest_genomes(s)
    result["country_similarity"] = country_similarity(s)
    result["aa_variants"] = aa_variants(s)
    return result


def parse_fasta(text):
    """Return [(name, sequence_text), ...]. Raw sequence gives one record."""
    records, name, buf = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None or buf:
                records.append((name or "query", "\n".join(buf)))
            name, buf = line[1:].strip() or "query", []
        elif line:
            buf.append(line)
    if name is not None or buf:
        records.append((name or "query", "\n".join(buf)))
    return records or [("query", "")]


def predict_records(text):
    out = []
    for name, seq in parse_fasta(text):
        r = predict(seq)
        r = {"name": name, **r}
        out.append(r)
    return out


if __name__ == "__main__":
    import sys
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else sys.stdin.read()
    results = predict_records(text)
    print(json.dumps(results[0] if len(results) == 1 else results, indent=2))
