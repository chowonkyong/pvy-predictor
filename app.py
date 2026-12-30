"""PVY Lineage Predictor - Streamlit app.

Run locally:   streamlit run app.py
Deploy:        Streamlit Community Cloud (main file: app.py)
Model:         canonical 6-mer centroid + logistic regression (model.json),
               trained on 806 high-confidence complete ORF sequences.
No deep-learning weights (.pkl / .pt) are needed at run time.
"""
import csv
import io
import json

import streamlit as st

from predictor import MODEL, predict_records

LABELS = MODEL["labels"]
DISPLAY = {lab: lab.replace("_", " ") for lab in LABELS}

st.set_page_config(page_title="PVY Lineage Predictor", page_icon="🥔", layout="wide")
st.title("PVY Lineage Predictor")
st.markdown(
    "Diagnostic prediction of *Potato virus Y* lineage "
    "(O, N, C, NTN-like recombinant, N-Wi-like recombinant) from a nucleotide sequence. "
    "Training cohort: 806 high-confidence complete ORF sequences (9,183 nt). "
    "Full-length group-external validation accuracy was 1.0000 "
    "(99% identity cluster, country, batch and year splits). "
    "Fragment predictions are provisional."
)

with st.sidebar:
    st.header("About")
    st.markdown(
        "**How it works.** The query is cut into overlapping 6-mers, "
        "counted, square-root transformed and compared with one centroid "
        "per lineage; a logistic regression on the same 6-mer profile "
        "gives the probabilities. No alignment and no deep-learning "
        "model file are needed.\n\n"
        "**Labels** are sequence-derived lineage labels, not serotype or "
        "phenotype, and accuracy is reproduction of the sequence-derived "
        "label rule. Logistic-regression probabilities are model scores, "
        "not calibrated confidence; read them with the centroid cosine "
        "and margin. **Primer check** is in silico only; off-target and "
        "experimental validation are still required."
    )
    st.markdown(
        "**Training counts**\n\n"
        + "\n".join(f"- {DISPLAY[k]}: {v}" for k, v in MODEL["training"]["counts"].items())
    )

example = st.selectbox(
    "Load an example (training cohort ORF)", ["(none)"] + LABELS,
    format_func=lambda x: DISPLAY.get(x, x),
)
default = ""
if example != "(none)":
    ex = MODEL["examples"][example]
    default = f">{ex['accession']} {example}\n{ex['sequence']}"

uploaded = st.file_uploader(
    "Upload a FASTA file (one or more records)", type=["fa", "fasta", "txt"]
)
text = st.text_area(
    "Or paste PVY sequence(s) (FASTA or raw, multiple records supported)",
    value=default, height=220,
)
if uploaded is not None:
    text = uploaded.read().decode("utf-8", "ignore")

if st.button("Predict lineage", type="primary") and text.strip():
    results = predict_records(text)
    rows = []
    for r in results:
        if "error" in r:
            st.error(f"{r['name']}: {r['error']}")
            continue
        rows.append(r)
        st.subheader(f"{r['name']} → {DISPLAY[r['prediction']]}")
        c1, c2, c3 = st.columns(3)
        c1.metric("Length", f"{r['length']:,} nt")
        c2.metric("Top probability", f"{max(r['probabilities'].values()) * 100:.1f}%")
        c3.metric("Margin", f"{r['margin'] * 100:.1f} pp")
        st.caption(f"Reliability: {r['reliability']}")
        if r["low_similarity_warning"]:
            st.warning(
                "Low similarity to all PVY lineage centroids. The sequence may "
                "not be PVY, or may be a divergent or novel recombinant."
            )
        table = [
            {
                "Lineage": DISPLAY[lab],
                "Probability (%)": round(p * 100, 2),
                "Centroid cosine": round(r["centroid_cosine"][lab], 3),
            }
            for lab, p in sorted(r["probabilities"].items(), key=lambda kv: -kv[1])
        ]
        st.dataframe(table, hide_index=True, width="stretch")
        st.bar_chart({row["Lineage"]: row["Probability (%)"] for row in table})
        if "ancestry_pattern_15win" in r:
            st.markdown("**Parental ancestry pattern (15 windows, 5′ to 3′)**")
            st.markdown(" ".join(f"`{w}`" for w in r["ancestry_pattern_15win"]))
        comp = r.get("completeness", {})
        if comp:
            st.markdown(
                f"**Completeness:** {comp['verdict']} "
                f"({comp['length_pct_of_orf']}% of the {comp['expected_orf_length']:,} nt ORF, "
                f"start {comp['start_codon']}, internal stops {comp['internal_stop_codons']})."
            )
        if r.get("nearest_genomes"):
            st.markdown("**Nearest reference genomes**")
            st.dataframe(
                [{"Accession": g["accession"], "Lineage": g["lineage"].replace("_", " "),
                  "Country": g["country"], "Host": g["host"],
                  "Identity (%)": g["identity_pct"]} for g in r["nearest_genomes"]],
                hide_index=True, width="stretch")
        if r.get("country_similarity"):
            st.markdown("**Country similarity** (similarity only, not origin)")
            st.markdown(", ".join(
                f"{c['country']} (n={c['n']}, {c['centroid_cosine']:.3f})"
                for c in r["country_similarity"]))
        av = r.get("aa_variants")
        if av:
            st.markdown(
                f"**Amino-acid variants vs {av['reference_accession']}** "
                f"({av['reference_lineage'].replace('_', ' ')}, {av['reference_country']}): "
                f"{av['total_variants']} total. "
                + ", ".join(f"{g['gene']} {g['variant_count']}" for g in av["genes"]))
        pf, pr = r["primer_forward"], r["primer_reverse"]
        st.markdown(
            f"**CP 95 nt primer check (in silico):** forward "
            f"`{MODEL['primers']['forward']}` {pf['mismatches']} mismatch(es) "
            f"at {pf['position']}; reverse `{MODEL['primers']['reverse']}` "
            f"{pr['mismatches']} mismatch(es) at {pr['position']}."
        )
        st.divider()

    if rows:
        buf = io.StringIO()
        writer = csv.writer(buf, delimiter="\t")
        writer.writerow(
            ["name", "length", "prediction", "top_probability", "margin",
             "reliability", "low_similarity_warning"]
            + [f"prob_{lab}" for lab in LABELS]
            + [f"cosine_{lab}" for lab in LABELS]
            + ["ancestry_pattern_15win", "completeness_verdict",
               "internal_stop_codons", "nearest_genomes",
               "country_similarity_top5", "aa_variant_total_vs_reference",
               "aa_variant_counts_by_gene"]
        )
        for r in rows:
            writer.writerow(
                [r["name"], r["length"], r["prediction"],
                 f"{max(r['probabilities'].values()):.4f}", f"{r['margin']:.4f}",
                 r["reliability"], r["low_similarity_warning"]]
                + [f"{r['probabilities'][lab]:.4f}" for lab in LABELS]
                + [f"{r['centroid_cosine'][lab]:.4f}" for lab in LABELS]
                + ["".join(r.get("ancestry_pattern_15win", [])),
                   r.get("completeness", {}).get("verdict", ""),
                   r.get("completeness", {}).get("internal_stop_codons", ""),
                   "; ".join(f"{g['accession']} {g['identity_pct']}% {g['country']}"
                             for g in r.get("nearest_genomes", [])),
                   "; ".join(f"{c['country']} {c['centroid_cosine']}"
                             for c in r.get("country_similarity", [])),
                   (r.get("aa_variants") or {}).get("total_variants", ""),
                   "; ".join(f"{g['gene']}={g['variant_count']}"
                             for g in (r.get("aa_variants") or {}).get("genes", []))]
            )
        d1, d2 = st.columns(2)
        d1.download_button("Download results (TSV)", buf.getvalue(),
                           file_name="pvy_predictions.tsv")
        d2.download_button("Download results (JSON)",
                           json.dumps(rows, indent=2),
                           file_name="pvy_predictions.json")
