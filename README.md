# PVY Lineage Predictor

Diagnostic prediction of *Potato virus Y* (PVY) lineage — O, N, C,
NTN-like recombinant and N-Wi-like recombinant — from a nucleotide
sequence, with a deployable Streamlit web app.

The model is a canonical 6-mer centroid plus multinomial logistic
regression trained on 806 high-confidence complete ORF sequences
(9,183 nt). In group-external validation (99% identity cluster, country,
submission batch and year splits) full-length accuracy was 1.0000, and
DNABERT-2 / ESM-2 embeddings did not beat this simple baseline in
the full 806-genome cohort. No deep-learning weight file
(`.pkl`, `.pt`) is needed at run time; all parameters are in
`model.json` (272 KB).

## Run the web app

Local:

```bash
pip install -r requirements.txt
streamlit run app.py
```

Deploy on Streamlit Community Cloud:

1. Push this folder to a public GitHub repository.
2. At <https://share.streamlit.io>, choose **New app**, select the
   repository and branch, and set the main file path to `app.py`.
3. Deploy. The public URL can then be cited in the manuscript together
   with the GitHub/Zenodo DOI.

## Command line

```bash
python3 predictor.py examples/example_sequences.fasta
```

`predictor.py` uses only the Python standard library. Input may be
FASTA (one or more records) or a raw sequence, at least 200 nt.
Output is JSON with the predicted lineage, per-lineage probabilities,
centroid cosines, margin, a 15-window parental ancestry pattern for
sequences of at least 6,000 nt, an in silico check of the CP 95 nt
primer pair, the five nearest reference genomes (accession, lineage,
country, host, identity), similarity to country groups, gene-wise
amino-acid variants against the Korean NTN-like reference MH603861.1,
and an ORF completeness check. The web app shows the same fields and
includes them in the TSV/JSON download.

## Repository contents

| Path | Contents |
|---|---|
| `app.py` | Streamlit web app (paste/upload, multi-record, TSV/JSON download) |
| `predictor.py` | Prediction core, standard library only, CLI included |
| `model.json` | 6-mer centroids, logistic regression weights, examples, primers |
| `requirements.txt` | `streamlit` only |
| `examples/example_sequences.fasta` | One training ORF per lineage |
| `reference_orfs_1.fasta` … `reference_orfs_8.fasta` | 806 cohort ORFs, split for upload size limits |
| `reference_metadata.tsv` | Accession, lineage, country, host for the 806 genomes |
| `tests/test_predictor.py` | Smoke tests for the prediction core |

## Validation summary

- Cohort: 1,125 complete-like records → 1,047 analysis cohort →
  807 high-confidence lineage labels → 806 complete ORF sequences.
- Labels were verified from sequence diagnostic sites and recombination
  structure, because GenBank strain annotation was unreliable
  (of 20 records annotated N-like, only 9 were pure N).
- Full-length group-external accuracy: 1.0000 for k-mer centroid,
  1-nearest-neighbour identity and logistic regression.
- Fragments degrade as expected: CP only about 0.96–0.98,
  200 nt about 0.85–0.91. Fragment predictions are provisional.
- CP 95 nt primer pair in silico coverage: 806/806 with at most
  one mismatch per primer.

## Limitations

Labels are sequence-derived lineage labels, not serotype or phenotype.
Accuracy figures measure reproduction of the sequence-derived label
rule, not agreement with independent biological typing. The primer
pair is an in silico design; off-target screening against related
potyviruses and host transcriptomes, and experimental validation,
are still required before diagnostic use. Nearest-genome identity and
amino-acid variants assume the query starts at ORF position 1 and use
position-wise comparison without alignment, so indels inflate variant
counts. Country similarity is similarity only, not an origin claim.

## Citation

Please cite the manuscript and this repository's Zenodo DOI
(to be inserted at release). See `CITATION.cff`.

## License

MIT. See `LICENSE`.
