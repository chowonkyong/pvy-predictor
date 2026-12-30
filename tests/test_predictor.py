import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from predictor import MODEL, predict, predict_records

def test_examples_predict_own_lineage():
    for label, ex in MODEL["examples"].items():
        r = predict(f">{ex['accession']}\n{ex['sequence']}")
        assert r["prediction"] == label, (label, r)

def test_multi_record_and_short():
    text = open(os.path.join(os.path.dirname(__file__), "..",
                             "examples", "example_sequences.fasta")).read()
    assert len(predict_records(text)) == 5
    assert "error" in predict("ACGT" * 10)

def test_extended_fields():
    ex = next(iter(MODEL["examples"].values()))
    r = predict(f">{ex['accession']}\n{ex['sequence']}")
    assert r["completeness"]["verdict"] == "complete ORF", r["completeness"]
    assert len(r["nearest_genomes"]) == 5
    assert r["nearest_genomes"][0]["identity_pct"] > 90
    assert len(r["country_similarity"]) == 5
    assert r["aa_variants"]["total_variants"] >= 0
    assert len(r["aa_variants"]["genes"]) == 10

if __name__ == "__main__":
    test_examples_predict_own_lineage()
    test_multi_record_and_short()
    test_extended_fields()
    print("all tests passed")
