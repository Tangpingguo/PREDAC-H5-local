import pytest

from predac_h5.alignment import align_records, load_aligned_vaccines
from predac_h5.analysis import score_query_vaccines
from predac_h5.io import load_vaccines, read_queries
from predac_h5.model import RandomForestModel, pad_for_model


def test_known_query_finds_expected_vaccine():
    queries = read_queries("examples/example_queries.fasta")[:3]
    vaccines = load_vaccines()
    aligned_queries, _ = align_records(queries)
    aligned_queries = {
        uid: pad_for_model(sequence)
        for uid, sequence in aligned_queries.items()
    }
    aligned_vaccines = load_aligned_vaccines(vaccines)
    model = RandomForestModel()
    _, closest, top = score_query_vaccines(
        model,
        queries,
        vaccines,
        aligned_queries,
        aligned_vaccines,
        top_n=3,
    )
    assert closest[0]["query"] == "A/chicken/Egypt/1020d/2010"
    assert closest[0]["closest_vaccine"] == "A/turkey/Turkey/1/2005"
    assert closest[0]["relationship"] == "Similar"
    assert closest[0]["probability"] == 0.046
    assert closest[0]["odds_ratio"] == 0.04821802935010482
    assert closest[0]["substitutions"] == [
        "N43D",
        "N54D",
        "N120S",
        "T151I",
        "S235P",
        "N309S",
    ]
    assert closest[2]["query"] == "A/chicken/Egypt/1036/2010"
    assert closest[2]["probability"] == 0.072
    assert closest[2]["odds_ratio"] == pytest.approx(0.0775862069)
    assert closest[2]["substitutions"] == [
        "N43D",
        "N120S",
        "T151I",
        "T185A",
        "S235P",
        "N309S",
    ]
    assert len(top) == len(queries) * 3


def test_model_metadata_matches_serialized_model():
    info = RandomForestModel().info()
    assert info["name"] == "RandomForestClassifier"
    assert info["features_used"] == 128
    assert info["trees"] == 500
    assert info["training_pairs"] == 448
