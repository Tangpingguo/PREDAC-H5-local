import csv
import json
from html.parser import HTMLParser

import networkx as nx
import pytest

import predac_h5.pipeline as pipeline
from predac_h5.pipeline import run_batch


class _LinkCollector(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        for name, value in attrs:
            if name in {"href", "src"}:
                self.links.append(value)


def test_batch_writes_report_tables_and_figures(tmp_path, fake_phyml):
    run_dir = run_batch(
        "examples/example_queries.fasta",
        tmp_path / "example",
        vaccines="A/Turkey/Turkey/1/2005,A/Vietnam/1203/2004",
        phyml_executable=fake_phyml,
    )

    expected = [
        "report.html",
        "tables/closest_vaccine.csv",
        "tables/top_vaccine_candidates.csv",
        "tables/all_query_vaccine_scores.csv",
        "tables/antigenic_pairs.csv",
        "tables/reference_summary.csv",
        "figures/network.png",
        "figures/network.svg",
        "figures/closest_vaccine.png",
        "figures/closest_vaccine.svg",
        "figures/reference_fraction.png",
        "figures/reference_fraction.svg",
        "figures/tree.png",
        "figures/tree.svg",
        "data/network.graphml",
        "data/all_relationships.graphml",
        "data/tree.nwk",
        "data/run_summary.json",
        "assets/cytoscape.min.js",
        "assets/echarts.min.js",
        "assets/phyd3.min.js",
    ]
    for relative_path in expected:
        assert (run_dir / relative_path).is_file(), relative_path
    assert not (run_dir / "legacy").exists()

    with (run_dir / "tables/closest_vaccine.csv").open(newline="") as handle:
        first = next(csv.DictReader(handle))
    assert first["query"] == "A/chicken/Egypt/1020d/2010"
    assert first["closest_vaccine"] == "A/turkey/Turkey/1/2005"
    assert float(first["probability"]) == 0.046
    assert first["amino_acid_differences"] == "6"
    assert first["substitutions"] == "N43D N54D N120S T151I S235P N309S"

    parser = _LinkCollector()
    parser.feed((run_dir / "report.html").read_text(encoding="utf-8"))
    for link in parser.links:
        assert (run_dir / link).is_file(), link

    report = (run_dir / "report.html").read_text(encoding="utf-8")
    assert "Antigenic correlation network" in report
    assert "Antigenic variants to the vaccine strains" in report
    assert "Antigenic and genetic relationship" in report
    assert "The predicted closest vaccine strain" in report
    assert "Phylogenetic tree" in report
    assert "HPAI H5Nx" in report
    assert '<span style="color:#ff0000">' in report

    summary = json.loads(
        (run_dir / "data/run_summary.json").read_text(encoding="utf-8")
    )
    assert summary["reference_catalogue"] == 42
    assert summary["vaccine_catalogue"] == 42
    assert "legacy_tables" not in summary["outputs"]

    network = nx.read_graphml(run_dir / "data/network.graphml")
    assert network.number_of_edges() > 0
    assert {
        data["relationship"] for _, _, data in network.edges(data=True)
    } == {"Similar"}
    complete_network = nx.read_graphml(
        run_dir / "data/all_relationships.graphml"
    )
    assert complete_network.number_of_edges() > network.number_of_edges()


def test_skip_tree_mode_has_no_broken_tree_link(tmp_path):
    run_dir = run_batch(
        "examples/example_queries.fasta",
        tmp_path / "no-tree",
        vaccines="A/Turkey/Turkey/1/2005",
        skip_tree=True,
    )

    assert not (run_dir / "data/tree.nwk").exists()
    assert not (run_dir / "figures/tree.png").exists()
    assert not (run_dir / "legacy").exists()
    report = (run_dir / "report.html").read_text(encoding="utf-8")
    assert "data/tree.nwk" not in report
    assert "figures/tree.png" not in report


def test_existing_output_directory_is_safe_to_reuse(tmp_path):
    output_dir = tmp_path / "results"
    output_dir.mkdir()
    other_file = output_dir / "notes.txt"
    other_file.write_text("keep this", encoding="utf-8")
    (output_dir / "previous-run").mkdir()

    run_dir = run_batch("examples/example_queries.fasta", output_dir, skip_tree=True)
    assert run_dir == output_dir
    assert (output_dir / "report.html").is_file()
    assert other_file.read_text(encoding="utf-8") == "keep this"

    with pytest.raises(FileExistsError, match="output file already exists"):
        run_batch("examples/example_queries.fasta", output_dir, skip_tree=True)

    stale_tree = output_dir / "data/tree.nwk"
    stale_tree.write_text("stale", encoding="utf-8")
    run_batch("examples/example_queries.fasta", output_dir, skip_tree=True, overwrite=True)
    assert not stale_tree.exists()
    assert other_file.read_text(encoding="utf-8") == "keep this"
    assert (output_dir / "previous-run").is_dir()


def test_csv_input_runs_without_tree(tmp_path):
    input_path = tmp_path / "queries.csv"
    input_path.write_text(
        "name,sequence\n"
        "short-a,ACDEFGHIKLMNPQRSTVWYACDEFGHIKL\n"
        "short-b,ACDEFGHIKLMNPQRSTVWYACDEFGHIKM\n",
        encoding="utf-8",
    )
    run_dir = run_batch(
        input_path,
        tmp_path / "results",
        vaccines="A/Turkey/Turkey/1/2005",
        skip_tree=True,
    )

    with (run_dir / "tables/closest_vaccine.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["query"] for row in rows] == ["short-a", "short-b"]


def test_missing_phyml_fails_before_writing_results(tmp_path, monkeypatch):
    def missing(_):
        raise FileNotFoundError("PhyML was not found")

    monkeypatch.setattr(pipeline, "find_phyml", missing)
    output_root = tmp_path / "results"
    with pytest.raises(FileNotFoundError, match="PhyML"):
        run_batch(
            "examples/example_queries.fasta",
            output_root,
        )
    assert not output_root.exists()


@pytest.mark.parametrize(
    ("selection", "expected_count"), [(None, 2), ("all", 42)]
)
def test_default_and_all_vaccines_are_used_in_pairwise_analysis(
    tmp_path, selection, expected_count
):
    run_dir = run_batch(
        "examples/example_queries.fasta",
        tmp_path / "vaccines",
        vaccines=selection,
        skip_tree=True,
    )
    summary = json.loads(
        (run_dir / "data/run_summary.json").read_text(encoding="utf-8")
    )
    selected = summary["selected_vaccines"]
    assert len(selected) == expected_count
    assert summary["context_references"] == expected_count
    assert {"A/Viet_Nam/1203/2004", "A/Viet_Nam/1194/2004"} <= set(selected)
    with (run_dir / "tables/antigenic_pairs.csv").open(newline="") as handle:
        pairs = list(csv.DictReader(handle))
    reference_names = {
        row[f"virus{index}"]
        for row in pairs
        for index in (1, 2)
        if row[f"role{index}"] == "vaccine"
    }
    assert reference_names == set(selected)
    total = summary["query_count"] + expected_count
    assert len(pairs) == total * (total - 1) // 2


def test_non_vaccine_reference_is_rejected(tmp_path):
    with pytest.raises(ValueError, match="vaccine not found"):
        run_batch(
            "examples/example_queries.fasta",
            tmp_path,
            vaccines="A/goose/Omsk/0114/2020",
            skip_tree=True,
        )


def test_more_than_2000_queries_reach_alignment(tmp_path, monkeypatch):
    from predac_h5.io import SequenceRecord

    queries = [
        SequenceRecord(uid=f"q{i}", name=f"q{i}", sequence="ACDEFGHIKLMN", role="query")
        for i in range(2001)
    ]
    monkeypatch.setattr(pipeline, "read_queries", lambda _: queries)

    class ReachedAlignment(Exception):
        pass

    def check_alignment(records, *, prealigned):
        assert len(records) == 2001
        raise ReachedAlignment

    monkeypatch.setattr(pipeline, "align_records", check_alignment)
    with pytest.raises(ReachedAlignment):
        run_batch("input.fasta", tmp_path, skip_tree=True)
