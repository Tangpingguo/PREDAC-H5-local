import csv
from html.parser import HTMLParser

from predac_h5.pipeline import run_batch


class _LinkCollector(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        for name, value in attrs:
            if name in {"href", "src"}:
                self.links.append(value)


def test_batch_writes_report_tables_and_figures(tmp_path):
    run_dir = run_batch(
        "examples/example_queries.fasta",
        tmp_path,
        name="example",
        vaccines="A/Turkey/Turkey/1/2005,A/Vietnam/1203/2004",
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
        "data/tree.nwk",
        "data/run_summary.json",
    ]
    for relative_path in expected:
        assert (run_dir / relative_path).is_file(), relative_path

    with (run_dir / "tables/closest_vaccine.csv").open(newline="") as handle:
        first = next(csv.DictReader(handle))
    assert first["query"] == "A/chicken/Egypt/1020d/2010"
    assert first["closest_vaccine"] == "A/Turkey/Turkey/1/2005"
    assert float(first["probability"]) == 0.046
    assert first["amino_acid_differences"] == "6"
    assert first["substitutions"] == "N43D N54D N120S T151I S235P N309S"

    parser = _LinkCollector()
    parser.feed((run_dir / "report.html").read_text(encoding="utf-8"))
    for link in parser.links:
        assert (run_dir / link).is_file(), link


def test_skip_tree_mode_has_no_broken_tree_link(tmp_path):
    run_dir = run_batch(
        "examples/example_queries.fasta",
        tmp_path,
        name="no-tree",
        vaccines="A/Turkey/Turkey/1/2005",
        skip_tree=True,
    )

    assert not (run_dir / "data/tree.nwk").exists()
    assert not (run_dir / "figures/tree.png").exists()
    report = (run_dir / "report.html").read_text(encoding="utf-8")
    assert "data/tree.nwk" not in report
    assert "figures/tree.png" not in report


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
        name="csv",
        vaccines="A/Turkey/Turkey/1/2005",
        skip_tree=True,
    )

    with (run_dir / "tables/closest_vaccine.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["query"] for row in rows] == ["short-a", "short-b"]
