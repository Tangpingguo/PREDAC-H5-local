from predac_h5.io import (
    SequenceRecord,
    disambiguate_query_names,
    load_vaccines,
    read_queries,
    select_vaccines,
)


def test_csv_aliases_and_all_vaccine_selection(tmp_path):
    input_path = tmp_path / "queries.csv"
    input_path.write_text(
        "id,ha1\nquery-a,ACDEFGHIK\nquery-b,ACDEFGHIL\n",
        encoding="utf-8",
    )

    queries = read_queries(input_path)
    assert [record.name for record in queries] == ["query-a", "query-b"]
    assert len(select_vaccines(load_vaccines(), "all")) == 38


def test_query_name_matching_a_vaccine_is_disambiguated():
    records = [
        SequenceRecord("q1", "A/Turkey/Turkey/1/2005", "ACDE", "query"),
        SequenceRecord("q2", "A/chicken/Egypt/1020d/2010", "ACDE", "query"),
    ]
    result = disambiguate_query_names(
        records, ["A/Turkey/Turkey/1/2005"]
    )
    assert result[0].name == "A/Turkey/Turkey/1/2005 [2]"
    assert result[1].name == "A/chicken/Egypt/1020d/2010"
