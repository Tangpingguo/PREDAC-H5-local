import csv
import hashlib
from collections import Counter

from predac_h5.resources import LEGACY_VACCINE_ALIASES, LEGACY_VACCINE_FASTA
from predac_h5.io import (
    SequenceRecord,
    disambiguate_query_names,
    load_references,
    load_vaccines,
    read_queries,
    select_references,
    select_vaccines,
)
from predac_h5.resources import REFERENCE_PROVENANCE
import json


def test_csv_aliases_and_all_vaccine_selection(tmp_path):
    input_path = tmp_path / "queries.csv"
    input_path.write_text(
        "id,ha1\nquery-a,ACDEFGHIK\nquery-b,ACDEFGHIL\n",
        encoding="utf-8",
    )

    queries = read_queries(input_path)
    assert [record.name for record in queries] == ["query-a", "query-b"]
    assert len(select_vaccines(load_vaccines(), "all")) == 42


def test_h5nx_catalogue_preserves_legacy_records():
    references = load_references()
    vaccines = load_vaccines()

    assert len(references) == 190
    assert len(vaccines) == 42
    assert Counter(record.subtype for record in references) == {
        "H5N1": 168,
        "H5N2": 2,
        "H5N6": 12,
        "H5N8": 8,
    }
    assert {len(record.sequence) for record in references} == {324}
    assert len(select_references(references, "all")) == 190

    legacy_only = [record for record in vaccines if record.source == "legacy_H5N1"]
    assert {record.name for record in legacy_only} == {
        "A/chicken/Ghana/20/2015",
        "A/environment/Hubei/950/2013",
        "A/Cambodia/X0810301/2013",
    }
    assert all(record.role == "vaccine" for record in legacy_only)


def test_all_archived_vaccine_names_remain_selectable():
    vaccines = load_vaccines()
    with LEGACY_VACCINE_ALIASES.open(encoding="utf-8", newline="") as handle:
        legacy_names = [row["legacy_name"] for row in csv.DictReader(handle)]

    assert len(legacy_names) == 38
    selected = select_vaccines(vaccines, ",".join(legacy_names))
    assert len(selected) == 38
    assert {record.name for record in selected} >= {
        "A/chicken/Ghana/20/2015",
        "A/environment/Hubei/950/2013",
        "A/Cambodia/X0810301/2013",
        "A/Viet_Nam/1203/2004",
    }


def test_archived_vaccine_fasta_is_unchanged():
    provenance = json.loads(REFERENCE_PROVENANCE.read_text(encoding="utf-8"))
    digest = hashlib.sha256(LEGACY_VACCINE_FASTA.read_bytes()).hexdigest()
    archive = read_queries(LEGACY_VACCINE_FASTA)

    assert digest == provenance["legacy_source_sha256"]
    assert len(archive) == provenance["legacy_archived_records"] == 38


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
