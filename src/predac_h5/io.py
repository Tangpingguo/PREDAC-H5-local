"""FASTA and CSV input/output helpers."""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Iterable, Sequence

from .resources import REFERENCE_FASTA, REFERENCE_METADATA, require_data_file


@dataclass(frozen=True)
class SequenceRecord:
    uid: str
    name: str
    sequence: str
    role: str
    subtype: str = ""
    clade: str = ""
    source: str = ""
    legacy_name: str = ""
    legacy_accession: str = ""


def clean_sequence(sequence: str) -> str:
    value = re.sub(r"\s+", "", str(sequence)).upper()
    if not value:
        raise ValueError("empty protein sequence")
    return value


def display_vaccine_name(name: str) -> str:
    return re.sub(r"_[A-Z]{1,3}\d{3,7}$", "", name.strip())


def normalize_name(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", name.casefold())


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    path = Path(path)
    records: list[tuple[str, str]] = []
    name: str | None = None
    parts: list[str] = []

    with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, clean_sequence("".join(parts))))
                name = line[1:].strip()
                parts = []
            else:
                if name is None:
                    raise ValueError(f"sequence appears before a FASTA header: {path}")
                parts.append(line)

    if name is not None:
        records.append((name, clean_sequence("".join(parts))))
    if not records:
        raise ValueError(f"no FASTA records found in {path}")
    return records


def read_queries(path: str | Path) -> list[SequenceRecord]:
    path = Path(path)
    if path.suffix.lower() in {".csv", ".tsv"}:
        rows = _read_sequence_table(path)
    else:
        rows = read_fasta(path)

    used: dict[str, int] = {}
    records = []
    for index, (name, sequence) in enumerate(rows, start=1):
        label = display_vaccine_name(name) or f"query_{index}"
        count = used.get(label, 0) + 1
        used[label] = count
        if count > 1:
            label = f"{label} [{count}]"
        records.append(
            SequenceRecord(
                uid=f"q{index:05d}",
                name=label,
                sequence=clean_sequence(sequence),
                role="query",
            )
        )
    return records


def disambiguate_query_names(
    records: Sequence[SequenceRecord],
    reserved_names: Sequence[str],
) -> list[SequenceRecord]:
    used = {normalize_name(name) for name in reserved_names}
    result = []
    for record in records:
        name = record.name
        index = 2
        while normalize_name(name) in used:
            name = f"{record.name} [{index}]"
            index += 1
        used.add(normalize_name(name))
        result.append(record if name == record.name else replace(record, name=name))
    return result


def _read_sequence_table(path: Path) -> list[tuple[str, str]]:
    delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError(f"missing header in {path}")
        columns = {name.strip().casefold(): name for name in reader.fieldnames}
        name_key = next(
            (columns[key] for key in ("name", "id", "sequence_id") if key in columns),
            None,
        )
        sequence_key = next(
            (columns[key] for key in ("sequence", "seq", "ha1") if key in columns),
            None,
        )
        if name_key is None or sequence_key is None:
            raise ValueError(
                f"{path} must contain name and sequence columns"
            )
        return [
            (row[name_key].strip(), clean_sequence(row[sequence_key]))
            for row in reader
            if row.get(name_key) and row.get(sequence_key)
        ]


def load_references() -> list[SequenceRecord]:
    fasta_rows = read_fasta(require_data_file(REFERENCE_FASTA))
    metadata_path = require_data_file(REFERENCE_METADATA)
    with metadata_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError(f"missing header in {metadata_path}")
        columns = {name.strip().casefold(): name for name in reader.fieldnames}
        required = {
            header: columns.get(header)
            for header in (
                "virus",
                "subtype",
                "clade",
                "is_vaccine",
                "source",
                "legacy_name",
                "legacy_accession",
            )
        }
        if any(column is None for column in required.values()):
            raise ValueError(
                f"{metadata_path} does not contain the expected columns"
            )
        metadata_rows = list(reader)

    if len(fasta_rows) != len(metadata_rows):
        raise ValueError(
            f"{len(metadata_rows)} metadata rows but "
            f"{len(fasta_rows)} reference FASTA records"
        )

    records = []
    seen_names = set()
    for index, ((fasta_name, sequence), row) in enumerate(
        zip(fasta_rows, metadata_rows), start=1
    ):
        name = row[required["virus"]].strip()
        if name != fasta_name:
            raise ValueError(
                "reference metadata and FASTA records are not in the same order: "
                f"{name!r} != {fasta_name!r}"
            )
        key = normalize_name(name)
        if key in seen_names:
            raise ValueError(f"duplicate reference name: {name}")
        seen_names.add(key)

        subtype = row[required["subtype"]].strip().rstrip("|")
        clade = row[required["clade"]].strip()
        vaccine_value = row[required["is_vaccine"]].strip()
        if vaccine_value not in {"0", "1"}:
            raise ValueError(
                f"invalid is_vaccine value for {name}: {vaccine_value!r}"
            )
        if not subtype:
            raise ValueError(f"missing subtype for {name}")
        if not clade:
            raise ValueError(f"missing clade for {name}")
        is_vaccine = vaccine_value == "1"
        records.append(
            SequenceRecord(
                uid=f"{'v' if is_vaccine else 'r'}{index:05d}",
                name=display_vaccine_name(name),
                sequence=clean_sequence(sequence),
                role="vaccine" if is_vaccine else "reference",
                subtype=subtype,
                clade=clade,
                source=row[required["source"]].strip(),
                legacy_name=row[required["legacy_name"]].strip(),
                legacy_accession=row[required["legacy_accession"]].strip(),
            )
        )
    return records


def load_vaccines() -> list[SequenceRecord]:
    return [record for record in load_references() if record.role == "vaccine"]


def write_fasta(path: Path, records: Iterable[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), 70):
                handle.write(sequence[start : start + 70] + "\n")


def select_vaccines(
    vaccines: Sequence[SequenceRecord], requested: str | None
) -> list[SequenceRecord]:
    return select_records(vaccines, requested, kind="vaccine")


def select_references(
    references: Sequence[SequenceRecord], requested: str | None
) -> list[SequenceRecord]:
    return select_records(references, requested, kind="reference")


def select_records(
    records: Sequence[SequenceRecord],
    requested: str | None,
    *,
    kind: str,
) -> list[SequenceRecord]:
    if not requested or requested.strip().casefold() == "auto":
        return []
    if requested.strip().casefold() == "all":
        return list(records)

    lookup = {normalize_name(record.name): record for record in records}
    for record in records:
        if record.legacy_name:
            lookup.setdefault(normalize_name(record.legacy_name), record)
    selected = []
    seen = set()
    for token in requested.split(","):
        key = normalize_name(token)
        if not key:
            continue
        record = lookup.get(key)
        if record is None:
            raise ValueError(f"{kind} not found: {token.strip()}")
        if record.uid not in seen:
            selected.append(record)
            seen.add(record.uid)
    if not selected:
        raise ValueError(f"no valid {kind} names were provided")
    return selected
