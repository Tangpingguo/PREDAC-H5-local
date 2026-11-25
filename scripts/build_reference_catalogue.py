#!/usr/bin/env python3
"""Build an additive H5Nx reference catalogue from curated and legacy data."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path


REFERENCE_WIDTH = 324
LEGACY_ALIASES = {
    "abhgooseqinghai1a2005": "abarheadedgooseqinghai1a2005",
    "abshongkong11612010": "abarnswallowhongkong11612010",
    "acmhongkong50522007": "acommonmagpiehongkong50522007",
    "ajwehongkong10382006": "ajapanesewhiteeyehongkong10382006",
    "ackbanglade11rs1984302011": "achickenbangladesh11rs1984302011",
}


def normalize_name(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", name.casefold())


def display_name(name: str) -> str:
    return re.sub(r"_[A-Z]{1,3}\d{3,7}$", "", name.strip())


def accession(name: str) -> str:
    match = re.search(r"_([A-Z]{1,3}\d{3,7})$", name.strip())
    return match.group(1) if match else ""


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    name = None
    parts = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(parts).upper()))
            name = line[1:].strip()
            parts = []
        elif line.strip():
            parts.append(re.sub(r"\s+", "", line))
    if name is not None:
        records.append((name, "".join(parts).upper()))
    if not records:
        raise ValueError(f"no FASTA records found in {path}")
    return records


def read_curated_metadata(path: Path) -> list[dict]:
    with path.open(encoding="gb18030", newline="") as handle:
        rows = list(csv.DictReader(handle))
        if not rows:
            raise ValueError(f"no metadata rows found in {path}")
        fieldnames = list(rows[0])
    if len(fieldnames) != 4:
        raise ValueError("curated metadata must contain exactly four columns")
    virus_column, subtype_column, clade_column, vaccine_column = fieldnames

    records = []
    for row in rows:
        vaccine_value = row[vaccine_column].strip()
        if vaccine_value not in {"", "0", "1"}:
            raise ValueError(
                f"invalid vaccine flag for {row[virus_column]}: "
                f"{vaccine_value!r}"
            )
        records.append(
            {
                "virus": row[virus_column].strip(),
                "subtype": row[subtype_column].strip().rstrip("|"),
                "clade": row[clade_column].strip(),
                "is_vaccine": int(vaccine_value == "1"),
            }
        )
    return records


def read_legacy_clades(path: Path) -> dict[str, str]:
    result = {}
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) < 3:
            raise ValueError(f"invalid legacy clade row: {line!r}")
        result[display_name(fields[0])] = fields[2].strip()
    return result


def write_fasta(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(f">{row['virus']}\n")
            sequence = row["sequence"]
            for start in range(0, len(sequence), 70):
                handle.write(sequence[start : start + 70] + "\n")


def sequence_relation(old_sequence: str, new_sequence: str) -> str:
    if old_sequence.ljust(REFERENCE_WIDTH, "-") == new_sequence:
        return "identical_324"
    return "curated_sequence_differs"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--curated-metadata", required=True, type=Path)
    parser.add_argument("--curated-fasta", required=True, type=Path)
    parser.add_argument("--legacy-vaccine-fasta", required=True, type=Path)
    parser.add_argument("--legacy-clade-map", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()

    curated_metadata = read_curated_metadata(args.curated_metadata)
    curated_fasta = read_fasta(args.curated_fasta)
    legacy_fasta = read_fasta(args.legacy_vaccine_fasta)
    legacy_clades = read_legacy_clades(args.legacy_clade_map)

    if len(curated_metadata) != len(curated_fasta):
        raise ValueError(
            f"{len(curated_metadata)} curated metadata rows but "
            f"{len(curated_fasta)} FASTA records"
        )
    if [row["virus"] for row in curated_metadata] != [
        name for name, _ in curated_fasta
    ]:
        raise ValueError("curated metadata and FASTA records are out of order")
    if any(len(sequence) != REFERENCE_WIDTH for _, sequence in curated_fasta):
        lengths = sorted({len(sequence) for _, sequence in curated_fasta})
        raise ValueError(
            f"curated references must be aligned to {REFERENCE_WIDTH} aa; "
            f"found {lengths}"
        )
    if len(legacy_fasta) != 38:
        raise ValueError(
            f"expected 38 archived vaccine records, found {len(legacy_fasta)}"
        )

    curated_by_key = {
        normalize_name(name): (name, sequence)
        for name, sequence in curated_fasta
    }
    legacy_by_canonical: dict[str, dict] = {}
    legacy_rows = []
    for raw_name, sequence in legacy_fasta:
        old_name = display_name(raw_name)
        old_key = normalize_name(old_name)
        canonical_key = LEGACY_ALIASES.get(old_key, old_key)
        hit = curated_by_key.get(canonical_key)
        clade = legacy_clades.get(old_name, "")
        if not clade:
            raise ValueError(f"missing legacy clade for {old_name}")
        legacy = {
            "legacy_name": old_name,
            "legacy_accession": accession(raw_name),
            "legacy_sequence": sequence,
            "clade": clade,
            "canonical_name": hit[0] if hit else old_name,
            "status": "matched" if hit else "legacy_only",
        }
        legacy_rows.append(legacy)
        if hit:
            legacy_by_canonical[canonical_key] = legacy

    output_rows = []
    seen = set()
    for metadata, (name, sequence) in zip(
        curated_metadata, curated_fasta
    ):
        key = normalize_name(name)
        if key in seen:
            raise ValueError(f"duplicate curated reference: {name}")
        seen.add(key)
        legacy = legacy_by_canonical.get(key)
        output_rows.append(
            {
                **metadata,
                "sequence": sequence,
                "source": (
                    "curated_2.0+legacy_H5N1"
                    if legacy
                    else "curated_2.0"
                ),
                "legacy_name": legacy["legacy_name"] if legacy else "",
                "legacy_accession": (
                    legacy["legacy_accession"] if legacy else ""
                ),
            }
        )

    for legacy in legacy_rows:
        if legacy["status"] != "legacy_only":
            continue
        key = normalize_name(legacy["legacy_name"])
        if key in seen:
            raise ValueError(
                f"legacy-only record duplicates a curated name: "
                f"{legacy['legacy_name']}"
            )
        seen.add(key)
        output_rows.append(
            {
                "virus": legacy["legacy_name"],
                "subtype": "H5N1",
                "clade": legacy["clade"],
                "is_vaccine": 1,
                "sequence": legacy["legacy_sequence"].ljust(
                    REFERENCE_WIDTH, "-"
                ),
                "source": "legacy_H5N1",
                "legacy_name": legacy["legacy_name"],
                "legacy_accession": legacy["legacy_accession"],
            }
        )

    matched = sum(row["source"].startswith("curated_2.0+") for row in output_rows)
    legacy_only = sum(row["source"] == "legacy_H5N1" for row in output_rows)
    vaccines = sum(row["is_vaccine"] for row in output_rows)
    if (len(output_rows), matched, legacy_only, vaccines) != (190, 35, 3, 42):
        raise ValueError(
            "unexpected merged catalogue counts: "
            f"records={len(output_rows)}, matched={matched}, "
            f"legacy_only={legacy_only}, vaccines={vaccines}"
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_fasta(args.output_dir / "reference_H5Nx.fasta", output_rows)
    with (args.output_dir / "reference_metadata.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(
            [
                "virus",
                "subtype",
                "clade",
                "is_vaccine",
                "source",
                "legacy_name",
                "legacy_accession",
            ]
        )
        for row in output_rows:
            writer.writerow(
                [
                    row["virus"],
                    row["subtype"],
                    row["clade"],
                    row["is_vaccine"],
                    row["source"],
                    row["legacy_name"],
                    row["legacy_accession"],
                ]
            )

    curated_sequences = {
        normalize_name(name): sequence
        for name, sequence in curated_fasta
    }
    with (args.output_dir / "legacy_vaccine_aliases.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(
            [
                "legacy_name",
                "curated_name",
                "legacy_accession",
                "clade",
                "status",
                "sequence_relation",
            ]
        )
        for legacy in legacy_rows:
            canonical_sequence = curated_sequences.get(
                normalize_name(legacy["canonical_name"])
            )
            relation = (
                sequence_relation(
                    legacy["legacy_sequence"], canonical_sequence
                )
                if canonical_sequence
                else "legacy_only_padded_324"
            )
            writer.writerow(
                [
                    legacy["legacy_name"],
                    legacy["canonical_name"],
                    legacy["legacy_accession"],
                    legacy["clade"],
                    legacy["status"],
                    relation,
                ]
            )

    digest = hashlib.sha256(args.legacy_vaccine_fasta.read_bytes()).hexdigest()
    provenance = {
        "policy": "append-only; curated records are canonical and legacy data "
        "remain available",
        "curated_source_files": [
            args.curated_metadata.name,
            args.curated_fasta.name,
        ],
        "legacy_source_file": args.legacy_vaccine_fasta.name,
        "legacy_source_sha256": digest,
        "curated_records": len(curated_fasta),
        "legacy_archived_records": len(legacy_fasta),
        "matched_legacy_records": matched,
        "legacy_only_records": legacy_only,
        "active_records": len(output_rows),
        "active_vaccines": vaccines,
        "subtype_counts": dict(
            sorted(Counter(row["subtype"] for row in output_rows).items())
        ),
    }
    (args.output_dir / "reference_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n",
        encoding="utf-8",
    )

    print(
        f"Wrote {len(output_rows)} active references "
        f"({vaccines} vaccines; {matched} legacy-matched, "
        f"{legacy_only} legacy-only)"
    )


if __name__ == "__main__":
    main()
