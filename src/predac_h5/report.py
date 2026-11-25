"""Table, JSON and legacy-format output writers."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Sequence


def write_csv(path: Path, rows: Sequence[dict], fieldnames: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    field: " ".join(map(str, row.get(field, [])))
                    if isinstance(row.get(field), list)
                    else row.get(field, "")
                    for field in fieldnames
                }
            )


def write_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )


def write_legacy_tables(
    directory: Path,
    pair_rows: Sequence[dict],
    closest: Sequence[dict],
    reference_rows: Sequence[dict],
) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / "antigenicGenetic").open("w", encoding="utf-8") as handle:
        for row in pair_rows:
            handle.write(
                "\t".join(
                    [
                        row["virus1"],
                        row["virus2"],
                        row["relationship"],
                        f"{row['odds_ratio']:.6f}",
                        *row["substitutions"],
                    ]
                )
                + "\n"
            )
    with (directory / "targetMostSimilarVaccine").open(
        "w", encoding="utf-8"
    ) as handle:
        for row in closest:
            handle.write(
                "\t".join(
                    [
                        row["query"],
                        row["closest_vaccine"],
                        row["relationship"],
                        f"{row['odds_ratio']:.6f}",
                        *row["substitutions"],
                    ]
                )
                + "\n"
            )
    with (directory / "variant2refer").open("w", encoding="utf-8") as handle:
        for row in reference_rows:
            variants = row["variant_queries"].split("; ") if row["variant_queries"] else []
            handle.write(
                "\t".join([row["reference"], *(variants or ["NO"])]) + "\n"
            )
    with (directory / "variantRatio2refer").open("w", encoding="utf-8") as handle:
        for row in reference_rows:
            handle.write(
                f"{row['reference']}\t{row['variant_fraction']:.2f}\n"
            )
