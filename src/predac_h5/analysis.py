"""Batch comparisons against the vaccine catalogue."""

from __future__ import annotations

from collections import OrderedDict
from typing import Sequence

from .io import SequenceRecord
from .model import RandomForestModel, odds_from_probability, protein_difference


def _score_pair(
    left: SequenceRecord,
    right: SequenceRecord,
    left_sequence: str,
    right_sequence: str,
    probability: float,
) -> dict:
    difference, substitutions = protein_difference(
        left_sequence, right_sequence
    )
    return {
        "virus1": left.name,
        "virus2": right.name,
        "role1": left.role,
        "role2": right.role,
        "probability": probability,
        "odds_ratio": odds_from_probability(probability),
        "relationship": "Variant" if probability >= 0.5 else "Similar",
        "amino_acid_differences": difference,
        "substitutions": substitutions,
    }


def score_query_vaccines(
    model: RandomForestModel,
    queries: Sequence[SequenceRecord],
    vaccines: Sequence[SequenceRecord],
    aligned_queries: dict[str, str],
    aligned_vaccines: dict[str, str],
    *,
    top_n: int = 5,
) -> tuple[list[dict], list[dict], list[dict]]:
    pairs = [
        (query, vaccine)
        for query in queries
        for vaccine in vaccines
    ]
    probabilities = model.predict_probabilities(
        [
            (aligned_queries[query.uid], aligned_vaccines[vaccine.uid])
            for query, vaccine in pairs
        ]
    )

    all_candidates = []
    by_query: dict[str, list[dict]] = {}
    for (query, vaccine), probability in zip(pairs, probabilities):
        row = _score_pair(
            query,
            vaccine,
            aligned_queries[query.uid],
            aligned_vaccines[vaccine.uid],
            probability,
        )
        all_candidates.append(row)
        by_query.setdefault(query.uid, []).append(row)

    closest = []
    top_candidates = []
    for query in queries:
        rows = sorted(
            by_query[query.uid],
            key=lambda row: (
                row["probability"],
                row["amino_acid_differences"],
                row["virus2"],
            ),
        )
        best = dict(rows[0])
        best["query"] = query.name
        best["closest_vaccine"] = rows[0]["virus2"]
        closest.append(best)
        for rank, row in enumerate(rows[:top_n], start=1):
            item = dict(row)
            item["query"] = query.name
            item["rank"] = rank
            top_candidates.append(item)
    return all_candidates, closest, top_candidates


def choose_context_vaccines(
    queries: Sequence[SequenceRecord],
    vaccines: Sequence[SequenceRecord],
    closest: Sequence[dict],
    selected: Sequence[SequenceRecord],
    *,
    limit: int = 8,
) -> list[SequenceRecord]:
    if selected:
        return list(selected)

    by_name = {record.name: record for record in vaccines}
    chosen: OrderedDict[str, SequenceRecord] = OrderedDict()
    for row in closest:
        record = by_name[row["closest_vaccine"]]
        chosen.setdefault(record.uid, record)
        if len(chosen) >= limit:
            break
    return list(chosen.values())


def score_context_pairs(
    model: RandomForestModel,
    queries: Sequence[SequenceRecord],
    references: Sequence[SequenceRecord],
    aligned: dict[str, str],
) -> list[dict]:
    records = [*queries, *references]
    pairs = []
    for index, left in enumerate(records):
        for right in records[index + 1 :]:
            pairs.append((left, right))
    probabilities = model.predict_probabilities(
        [(aligned[left.uid], aligned[right.uid]) for left, right in pairs]
    )
    return [
        _score_pair(
            left,
            right,
            aligned[left.uid],
            aligned[right.uid],
            probability,
        )
        for (left, right), probability in zip(pairs, probabilities)
    ]


def reference_summary(
    queries: Sequence[SequenceRecord],
    references: Sequence[SequenceRecord],
    pair_rows: Sequence[dict],
) -> list[dict]:
    lookup = {}
    for row in pair_rows:
        lookup[frozenset((row["virus1"], row["virus2"]))] = row

    result = []
    for reference in references:
        variants = []
        for query in queries:
            row = lookup.get(frozenset((query.name, reference.name)))
            if row is not None and row["relationship"] == "Variant":
                variants.append(query.name)
        result.append(
            {
                "reference": reference.name,
                "query_count": len(queries),
                "variant_count": len(variants),
                "variant_fraction": (
                    len(variants) / len(queries) if queries else 0.0
                ),
                "variant_queries": "; ".join(variants),
            }
        )
    return result


def collect_warnings(
    queries: Sequence[SequenceRecord],
    closest: Sequence[dict],
    *,
    sequence_length: int = 320,
) -> list[str]:
    messages = []
    closest_by_query = {row["query"]: row for row in closest}
    for query in queries:
        nonstandard = sum(
            aa not in "ACDEFGHIKLMNPQRSTVWY-"
            for aa in query.sequence
        )
        if query.sequence and nonstandard / len(query.sequence) > 0.10:
            messages.append(
                f"{query.name} contains more than 10% non-standard amino acids."
            )
        row = closest_by_query[query.name]
        distance = row["amino_acid_differences"] / sequence_length
        if distance > 0.10:
            messages.append(
                f"{query.name} differs from its closest vaccine by "
                f"{distance:.1%}; interpret the prediction with caution."
            )
    return messages
