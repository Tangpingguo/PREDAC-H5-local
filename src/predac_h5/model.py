"""Random forest scoring and sequence difference helpers."""

from __future__ import annotations

import json
import warnings
from pathlib import Path
from typing import Sequence

import joblib
import numpy as np

from .resources import METADATA_PATH, MODEL_PATH, require_data_file

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
MODEL_WIDTH = 324


def pad_for_model(sequence: str) -> str:
    value = sequence.strip().upper()
    if not value:
        raise ValueError("empty protein sequence")
    if len(value) > MODEL_WIDTH:
        raise ValueError(
            f"sequence length {len(value)} exceeds model width {MODEL_WIDTH}"
        )
    return value.ljust(MODEL_WIDTH, "-")


def protein_difference(seq1: str, seq2: str) -> tuple[int, list[str]]:
    if len(seq1) != len(seq2):
        raise ValueError("aligned sequences must have equal length")
    count = 0
    substitutions = []
    for index, (aa1, aa2) in enumerate(zip(seq1, seq2), start=1):
        if aa1 not in STANDARD_AA or aa2 not in STANDARD_AA:
            continue
        if aa1 != aa2:
            count += 1
            substitutions.append(f"{aa1}{index}{aa2}")
    return count, substitutions


def odds_from_probability(probability: float) -> float:
    probability = min(max(float(probability), 1e-6), 1.0 - 1e-6)
    return probability / (1.0 - probability)


class RandomForestModel:
    def __init__(self, model_path: Path | str = MODEL_PATH):
        model_path = Path(model_path)
        require_data_file(model_path)
        require_data_file(METADATA_PATH)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.model = joblib.load(model_path)
        self.metadata = json.loads(METADATA_PATH.read_text(encoding="utf-8"))
        self.feature_cols = list(self.metadata["used_feature_cols"])
        self.feature_indices = [
            int(column.split("_", 1)[1]) - 1 for column in self.feature_cols
        ]
        expected = len(self.feature_indices)
        actual = getattr(self.model, "n_features_in_", None)
        if actual != expected:
            raise RuntimeError(
                f"model expects {actual} features but metadata lists {expected}"
            )

    def pair_features(self, seq1: str, seq2: str) -> list[int]:
        aligned1 = pad_for_model(seq1)
        aligned2 = pad_for_model(seq2)
        mutations = [
            int(
                aa1 == "-"
                or aa2 == "-"
                or aa1 != aa2
            )
            for aa1, aa2 in zip(aligned1, aligned2)
        ]
        return [mutations[index] for index in self.feature_indices]

    def predict_probabilities(
        self,
        sequence_pairs: Sequence[tuple[str, str]],
        *,
        batch_size: int = 4096,
    ) -> list[float]:
        probabilities: list[float] = []
        for start in range(0, len(sequence_pairs), batch_size):
            batch = sequence_pairs[start : start + batch_size]
            matrix = np.asarray(
                [self.pair_features(seq1, seq2) for seq1, seq2 in batch],
                dtype=np.float64,
            )
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=UserWarning)
                values = self.model.predict_proba(matrix)[:, 1]
            probabilities.extend(float(value) for value in values)
        return probabilities

    def info(self) -> dict:
        return {
            "name": self.metadata.get("model_name"),
            "feature_set": self.metadata.get("feature_set_name"),
            "training_pairs": self.metadata.get("n_samples"),
            "positive_pairs": self.metadata.get("n_positive"),
            "negative_pairs": self.metadata.get("n_negative"),
            "features_used": len(self.feature_cols),
            "trees": getattr(self.model, "n_estimators", None),
            "threshold": 0.5,
            "score": "odds = p / (1 - p)",
        }
