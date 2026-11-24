"""Neighbor-joining tree built from aligned HA1 sequences."""

from __future__ import annotations

from pathlib import Path
from typing import Sequence

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

from .io import SequenceRecord
from .model import STANDARD_AA


def _p_distance(seq1: str, seq2: str) -> float:
    informative = 0
    differences = 0
    for aa1, aa2 in zip(seq1, seq2):
        if aa1 in STANDARD_AA and aa2 in STANDARD_AA:
            informative += 1
            differences += int(aa1 != aa2)
    return differences / informative if informative else 1.0


def build_tree(
    records: Sequence[SequenceRecord],
    aligned: dict[str, str],
):
    if len(records) < 3:
        return None
    names = [record.name for record in records]
    matrix = []
    for row_index, left in enumerate(records):
        values = []
        for right in records[: row_index + 1]:
            values.append(
                0.0
                if left.uid == right.uid
                else _p_distance(aligned[left.uid], aligned[right.uid])
            )
        matrix.append(values)
    distance = DistanceMatrix(names, matrix)
    tree = DistanceTreeConstructor().nj(distance)
    tree.ladderize()
    tree.name = "Neighbor-joining tree from HA1 p-distances"
    return tree


def write_newick(tree, path: Path) -> None:
    if tree is not None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(tree.format("newick") + "\n", encoding="utf-8")


def draw_tree(tree, path: Path) -> None:
    if tree is None:
        return
    labels = [terminal.name or "" for terminal in tree.get_terminals()]
    height = max(3.6, 0.23 * len(labels) + 1.8)
    fig, ax = plt.subplots(figsize=(8.4, height))
    try:
        ax.set_title("Neighbor-joining tree of HA1 sequences", fontsize=11)
        plt.subplots_adjust(left=0.03, right=0.72, top=0.93, bottom=0.05)
        from Bio import Phylo

        Phylo.draw(
            tree,
            axes=ax,
            do_show=False,
            label_func=(
                lambda clade: (clade.name or "") if clade.is_terminal() else ""
            ),
            label_colors={"query": "#B35C16", "vaccine": "#2D5F87"},
        )
        ax.set_xlabel("p-distance", fontsize=9)
        ax.set_yticks([])
        ax.set_ylabel("")
        for text in ax.texts:
            text.set_fontsize(max(6.0, min(8.0, 140 / len(labels))))
        for spine in ax.spines.values():
            spine.set_color("#B5B5B5")
    except Exception:
        ax.clear()
        ax.axis("off")
        ax.text(
            0.01,
            0.99,
            tree.format("newick"),
            va="top",
            ha="left",
            family="monospace",
            fontsize=5.5,
        )
    fig.savefig(path, dpi=220, bbox_inches="tight", facecolor="white")
    fig.savefig(path.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
