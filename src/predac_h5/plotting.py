"""Figures for local PREDAC-H5 reports."""

from __future__ import annotations

from pathlib import Path
from typing import Sequence

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import networkx as nx
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from .io import SequenceRecord

VACCINE_COLOR = "#3B79A8"
VARIANT_COLOR = "#C94C3A"
SIMILAR_COLOR = "#858D8E"
NODE_COLOR = "#DB85CE"


def _save(fig, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=240, bbox_inches="tight", facecolor="white")
    fig.savefig(path.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_network(
    pair_rows: Sequence[dict],
    queries: Sequence[SequenceRecord],
    references: Sequence[SequenceRecord],
    path: Path,
    *,
    max_nodes: int = 120,
) -> None:
    query_names = [record.name for record in queries]
    reference_names = [record.name for record in references]
    reference_names = reference_names[:max_nodes]
    allowed_queries = query_names[: max(0, max_nodes - len(reference_names))]
    keep = set(allowed_queries) | set(reference_names)

    graph = nx.Graph()
    for name in allowed_queries:
        graph.add_node(name, role="query")
    for name in reference_names:
        graph.add_node(name, role="vaccine")
    for row in pair_rows:
        if (
            row["relationship"] == "Similar"
            and row["virus1"] in keep
            and row["virus2"] in keep
        ):
            graph.add_edge(
                row["virus1"],
                row["virus2"],
                relationship=row["relationship"],
            )

    fig, ax = plt.subplots(figsize=(9.2, 6.8))
    if graph.number_of_nodes() == 0:
        ax.axis("off")
        ax.text(0.5, 0.5, "No network available", ha="center")
        _save(fig, path)
        return

    position = nx.kamada_kawai_layout(graph, scale=1.0)
    nx.draw_networkx_edges(
        graph,
        position,
        edge_color=SIMILAR_COLOR,
        width=0.8,
        alpha=0.65,
        ax=ax,
    )

    for role, marker in (
        ("query", "o"),
        ("vaccine", "^"),
    ):
        nodes = [
            node for node, data in graph.nodes(data=True)
            if data.get("role") == role
        ]
        nx.draw_networkx_nodes(
            graph,
            position,
            nodelist=nodes,
            node_color=NODE_COLOR,
            node_shape=marker,
            node_size=250 if role == "query" else 330,
            linewidths=2,
            edgecolors="#707070",
            alpha=0.9,
            ax=ax,
        )

    handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="none",
            markerfacecolor=NODE_COLOR,
            markeredgecolor="#707070",
            markersize=9,
            label="Inputted strain",
        ),
        Line2D(
            [0],
            [0],
            marker="^",
            color="none",
            markerfacecolor=NODE_COLOR,
            markeredgecolor="#707070",
            markersize=10,
            label="Reference strain",
        ),
        Patch(facecolor=SIMILAR_COLOR, label="Antigenic similarity"),
    ]
    ax.legend(
        handles=handles,
        frameon=False,
        loc="upper right",
        ncol=3,
        fontsize=8,
    )
    ax.set_title("Antigenic correlation network", fontsize=11)
    ax.axis("off")
    fig.tight_layout()
    _save(fig, path)


def plot_closest_vaccines(rows: Sequence[dict], path: Path) -> None:
    selected = list(rows)
    if len(selected) > 40:
        selected = sorted(
            selected, key=lambda row: row["odds_ratio"], reverse=True
        )[:40]
    fig_height = max(3.0, 0.25 * len(selected) + 1.4)
    fig, ax = plt.subplots(figsize=(8.6, fig_height))
    labels = [row["query"] for row in selected]
    values = [row["odds_ratio"] for row in selected]
    colors = [
        VARIANT_COLOR if row["relationship"] == "Variant" else VACCINE_COLOR
        for row in selected
    ]
    positions = list(range(len(selected)))
    ax.barh(positions, values, color=colors, height=0.68)
    ax.set_yticks(positions, labels, fontsize=7)
    ax.invert_yaxis()
    ax.axvline(1.0, color="#555555", linestyle="--", linewidth=0.8)
    ax.set_xlabel("Predicted odds ratio", fontsize=9)
    ax.set_title("Closest vaccine strain for each query", fontsize=11)
    ax.text(
        1.01,
        1.01,
        "odds >= 1 indicates Variant",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=7,
        color="#666666",
    )
    for position, value in zip(positions, values):
        ax.text(value + 0.015, position, f"{value:.2f}", va="center", fontsize=6.5)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.6)
    ax.set_axisbelow(True)
    fig.tight_layout()
    _save(fig, path)


def plot_reference_fraction(rows: Sequence[dict], path: Path) -> None:
    if not rows:
        return
    fig_height = max(2.8, 0.32 * len(rows) + 1.2)
    fig, ax = plt.subplots(figsize=(8.0, fig_height))
    labels = [row["reference"] for row in rows]
    values = [100.0 * row["variant_fraction"] for row in rows]
    positions = list(range(len(rows)))
    ax.barh(positions, values, color="#3398DB", height=0.65)
    ax.set_yticks(positions, labels, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel(
        "Percentage of predicted antigenic variants to the reference strains",
        fontsize=10,
        fontweight="bold",
    )
    ax.xaxis.set_label_position("top")
    ax.xaxis.tick_top()
    for position, value in zip(positions, values):
        ax.text(
            min(value + 1.5, 96),
            position,
            f"{value:.1f}%",
            va="center",
            fontsize=6.5,
        )
    for spine in ("right",):
        ax.spines[spine].set_visible(False)
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.6)
    ax.set_axisbelow(True)
    fig.tight_layout()
    _save(fig, path)
