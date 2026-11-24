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

QUERY_COLOR = "#D9822B"
VACCINE_COLOR = "#3B79A8"
VARIANT_COLOR = "#C94C3A"
SIMILAR_COLOR = "#7EA8C4"
TEXT_COLOR = "#222222"


def _save(fig, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=240, bbox_inches="tight", facecolor="white")
    fig.savefig(path.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def _vertical_positions(count: int) -> list[float]:
    if count <= 1:
        return [0.0]
    return [1.0 - 2.0 * index / (count - 1) for index in range(count)]


def plot_network(
    pair_rows: Sequence[dict],
    queries: Sequence[SequenceRecord],
    references: Sequence[SequenceRecord],
    path: Path,
    *,
    max_nodes: int = 120,
) -> None:
    query_names = [record.name for record in queries]
    reference_names = [
        record.name for record in references[:max_nodes]
    ]
    allowed_queries = query_names[: max_nodes - len(reference_names)]
    keep = set(allowed_queries) | set(reference_names)

    graph = nx.Graph()
    for name in allowed_queries:
        graph.add_node(name, role="query")
    for name in reference_names:
        graph.add_node(name, role="vaccine")
    for row in pair_rows:
        is_query_reference = row["role1"] != row["role2"]
        if (
            is_query_reference
            and row["virus1"] in keep
            and row["virus2"] in keep
        ):
            graph.add_edge(
                row["virus1"],
                row["virus2"],
                relationship=row["relationship"],
            )

    max_column = max(len(allowed_queries), len(reference_names), 1)
    fig_height = max(6.8, min(16.0, 0.22 * max_column + 2.5))
    fig, ax = plt.subplots(figsize=(9.2, fig_height))
    if graph.number_of_nodes() == 0:
        ax.axis("off")
        ax.text(0.5, 0.5, "No network available", ha="center")
        _save(fig, path)
        return

    position = {}
    for name, y in zip(allowed_queries, _vertical_positions(len(allowed_queries))):
        position[name] = (-0.72, y)
    for name, y in zip(reference_names, _vertical_positions(len(reference_names))):
        position[name] = (0.72, y)
    for relationship, color in (
        ("Similar", SIMILAR_COLOR),
        ("Variant", VARIANT_COLOR),
    ):
        edges = [
            (left, right)
            for left, right, data in graph.edges(data=True)
            if data.get("relationship") == relationship
        ]
        nx.draw_networkx_edges(
            graph,
            position,
            edgelist=edges,
            edge_color=color,
            width=1.0,
            alpha=0.72,
            ax=ax,
        )

    for role, color, marker, label in (
        ("query", QUERY_COLOR, "o", "Query"),
        ("vaccine", VACCINE_COLOR, "^", "Vaccine reference"),
    ):
        nodes = [
            node for node, data in graph.nodes(data=True)
            if data.get("role") == role
        ]
        nx.draw_networkx_nodes(
            graph,
            position,
            nodelist=nodes,
            node_color=color,
            node_shape=marker,
            node_size=130 if role == "query" else 170,
            linewidths=0.5,
            edgecolors="white",
            ax=ax,
        )

    label_size = 6.2 if max_column <= 25 else 5.5
    for name in allowed_queries:
        ax.text(
            position[name][0] - 0.05,
            position[name][1],
            name,
            ha="right",
            va="center",
            fontsize=label_size,
            color=TEXT_COLOR,
        )
    for name in reference_names:
        ax.text(
            position[name][0] + 0.05,
            position[name][1],
            name,
            ha="left",
            va="center",
            fontsize=label_size,
            color=TEXT_COLOR,
        )

    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=QUERY_COLOR,
               markeredgecolor="white", markersize=8, label="Query"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor=VACCINE_COLOR,
               markeredgecolor="white", markersize=8, label="Vaccine reference"),
        Patch(facecolor=SIMILAR_COLOR, label="Similar"),
        Patch(facecolor=VARIANT_COLOR, label="Variant"),
    ]
    ax.legend(
        handles=handles,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.065),
        ncol=4,
        fontsize=8,
    )
    ax.set_title("Antigenic relationship network", fontsize=11, pad=26)
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-1.08, 1.08)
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
    ax.barh(positions, values, color=VACCINE_COLOR, height=0.65)
    ax.set_yticks(positions, labels, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Queries predicted as variants (%)", fontsize=9)
    ax.set_title("Variant fraction against selected reference strains", fontsize=11)
    for position, value in zip(positions, values):
        ax.text(
            min(value + 1.5, 96),
            position,
            f"{value:.1f}%",
            va="center",
            fontsize=6.5,
        )
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.6)
    ax.set_axisbelow(True)
    fig.tight_layout()
    _save(fig, path)
