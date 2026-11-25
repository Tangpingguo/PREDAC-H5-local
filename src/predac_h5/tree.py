"""PhyML tree generation and rendering."""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Sequence

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from Bio import Phylo

from .io import SequenceRecord


def find_phyml(executable: str | Path | None = None) -> Path:
    candidate = executable or os.environ.get("PREDAC_H5_PHYML") or "phyml"
    path = Path(candidate).expanduser()
    if path.is_file():
        return path
    located = shutil.which(str(candidate))
    if located:
        return Path(located)
    raise FileNotFoundError(
        "PhyML was not found; install it with "
        "'conda install -c bioconda phyml', set PREDAC_H5_PHYML, "
        "or use --phyml /path/to/phyml"
    )


def build_phyml_tree(
    records: Sequence[SequenceRecord],
    aligned: dict[str, str],
    executable: str | Path | None = None,
):
    if len(records) < 3:
        return None
    phyml = find_phyml(executable).resolve()
    length = len(aligned[records[0].uid])
    if any(len(aligned[record.uid]) != length for record in records):
        raise ValueError("aligned sequences must have equal length")

    with tempfile.TemporaryDirectory(prefix="predac-h5-phyml-") as temp:
        work_dir = Path(temp)
        phylip_path = work_dir / "sequences.phy"
        names = {}
        with phylip_path.open("w", encoding="utf-8") as handle:
            handle.write(f"{len(records)} {length}\n")
            for index, record in enumerate(records, start=1):
                identifier = f"s{index:04d}"
                names[identifier] = record.name
                handle.write(
                    identifier.ljust(10) + aligned[record.uid] + "\n"
                )
        completed = subprocess.run(
            [
                str(phyml),
                "-i",
                phylip_path.name,
                "-d",
                "aa",
                "-q",
                "-b",
                "0",
            ],
            cwd=work_dir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=300,
            check=False,
        )
        tree_path = work_dir / (phylip_path.name + "_phyml_tree.txt")
        if completed.returncode != 0 or not tree_path.is_file():
            message = completed.stdout.decode("utf-8", errors="replace").strip()
            raise RuntimeError(f"PhyML failed: {message or completed.returncode}")
        tree = Phylo.read(tree_path, "newick")

    for terminal in tree.get_terminals():
        terminal.name = names.get(terminal.name or "", terminal.name)
    tree.name = "PhyML maximum-likelihood tree"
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
        ax.set_title("PhyML tree of HA1 sequences", fontsize=11)
        plt.subplots_adjust(left=0.03, right=0.72, top=0.93, bottom=0.05)
        Phylo.draw(
            tree,
            axes=ax,
            do_show=False,
            label_func=(
                lambda clade: (clade.name or "") if clade.is_terminal() else ""
            ),
            label_colors={"query": "#B35C16", "vaccine": "#2D5F87"},
        )
        ax.set_xlabel("substitutions per site", fontsize=9)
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
