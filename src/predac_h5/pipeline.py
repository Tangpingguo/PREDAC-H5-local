"""End-to-end local prediction pipeline."""

from __future__ import annotations

from collections import Counter
from datetime import datetime
from pathlib import Path

import networkx as nx

from . import __version__
from .alignment import (
    REFERENCE_ALIGNED_LENGTH,
    align_records,
    load_aligned_references,
)
from .analysis import (
    choose_context_vaccines,
    collect_warnings,
    reference_summary,
    score_context_pairs,
    score_query_vaccines,
)
from .io import (
    disambiguate_query_names,
    load_vaccines,
    read_queries,
    select_vaccines,
    write_fasta,
)
from .model import RandomForestModel, pad_for_model
from .plotting import (
    plot_closest_vaccines,
    plot_network,
    plot_reference_fraction,
)
from .report import write_csv, write_json
from .resources import ASSET_DIR
from .tree import build_phyml_tree, draw_tree, find_phyml, write_newick
from .web_report import write_report

DEFAULT_VACCINES = "A/Vietnam/1203/2004,A/Vietnam/1194/2004"
OUTPUT_FILES = (
    "report.html", "inputs/queries.fasta", "data/aligned_sequences.fasta",
    "data/network.graphml", "data/all_relationships.graphml", "data/tree.nwk",
    "data/run_summary.json", "tables/closest_vaccine.csv",
    "tables/top_vaccine_candidates.csv", "tables/all_query_vaccine_scores.csv",
    "tables/antigenic_pairs.csv", "tables/reference_summary.csv",
    *(
        f"figures/{name}.{ext}"
        for name in ("network", "closest_vaccine", "reference_fraction", "tree")
        for ext in ("png", "svg")
    ),
)


def run_batch(
    input_path: str | Path,
    output_dir: str | Path = "results",
    *,
    vaccines: str | None = None,
    top_candidates: int = 5,
    prealigned: bool = False,
    skip_tree: bool = False,
    phyml_executable: str | Path | None = None,
    max_network_nodes: int = 120,
    overwrite: bool = False,
) -> Path:
    input_path = Path(input_path).expanduser().resolve()
    run_dir = Path(output_dir).expanduser().resolve()
    run_name = run_dir.name or "results"
    output_files = [run_dir / path for path in OUTPUT_FILES]
    output_files.extend(
        run_dir / "assets" / asset.name
        for asset in ASSET_DIR.iterdir()
        if asset.is_file()
    )
    if input_path in output_files:
        raise ValueError("input file conflicts with an output file")
    conflicts = [
        path for path in output_files if path.exists() or path.is_symlink()
    ]
    if conflicts and not overwrite:
        raise FileExistsError(
            f"output file already exists: {conflicts[0]}; use -f to replace results"
        )
    if any(path.is_dir() for path in conflicts):
        raise IsADirectoryError("an output file path is an existing directory")

    queries = read_queries(input_path)
    if top_candidates < 1:
        raise ValueError("top_candidates must be at least 1")
    if max_network_nodes < 1:
        raise ValueError("max_network_nodes must be at least 1")
    vaccine_records = load_vaccines()
    queries = disambiguate_query_names(
        queries, [record.name for record in vaccine_records]
    )
    selected_vaccines = select_vaccines(
        vaccine_records, DEFAULT_VACCINES if vaccines is None else vaccines
    )

    template_aligned, alignment_methods = align_records(
        queries, prealigned=prealigned
    )
    model_aligned_queries = {
        uid: pad_for_model(sequence)
        for uid, sequence in template_aligned.items()
    }
    aligned_references = load_aligned_references(vaccine_records)
    aligned_vaccines = {
        record.uid: aligned_references[record.uid]
        for record in vaccine_records
    }
    aligned = {**aligned_references, **model_aligned_queries}

    model = RandomForestModel()
    all_candidates, closest, top_rows = score_query_vaccines(
        model,
        queries,
        vaccine_records,
        model_aligned_queries,
        aligned_vaccines,
        top_n=top_candidates,
    )
    context_references = choose_context_vaccines(
        queries,
        vaccine_records,
        closest,
        selected_vaccines,
    )
    phyml = None
    if not skip_tree and len(queries) + len(context_references) >= 3:
        phyml = find_phyml(phyml_executable)
    pair_rows = score_context_pairs(
        model, queries, context_references, aligned
    )
    reference_rows = reference_summary(
        queries, context_references, pair_rows
    )
    warnings = collect_warnings(
        queries, closest, sequence_length=REFERENCE_ALIGNED_LENGTH
    )

    tables_dir = run_dir / "tables"
    data_dir = run_dir / "data"
    figures_dir = run_dir / "figures"
    inputs_dir = run_dir / "inputs"
    if overwrite:
        for path in conflicts:
            path.unlink()
    for directory in (tables_dir, data_dir, figures_dir, inputs_dir):
        directory.mkdir(parents=True, exist_ok=True)

    write_fasta(
        inputs_dir / "queries.fasta",
        [(record.name, record.sequence) for record in queries],
    )
    write_fasta(
        data_dir / "aligned_sequences.fasta",
        [(record.name, template_aligned[record.uid]) for record in queries],
    )

    closest_fields = [
        "query",
        "closest_vaccine",
        "relationship",
        "probability",
        "odds_ratio",
        "amino_acid_differences",
        "substitutions",
    ]
    candidate_fields = [
        "query",
        "rank",
        "virus2",
        "relationship",
        "probability",
        "odds_ratio",
        "amino_acid_differences",
        "substitutions",
    ]
    all_candidate_fields = [
        "virus1",
        "virus2",
        "relationship",
        "probability",
        "odds_ratio",
        "amino_acid_differences",
        "substitutions",
    ]
    pair_fields = [
        "virus1",
        "virus2",
        "role1",
        "role2",
        "relationship",
        "probability",
        "odds_ratio",
        "amino_acid_differences",
        "substitutions",
    ]
    reference_fields = [
        "reference",
        "query_count",
        "variant_count",
        "variant_fraction",
        "variant_queries",
    ]
    write_csv(tables_dir / "closest_vaccine.csv", closest, closest_fields)
    write_csv(
        tables_dir / "top_vaccine_candidates.csv", top_rows, candidate_fields
    )
    write_csv(
        tables_dir / "all_query_vaccine_scores.csv",
        all_candidates,
        all_candidate_fields,
    )
    write_csv(tables_dir / "antigenic_pairs.csv", pair_rows, pair_fields)
    write_csv(
        tables_dir / "reference_summary.csv", reference_rows, reference_fields
    )

    all_graph = nx.Graph()
    network_graph = nx.Graph()
    for record in [*queries, *context_references]:
        attributes = {
            "role": record.role,
            "shape": "TRIANGLE" if record.role == "vaccine" else "ELLIPSE",
        }
        all_graph.add_node(record.name, **attributes)
        network_graph.add_node(record.name, **attributes)
    for row in pair_rows:
        attributes = {
            "relationship": row["relationship"],
            "probability": f"{row['probability']:.6f}",
            "odds_ratio": f"{row['odds_ratio']:.6f}",
            "amino_acid_differences": row["amino_acid_differences"],
            "substitutions": " ".join(row["substitutions"]),
        }
        all_graph.add_edge(
            row["virus1"],
            row["virus2"],
            **attributes,
        )
        if row["relationship"] == "Similar":
            network_graph.add_edge(
                row["virus1"], row["virus2"], **attributes
            )
    nx.write_graphml(network_graph, data_dir / "network.graphml")
    nx.write_graphml(
        all_graph, data_dir / "all_relationships.graphml"
    )

    tree = None
    resolved_tree_method = "not generated"
    if not skip_tree:
        tree = build_phyml_tree(
            [*queries, *context_references],
            aligned,
            executable=phyml,
        )
        if tree is not None:
            resolved_tree_method = "PhyML maximum likelihood"
        write_newick(tree, data_dir / "tree.nwk")

    plot_network(
        pair_rows,
        queries,
        context_references,
        figures_dir / "network.png",
        max_nodes=max_network_nodes,
    )
    plot_closest_vaccines(closest, figures_dir / "closest_vaccine.png")
    plot_reference_fraction(
        reference_rows, figures_dir / "reference_fraction.png"
    )
    draw_tree(tree, figures_dir / "tree.png")

    summary = {
        "software_version": __version__,
        "run_name": run_name,
        "completed_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "input_file": input_path.name,
        "query_count": len(queries),
        "reference_catalogue": len(vaccine_records),
        "vaccine_catalogue": len(vaccine_records),
        "catalogue_by_subtype": dict(
            Counter(record.subtype for record in vaccine_records)
        ),
        "selected_vaccines": [
            record.name for record in selected_vaccines
        ],
        "selected_references": [],
        "context_references": len(context_references),
        "candidate_pairs": len(all_candidates),
        "context_pairs": len(pair_rows),
        "candidate_result_counts": dict(
            Counter(row["relationship"] for row in all_candidates)
        ),
        "context_result_counts": dict(
            Counter(row["relationship"] for row in pair_rows)
        ),
        "alignment_summary": {
            "query_methods": dict(Counter(alignment_methods.values())),
            "query_model_width": REFERENCE_ALIGNED_LENGTH,
            "reference_method": "packaged 324-column aligned sequences",
        },
        "tree_method": resolved_tree_method,
        "model": model.info(),
        "warnings": warnings,
        "outputs": {
            "report": "report.html",
            "closest_vaccine": "tables/closest_vaccine.csv",
            "pairwise_relationships": "tables/antigenic_pairs.csv",
            "network": "data/network.graphml",
            "all_relationships": "data/all_relationships.graphml",
            "tree": "data/tree.nwk" if tree is not None else None,
            "figures": "figures/",
        },
    }
    write_json(data_dir / "run_summary.json", summary)
    write_report(
        run_dir,
        run_name=run_name,
        summary=summary,
        closest=closest,
        pair_rows=pair_rows,
        reference_rows=reference_rows,
        warnings=warnings,
        max_network_nodes=max_network_nodes,
    )
    return run_dir
