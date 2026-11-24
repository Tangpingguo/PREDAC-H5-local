"""CSV, table and HTML report writers."""

from __future__ import annotations

import csv
import html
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


def _format_value(value) -> str:
    if isinstance(value, float):
        return f"{value:.4f}"
    if isinstance(value, list):
        return " ".join(str(item) for item in value)
    return str(value)


def _table(rows: Sequence[dict], columns: Sequence[str], limit: int | None = None) -> str:
    selected = rows[:limit] if limit else rows
    head = "".join(f"<th>{html.escape(column)}</th>" for column in columns)
    body = []
    for row in selected:
        cells = "".join(
            f"<td>{html.escape(_format_value(row.get(column, '')))}</td>"
            for column in columns
        )
        body.append(f"<tr>{cells}</tr>")
    return (
        "<div class='table-wrap'><table><thead><tr>"
        + head
        + "</tr></thead><tbody>"
        + "".join(body)
        + "</tbody></table></div>"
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


def write_report(
    run_dir: Path,
    *,
    run_name: str,
    summary: dict,
    closest: Sequence[dict],
    top_candidates: Sequence[dict],
    pair_rows: Sequence[dict],
    reference_rows: Sequence[dict],
    warnings: Sequence[str],
    figures: dict[str, str],
) -> Path:
    closest_columns = [
        "query",
        "closest_vaccine",
        "relationship",
        "probability",
        "odds_ratio",
        "amino_acid_differences",
        "substitutions",
    ]
    candidate_columns = [
        "query",
        "rank",
        "virus2",
        "relationship",
        "probability",
        "odds_ratio",
        "amino_acid_differences",
        "substitutions",
    ]
    pair_columns = [
        "virus1",
        "virus2",
        "relationship",
        "probability",
        "odds_ratio",
        "amino_acid_differences",
        "substitutions",
    ]
    reference_columns = [
        "reference",
        "query_count",
        "variant_count",
        "variant_fraction",
    ]

    figure_html = []
    for label, relative in figures.items():
        path = run_dir / relative
        if path.is_file():
            figure_html.append(
                "<section><h2>"
                + html.escape(label)
                + "</h2><a href='"
                + html.escape(relative)
                + "'><img src='"
                + html.escape(relative)
                + "'></a></section>"
            )

    warnings_html = ""
    if warnings:
        items = "".join(f"<li>{html.escape(item)}</li>" for item in warnings)
        warnings_html = f"<section class='notice'><h2>Warnings</h2><ul>{items}</ul></section>"

    model = summary["model"]
    tree_link = ""
    if (run_dir / "data" / "tree.nwk").is_file():
        tree_link = " | <a href='data/tree.nwk'>Newick tree</a>"
    metrics = [
        ("Queries", summary["query_count"]),
        ("Vaccine catalogue", summary["vaccine_catalogue"]),
        ("Context references", summary["context_references"]),
        ("Candidate pairs", summary["candidate_pairs"]),
        ("Variant pairs", summary["context_result_counts"].get("Variant", 0)),
        ("Similar pairs", summary["context_result_counts"].get("Similar", 0)),
    ]
    cards = "".join(
        f"<div class='card'><span>{html.escape(label)}</span><strong>{value}</strong></div>"
        for label, value in metrics
    )

    html_text = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PREDAC-H5 result: {html.escape(run_name)}</title>
<style>
:root {{ --ink:#222; --muted:#666; --line:#ddd; --orange:#d9822b; --blue:#3b79a8; }}
* {{ box-sizing:border-box; }}
body {{ margin:0; font-family:Arial,Helvetica,sans-serif; color:var(--ink); background:#f7f7f5; }}
header {{ background:white; border-bottom:1px solid var(--line); padding:30px 5vw 24px; }}
main {{ width:min(1180px,92vw); margin:24px auto 60px; }}
h1 {{ margin:0 0 8px; font-size:28px; }}
h2 {{ margin:0 0 12px; font-size:18px; }}
p {{ line-height:1.55; }}
.meta {{ color:var(--muted); font-size:13px; }}
.cards {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(150px,1fr)); gap:10px; margin:18px 0 28px; }}
.card {{ background:white; border:1px solid var(--line); padding:13px 15px; }}
.card span {{ display:block; color:var(--muted); font-size:12px; }}
.card strong {{ display:block; margin-top:4px; font-size:22px; color:var(--blue); }}
section {{ background:white; border:1px solid var(--line); padding:18px; margin:16px 0; }}
figure, section img {{ max-width:100%; height:auto; display:block; margin:0 auto; }}
.table-wrap {{ overflow-x:auto; }}
table {{ width:100%; border-collapse:collapse; font-size:12px; }}
th {{ background:#edf3f7; text-align:left; position:sticky; top:0; }}
th,td {{ border-bottom:1px solid #e7e7e7; padding:7px 8px; vertical-align:top; }}
tr:hover td {{ background:#fafafa; }}
code {{ background:#f2f2f2; padding:2px 5px; }}
.notice {{ border-left:4px solid var(--orange); }}
a {{ color:var(--blue); }}
.small {{ color:var(--muted); font-size:12px; }}
details {{ margin-top:12px; }}
</style>
</head>
<body>
<header>
<h1>PREDAC-H5 local prediction</h1>
<p>Batch comparison of H5N1 HA1 sequences with the vaccine reference catalogue.</p>
<p class="meta">Run: {html.escape(run_name)} | Completed: {html.escape(summary['completed_at'])} | Model: {html.escape(str(model['name']))}, {model['features_used']} features, {model['trees']} trees</p>
</header>
<main>
<div class="cards">{cards}</div>
{warnings_html}
{''.join(figure_html)}
<section>
<h2>Closest vaccine for each query</h2>
{_table(closest, closest_columns)}
<p class="small"><a href="tables/closest_vaccine.csv">Download as CSV</a></p>
</section>
<section>
<h2>Reference strain comparison</h2>
{_table(reference_rows, reference_columns)}
<p class="small"><a href="tables/reference_summary.csv">Download as CSV</a></p>
</section>
<section>
<h2>Top vaccine candidates</h2>
{_table(top_candidates, candidate_columns, limit=300)}
<p class="small"><a href="tables/top_vaccine_candidates.csv">All top candidates</a> |
<a href="tables/all_query_vaccine_scores.csv">All query-vaccine scores</a></p>
</section>
<section>
<h2>Pairwise antigenic relationships</h2>
{_table(pair_rows, pair_columns, limit=500)}
<p class="small"><a href="tables/antigenic_pairs.csv">Full pairwise table</a> |
<a href="data/network.graphml">GraphML network</a>{tree_link}</p>
</section>
<section>
<h2>Run summary</h2>
<p>Alignment: {html.escape(str(summary['alignment_summary']))}</p>
<p>Tree: {html.escape(str(summary['tree_method']))}</p>
<p>Odds ratio is defined as <code>p / (1 - p)</code>, where <code>p</code> is the random forest probability of an antigenic variant.</p>
<p class="small"><a href="data/run_summary.json">run_summary.json</a></p>
</section>
</main>
</body>
</html>
"""
    path = run_dir / "report.html"
    path.write_text(html_text, encoding="utf-8")
    _write_index(run_dir.parent)
    return path


def _write_index(output_root: Path) -> None:
    runs = sorted(
        (
            path for path in output_root.iterdir()
            if path.is_dir() and (path / "report.html").is_file()
        ),
        key=lambda path: path.name,
        reverse=True,
    )
    items = "".join(
        f"<li><a href='{html.escape(path.name)}/report.html'>{html.escape(path.name)}</a></li>"
        for path in runs
    )
    html_text = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PREDAC-H5 local results</title>
<style>
body {{ font-family:Arial,Helvetica,sans-serif; max-width:840px; margin:40px auto; color:#222; }}
a {{ color:#3b79a8; }} li {{ margin:8px 0; }}
</style></head><body>
<h1>PREDAC-H5 local results</h1>
<ul>{items or '<li>No completed runs.</li>'}</ul>
</body></html>
"""
    (output_root / "index.html").write_text(html_text, encoding="utf-8")
