"""Interactive result page styled after the PREDAV-H5 website."""

from __future__ import annotations

import html
import json
import re
import shutil
from io import StringIO
from pathlib import Path
from typing import Sequence

from Bio import Phylo

from .resources import ASSET_DIR


_EPITOPE_COLORS = {
    "A": "#ff0000",
    "B": "#00ff00",
    "C": "#0000ff",
    "D": "#ff8000",
    "E": "#00ffff",
}
_EPITOPE_SITES = {
    "A": (
        "115 117 118 120 121 125 126 127 128 129 131 133 134 136 137 "
        "138 139 140 141 142 144 146 148 164 165 252"
    ),
    "B": (
        "123 124 151 152 153 154 155 156 159 160 161 182 183 184 185 "
        "186 188 189 190 192 193 194 195"
    ),
    "C": (
        "34 35 36 37 38 40 43 44 45 269 270 272 273 275 276 277 282 "
        "291 294 296 297 301 302 304 305 307 308 309 310"
    ),
    "D": (
        "88 94 95 96 97 110 113 114 162 163 167 168 169 170 171 173 "
        "178 197 199 203 204 205 208 209 210 211 212 213 214 215 217 "
        "219 222 223 224 225 227 234 235 236 238 240 242 244"
    ),
    "E": "48 50 53 54 66 69 71 72 73 74 80 83 84 86 102 256 257 258 262 263",
}
_SITE_COLORS = {
    int(site): _EPITOPE_COLORS[group]
    for group, sites in _EPITOPE_SITES.items()
    for site in sites.split()
}
_AA_SUBSTITUTION = re.compile(r"^[A-Z](\d+)[A-Z]$")


def _escape(value: object) -> str:
    return html.escape(str(value))


def _json_for_script(value: object) -> str:
    return json.dumps(value, ensure_ascii=False).replace("</", "<\\/")


def _substitutions_html(substitutions: Sequence[str]) -> str:
    parts = []
    for substitution in substitutions:
        match = _AA_SUBSTITUTION.fullmatch(substitution)
        color = _SITE_COLORS.get(int(match.group(1))) if match else None
        text = _escape(substitution)
        if color:
            parts.append(f'<span style="color:{color}">{text}</span>')
        else:
            parts.append(text)
    return " ".join(parts)


def _table_block(
    table_id: str,
    headers: Sequence[str],
    rows: Sequence[Sequence[str]],
    *,
    page_size: int = 10,
) -> str:
    head = "".join(f"<th>{_escape(header)}</th>" for header in headers)
    body = "".join(
        "<tr>" + "".join(f"<td>{cell}</td>" for cell in row) + "</tr>"
        for row in rows
    )
    return f"""
    <div class="data-table" data-page-size="{page_size}">
      <div class="table-tools">
        <label>Search: <input type="search" class="table-search"></label>
        <span class="table-count"></span>
      </div>
      <div class="table-scroll">
        <table id="{_escape(table_id)}">
          <thead><tr>{head}</tr></thead>
          <tbody>{body}</tbody>
        </table>
      </div>
      <div class="table-pager">
        <button type="button" class="page-prev">Previous</button>
        <span class="page-info"></span>
        <button type="button" class="page-next">Next</button>
      </div>
    </div>
    """


def _network_elements(
    pair_rows: Sequence[dict],
    *,
    max_nodes: int,
) -> tuple[list[dict], bool]:
    roles: dict[str, str] = {}
    for row in pair_rows:
        roles.setdefault(row["virus1"], row["role1"])
        roles.setdefault(row["virus2"], row["role2"])
    if len(roles) > max_nodes:
        return [], True

    elements = [
        {
            "data": {"id": name},
            "classes": "TRIANGLE"
            if role in {"vaccine", "reference"}
            else "ELLIPSE",
        }
        for name, role in roles.items()
    ]
    for index, row in enumerate(
        (row for row in pair_rows if row["relationship"] == "Similar"),
        start=1,
    ):
        elements.append(
            {
                "data": {
                    "id": f"edge-{index}",
                    "source": row["virus1"],
                    "target": row["virus2"],
                    "odds": f"{row['odds_ratio']:.6f}",
                }
            }
        )
    return elements, False


def _bar_data(reference_rows: Sequence[dict]) -> dict:
    ordered = list(reversed(reference_rows))
    return {
        "labels": [row["reference"] for row in ordered],
        "values": [int(row["variant_fraction"] * 100) for row in ordered],
    }


def _tree_newick(run_dir: Path) -> str:
    path = run_dir / "data" / "tree.nwk"
    if not path.is_file():
        return ""
    tree = Phylo.read(StringIO(path.read_text(encoding="utf-8")), "newick")
    for terminal in tree.get_terminals():
        terminal.name = re.sub(r"[^A-Za-z0-9_./-]", "", terminal.name or "")
    return tree.format("newick").strip()


def _epitope_legend() -> str:
    items = "".join(
        f'<span class="legend-item"><i style="background:{color}"></i>{group}</span>'
        for group, color in _EPITOPE_COLORS.items()
    )
    return (
        '<div class="epitope-legend"><strong>Genetic difference on epitope</strong>'
        f"{items}</div>"
    )


def _closest_table(closest: Sequence[dict]) -> str:
    rows = [
        [
            _escape(row["query"]),
            _escape(row["closest_vaccine"]),
            _escape(row["relationship"]),
            f"{row['odds_ratio']:.6f}",
            _substitutions_html(row["substitutions"]),
        ]
        for row in closest
    ]
    return _table_block(
        "closestVaccineTable",
        [
            "Inputted virus",
            "Most antigenic similar vaccine strain",
            "Antigenic relationship",
            "Predicted odds ratio",
            "Genetic Difference",
        ],
        rows,
    )


def _pair_table(pair_rows: Sequence[dict]) -> str:
    rows = [
        [
            _escape(row["virus1"]),
            _escape(row["virus2"]),
            _escape(row["relationship"]),
            f"{row['odds_ratio']:.6f}",
            _substitutions_html(row["substitutions"]),
        ]
        for row in pair_rows
    ]
    return _table_block(
        "antigenicGeneticTable",
        [
            "Virus1",
            "Virus2",
            "Antigenic relationship",
            "Predicted odds ratio",
            "Genetic Difference",
        ],
        rows,
    )


def _reference_table(reference_rows: Sequence[dict]) -> str:
    rows = []
    for row in reference_rows:
        variants = row["variant_queries"].split("; ") if row["variant_queries"] else []
        variant_cell = "<br>".join(_escape(name) for name in variants) or "NO"
        rows.append([_escape(row["reference"]), variant_cell])
    return _table_block(
        "referenceVariantTable",
        ["Reference strains", "Antigenic variants to the reference strains"],
        rows,
        page_size=5,
    )


def write_report(
    run_dir: Path,
    *,
    run_name: str,
    summary: dict,
    closest: Sequence[dict],
    pair_rows: Sequence[dict],
    reference_rows: Sequence[dict],
    warnings: Sequence[str],
    max_network_nodes: int,
) -> Path:
    assets_dir = run_dir / "assets"
    assets_dir.mkdir(parents=True, exist_ok=True)
    for asset in ASSET_DIR.iterdir():
        if asset.is_file():
            shutil.copy2(asset, assets_dir / asset.name)

    network_elements, network_too_large = _network_elements(
        pair_rows, max_nodes=max_network_nodes
    )
    tree_newick = _tree_newick(run_dir)
    warning_html = ""
    if warnings:
        items = "".join(f"<li>{_escape(item)}</li>" for item in warnings)
        warning_html = f'<section class="warning"><h3>Warnings</h3><ul>{items}</ul></section>'

    network_message = ""
    if network_too_large:
        network_message = (
            '<p class="notice">The network contains more than '
            f"{max_network_nodes} nodes. Download the GraphML file and open it "
            "in Cytoscape.</p>"
        )
    tree_message = (
        ""
        if tree_newick
        else '<p class="notice">The phylogenetic tree was not generated.</p>'
    )
    tree_download = (
        '<div class="downloads"><a href="data/tree.nwk">Download Newick tree</a></div>'
        if tree_newick
        else ""
    )
    model = summary["model"]

    html_text = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PREDAV-H5 result: {_escape(run_name)}</title>
<link rel="stylesheet" href="assets/phyd3.min.css">
<style>
:root {{ --blue:#2d89b5; --pale:#eaf4f9; --line:#d9e1e5; --ink:#222; --muted:#667; }}
* {{ box-sizing:border-box; }}
body {{ margin:0; color:var(--ink); background:#fff; font-family:Arial,Helvetica,sans-serif; }}
.site {{ max-width:1180px; margin:0 auto; padding:22px 24px 48px; }}
.site-header {{ display:flex; align-items:center; gap:24px; border-bottom:3px solid var(--blue); padding-bottom:18px; }}
.brand {{ color:var(--blue); font-size:30px; font-weight:700; white-space:nowrap; }}
.site-header h1 {{ margin:0 0 5px; font-size:24px; font-weight:500; }}
.site-header p {{ margin:0; color:var(--muted); }}
.run-meta {{ margin:14px 0 0; color:var(--muted); font-size:13px; }}
.tabs {{ display:flex; flex-wrap:wrap; gap:8px; margin:24px 0 18px; border-bottom:1px solid var(--line); }}
.tab-button {{ border:1px solid var(--line); border-bottom:0; background:#f6f8f9; color:#345; padding:10px 14px; cursor:pointer; font-size:13px; }}
.tab-button.active {{ background:var(--blue); border-color:var(--blue); color:white; }}
.tab-panel {{ display:none; min-height:300px; }}
.tab-panel.active {{ display:block; }}
h2 {{ margin:6px 0 10px; font-size:21px; font-weight:500; }}
h3 {{ font-size:16px; margin:14px 0 8px; }}
p {{ line-height:1.55; }}
.panel-intro {{ color:#445; margin:0 0 16px; }}
.network-wrap {{ position:relative; width:100%; height:620px; border:1px solid var(--line); background:#fff; }}
#networkContainer {{ width:100%; height:100%; }}
.node-tooltip {{ position:fixed; display:none; z-index:20; pointer-events:none; background:#fff; border:1px solid #777; padding:5px 8px; font-size:12px; box-shadow:0 2px 8px rgba(0,0,0,.16); }}
.network-legend {{ display:flex; flex-wrap:wrap; gap:20px; margin:10px 0; font-size:13px; }}
.network-legend i {{ display:inline-block; width:14px; height:14px; border:2px solid #707070; background:#db85ce; vertical-align:-2px; margin-right:5px; border-radius:50%; }}
.network-legend i.triangle {{ width:0; height:0; border:0; border-left:7px solid transparent; border-right:7px solid transparent; border-bottom:13px solid #db85ce; border-radius:0; background:transparent; }}
#variantChart, #treeCanvas {{ width:790px; max-width:100%; height:500px; }}
.data-table {{ margin-top:14px; }}
.table-tools {{ display:flex; justify-content:space-between; align-items:center; gap:15px; margin-bottom:7px; }}
.table-tools input {{ padding:5px 7px; border:1px solid var(--line); }}
.table-count, .page-info {{ color:var(--muted); font-size:12px; }}
.table-scroll {{ overflow:auto; border:1px solid var(--line); }}
table {{ width:100%; border-collapse:collapse; font-size:12px; }}
th {{ background:var(--pale); color:#234; text-align:left; padding:9px 8px; white-space:nowrap; }}
td {{ border-top:1px solid #e8edef; padding:8px; vertical-align:top; line-height:1.5; }}
tbody tr:nth-child(even) {{ background:#f8fafb; }}
.table-pager {{ display:flex; justify-content:flex-end; align-items:center; gap:10px; margin-top:8px; }}
.table-pager button, .downloads a {{ border:1px solid var(--line); background:#f5f8fa; color:#245; padding:6px 10px; text-decoration:none; }}
.epitope-legend {{ display:flex; flex-wrap:wrap; gap:12px; align-items:center; font-size:12px; margin:10px 0; }}
.legend-item i {{ display:inline-block; width:10px; height:10px; margin-right:4px; }}
.downloads {{ display:flex; flex-wrap:wrap; gap:10px; margin:18px 0; }}
.warning, .notice {{ border-left:4px solid #d9822b; background:#fff9f1; padding:10px 14px; }}
.footer {{ margin-top:30px; border-top:1px solid var(--line); padding-top:12px; color:var(--muted); font-size:12px; }}
@media (max-width:700px) {{ .site-header {{ align-items:flex-start; flex-direction:column; gap:8px; }} .network-wrap {{ height:500px; }} }}
</style>
</head>
<body>
<main class="site">
  <header class="site-header">
    <div class="brand">PREDAV-H5</div>
    <div>
      <h1>Predicting antigenic variants for HPAI H5Nx viruses</h1>
      <p>Prediction of antigenic variants for HPAI H5Nx viruses</p>
    </div>
  </header>
  <p class="run-meta">Run {_escape(run_name)} · {_escape(summary['completed_at'])} · Random forest with {model['features_used']} site features and {model['trees']} trees</p>
  {warning_html}

  <nav class="tabs" aria-label="Result views">
    <button class="tab-button active" data-panel="networkPanel">Antigenic correlation network</button>
    <button class="tab-button" data-panel="variantPanel">Antigenic variants to the reference strains</button>
    <button class="tab-button" data-panel="relationshipPanel">Antigenic and genetic relationship</button>
    <button class="tab-button" data-panel="vaccinePanel">The predicted closest vaccine strain</button>
    <button class="tab-button" data-panel="treePanel">Phylogenetic tree</button>
  </nav>

  <section class="tab-panel active" id="networkPanel">
    <h2>Antigenic correlation network</h2>
    {network_message}
    <div class="network-wrap"><div id="networkContainer"></div></div>
    <div id="networkTooltip" class="node-tooltip"></div>
    <div class="network-legend">
      <span><i></i>User-inputted test strains</span>
      <span><i class="triangle"></i>Reference strains</span>
      <span>Grey line: predicted antigenic similarity</span>
    </div>
    <p class="panel-intro">Nodes in circles are user-inputted test strains, while triangles are reference strains. A line connects strains predicted to be antigenically similar. Click or hover over a node to show its name.</p>
    <div class="downloads">
      <a href="data/network.graphml">Download network GraphML</a>
      <a href="data/all_relationships.graphml">Download all relationships GraphML</a>
    </div>
  </section>

  <section class="tab-panel" id="variantPanel">
    <h2>Antigenic variants to the reference strains</h2>
    <p class="panel-intro">The bar plot shows the percentage of viruses predicted as antigenic variants to each selected reference strain.</p>
    <div id="variantChart"></div>
    <p class="panel-intro">The table shows the user-inputted viruses predicted as antigenic variants to each reference strain.</p>
    {_reference_table(reference_rows)}
  </section>

  <section class="tab-panel" id="relationshipPanel">
    <h2>Antigenic and genetic relationship</h2>
    <p class="panel-intro">The table shows antigenic and genetic differences for every pair of viruses, including reference strains.</p>
    {_epitope_legend()}
    {_pair_table(pair_rows)}
    <div class="downloads"><a href="tables/antigenic_pairs.csv">Download table</a></div>
  </section>

  <section class="tab-panel" id="vaccinePanel">
    <h2>The predicted closest vaccine strain</h2>
    <p class="panel-intro">The table shows the most antigenically similar vaccine strain for each inputted virus and the antigenic and genetic differences between them.</p>
    {_epitope_legend()}
    {_closest_table(closest)}
    <div class="downloads"><a href="tables/closest_vaccine.csv">Download table</a></div>
  </section>

  <section class="tab-panel" id="treePanel">
    <h2>Phylogenetic tree</h2>
    {tree_message}
    <div id="treeCanvas"></div>
    <p class="panel-intro">Tree method: {_escape(summary['tree_method'])}.</p>
    {tree_download}
  </section>

  <footer class="footer">PREDAV-H5 local · Results generated from the bundled H5Nx random forest model and reference catalogue.</footer>
</main>
<script id="network-data" type="application/json">{_json_for_script(network_elements)}</script>
<script id="bar-data" type="application/json">{_json_for_script(_bar_data(reference_rows))}</script>
<script id="tree-data" type="application/json">{_json_for_script(tree_newick)}</script>
<script src="assets/jquery.min.js"></script>
<script src="assets/d3.min.js"></script>
<script src="assets/phyd3.min.js"></script>
<script src="assets/cytoscape.min.js"></script>
<script src="assets/echarts.min.js"></script>
<script>
{_APP_JS}
</script>
</body>
</html>
"""
    path = run_dir / "report.html"
    path.write_text(html_text, encoding="utf-8")
    _write_index(run_dir.parent)
    return path


_APP_JS = r"""
(function () {
  "use strict";
  const networkElements = JSON.parse(document.getElementById("network-data").textContent);
  const barData = JSON.parse(document.getElementById("bar-data").textContent);
  const treeNewick = JSON.parse(document.getElementById("tree-data").textContent);
  const tooltip = document.getElementById("networkTooltip");
  let network = null;
  let chart = null;
  let treeBuilt = false;

  function showPanel(panelId) {
    document.querySelectorAll(".tab-panel").forEach(function (panel) {
      panel.classList.toggle("active", panel.id === panelId);
    });
    document.querySelectorAll(".tab-button").forEach(function (button) {
      button.classList.toggle("active", button.dataset.panel === panelId);
    });
    window.requestAnimationFrame(function () {
      if (panelId === "networkPanel") {
        initNetwork();
        if (network) network.resize();
      } else if (panelId === "variantPanel") {
        initChart();
        if (chart) chart.resize();
      } else if (panelId === "treePanel") {
        initTree();
      }
    });
  }

  function initNetwork() {
    if (network || networkElements.length === 0 || typeof cytoscape === "undefined") return;
    network = cytoscape({
      container: document.getElementById("networkContainer"),
      elements: networkElements,
      style: [
        {
          selector: "node",
          style: {
            "background-color": "#db85ce",
            "background-opacity": 0.9,
            "border-width": 2,
            "border-color": "#707070",
            width: 26,
            height: 26
          }
        },
        { selector: "node.TRIANGLE", style: { shape: "triangle", width: 32, height: 32 } },
        { selector: "edge", style: { width: 1, "line-color": "#858d8e" } }
      ],
      layout: {
        name: "cose",
        animate: false,
        fit: true,
        padding: 35,
        nodeRepulsion: 400000,
        idealEdgeLength: 110,
        componentSpacing: 80
      }
    });
    network.on("mouseover", "node", function (event) {
      const node = event.target;
      const point = node.renderedPosition();
      const rect = event.cy.container().getBoundingClientRect();
      tooltip.textContent = node.id();
      tooltip.style.display = "block";
      tooltip.style.left = (rect.left + point.x + 14) + "px";
      tooltip.style.top = (rect.top + point.y + 14) + "px";
    });
    network.on("mouseout", "node", function () {
      tooltip.style.display = "none";
    });
  }

  function initChart() {
    if (chart || typeof echarts === "undefined") return;
    chart = echarts.init(document.getElementById("variantChart"));
    chart.setOption({
      color: ["#3398DB"],
      tooltip: {
        trigger: "axis",
        axisPointer: { type: "shadow" },
        formatter: "{b0}<br />{c0}%"
      },
      grid: { left: "10%", right: "4%", bottom: "3%", containLabel: true },
      xAxis: {
        position: "top",
        type: "value",
        min: 0,
        max: 100,
        axisLabel: { formatter: "{value}%" },
        name: "Percentage of predicted antigenic variants to the reference strains",
        nameLocation: "center",
        nameGap: 40,
        nameTextStyle: { fontSize: 14, fontWeight: "bold" }
      },
      yAxis: { type: "category", data: barData.labels },
      series: [{ type: "bar", data: barData.values }]
    });
  }

  function initTree() {
    if (treeBuilt || !treeNewick || typeof phyd3 === "undefined") return;
    try {
      const tree = phyd3.newick.parse(treeNewick);
      phyd3.phylogram.build("#treeCanvas", tree, {
        dynamicHide: true,
        showDomains: false,
        foregroundColor: "black",
        height: 500,
        margin: 20
      });
      treeBuilt = true;
    } catch (error) {
      document.getElementById("treeCanvas").textContent = "Unable to render the tree: " + error;
    }
  }

  function setupDataTable(root) {
    const allRows = Array.from(root.querySelectorAll("tbody tr"));
    const pageSize = parseInt(root.dataset.pageSize || "10", 10);
    const search = root.querySelector(".table-search");
    const info = root.querySelector(".page-info");
    const count = root.querySelector(".table-count");
    let filtered = allRows.slice();
    let page = 0;

    function render() {
      const pages = Math.max(1, Math.ceil(filtered.length / pageSize));
      page = Math.max(0, Math.min(page, pages - 1));
      const start = page * pageSize;
      const visible = new Set(filtered.slice(start, start + pageSize));
      allRows.forEach(function (row) { row.style.display = visible.has(row) ? "" : "none"; });
      info.textContent = "Page " + (page + 1) + " of " + pages;
      count.textContent = filtered.length + " rows";
      root.querySelector(".page-prev").disabled = page === 0;
      root.querySelector(".page-next").disabled = page >= pages - 1;
    }

    search.addEventListener("input", function () {
      const query = search.value.trim().toLowerCase();
      filtered = allRows.filter(function (row) {
        return row.textContent.toLowerCase().includes(query);
      });
      page = 0;
      render();
    });
    root.querySelector(".page-prev").addEventListener("click", function () {
      page -= 1;
      render();
    });
    root.querySelector(".page-next").addEventListener("click", function () {
      page += 1;
      render();
    });
    render();
  }

  document.querySelectorAll(".tab-button").forEach(function (button) {
    button.addEventListener("click", function () { showPanel(button.dataset.panel); });
  });
  document.querySelectorAll(".data-table").forEach(setupDataTable);
  window.addEventListener("resize", function () {
    if (network) network.resize();
    if (chart) chart.resize();
  });
  showPanel("networkPanel");
})();
"""


def _write_index(output_root: Path) -> None:
    runs = sorted(
        (
            path
            for path in output_root.iterdir()
            if path.is_dir() and (path / "report.html").is_file()
        ),
        key=lambda path: path.name,
        reverse=True,
    )
    items = "".join(
        f"<li><a href='{_escape(path.name)}/report.html'>{_escape(path.name)}</a></li>"
        for path in runs
    )
    html_text = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PREDAV-H5 local results</title>
<style>
body {{ font-family:Arial,Helvetica,sans-serif; max-width:840px; margin:40px auto; color:#222; }}
a {{ color:#2d89b5; }} li {{ margin:8px 0; }}
</style>
</head>
<body>
<h1>PREDAV-H5 local results</h1>
<ul>{items or '<li>No completed runs.</li>'}</ul>
</body>
</html>
"""
    (output_root / "index.html").write_text(html_text, encoding="utf-8")
