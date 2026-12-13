#!/usr/bin/env python3
"""Render an OpenProblems-style leaderboard from a benchmark run's report/ directory.

Scores are scaled per dataset x metric against the control methods
(worst control = 0, best control = 1, direction taken from the metric's
`maximize` flag). The overall score per method is the flat mean of scaled
scores across all non-degenerate dataset x metric cells; failed or missing
method scores count as 0 (the OpenProblems convention).

Usage:
    uv run python scripts/render_leaderboard.py <run_dir> \
        [--report-dir DIR] [--output-html PATH] [--output-csv PATH] [--output-md PATH]
"""

import argparse
import html
import json
import math
import sys
from pathlib import Path

import pandas as pd

CONTROL_SPREAD_EPSILON_DEFAULT = 1e-12

# Sequential blue ramp (light mode steps 100->700) for scaled-score cell fills.
SEQ_RAMP = [
    "#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7",
    "#3987e5", "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b",
]
# From this ramp index on, white ink is needed on top of the fill.
SEQ_RAMP_DARK_INK_FROM = 6


def load_report(report_dir: Path) -> dict:
    data = {}
    for name in ["results", "method_info", "metric_info", "dataset_info", "task_info"]:
        path = report_dir / f"{name}.json"
        if not path.exists():
            if name in ("dataset_info", "task_info"):
                data[name] = None
                continue
            sys.exit(f"error: required input {path} not found")
        with open(path) as f:
            data[name] = json.load(f)
    return data


def build_long_scores(results: list, all_metrics: set, warnings: list) -> pd.DataFrame:
    rows = []
    for entry in results:
        absent = all_metrics - set(entry.get("metric_names") or [])
        for metric in sorted(absent):
            warnings.append(
                f"metric {metric} not reported for {entry['dataset_name']} / {entry['method_name']}"
            )
        dataset = entry["dataset_name"]
        method = entry["method_name"]
        succeeded = entry.get("succeeded", False)
        if not succeeded:
            warnings.append(f"run failed: {dataset} / {method}")
        reported = dict(zip(entry.get("metric_names") or [], entry.get("metric_values") or []))
        # Emit a row for every known metric, even ones this run did not report.
        # A failed run reports no metrics at all; without these rows it would drop
        # out of the mean instead of counting as the worst control (scaled 0).
        for metric in sorted(all_metrics | set(reported)):
            value = reported.get(metric)
            raw = float(value) if succeeded and isinstance(value, (int, float)) else math.nan
            if succeeded and raw != raw and metric in reported:
                warnings.append(f"missing metric value: {dataset} / {method} / {metric}")
            rows.append({
                "dataset": dataset,
                "method": method,
                "metric": metric,
                "raw": raw,
                "succeeded": succeeded,
            })
    return pd.DataFrame(rows)


def scale_scores(
    long_df: pd.DataFrame,
    controls: set,
    maximize: dict,
    warnings: list,
    epsilon: float,
) -> pd.DataFrame:
    """Add a `scaled` column: worst control = 0, best control = 1 per dataset x metric."""
    long_df = long_df.copy()
    long_df["scaled"] = math.nan
    for (dataset, metric), cell in long_df.groupby(["dataset", "metric"]):
        if metric not in maximize:
            warnings.append(f"metric {metric} missing from metric_info; cell {dataset}/{metric} skipped")
            continue
        ctrl = cell[cell["method"].isin(controls)]["raw"].dropna()
        if len(ctrl) < 2:
            warnings.append(
                f"fewer than 2 control scores for {dataset} / {metric}; cell excluded from scaling"
            )
            continue
        best = ctrl.max() if maximize[metric] else ctrl.min()
        worst = ctrl.min() if maximize[metric] else ctrl.max()
        if abs(best - worst) < epsilon:
            warnings.append(f"degenerate control spread for {dataset} / {metric}; cell excluded")
            continue
        scaled = (cell["raw"] - worst) / (best - worst)
        # Failed runs / missing values count as the worst control.
        scaled = scaled.fillna(0.0)
        long_df.loc[cell.index, "scaled"] = scaled
    return long_df


def aggregate(long_df: pd.DataFrame, results: list) -> pd.DataFrame:
    valid = long_df.dropna(subset=["scaled"])
    overall = valid.groupby("method")["scaled"].mean().rename("overall_score")
    per_metric = valid.pivot_table(index="method", columns="metric", values="scaled", aggfunc="mean")

    resources = []
    for entry in results:
        resources.append({
            "method": entry["method_name"],
            "duration_s": sum(entry.get("run_duration_secs") or [math.nan]),
            "peak_memory_mb": max(entry.get("run_peak_memory_mb") or [math.nan]),
        })
    res_df = pd.DataFrame(resources).groupby("method").agg(
        mean_duration_s=("duration_s", "mean"),
        peak_memory_gb=("peak_memory_mb", lambda s: s.max() / 1024),
    )

    table = pd.concat([overall, per_metric, res_df], axis=1)
    table = table.sort_values("overall_score", ascending=False)
    table.insert(0, "rank", range(1, len(table) + 1))
    return table


def ramp_color(value: float) -> tuple:
    """Map a scaled score to (fill hex, ink) — clamped to [0, 1] for color only."""
    if value != value:
        return None, None
    clamped = min(max(value, 0.0), 1.0)
    idx = round(clamped * (len(SEQ_RAMP) - 1))
    ink = "var(--ink-on-dark)" if idx >= SEQ_RAMP_DARK_INK_FROM else "var(--ink-on-light)"
    return SEQ_RAMP[idx], ink


def fmt(value, digits=4) -> str:
    if value is None or (isinstance(value, float) and value != value):
        return "–"
    return f"{value:.{digits}f}"


def score_cell(value: float) -> str:
    fill, ink = ramp_color(value)
    if fill is None:
        return "<td class='num'>–</td>"
    return (
        f"<td class='num score' data-sort='{value:.6f}' "
        f"style='background:{fill};color:{ink}'>{value:.4f}</td>"
    )


def render_html(
    table: pd.DataFrame,
    long_df: pd.DataFrame,
    method_labels: dict,
    controls: set,
    metric_meta: list,
    dataset_labels: dict,
    task_info: dict,
    warnings: list,
    notes: list = (),
) -> str:
    metrics = [m["name"] for m in metric_meta if m["name"] in long_df["metric"].unique()]
    arrow = {m["name"]: "↑" if m.get("maximize") else "↓" for m in metric_meta}

    task_name = (task_info or {}).get("label") or (task_info or {}).get("name") or "Benchmark"
    commit = (task_info or {}).get("commit") or "unknown"
    timestamp = (task_info or {}).get("timestamp") or "unknown"
    n_datasets = long_df["dataset"].nunique()
    n_methods = long_df["method"].nunique()

    def method_name_cell(method: str) -> str:
        label = html.escape(method_labels.get(method, method))
        tag = " <span class='tag'>control</span>" if method in controls else ""
        return f"<td class='method' data-sort='{html.escape(method)}'>{label}{tag}</td>"

    # Overall ranked table
    header_cells = "".join(
        f"<th class='num sortable' data-col='{i + 3}'>{html.escape(m)} "
        f"<span class='dir'>{arrow.get(m, '')}</span></th>"
        for i, m in enumerate(metrics)
    )
    overall_rows = []
    for method, row in table.iterrows():
        metric_cells = "".join(score_cell(row.get(m, math.nan)) for m in metrics)
        overall_rows.append(
            "<tr>"
            f"<td class='num'>{int(row['rank'])}</td>"
            f"{method_name_cell(method)}"
            f"{score_cell(row['overall_score'])}"
            f"{metric_cells}"
            f"<td class='num' data-sort='{row['mean_duration_s']}'>{fmt(row['mean_duration_s'], 1)}</td>"
            f"<td class='num' data-sort='{row['peak_memory_gb']}'>{fmt(row['peak_memory_gb'], 1)}</td>"
            "</tr>"
        )

    # Per-dataset sections
    dataset_sections = []
    for dataset in sorted(long_df["dataset"].unique()):
        cell = long_df[long_df["dataset"] == dataset]
        pivot_scaled = cell.pivot_table(index="method", columns="metric", values="scaled", aggfunc="first")
        pivot_raw = cell.pivot_table(index="method", columns="metric", values="raw", aggfunc="first")
        order = pivot_scaled.mean(axis=1).sort_values(ascending=False).index
        body = []
        for method in order:
            cells = []
            for m in metrics:
                scaled = pivot_scaled.get(m, pd.Series(dtype=float)).get(method, math.nan)
                raw = pivot_raw.get(m, pd.Series(dtype=float)).get(method, math.nan)
                fill, ink = ramp_color(scaled)
                style = f" style='background:{fill};color:{ink}'" if fill else ""
                cells.append(f"<td class='num'{style}>{fmt(scaled)} <span class='raw'>({fmt(raw)})</span></td>")
            body.append(f"<tr>{method_name_cell(method)}{''.join(cells)}</tr>")
        label = html.escape(dataset_labels.get(dataset, dataset))
        dataset_sections.append(f"""
<details>
  <summary>{label}</summary>
  <table>
    <thead><tr><th>Method</th>{''.join(f"<th class='num'>{html.escape(m)} <span class='dir'>{arrow.get(m, '')}</span></th>" for m in metrics)}</tr></thead>
    <tbody>{''.join(body)}</tbody>
  </table>
  <p class='note'>Values shown as scaled (raw).</p>
</details>""")

    notes_block = (
        "<h2>Notes</h2><ul class='note'>" + "".join(f"<li>{html.escape(n)}</li>" for n in notes) + "</ul>"
        if notes else ""
    )

    warning_items = "".join(f"<li>{html.escape(w)}</li>" for w in warnings)
    warnings_block = (
        f"<details class='warnings'><summary>{len(warnings)} warning(s)</summary><ul>{warning_items}</ul></details>"
        if warnings else "<p class='note'>No warnings.</p>"
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(task_name)} — Leaderboard</title>
<style>
.viz-root {{
  color-scheme: light;
  --surface-1: #fcfcfb;
  --page: #f9f9f7;
  --text-primary: #0b0b0b;
  --text-secondary: #52514e;
  --muted: #898781;
  --grid: #e1e0d9;
  --border: rgba(11,11,11,0.10);
  --ink-on-light: #0b0b0b;
  --ink-on-dark: #ffffff;
}}
@media (prefers-color-scheme: dark) {{
  :root:where(:not([data-theme="light"])) .viz-root {{
    color-scheme: dark;
    --surface-1: #1a1a19;
    --page: #0d0d0d;
    --text-primary: #ffffff;
    --text-secondary: #c3c2b7;
    --muted: #898781;
    --grid: #2c2c2a;
    --border: rgba(255,255,255,0.10);
  }}
}}
body.viz-root {{ margin: 0; background: var(--page); font-family: system-ui, -apple-system, "Segoe UI", sans-serif; color: var(--text-primary); }}
main {{ max-width: 1100px; margin: 0 auto; padding: 24px 20px 48px; }}
h1 {{ font-size: 22px; margin: 0 0 4px; }}
h2 {{ font-size: 16px; margin: 28px 0 8px; }}
.meta {{ color: var(--text-secondary); font-size: 13px; margin: 0 0 20px; }}
table {{ border-collapse: collapse; width: 100%; background: var(--surface-1); border: 1px solid var(--border); font-size: 13px; }}
th, td {{ padding: 6px 10px; border-bottom: 1px solid var(--grid); text-align: left; }}
th {{ color: var(--text-secondary); font-weight: 600; white-space: nowrap; }}
th.sortable {{ cursor: pointer; }}
th.sortable:hover {{ color: var(--text-primary); }}
td.num, th.num {{ text-align: right; font-variant-numeric: tabular-nums; }}
td.method {{ white-space: nowrap; }}
.tag {{ font-size: 10px; border: 1px solid var(--border); border-radius: 3px; padding: 1px 4px; color: var(--text-secondary); vertical-align: middle; }}
.dir {{ color: var(--muted); font-weight: 400; }}
.raw {{ color: inherit; opacity: 0.75; font-size: 11px; }}
.note {{ color: var(--muted); font-size: 12px; }}
details {{ margin: 10px 0; }}
summary {{ cursor: pointer; font-size: 14px; padding: 4px 0; color: var(--text-primary); }}
.warnings ul {{ font-size: 12px; color: var(--text-secondary); }}
</style>
</head>
<body class="viz-root">
<main>
<h1>{html.escape(task_name)} — Leaderboard</h1>
<p class="meta">
  commit <code>{html.escape(str(commit))}</code> · {html.escape(str(timestamp))} ·
  {n_datasets} datasets · {n_methods} methods · {len(metrics)} metrics<br>
  Scores scaled per dataset &times; metric against control methods
  (worst control = 0, best control = 1); overall = mean of scaled scores.
  Click a column header to sort.
</p>

<h2>Overall ranking</h2>
<table id="overall">
<thead><tr>
  <th class="num sortable" data-col="0">Rank</th>
  <th class="sortable" data-col="1">Method</th>
  <th class="num sortable" data-col="2">Overall ↑</th>
  {header_cells}
  <th class="num sortable" data-col="{3 + len(metrics)}">Mean duration (s)</th>
  <th class="num sortable" data-col="{4 + len(metrics)}">Peak memory (GB)</th>
</tr></thead>
<tbody>
{''.join(overall_rows)}
</tbody>
</table>
<p class="note">Metric columns show the mean scaled score across datasets; ↑/↓ marks the raw metric's direction. Scaled scores can fall outside [0, 1]; cell color is clamped to that range.</p>
{notes_block}

<h2>Per-dataset results</h2>
{''.join(dataset_sections)}

<h2>Warnings</h2>
{warnings_block}
</main>
<script>
document.querySelectorAll('#overall th.sortable').forEach(th => {{
  th.addEventListener('click', () => {{
    const col = +th.dataset.col;
    const tbody = th.closest('table').querySelector('tbody');
    const rows = Array.from(tbody.rows);
    const asc = th.dataset.asc !== 'true';
    th.closest('tr').querySelectorAll('th').forEach(h => delete h.dataset.asc);
    th.dataset.asc = asc;
    rows.sort((a, b) => {{
      const ca = a.cells[col], cb = b.cells[col];
      const va = ca.dataset.sort ?? ca.textContent.trim();
      const vb = cb.dataset.sort ?? cb.textContent.trim();
      const na = parseFloat(va), nb = parseFloat(vb);
      const cmp = (!isNaN(na) && !isNaN(nb)) ? na - nb : String(va).localeCompare(String(vb));
      return asc ? cmp : -cmp;
    }});
    rows.forEach(r => tbody.appendChild(r));
  }});
}});
</script>
</body>
</html>
"""


def render_markdown(
    table: pd.DataFrame,
    long_df: pd.DataFrame,
    method_labels: dict,
    controls: set,
    metric_meta: list,
    task_info: dict,
    warnings: list,
    notes: list = (),
) -> str:
    metrics = [m["name"] for m in metric_meta if m["name"] in long_df["metric"].unique()]
    arrow = {m["name"]: "↑" if m.get("maximize") else "↓" for m in metric_meta}
    task_name = (task_info or {}).get("label") or (task_info or {}).get("name") or "Benchmark"

    lines = [f"# {task_name} — Leaderboard", ""]
    lines.append(
        "Scores scaled per dataset × metric against control methods "
        "(worst control = 0, best control = 1); overall = mean of scaled scores."
    )
    lines.append("")
    header = "| Rank | Method | Overall ↑ | " + " | ".join(f"{m} {arrow.get(m, '')}" for m in metrics) + " |"
    lines += [header, "|" + "---|" * (3 + len(metrics))]
    for method, row in table.iterrows():
        label = method_labels.get(method, method) + (" (control)" if method in controls else "")
        cells = " | ".join(fmt(row.get(m, math.nan)) for m in metrics)
        lines.append(f"| {int(row['rank'])} | {label} | {fmt(row['overall_score'])} | {cells} |")
    lines.append("")
    if notes:
        lines.append("## Notes")
        lines.append("")
        lines += [f"- {n}" for n in notes]
        lines.append("")

    # Per-study tables: group datasets by study prefix (text before the first '__').
    long_df = long_df.copy()
    long_df["study"] = long_df["dataset"].str.split("__").str[0]
    for study in sorted(long_df["study"].unique()):
        sub = long_df[long_df["study"] == study].dropna(subset=["scaled"])
        if sub.empty:
            continue
        pivot = sub.pivot_table(index="method", columns="metric", values="scaled", aggfunc="mean")
        order = pivot.mean(axis=1).sort_values(ascending=False).index
        lines.append(f"## {study} ({sub['dataset'].nunique()} queries)")
        lines.append("")
        lines.append("| Method | " + " | ".join(f"{m} {arrow.get(m, '')}" for m in metrics) + " |")
        lines.append("|" + "---|" * (1 + len(metrics)))
        for method in order:
            label = method_labels.get(method, method) + (" (control)" if method in controls else "")
            cells = " | ".join(
                fmt(pivot.get(m, pd.Series(dtype=float)).get(method, math.nan)) for m in metrics
            )
            lines.append(f"| {label} | {cells} |")
        lines.append("")

    if warnings:
        lines.append(f"## Warnings ({len(warnings)})")
        lines.append("")
        lines += [f"- {w}" for w in warnings]
        lines.append("")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run_dir", type=Path, help="Benchmark run directory (containing report/)")
    parser.add_argument("--report-dir", type=Path, default=None)
    parser.add_argument("--output-html", type=Path, default=None)
    parser.add_argument("--output-csv", type=Path, default=None)
    parser.add_argument("--output-md", type=Path, default=None)
    parser.add_argument("--control-spread-epsilon", type=float, default=CONTROL_SPREAD_EPSILON_DEFAULT)
    parser.add_argument("--note", action="append", default=[],
                        help="Free-text note shown under the overall ranking (repeatable), e.g. run provenance.")
    args = parser.parse_args()

    report_dir = args.report_dir or args.run_dir / "report"
    output_html = args.output_html or args.run_dir / "leaderboard.html"
    output_csv = args.output_csv or args.run_dir / "leaderboard.csv"

    data = load_report(report_dir)
    warnings = []

    method_info = data["method_info"]
    controls = {m["name"] for m in method_info if m.get("type") == "control_method"}
    method_labels = {m["name"]: m.get("label") or m["name"] for m in method_info}
    if len(controls) < 2:
        warnings.append(f"only {len(controls)} control method(s) found; control-scaling needs 2")
    maximize = {m["name"]: bool(m.get("maximize")) for m in data["metric_info"]}
    dataset_labels = {
        d.get("dataset_name") or d.get("name"): d.get("dataset_label") or d.get("label") or d.get("dataset_name") or d.get("name")
        for d in (data["dataset_info"] or [])
    }

    long_df = build_long_scores(data["results"], set(maximize), warnings)
    if long_df.empty:
        sys.exit("error: no scores found in results.json")
    long_df = scale_scores(long_df, controls, maximize, warnings, args.control_spread_epsilon)
    table = aggregate(long_df, data["results"])

    n_cells = long_df["scaled"].notna().sum()
    print(f"{long_df['dataset'].nunique()} datasets, {long_df['method'].nunique()} methods, "
          f"{long_df['metric'].nunique()} metrics; {n_cells}/{len(long_df)} score cells scaled")

    output_html.parent.mkdir(parents=True, exist_ok=True)
    output_html.write_text(render_html(
        table, long_df, method_labels, controls, data["metric_info"],
        dataset_labels, data["task_info"], warnings, args.note,
    ))
    print(f"wrote {output_html}")

    table.to_csv(output_csv, index_label="method")
    print(f"wrote {output_csv}")

    if args.output_md:
        args.output_md.write_text(render_markdown(
            table, long_df, method_labels, controls, data["metric_info"],
            data["task_info"], warnings, args.note,
        ))
        print(f"wrote {args.output_md}")

    for w in warnings:
        print(f"warning: {w}", file=sys.stderr)


if __name__ == "__main__":
    main()
