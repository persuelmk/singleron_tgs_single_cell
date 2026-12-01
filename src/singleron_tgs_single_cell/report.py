"""Generate a self-contained HTML report from pipeline.summary.json."""

from __future__ import annotations

import html
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def _esc(value: Any) -> str:
    return html.escape("" if value is None else str(value))


def _fmt(value: Any) -> str:
    if value is None:
        return "—"
    if isinstance(value, float):
        if abs(value) >= 1000 or abs(value) < 0.001 and value != 0:
            return f"{value:.4g}"
        return f"{value:.4f}".rstrip("0").rstrip(".")
    if isinstance(value, bool):
        return "yes" if value else "no"
    return str(value)


def _kv_rows(data: dict[str, Any], *, prefix: str = "") -> list[tuple[str, str]]:
    rows: list[tuple[str, str]] = []
    for key, value in data.items():
        name = f"{prefix}{key}" if not prefix else f"{prefix}.{key}"
        if isinstance(value, dict):
            rows.extend(_kv_rows(value, prefix=name))
        elif isinstance(value, list):
            if value and all(isinstance(x, (str, int, float, bool)) or x is None for x in value):
                rows.append((name, ", ".join(_fmt(x) for x in value)))
            else:
                rows.append((name, json.dumps(value, ensure_ascii=False)))
        else:
            rows.append((name, _fmt(value)))
    return rows


def _table(rows: list[tuple[str, str]], *, caption: str | None = None) -> str:
    if not rows:
        return "<p class='muted'>（无）</p>"
    body = "".join(
        f"<tr><th>{_esc(k)}</th><td><code>{_esc(v)}</code></td></tr>" for k, v in rows
    )
    cap = f"<caption>{_esc(caption)}</caption>" if caption else ""
    return f"<table>{cap}<tbody>{body}</tbody></table>"


def _pick_highlights(steps: dict[str, Any]) -> list[tuple[str, str]]:
    """Pull a few high-signal metrics across steps for the overview cards."""
    cards: list[tuple[str, str]] = []
    for name, step in steps.items():
        if not isinstance(step, dict):
            continue
        counts = step.get("counts") if isinstance(step.get("counts"), dict) else {}
        rates = step.get("rates") if isinstance(step.get("rates"), dict) else {}
        short = name.replace(".summary.json", "")
        if "extract" in name and counts:
            if "tgs_unique_read_ids" in counts:
                cards.append((f"{short}: TGS reads", _fmt(counts["tgs_unique_read_ids"])))
            if "ngs_unique_read_ids" in counts:
                cards.append((f"{short}: NGS reads", _fmt(counts["ngs_unique_read_ids"])))
        if "stage1" in name:
            for key in ("input_reads", "tier1", "tier2", "tier3", "n_unique_best"):
                if key in step:
                    cards.append((f"stage1: {key}", _fmt(step[key])))
            tier = step.get("tier_counts") if isinstance(step.get("tier_counts"), dict) else {}
            for key, value in tier.items():
                cards.append((f"stage1: {key}", _fmt(value)))
        if "structure_qc" in name and counts:
            for key in ("reads", "full_length", "chimera", "no_linker"):
                if key in counts:
                    cards.append((f"QC: {key}", _fmt(counts[key])))
            if "full_length_over_all" in rates:
                cards.append(("QC: full_length rate", _fmt(rates["full_length_over_all"])))
        if "tier2_joint" in name or "tier2_confidence" in name:
            for key in ("rescued", "assigned", "tier2_reads", "n_assigned"):
                if key in step:
                    cards.append((f"{short}: {key}", _fmt(step[key])))
            conf = step.get("confidence_counts")
            if isinstance(conf, dict):
                for key, value in conf.items():
                    cards.append((f"{short}: {key}", _fmt(value)))
        if "umi_cluster" in name and counts:
            for key in ("reads", "cells", "genes", "umi_groups"):
                if key in counts:
                    cards.append((f"UMI: {key}", _fmt(counts[key])))
        if name.endswith("_tagged.summary.json") and counts:
            for key in ("input_alignments", "tagged_alignments", "written"):
                if key in counts:
                    cards.append((f"BAM tags: {key}", _fmt(counts[key])))
    # de-dupe while preserving order
    seen: set[str] = set()
    out: list[tuple[str, str]] = []
    for title, value in cards:
        if title in seen:
            continue
        seen.add(title)
        out.append((title, value))
    return out[:24]


def render_html(summary: dict[str, Any]) -> str:
    generated = datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")
    label = summary.get("label") or summary.get("sample_name") or "run"
    params = summary.get("parameters") if isinstance(summary.get("parameters"), dict) else {}
    inputs = summary.get("inputs") if isinstance(summary.get("inputs"), dict) else {}
    outputs = summary.get("outputs") if isinstance(summary.get("outputs"), dict) else {}
    steps = summary.get("steps") if isinstance(summary.get("steps"), dict) else {}
    skipped = summary.get("steps_skipped_stale_or_missing") or []

    overview_rows = [
        ("status", summary.get("status")),
        ("label", summary.get("label")),
        ("sample_name", summary.get("sample_name")),
        ("region", summary.get("region")),
        ("tier1_only", summary.get("tier1_only")),
        ("run_started_at", summary.get("run_started_at")),
        ("run_finished_at", summary.get("run_finished_at")),
        ("output_dir", summary.get("output_dir")),
        ("config", summary.get("config_path")),
    ]
    overview_table = _table([(k, _fmt(v)) for k, v in overview_rows if v is not None])

    cards = _pick_highlights(steps)
    cards_html = "".join(
        f"<div class='card'><div class='card-k'>{_esc(k)}</div><div class='card-v'>{_esc(v)}</div></div>"
        for k, v in cards
    ) or "<p class='muted'>暂无高亮统计（各步 summary 可能缺失）。</p>"

    step_sections = []
    for name, step in steps.items():
        if not isinstance(step, dict):
            continue
        blocks = [f"<h3 id='{_esc(name)}'>{_esc(name)}</h3>"]
        for section_key, title in (
            ("parameters", "本步参数"),
            ("counts", "计数"),
            ("rates", "比率"),
            ("inputs", "输入"),
            ("outputs", "输出"),
        ):
            blob = step.get(section_key)
            if isinstance(blob, dict) and blob:
                blocks.append(_table(_kv_rows(blob), caption=title))
        # leftover scalar keys at top level of step
        skip_keys = {
            "parameters", "counts", "rates", "inputs", "outputs", "status", "scope",
        }
        extras = {
            k: v for k, v in step.items()
            if k not in skip_keys and not isinstance(v, (dict, list))
        }
        if extras:
            blocks.append(_table([(k, _fmt(v)) for k, v in extras.items()], caption="其它字段"))
        nested = {
            k: v for k, v in step.items()
            if k not in skip_keys and isinstance(v, (dict, list))
        }
        if nested:
            blocks.append(_table(_kv_rows(nested), caption="嵌套字段"))
        step_sections.append("<section class='step'>" + "".join(blocks) + "</section>")

    skipped_html = ""
    if skipped:
        rows = []
        for item in skipped:
            if isinstance(item, dict):
                rows.append((item.get("path", ""), item.get("reason", "")))
            else:
                rows.append((str(item), ""))
        skipped_html = "<h2>跳过的步骤摘要</h2>" + _table(rows, caption="missing / stale")

    return f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>singleron-tgs-single-cell report — {_esc(label)}</title>
<style>
:root {{
  --bg: #f6f4ef;
  --ink: #1c1a16;
  --muted: #5c574e;
  --card: #fffdf8;
  --line: #d9d2c5;
  --accent: #0f5c4c;
}}
* {{ box-sizing: border-box; }}
body {{
  margin: 0;
  font: 15px/1.55 "IBM Plex Sans", "Noto Sans SC", "Source Han Sans SC", sans-serif;
  color: var(--ink);
  background:
    radial-gradient(900px 400px at 10% -10%, #e7efe9 0%, transparent 60%),
    radial-gradient(700px 360px at 100% 0%, #efe6d6 0%, transparent 55%),
    var(--bg);
}}
header {{
  padding: 2.2rem 1.5rem 1.2rem;
  border-bottom: 1px solid var(--line);
  background: linear-gradient(180deg, rgba(255,255,255,0.7), transparent);
}}
header .eyebrow {{
  letter-spacing: 0.08em;
  text-transform: uppercase;
  font-size: 0.75rem;
  color: var(--accent);
  font-weight: 600;
}}
h1 {{ margin: 0.35rem 0 0.4rem; font-size: 1.85rem; font-weight: 650; }}
.sub {{ color: var(--muted); margin: 0; }}
main {{ max-width: 1080px; margin: 0 auto; padding: 1.25rem 1.25rem 3rem; }}
h2 {{ margin-top: 2rem; font-size: 1.2rem; border-bottom: 1px solid var(--line); padding-bottom: 0.35rem; }}
h3 {{ margin: 1.2rem 0 0.5rem; font-size: 1.02rem; color: var(--accent); }}
.cards {{
  display: grid;
  grid-template-columns: repeat(auto-fill, minmax(180px, 1fr));
  gap: 0.75rem;
  margin: 1rem 0 1.5rem;
}}
.card {{
  background: var(--card);
  border: 1px solid var(--line);
  border-radius: 10px;
  padding: 0.85rem 0.95rem;
}}
.card-k {{ font-size: 0.78rem; color: var(--muted); margin-bottom: 0.25rem; }}
.card-v {{ font-size: 1.15rem; font-weight: 650; word-break: break-word; }}
table {{
  width: 100%;
  border-collapse: collapse;
  background: var(--card);
  border: 1px solid var(--line);
  border-radius: 10px;
  overflow: hidden;
  margin: 0.6rem 0 1rem;
}}
caption {{
  text-align: left;
  font-weight: 600;
  padding: 0.55rem 0.75rem;
  color: var(--muted);
}}
th, td {{
  padding: 0.45rem 0.75rem;
  border-top: 1px solid var(--line);
  vertical-align: top;
  text-align: left;
}}
th {{
  width: 32%;
  color: var(--muted);
  font-weight: 550;
  background: #faf7f1;
}}
code {{
  font-family: "IBM Plex Mono", ui-monospace, monospace;
  font-size: 0.86em;
  word-break: break-all;
}}
.step {{ margin-bottom: 1.5rem; }}
.muted {{ color: var(--muted); }}
footer {{
  max-width: 1080px;
  margin: 0 auto 2rem;
  padding: 0 1.25rem;
  color: var(--muted);
  font-size: 0.85rem;
}}
nav.toc a {{ color: var(--accent); margin-right: 0.85rem; text-decoration: none; }}
nav.toc a:hover {{ text-decoration: underline; }}
</style>
</head>
<body>
<header>
  <div class="eyebrow">singleron-tgs-single-cell</div>
  <h1>Pipeline report — {_esc(label)}</h1>
  <p class="sub">生成时间 {_esc(generated)}</p>
</header>
<main>
  <h2>概览</h2>
  {overview_table}

  <h2>关键统计</h2>
  <div class="cards">{cards_html}</div>

  <h2>运行参数</h2>
  {_table(_kv_rows(params), caption="CLI / PipelineOptions")}

  <h2>输入路径</h2>
  {_table(_kv_rows(inputs) if inputs else [], caption="config / inputs")}

  <h2>主要输出</h2>
  {_table(_kv_rows(outputs) if outputs else [], caption="outputs")}

  {skipped_html}

  <h2>分步结果</h2>
  <nav class="toc">
    {''.join(f'<a href="#{_esc(name)}">{_esc(name.replace(".summary.json",""))}</a>' for name in steps)}
  </nav>
  {''.join(step_sections) if step_sections else "<p class='muted'>没有写入本轮的步骤 summary。</p>"}
</main>
<footer>
  源数据：pipeline.summary.json · 本页为离线单文件 HTML，可直接用浏览器打开。
</footer>
</body>
</html>
"""


def write_html_report(summary: dict[str, Any], output_path: str | Path) -> Path:
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(render_html(summary), encoding="utf-8")
    return path


def write_html_report_from_json(summary_json: str | Path, output_path: str | Path | None = None) -> Path:
    src = Path(summary_json)
    summary = json.loads(src.read_text(encoding="utf-8"))
    out = Path(output_path) if output_path else src.with_name("pipeline.report.html")
    return write_html_report(summary, out)
