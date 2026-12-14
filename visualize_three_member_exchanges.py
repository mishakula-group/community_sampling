#!/usr/bin/env python3
"""Read flux-sampling archives and export exchange tables plus an HTML heatmap.

Input: directory containing flux_samples_*.csv or flux_samples_*.csv.gz.
Participant labels and TF reaction columns are inferred from reaction IDs; no
organism names are hard-coded. Designed for exactly three-member communities.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import html
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import TextIO


def open_text(path: Path) -> TextIO:
    return gzip.open(path, "rt", encoding="utf-8-sig", newline="") if path.suffix == ".gz" else path.open("r", encoding="utf-8-sig", newline="")


def parse_flux(value: str) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"Non-finite flux value: {value!r}")
    return number


def resolve_column(headers: list[str], requested: str, aliases: tuple[str, ...]) -> str:
    for candidate in (requested, *aliases):
        if candidate in headers:
            return candidate
    raise SystemExit(f"Target reaction {requested!r} not found. Tried: {', '.join((requested, *aliases))}")


def parse_tf_id(reaction_id: str) -> tuple[str, str] | None:
    """Infer (organism, metabolite key) from IDs like org_TF_ser__L_org_e."""
    if reaction_id.startswith("SK_"):
        return None
    match = re.match(r"^(.+?)_TF_(.+)$", reaction_id)
    if not match:
        return None
    organism, metabolite = match.groups()
    # Community models may append the member ID and e0 compartment twice.
    suffixes = (f"_{organism}_e0_{organism}_e", f"_{organism}_e")
    for suffix in suffixes:
        if metabolite.endswith(suffix):
            metabolite = metabolite[:-len(suffix)]
            break
    else:
        # Fallback for IDs that carry the compartment but not the member suffix.
        if metabolite.endswith("_e"):
            metabolite = metabolite[:-2]
    return organism, metabolite


def write_rows(path: Path, fields: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def make_html(organisms: list[str], groups: dict[int, dict[str, dict[str, tuple[float, str]]]],
              top_rows: list[dict[str, object]], target_columns: list[str], output: Path) -> None:
    ranks = sorted(groups)
    all_fluxes = [abs(v) for by_met in groups.values() for by_org in by_met.values() for v, _ in by_org.values()]
    max_abs = max(all_fluxes, default=1.0)
    panels = []
    for rank in ranks:
        rows = []
        for metabolite in sorted(groups[rank]):
            cells = []
            for organism in organisms:
                entry = groups[rank][metabolite].get(organism)
                if entry is None:
                    cells.append('<td class="empty">—</td>')
                    continue
                flux, reaction = entry
                opacity = 0.15 + 0.75 * math.log1p(abs(flux)) / math.log1p(max_abs or 1.0)
                color = "214,121,66" if flux > 0 else "62,132,190"
                direction = "выделение в среду" if flux > 0 else "поглощение из среды"
                tooltip = html.escape(f"{reaction}; поток {flux:.10g}; {direction}")
                cells.append(
                    f'<td class="flux" data-abs="{abs(flux):.12g}" '
                    f'style="--cell-bg:rgba({color},{opacity:.3f})" title="{tooltip}">{flux:+.4g}</td>'
                )
            rows.append(f'<tr><th scope="row">{html.escape(metabolite)}</th>{"".join(cells)}</tr>')
        columns = "".join(f'<th scope="col">{html.escape(org)}</th>' for org in organisms)
        solution = top_rows[rank - 1]
        target_summary = " &nbsp;|&nbsp; ".join(
            f"{html.escape(col)}: {float(solution[col]):+.5g}" for col in target_columns
        )
        panels.append(
            f'<section class="panel" data-rank="{rank}" {"" if rank == ranks[0] else "hidden"}>'
            f'<h2>Решение #{rank} (sample {html.escape(str(solution["solution_id"]))})</h2>'
            f'<p class="targets">{target_summary}</p>'
            f'<table><thead><tr><th>Метаболит</th>{columns}</tr></thead><tbody>{"".join(rows)}</tbody></table></section>'
        )
    options = "".join(f'<option value="{rank}">#{rank}</option>' for rank in ranks)
    doc = f'''<!doctype html>
<html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Обменные потоки трёхчленного сообщества</title>
<style>
:root {{ color-scheme:light dark; font:15px/1.45 system-ui,sans-serif; }} body {{ margin:0 auto; padding:20px; max-width:1000px; }}
h1 {{ font-size:1.35rem; }} .controls,.legend {{ display:flex; gap:16px; flex-wrap:wrap; align-items:center; margin:12px 0; }}
label {{ display:flex; gap:8px; align-items:center; }} select,input {{ font:inherit; }}
.swatch {{ display:inline-block; width:16px; height:16px; border-radius:3px; vertical-align:middle; }}
.positive {{ background:rgba(214,121,66,.75); }} .negative {{ background:rgba(62,132,190,.75); }}
.table-wrap {{ overflow:auto; max-height:72vh; }} table {{ border-collapse:separate; border-spacing:2px; width:100%; }}
th,td {{ padding:7px 10px; text-align:right; font-variant-numeric:tabular-nums; }}
thead th {{ position:sticky; top:0; background:Canvas; }} th:first-child {{ text-align:left; position:sticky; left:0; background:Canvas; }}
td.flux {{ background:var(--cell-bg); border-radius:3px; }} td.empty {{ opacity:.45; text-align:center; }} .note {{ opacity:.8; }}
</style>
<main><h1>Обменные потоки трёх участников</h1>
<div class="controls"><label>Решение <select id="rank">{options}</select></label>
<label>Минимальный |поток|: <output id="cutoff-label">0</output>
<input id="cutoff" type="range" min="0" max="{max_abs:.10g}" step="{max_abs/200:.10g}" value="0"></label></div>
<div class="legend"><span><i class="swatch positive"></i> положительный поток: выход в среду</span>
<span><i class="swatch negative"></i> отрицательный поток: поглощение из среды</span>
<span>Насыщенность — log-масштаб |потока|; в ячейке указано точное значение.</span></div>
<p class="note">Строка включается, если для метаболита есть потоки противоположных знаков у разных организмов. Величины потоков между участниками могут различаться; tooltip содержит ID реакции и полный flux.</p>
<div class="table-wrap">{"".join(panels)}</div></main>
<script>
const r=document.getElementById('rank'), s=document.getElementById('cutoff'), o=document.getElementById('cutoff-label');
function render() {{ const rank=r.value, cutoff=Number(s.value); o.value=Number(cutoff.toPrecision(3));
 for(const p of document.querySelectorAll('.panel')) {{ p.hidden=p.dataset.rank!==rank; if(p.hidden) continue;
  for(const tr of p.querySelectorAll('tbody tr')) {{ let visible=false; for(const td of tr.querySelectorAll('td.flux')) {{ td.hidden=Number(td.dataset.abs)<cutoff; visible ||= !td.hidden; }} tr.hidden=!visible; }} }} }}
r.addEventListener('change',render); s.addEventListener('input',render); render();
</script></html>'''
    output.write_text(doc, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sampling_dir", type=Path, help="Folder with flux_samples_*.csv[.gz]")
    parser.add_argument("--outdir", type=Path, default=Path("three_member_exchange_results"))
    parser.add_argument("--top", type=int, default=5, help="Number of best sampled solutions to include")
    parser.add_argument("--ch4-reaction", default="EX_ch4_e")
    parser.add_argument("--clo4-reaction", default="EX_clo4_e")
    parser.add_argument("--co2-reaction", default="EX_co2_medium")
    parser.add_argument("--no3-reaction", default="EX_no3_medium")
    parser.add_argument("--zero-tolerance", type=float, default=1e-9,
                        help="Absolute fluxes at or below this value are treated as zero for exchange detection")
    args = parser.parse_args()
    if args.top < 1 or args.zero_tolerance < 0:
        parser.error("--top must be positive and --zero-tolerance non-negative")

    files = sorted(p for p in args.sampling_dir.glob("flux_samples_*.csv*") if p.is_file())
    if not files:
        raise SystemExit(f"No flux_samples_*.csv[.gz] files found in {args.sampling_dir}")
    with open_text(files[0]) as stream:
        headers = next(csv.reader(stream))
    ch4_col = resolve_column(headers, args.ch4_reaction, ("EX_ch4_medium", "EX_ch4s_medium"))
    clo4_col = resolve_column(headers, args.clo4_reaction, ("EX_clo4_medium",))
    co2_col = resolve_column(headers, args.co2_reaction, ("EX_co2_e", "EX_co2s_medium"))
    no3_col = resolve_column(headers, args.no3_reaction, ("EX_no3_e",))
    target_columns = [ch4_col, clo4_col, co2_col, no3_col]
    tf_columns: list[tuple[str, str, str]] = []
    for reaction_id in headers:
        parsed = parse_tf_id(reaction_id)
        if parsed:
            organism, metabolite = parsed
            tf_columns.append((reaction_id, organism, metabolite))
    organisms = sorted({org for _, org, _ in tf_columns})
    if len(organisms) != 3:
        raise SystemExit(f"Expected exactly 3 participants from TF reaction IDs, found {len(organisms)}: {organisms}")

    # First pass reads only the two target fluxes, keeping large compressed batches out of memory.
    candidates: list[dict[str, object]] = []
    global_id = 0
    row_locations: dict[str, dict[int, int]] = defaultdict(dict)
    for path in files:
        with open_text(path) as stream:
            reader = csv.DictReader(stream)
            if reader.fieldnames != headers:
                raise SystemExit(f"Column header mismatch in {path.name}")
            for row_number, row in enumerate(reader, 1):
                global_id += 1
                ch4, clo4 = parse_flux(row[ch4_col]), parse_flux(row[clo4_col])
                co2, no3 = parse_flux(row[co2_col]), parse_flux(row[no3_col])
                ch4_in, clo4_in = max(0.0, -ch4), max(0.0, -clo4)
                candidates.append({
                    "solution_id": global_id, "source_file": path.name, "row_number": row_number,
                    ch4_col: ch4, clo4_col: clo4, co2_col: co2, no3_col: no3,
                    "co2_uptake": max(0.0, -co2), "no3_uptake": max(0.0, -no3),
                    "ch4_uptake": ch4_in, "clo4_uptake": clo4_in,
                    "combined_uptake": ch4_in + clo4_in, "both_consumed": ch4 < 0 and clo4 < 0,
                })
    candidates.sort(key=lambda x: (
        not bool(x["both_consumed"]), -float(x["combined_uptake"]),
        -min(float(x["ch4_uptake"]), float(x["clo4_uptake"])), int(x["solution_id"]),
    ))
    selected = candidates[:args.top]
    selected_ids = {int(x["solution_id"]): (rank, x) for rank, x in enumerate(selected, 1)}

    # Second pass reads TF fluxes only for the selected rows.
    selected_by_file: dict[str, dict[int, int]] = defaultdict(dict)
    for sample_id, (rank, item) in selected_ids.items():
        selected_by_file[str(item["source_file"])][int(item["row_number"])] = sample_id
    records: dict[int, dict[str, dict[str, tuple[float, str]]]] = defaultdict(lambda: defaultdict(dict))
    for path in files:
        rows_needed = selected_by_file.get(path.name)
        if not rows_needed:
            continue
        with open_text(path) as stream:
            reader = csv.DictReader(stream)
            for row_number, row in enumerate(reader, 1):
                sample_id = rows_needed.get(row_number)
                if sample_id is None:
                    continue
                rank, _ = selected_ids[sample_id]
                for reaction_id, organism, metabolite in tf_columns:
                    flux = parse_flux(row[reaction_id])
                    if abs(flux) > args.zero_tolerance:
                        records[rank][metabolite][organism] = (flux, reaction_id)

    # Retain only metabolite groups with at least one cross-member opposite-sign pair.
    exchanges: dict[int, dict[str, dict[str, tuple[float, str]]]] = defaultdict(dict)
    long_rows: list[dict[str, object]] = []
    wide_rows: list[dict[str, object]] = []
    for rank, metabolites in records.items():
        sample_id = int(selected[rank - 1]["solution_id"])
        _, sample = selected_ids[sample_id]
        for metabolite, by_org in metabolites.items():
            donors = [org for org, (flux, _) in by_org.items() if flux > args.zero_tolerance]
            receivers = [org for org, (flux, _) in by_org.items() if flux < -args.zero_tolerance]
            if not donors or not receivers:
                continue
            exchanges[rank][metabolite] = by_org
            row: dict[str, object] = {
                "rank": rank, "solution_id": sample["solution_id"], "source_file": sample["source_file"],
                "metabolite": metabolite, "releasing_organisms": ";".join(sorted(donors)),
                "uptake_organisms": ";".join(sorted(receivers)),
            }
            for organism in organisms:
                entry = by_org.get(organism)
                row[f"{organism}_flux"] = entry[0] if entry else ""
                row[f"{organism}_reaction"] = entry[1] if entry else ""
                if entry:
                    direction = "release_to_medium" if entry[0] > 0 else "uptake_from_medium"
                    long_rows.append({
                        "rank": rank, "solution_id": sample["solution_id"], "source_file": sample["source_file"],
                        "metabolite": metabolite, "organism": organism, "reaction_id": entry[1],
                        "flux": entry[0], "direction": direction,
                    })
            wide_rows.append(row)

    for rank in range(1, len(selected) + 1):
        exchanges.setdefault(rank, {})
    wide_rows.sort(key=lambda row: (int(row["rank"]), str(row["metabolite"])))
    long_rows.sort(key=lambda row: (int(row["rank"]), str(row["metabolite"]), str(row["organism"])))

    args.outdir.mkdir(parents=True, exist_ok=True)
    top_fields = ["rank", "solution_id", "source_file", ch4_col, clo4_col, co2_col, no3_col,
                  "ch4_uptake", "clo4_uptake", "co2_uptake", "no3_uptake", "combined_uptake", "both_consumed"]
    write_rows(args.outdir / "top_solutions.csv", top_fields,
               [{"rank": rank, **{k: item[k] for k in top_fields if k != "rank"}}
                for rank, item in enumerate(selected, 1)])
    exchange_fields = ["rank", "solution_id", "source_file", "metabolite", "releasing_organisms", "uptake_organisms"]
    for organism in organisms:
        exchange_fields.extend([f"{organism}_flux", f"{organism}_reaction"])
    write_rows(args.outdir / "exchange_metabolite_fluxes.csv", exchange_fields, wide_rows)
    write_rows(args.outdir / "exchange_metabolite_fluxes_long.csv",
               ["rank", "solution_id", "source_file", "metabolite", "organism", "reaction_id", "flux", "direction"], long_rows)
    html_path = args.outdir / "three_member_exchange_fluxes.html"
    make_html(organisms, exchanges, selected, target_columns, html_path)

    print(f"Read {len(candidates)} sampled solutions across {len(files)} archive(s)")
    print(f"Detected 3 participants from TF IDs: {', '.join(organisms)}")
    print(f"Ranking is based on CH4 and ClO4 uptake; CO2 and NO3 are included as additional reported fluxes.")
    print(f"Selected {len(selected)} solution(s); found {len(wide_rows)} solution/metabolite exchange rows")
    print(f"Wrote {args.outdir / 'top_solutions.csv'}")
    print(f"Wrote {args.outdir / 'exchange_metabolite_fluxes.csv'} and long-format table")
    print(f"Wrote {html_path}")


if __name__ == "__main__":
    main()
