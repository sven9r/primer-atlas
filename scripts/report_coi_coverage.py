#!/usr/bin/env python3
"""Build a standalone COI reference coverage report from pinned local summaries."""
import csv
import gzip
import hashlib
import io
import json
from collections import Counter, defaultdict
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FAMILY = ROOT / "data/family_inventory/COI/coverage/coi-family-v1-8bff9461e4501607"
ORIGIN = ROOT / "data/coi_geography/20261119-coi-family-inventory-qa"
REPORT = ROOT / "logs/qa/coi-coverage.html"
RESOLUTION = ("coordinates", "locality", "country", "unresolved")
FAMILY_COUNTS = ("zero_verified_families", "sparse_families", "represented_families")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def checked_csv(path, expected):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == expected, f"Checksum mismatch for {path}")
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    return csv.DictReader(io.StringIO(data.decode("utf-8")))


def load():
    family = json.loads((FAMILY / "manifest.json").read_text(encoding="utf-8"))
    geo = json.loads((ORIGIN / "manifest.json").read_text(encoding="utf-8"))
    require(family["inventory_id"] == FAMILY.name and family["sparse_below"] == 3
            and geo["release_version"] == ORIGIN.name, "Unexpected snapshot or thresholds")
    # Only the group and resolution category enter the geography tallies.
    origins = defaultdict(Counter)
    for row in checked_csv(ORIGIN / "geography.csv.gz", geo["geography"]["sha256"]):
        origins[row["target_group"]][row["geographic_resolution"]] += 1
    require(sum(origins.values(), Counter()) == geo["resolution_counts"], "Origin totals differ")

    groups = {}
    fields = ("retained_records", "verified_records", "unassigned_verified_records",
              "included_families") + FAMILY_COUNTS
    for row in checked_csv(FAMILY / "groups.csv", family["artifacts"]["groups.csv"]["sha256"]):
        name = row["display_group"]
        counts = Counter({field: int(row[field]) for field in fields})
        require(name not in groups and name in origins, f"Invalid group {name}")
        require(sum(counts[k] for k in FAMILY_COUNTS) == counts["included_families"],
                f"Family counts differ for {name}")
        require(sum(origins[name][k] for k in RESOLUTION) == counts["retained_records"],
                f"Retained counts differ for {name}")
        groups[name] = counts + origins[name]
    total = sum(groups.values(), Counter())
    require(len(groups) == family["supported_display_groups"] == 22 and set(groups) == set(origins)
            and total["retained_records"] == family["retained_count"] == geo["geography"]["rows"]
            and total["verified_records"] == family["verified_marker_count"], "Inconsistent totals")
    return groups, total, family


def table(title, description, groups, total, fields, labels, denominator, unit):
    headings = ["Group", "Verified", unit, "Distribution"] + labels
    options = "".join(f'<option value="{i}">{text}{" share" if i > 3 else ""}</option>'
                      for i, text in enumerate(headings) if i != 3)
    head = "".join(f'<th scope="col">{text}</th>' for text in headings)
    legend = "".join(f'<span><i class="c{i}"></i>{label}</span>' for i, label in enumerate(labels))

    def row(name, values):
        n = values[denominator]
        cells, bars = [], []
        for i, key in enumerate(fields):
            count = values[key]
            share = count / n
            bars.append(f'<i class="c{i}" style="width:{share:.5%}"></i>')
            cells.append(f'<td data-sort="{share}" data-label="{labels[i]}">{count:,}'
                         f'<small>{share:.1%}</small></td>')
        return (f'<tr><th scope="row">{escape(name)}</th>'
                f'<td data-sort="{values["verified_records"]}" data-label="Verified">{values["verified_records"]:,}</td>'
                f'<td data-sort="{n}" data-label="{unit}">{n:,}</td>'
                f'<td><div class="bar" aria-hidden="true">{"".join(bars)}</div></td>'
                f'{"".join(cells)}</tr>')

    rows = "".join(row(name, groups[name]) for name in sorted(groups))
    return f"""
<section id="{denominator}">
<h2>{title}</h2><p>{description}</p>
<div class="tools"><div class="legend">{legend}</div>
<div class="sort"><label>Sort by <select>{options}</select></label>
<button type="button" aria-label="Reverse sort direction">Ascending ↑</button></div></div>
<div class="sr" role="status"></div>
<table><caption class="sr">{title}. Category columns show counts and shares of {unit.lower()}.</caption>
<thead><tr>{head}</tr></thead><tbody class="total">{row("All groups", total)}</tbody>
<tbody class="groups">{rows}</tbody></table>
</section>"""


def render():
    groups, total, family = load()
    verified = total["verified_records"]
    n = total["included_families"]
    zero = total["zero_verified_families"]
    records = total["retained_records"]
    minimum = min(group["verified_records"] for group in groups.values())
    passed = sum(group["verified_records"] >= 100 for group in groups.values())
    return HEAD + f"""
<header><strong>Primer Atlas</strong><span>COI &nbsp; / &nbsp; Local reference snapshot</span></header>
<main><h1>How well are arthropod families represented?</h1>
<p class="intro">{"The reference meets both record targets." if verified >= 10000 and passed == len(groups) else "One or more record targets remain unmet."} Of {n:,} families in the inventory,
<strong>{zero:,} ({zero/n:.1%})</strong> have no verified COI record assigned to them.</p>
<div class="metrics">
<div>Verified records<b>{verified:,}</b>Goal ≥ 10,000</div>
<div>Smallest group<b>{minimum:,}</b>Goal ≥ 100 verified</div>
<div>Groups meeting goal<b>{passed} / {len(groups)}</b>By verified count</div>
<div>With coordinates<b>{total["coordinates"]/records:.1%}</b>Of {records:,} retained</div>
</div>
<nav aria-label="Coverage sections"><a href="#included_families">Family coverage ↓</a>
<a href="#retained_records">Specimen origins ↓</a></nav>
""" + table("Family coverage", f"""Each bar groups families by their number of verified COI records.
{total["unassigned_verified_records"]:,} verified records lack a resolved family assignment.
The inventory follows NCBI taxonomy for 1 November 2026. A gap here may reflect sampling or unresolved taxonomy.""",
            groups, total, FAMILY_COUNTS, ["Zero", "1–2", "≥3"], "included_families", "Families") + table(
        "Specimen origins", """Each bar includes all retained records, including those without a verified COI marker.
The most precise reported location determines the category. A collection site alone cannot establish a species’ range.""",
        groups, total, RESOLUTION, ["Coordinates", "Locality", "Country only", "Unknown"], "retained_records", "Retained") + f"""
<footer><strong>Snapshot sources</strong><p>Family inventory <code>{escape(family["inventory_id"])}</code>
for panel <code>{escape(family["panel_release_id"])}</code>. Reported origins from
<code>{escape(ORIGIN.name)}</code>. Both files passed SHA-256 verification.
Retained record totals agree within each group. This report compares aggregate counts only.</p>
<p>Acari and Collembola each combine several orders. Family counts depend on the inventory
and do not establish completeness against specialist checklists. Coverage does not establish amplification success.</p>
</footer></main>""" + END


HEAD = """<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>COI reference coverage · Primer Atlas</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#16363a;background:#fcfcf8;font:16px/1.5 system-ui,sans-serif}
main,header{width:min(1100px,93%);margin:auto}header,.tools,.legend,nav,.sort{display:flex;align-items:center;gap:16px;flex-wrap:wrap}
header,.tools{justify-content:space-between}header{padding:18px 0;border-bottom:1px solid #c7d7d4}
header strong{color:#096858;font-size:19px}header span{font-size:13px;font-weight:600;letter-spacing:.04em}
h1,h2{font-family:Georgia,serif;font-weight:500;line-height:1.15;letter-spacing:-.025em}
h1{font-size:clamp(34px,4.6vw,52px);margin:38px 0 14px}h2{font-size:32px;margin:0 0 10px}
p{margin:0 0 18px;max-width:83ch;color:#425960}.intro{font-size:19px;max-width:75ch}strong{color:#123d3b}
.metrics{display:grid;grid-template-columns:repeat(4,1fr);background:#e5efea;padding:20px 0;border-radius:8px;margin:25px 0 16px}
.metrics div{padding:0 22px;font-size:14px;color:#365858}.metrics b{display:block;color:#094d45;font-size:31px;line-height:1.4}
nav{font-size:15px;gap:24px}a{color:#076154;text-underline-offset:4px}section{margin:38px 0 56px;scroll-margin-top:12px}
.tools{margin:16px 0;font-size:14px}.legend span{display:flex;align-items:center;gap:7px}.legend i{width:13px;height:13px;border-radius:3px}
.c0{background:#c9d7dc}.c1{background:#dc9939}.c2{background:#138071}
#retained_records .c0{background:#156d77}#retained_records .c1{background:#65aea4}
#retained_records .c2{background:#e3ab4f}.c3{background:#c9d7dc}
.sort{gap:7px}button,select{font:inherit;color:#134642;border:1px solid #a1b6b0;background:white;min-height:38px;border-radius:5px;padding:5px 9px;cursor:pointer}
button:hover,select:hover{background:#e5efea}:focus-visible{outline:3px solid #206aaf;outline-offset:3px}
table{width:100%;border-spacing:0;border-collapse:collapse;font-size:14px;font-variant-numeric:tabular-nums}
th,td{text-align:right;border-bottom:1px solid #dfe6e2;padding:8px 10px}th:first-child{text-align:left}
thead{position:sticky;top:0;background:#163e40;color:white;font-size:13px}thead th{font-weight:550}
th:nth-child(4),td:nth-child(4){width:29%;text-align:left}.bar{display:flex;overflow:hidden;height:13px;border-radius:3px}
td small{display:block;color:#496467;font-size:12px}.total{background:#e5efea;font-weight:bold}.groups tr:hover{background:#f0f3ef}
footer{padding:20px 0 38px;border-top:1px solid #bccfc9;font-size:14px}code{overflow-wrap:anywhere}
.sr{position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%);white-space:nowrap}
@media(max-width:870px){
.metrics{grid-template-columns:repeat(2,1fr);row-gap:16px}.metrics div{padding:0 12px;font-size:13px}
.metrics b{font-size:25px}header{gap:4px}h1{margin-top:24px}.intro{font-size:17px}
.legend{gap:8px 12px}.tools{font-size:13px}.sort{width:100%;justify-content:space-between}
button,select{min-height:44px;padding:6px}nav{gap:15px;font-size:14px}
table,tbody{display:block}thead{position:absolute;clip-path:inset(50%);width:1px;height:1px;overflow:hidden}
tr{display:grid;grid-template-columns:repeat(6,1fr);padding:12px 6px;border-bottom:1px solid #ccd9d5;align-items:end}
th,td{border:0;padding:2px;grid-column:span 2}th:first-child{grid-column:span 3;font-size:16px}
td:nth-child(2){grid-column:span 1}td:nth-child(4){grid-column:1/-1;width:100%;padding:10px 0}
td:before{content:attr(data-label);display:block;font-size:11px;color:#365858;font-weight:500}
td:nth-child(n+5){text-align:left}#retained_records tr{grid-template-columns:repeat(8,1fr)}
#retained_records th:first-child{grid-column:span 4}#retained_records td:nth-child(2){grid-column:span 2}
}
@media print{body{background:white}nav,.sort{display:none}tr{break-inside:avoid}*{print-color-adjust:exact}thead{position:static}}
</style><body>"""

END = """
<script>
for(const section of document.querySelectorAll("section")){
  const select=section.querySelector("select"),button=section.querySelector("button");
  const body=section.querySelector(".groups"),headers=section.querySelectorAll("thead th");
  let ascending=true;
  function sort(){
    const col=Number(select.value);
    const rows=[...body.rows];
    rows.sort((a,b)=>{
      const name=a.cells[0].textContent.localeCompare(b.cells[0].textContent,"en");
      const diff=col===0?name:Number(a.cells[col].dataset.sort)-Number(b.cells[col].dataset.sort);
      return (ascending?diff:-diff)||name;
    });
    body.replaceChildren(...rows);
    headers.forEach(h=>h.removeAttribute("aria-sort"));
    headers[col].setAttribute("aria-sort",ascending?"ascending":"descending");
    button.textContent=ascending?"Ascending ↑":"Descending ↓";
    section.querySelector("[role=status]").textContent="Sorted by "+select.selectedOptions[0].text+", "+button.textContent;
  }
  select.onchange=()=>{ascending=select.value==="0";sort()};
  button.onclick=()=>{ascending=!ascending;sort()};
}
</script></body></html>
"""


if __name__ == "__main__":
    page = render()
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text(page, encoding="utf-8")
    print(f"Verified both input digests and 22 group totals. Wrote {REPORT}")
