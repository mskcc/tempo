"""Write comparison tables (TSV), an HTML report, and a de-identified JSON summary."""
import html
import json
import re
from collections import Counter

_SHIFT = re.compile(r"(.*: breakpoint shifted )(\d+)bp$")


def fmt_call(call):
    if call is None:
        return ""
    return "{}:{}-{}:{} {}".format(call["chrom_a"], call["pos_a"], call["chrom_b"], call["pos_b"], call["strands"])


def write_tsv(path, rows, fields):
    with open(path, "w") as fh:
        fh.write("\t".join(fields) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(f, "")) for f in fields) + "\n")


def _table(rows, fields):
    head = "".join("<th>{}</th>".format(html.escape(f)) for f in fields)
    body = "".join(
        "<tr>" + "".join("<td data-v='{0}'>{0}</td>".format(html.escape(str(r.get(f, ""))))
                         for f in fields) + "</tr>"
        for r in rows
    )
    return ("<input class='filter' type='search' placeholder='filter rows'> <span class='nrows'></span>"
            "<table class='sv'><thead><tr>{}</tr></thead><tbody>{}</tbody></table>").format(head, body)


# Click a header to sort (numbers numerically; click again to reverse); type in the box to keep matching rows.
_SCRIPT = """<script>
document.querySelectorAll('table.sv').forEach(function (t) {
  var count = t.previousElementSibling, box = count.previousElementSibling;
  var rows = Array.prototype.slice.call(t.tBodies[0].rows);
  function show() {
    var q = box.value.toLowerCase(), n = 0;
    rows.forEach(function (r) { var ok = r.textContent.toLowerCase().indexOf(q) >= 0; r.hidden = !ok; if (ok) n++; });
    count.textContent = n + ' of ' + rows.length + ' rows';
  }
  box.addEventListener('input', show);
  var heads = Array.prototype.slice.call(t.tHead.rows[0].cells);
  heads.forEach(function (th, i) {
    th.addEventListener('click', function () {
      var dir = th.dataset.dir === 'asc' ? -1 : 1;
      heads.forEach(function (h) { delete h.dataset.dir; });
      th.dataset.dir = dir === 1 ? 'asc' : 'desc';
      rows.sort(function (a, b) {
        var x = a.cells[i].dataset.v, y = b.cells[i].dataset.v, nx = Number(x), ny = Number(y);
        var num = x !== '' && y !== '' && !isNaN(nx) && !isNaN(ny);
        return dir * (num ? nx - ny : x.localeCompare(y));
      });
      rows.forEach(function (r) { t.tBodies[0].appendChild(r); });
    });
  });
  show();
});
</script>"""


def write_html(path, title, sections):
    """sections: list of (heading, rows, fields)."""
    parts = [
        "<!doctype html><html><head><meta charset='utf-8'><title>{}</title>".format(html.escape(title)),
        "<style>body{font-family:sans-serif;margin:2em}table{border-collapse:collapse;margin-bottom:2em}"
        "td,th{border:1px solid #ccc;padding:2px 6px;font-size:13px}th{background:#eee;cursor:pointer}"
        "th[data-dir=asc]:after{content:' \\25b2'}th[data-dir=desc]:after{content:' \\25bc'}"
        ".filter{margin:4px 0}.nrows{color:#666;font-size:12px}</style></head><body>",
        "<h1>{}</h1>".format(html.escape(title)),
    ]
    for heading, rows, fields in sections:
        parts.append("<h2>{}</h2>".format(html.escape(heading)))
        parts.append(_table(rows, fields))
    parts.append(_SCRIPT)
    parts.append("</body></html>")
    with open(path, "w") as fh:
        fh.write("".join(parts))


def summarize(rows, keys, count_field=None):
    """Group rows by keys; n = row count (or sum of count_field)."""
    counter = Counter()
    for r in rows:
        counter[tuple(r[k] for k in keys)] += r[count_field] if count_field else 1
    return [dict(zip(keys, k), n=n) for k, n in sorted(counter.items())]


def gene_summary(gene_rows):
    """Per comparison/level/gene/category: number of events and of distinct samples."""
    groups = {}
    for r in gene_rows:
        key = (r["comparison"], r["level"], r["gene"], r["impact"], r["category"])
        g = groups.setdefault(key, {"n_events": 0, "samples": set()})
        g["n_events"] += 1
        g["samples"].add(r["sample"])
    out = []
    for (comparison, level, gene, impact, category), g in sorted(groups.items()):
        out.append({"comparison": comparison, "level": level, "gene": gene, "impact": impact,
                    "category": category, "n_events": g["n_events"], "n_samples": len(g["samples"])})
    return out


def shift_bucket(label):
    """'delly: breakpoint shifted 37bp' -> 'delly: breakpoint shifted <=100bp'; other labels unchanged."""
    m = _SHIFT.match(label)
    if not m:
        return label
    n = int(m.group(2))
    return m.group(1) + ("<=10bp" if n <= 10 else "<=100bp" if n <= 100 else ">100bp")


def deid_summary(meta, count_rows, match_rows, gene_rows, sample_labels):
    """Aggregate-only summary: samples relabeled S1..Sn; no IDs, no coordinates (exact shifts bucketed)."""
    relabeled_counts = [dict(r, sample=sample_labels[r["sample"]]) for r in count_rows]
    relabeled_matches = [dict(r, sample=sample_labels[r["sample"]]) for r in match_rows]
    attribution = []
    for r in match_rows:
        for label in (r["attribution"].split("; ") if r["attribution"] else []):
            attribution.append({"comparison": r["comparison"], "level": r["level"],
                                "category": r["category"], "label": shift_bucket(label)})
    genes = [dict(r, sample=sample_labels[r["sample"]]) for r in gene_rows]
    return {
        "meta": meta,
        "counts": summarize(relabeled_counts, ["sample", "run", "level", "caller", "svtype", "passed"], "n"),
        "match_summary": summarize(relabeled_matches, ["sample", "comparison", "level", "category"]),
        "attribution_summary": summarize(attribution, ["comparison", "level", "category", "label"]),
        "genes": gene_summary(genes),
    }


def write_json(path, data):
    with open(path, "w") as fh:
        json.dump(data, fh, indent=1, sort_keys=True)
