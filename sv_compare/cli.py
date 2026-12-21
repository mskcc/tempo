"""sv_compare command line: compare Tempo SV outputs of several runs against a baseline.

Example:
  python3 -m sv_compare.cli --runs runs.tsv --oncokb cancerGeneList.tsv --label wgs --outdir out/wgs
"""
import argparse
import os
import random
import sys

from .attribute import attribute
from .bedpe import read_bedpe
from .discover import pair_paths, read_pairs, read_runs
from .genes import gene_rows, load_gene_list
from .match import explain_filter_flips, match_calls
from .raw_counts import build_index, count_by_type, load_raw
from .report import fmt_call, summarize, gene_summary, deid_summary, write_html, write_json, write_tsv

COUNT_FIELDS = ["sample", "run", "level", "caller", "svtype", "passed", "n"]
MATCH_FIELDS = ["sample", "comparison", "level", "category", "changes", "svtype", "shift",
                "base_call", "new_call", "base_callers", "new_callers", "base_filter", "new_filter",
                "filter_note", "attribution"]
GENE_FIELDS = ["sample", "comparison", "level", "gene", "impact", "category", "changes", "effect_base",
               "effect_new", "svtype", "shift", "base_call", "new_call", "base_callers", "new_callers",
               "base_filter", "new_filter", "filter_note", "attribution"]


def parse_args(argv):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--runs", required=True, help="TSV with columns run, outDir, pairing")
    p.add_argument("--baseline", help="baseline run label (default: first row of --runs)")
    p.add_argument("--oncokb", required=True, help="OncoKB cancerGeneList TSV")
    p.add_argument("--impact", help="optional IMPACT gene list (one per line); overrides MSK-IMPACT column")
    p.add_argument("--window", type=int, default=100, help="breakpoint match window for merged calls (bp)")
    p.add_argument("--raw-window", type=int, default=500,
                   help="window for raw-call lookups in attribution (bp); wider because the merged "
                        "breakpoint can come from a different caller")
    p.add_argument("--label", default="sv_compare", help="label used in report titles, e.g. wgs")
    p.add_argument("--outdir", required=True)
    args = p.parse_args(argv)
    if args.baseline and args.baseline not in [r["run"] for r in read_runs(args.runs)]:
        p.error("--baseline {} is not a run in {}".format(args.baseline, args.runs))
    return args


def load_run(out_dir, pair):
    paths = pair_paths(out_dir, pair)
    calls = read_bedpe(paths["bedpe"])
    raw = {caller: load_raw(path) for caller, path in paths["raw"].items()}
    return calls, raw


def count_rows(pair, run, calls, raw):
    rows = []
    sets = [("raw", caller, c) for caller, c in sorted(raw.items())]
    sets += [("merged", "merged", calls), ("filtered", "merged", [c for c in calls if c["passed"]])]
    for level, caller, cs in sets:
        for (svtype, passed), n in sorted(count_by_type(cs).items()):
            rows.append({"sample": pair, "run": run, "level": level, "caller": caller,
                         "svtype": svtype, "passed": passed, "n": n})
    return rows


def result_row(pair, comparison, level, r):
    ref = r["base"] or r["new"]
    return {
        "sample": pair, "comparison": comparison, "level": level, "category": r["category"],
        "changes": ",".join(r["changes"]), "svtype": ref["svtype"],
        "shift": "" if r["shift"] is None else r["shift"],
        "base_call": fmt_call(r["base"]), "new_call": fmt_call(r["new"]),
        "base_callers": ",".join(r["base"]["callers"]) if r["base"] else "",
        "new_callers": ",".join(r["new"]["callers"]) if r["new"] else "",
        "base_filter": r["base"]["filter"] if r["base"] else "",
        "new_filter": r["new"]["filter"] if r["new"] else "",
        "filter_note": r.get("filter_note", ""), "attribution": "; ".join(r.get("attribution", [])),
    }


def missing_callers(loaded):
    """{(caller, run)} for callers with a raw VCF in some runs of this pair but not in `run`."""
    raw_by_run = {run_label: set(raw) for run_label, (_, raw) in loaded.items()}
    all_callers = set().union(*raw_by_run.values())
    return {(caller, run_label) for run_label, have in raw_by_run.items() for caller in all_callers - have}


def compare_pair(pair, runs, baseline, genes, window, raw_window):
    """Return (count rows, match rows, gene rows, {(caller, run)} of callers missing in a run)."""
    loaded = {run["run"]: load_run(run["outDir"], pair) for run in runs}
    counts, matches, gene_out = [], [], []
    for run_label, (calls, raw) in loaded.items():
        counts += count_rows(pair, run_label, calls, raw)
    base_calls, base_raw = loaded[baseline]
    base_index = {c: build_index(v) for c, v in base_raw.items()}
    for run_label, (new_calls, new_raw) in loaded.items():
        if run_label == baseline:
            continue
        comparison = "{}_vs_{}".format(baseline, run_label)
        new_index = {c: build_index(v) for c, v in new_raw.items()}
        merged = match_calls(base_calls, new_calls, window)
        filtered = explain_filter_flips(
            match_calls([c for c in base_calls if c["passed"]], [c for c in new_calls if c["passed"]], window),
            base_calls, new_calls, window)
        # attribution depends only on the (base call, new call) pair, so the filtered level
        # reuses what the merged level computed (keyed by object identity: same call dicts)
        attributed = {}
        for level, results in (("merged", merged), ("filtered", filtered)):
            for r in results:
                if r["category"] != "shared_unchanged":
                    key = (id(r["base"]), id(r["new"]))
                    if key not in attributed:
                        attributed[key] = attribute(r["base"], r["new"], base_index, new_index, raw_window)
                    r["attribution"] = attributed[key]
                row = result_row(pair, comparison, level, r)
                matches.append(row)
            for g in gene_rows(results, genes):
                row = result_row(pair, comparison, level, g["result"])
                row.update({"gene": g["gene"], "impact": g["impact"], "category": g["category"],
                            "effect_base": g["effect_base"], "effect_new": g["effect_new"]})
                gene_out.append(row)
    return counts, matches, gene_out, missing_callers(loaded)


def sample_labels(pairs):
    """{pair: 'S1'..'Sn'} in a random order, so labels cannot be recomputed from the pairing file."""
    shuffled = list(pairs)
    random.SystemRandom().shuffle(shuffled)
    return {p: "S{}".format(i + 1) for i, p in enumerate(shuffled)}


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    runs = read_runs(args.runs)
    baseline = args.baseline or runs[0]["run"]
    genes = load_gene_list(args.oncokb, args.impact)
    pairs = read_pairs(next(r["pairing"] for r in runs if r["run"] == baseline))
    complete = [p for p in pairs
                if all(os.path.exists(pair_paths(r["outDir"], p)["bedpe"]) for r in runs)]
    skipped = [p for p in pairs if p not in complete]
    if not os.path.isdir(args.outdir):
        os.makedirs(args.outdir)

    counts, matches, gene_out, missing = [], [], [], set()
    for pair in complete:
        c, m, g, mc = compare_pair(pair, runs, baseline, genes, args.window, args.raw_window)
        counts += c
        matches += m
        gene_out += g
        missing |= mc
    # caller names and run labels only; such callers are left out of attribution
    callers_missing = ["{}({})".format(caller, run) for caller, run in sorted(missing)]

    out = lambda name: os.path.join(args.outdir, name)
    write_tsv(out("counts.tsv"), counts, COUNT_FIELDS)
    write_tsv(out("matches.tsv"), [m for m in matches if m["category"] != "shared_unchanged"], MATCH_FIELDS)
    write_tsv(out("genes.tsv"), gene_out, GENE_FIELDS)
    genes_summary = gene_summary(gene_out)
    write_tsv(out("gene_summary.tsv"), genes_summary,
              ["comparison", "level", "gene", "impact", "category", "n_events", "n_samples"])
    with open(out("skipped_pairs.txt"), "w") as fh:
        fh.write("".join(p + "\n" for p in skipped))

    count_totals = summarize(counts, ["run", "level", "caller", "svtype", "passed"], "n")
    match_totals = summarize(matches, ["comparison", "level", "category"])
    title = "SV comparison ({}) baseline {}".format(args.label, baseline)
    write_html(out("report.html"), title, [
        ("Counts by SV type (all pairs)", count_totals, ["run", "level", "caller", "svtype", "passed", "n"]),
        ("Match categories (all pairs)", match_totals, ["comparison", "level", "category", "n"]),
        ("Cancer genes (OncoKB; impact = MSK-IMPACT)", [g for g in genes_summary if g["category"] != "shared_unchanged"],
         ["comparison", "level", "gene", "impact", "category", "n_events", "n_samples"]),
        ("Cancer-gene events", [g for g in gene_out if g["category"] != "shared_unchanged"], GENE_FIELDS),
    ])

    labels = sample_labels(complete)
    meta = {"label": args.label, "baseline": baseline, "runs": [r["run"] for r in runs],
            "window": args.window, "raw_window": args.raw_window,
            "n_pairs_compared": len(complete), "n_pairs_skipped": len(skipped),
            "callers_missing": callers_missing, "oncokb_file": os.path.basename(args.oncokb),
            "n_genes": len(genes), "n_impact": sum(1 for g in genes.values() if g)}
    write_json(out("summary_deid.json"), deid_summary(meta, counts, matches, gene_out, labels))

    # stdout carries aggregates only (no sample IDs or coordinates)
    print("pairs compared: {}  skipped: {}".format(len(complete), len(skipped)))
    if callers_missing:
        print("callers missing in some runs: " + ", ".join(callers_missing))
    for row in match_totals:
        print("{comparison}\t{level}\t{category}\t{n}".format(**row))
    return 0


if __name__ == "__main__":
    sys.exit(main())
