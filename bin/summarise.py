#!/usr/bin/env python3
import csv
import glob
import sys
from collections import Counter
from statistics import median

STEPS = ["stain", "histoqc", "trident", "histoplus"]
MEDIANS = {"stain": ["h_p99", "e_p99", "clipped_pct"], "trident": ["tissue_mm2"],
           "histoplus": ["tiles", "cells", "n_cancer_cell", "n_lymphocytes", "n_fibroblasts", "seconds"]}


def read(step):
    rows = {}
    for p in sorted(glob.glob(f"{step}/*.tsv")):
        for r in csv.DictReader(open(p, newline="", errors="replace"), delimiter="\t"):
            rows[r["name"]] = r
    return rows


def main():
    names = [r["name"] for r in csv.DictReader(open("samplesheet.csv", newline=""))]
    data = {s: read(s) for s in STEPS}
    cols = ["name"] + [f"{s}_{k}" for s in STEPS for k in dict.fromkeys(k for r in data[s].values() for k in r) if k != "name"]
    with open("wsi_results.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", restval="")
        w.writeheader()
        for n in names:
            w.writerow({"name": n, **{f"{s}_{k}": v for s in STEPS for k, v in data[s].get(n, {}).items() if k != "name"}})

    off = [a for i, a in enumerate(sys.argv) if i > 0 and sys.argv[i - 1] == "--off"]
    out = [f"slides in samplesheet: {len(names)}"]
    for s in STEPS:
        if s in off:
            out.append(f"\n{s}: off")
            continue
        rows = [data[s].get(n) for n in names]
        ok = [r for r in rows if r and not r.get("error")]
        out.append(f"\n{s}: ok {len(ok)}, failed {sum(1 for r in rows if r and r.get('error'))}, no result {rows.count(None)}")
        out += [f"  {e}: {c}" for e, c in Counter(r["error"] for r in rows if r and r.get("error")).most_common()]
        keys = MEDIANS.get(s, []) + ([k for k in ok[0] if k.startswith("tiles_")] if s == "trident" and ok else [])
        for k in keys:
            v = [float(r[k]) for r in ok if r.get(k) not in (None, "")]
            if v:
                out.append(f"  {k}: median {median(v):.4g}, min {min(v):.4g}, max {max(v):.4g}")
    text = "\n".join(out)
    print(text)
    open("wsi_summary.txt", "w").write(text + "\n")

    html = ["<html><body style='font-family:sans-serif'><h2>wsi pipeline</h2>", f"<pre>{text}</pre>"]
    for n in names:
        if n in data["trident"] and not data["trident"][n].get("error"):
            html.append(f"<p>{n}</p><img src='trident/{n}_tissue.jpg' style='max-width:600px'>")
        if data["histoplus"].get(n, {}).get("plots") == "True":
            html.append(f"<img src='histoplus/{n}/{n}_classes.png' style='max-width:1200px'>")
    open("index.html", "w").write("\n".join(html) + "</body></html>\n")


if __name__ == "__main__":
    main()
