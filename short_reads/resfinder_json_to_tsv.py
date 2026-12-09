#!/usr/bin/env python3
"""ResFinder sample.json files -> one tab-separated table (gzip), one row per hit.

Usage:
    python3 resfinder_json_to_tsv.py out.tsv.gz  */resfinder/sample.json.gz
    python3 resfinder_json_to_tsv.py out.tsv.gz  @list_of_json_paths.txt

Both sample.json and sample.json.gz are read. Sample name = name of the directory two levels above
the json (<sample>/resfinder/sample.json.gz).
Samples without hits give no rows. Unreadable json files are reported on stderr and skipped.
Needs only the Python standard library.
"""
import gzip
import json
import sys
from pathlib import Path

COLUMNS = ["sample", "name", "ref_acc", "identity", "coverage", "alignment_length",
           "ref_seq_length", "depth", "ref_start_pos", "ref_end_pos", "phenotypes"]


def paths_from_args(args):
    for a in args:
        if a.startswith("@"):
            with open(a[1:]) as handle:
                for line in handle:
                    if line.strip():
                        yield line.strip()
        else:
            yield a


def main():
    out, args = sys.argv[1], sys.argv[2:]
    n_files = n_rows = n_bad = 0
    with gzip.open(out, "wt") as o:
        o.write("\t".join(COLUMNS) + "\n")
        for p in paths_from_args(args):
            n_files += 1
            try:
                opener = gzip.open if p.endswith(".gz") else open
                with opener(p, "rt") as handle:
                    regions = json.load(handle)["seq_regions"]
            except Exception as e:
                n_bad += 1
                print("SKIPPED %s: %s" % (p, e), file=sys.stderr)
                continue
            sample = Path(p).resolve().parent.parent.name
            for x in regions.values():
                row = [sample, x["name"], x["ref_acc"], x["identity"], x["coverage"],
                       x["alignment_length"], x["ref_seq_length"], x["depth"],
                       x["ref_start_pos"], x["ref_end_pos"], ";".join(x.get("phenotypes", []))]
                o.write("\t".join(str(v) for v in row) + "\n")
                n_rows += 1
    print("files: %d | skipped: %d | rows: %d" % (n_files, n_bad, n_rows), file=sys.stderr)


if __name__ == "__main__":
    main()
