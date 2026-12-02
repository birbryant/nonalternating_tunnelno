#!/usr/bin/env python3
"""
Compile subjob JSONL files into one file with exactly one record per knot.

    python merge_jsonl.py KNOTFILE NTASKS OUT.jsonl results/edge_*.jsonl

"""

import json
import sys


def content(r):
    return json.dumps({k: v for k, v in r.items() if k != "seconds"}, sort_keys=True)


def main(knotfile, ntasks, out, *parts):
    ntasks = int(ntasks)
    with open(knotfile) as fh:
        names = list(dict.fromkeys(l.strip().replace("_", "") for l in fh
                                   if l.strip() and not l.startswith("#")))
    wanted = set(names)

    best, copies, unknown, conflict = {}, {}, [], set()
    for path in parts:
        with open(path) as fh:
            for l in fh:
                if not l.strip():
                    continue
                r = json.loads(l)
                k = r["knot"]
                if k not in wanted:
                    unknown.append((path, k))
                    continue
                copies[k] = copies.get(k, 0) + 1
                if k not in best:
                    best[k] = r
                elif content(best[k]) != content(r):
                    conflict.add(k)

    dup = {k: c for k, c in copies.items() if c > 1}
    missing = [k for k in names if k not in best]
    print("%d knots in list, %d found, %d with repeated identical records, "
          "%d conflicting, %d missing, %d not in list"
          % (len(names), len(best), len(dup) - len(conflict), len(conflict),
             len(missing), len(unknown)))
    if missing:
        pos = {k: i for i, k in enumerate(names)}
        idx = sorted({pos[k] % ntasks for k in missing})
        print("missing (first 20):", missing[:20])
        print("resubmit these subjob indices:", idx)
    if unknown:
        print("records not in the knot list (first 20):", unknown[:20])
    if conflict:
        print("CONFLICTING records (first 20):", sorted(conflict)[:20])
    if missing or unknown or conflict:
        sys.exit("not written: fix the problems above first")

    with open(out, "w") as fo:
        for k in names:
            fo.write(json.dumps(best[k]) + "\n")
    print("wrote %d records, one per knot, to %s" % (len(names), out))

    #A record is present for every knot; check the drill test actually finished.
    errors = [k for k in names if str(best[k].get("note", "")).startswith("error")]
    if errors:
        pos = {k: i for i, k in enumerate(names)}
        print("WARNING: %d knots have an error record (drill check NOT completed):"
              % len(errors), errors[:20])
        print("their subjob indices:", sorted({pos[k] % ntasks for k in errors}))
    else:
        print("every knot has a completed check (no error records)")


if __name__ == "__main__":
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3], *sys.argv[4:])