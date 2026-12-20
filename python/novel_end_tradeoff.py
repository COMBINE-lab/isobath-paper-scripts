"""Discovery and end placement scored together, at a range of end tolerances.

Two questions cannot be answered separately. A method that reports few novel transcripts can place
their ends very precisely, and a method that reports many will be judged on harder cases; comparing
per-transcript end accuracy rewards the first and comparing discovery rewards the second. Neither
alone says which output is more useful.

The measure here counts a novel transcript as recovered only if its intron chain is right *and* both
ends are within w of the true ends, and normalizes by every novel transcript in the truth rather than
by what each method chose to report. Sweeping w traces the whole trade-off: at w = 0 it is a test of
coordinate agreement, and as w grows it becomes a test of discovery.

Usage: uv run python novel_end_tradeoff.py --truth truth.gtf --annotation annotation.gtf \
         --pred isobath=a.gtf bambu=b.gtf ... --out novel_end_tradeoff.tsv
"""

import argparse

import numpy as np
import pandas as pd

from end_accuracy import by_chain


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--pred", nargs="+", required=True)
    ap.add_argument("--windows", type=int, nargs="+", default=[0, 2, 5, 10, 25, 50, 100])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    truth = by_chain(a.truth)
    ann = set(by_chain(a.annotation))
    novel = {c for c in truth if c not in ann}
    print(f"{len(novel)} novel multi-exon transcripts in the truth")

    rows = []
    for spec in a.pred:
        name, path = spec.split("=", 1)
        pred = by_chain(path)
        calls = [c for c in pred if c not in ann]
        hit = [c for c in calls if c in novel]
        for w in a.windows:
            ok = sum(1 for c in hit if abs(pred[c][0] - truth[c][0]) <= w and abs(pred[c][1] - truth[c][1]) <= w)
            rec = ok / len(novel)
            prec = ok / max(len(calls), 1)
            rows.append(dict(method=name, window=w, novel_calls=len(calls), chain_ok=len(hit), full_ok=ok,
                             recall=rec, precision=prec, f1=2 * rec * prec / (rec + prec) if rec + prec else 0.0))
    out = pd.DataFrame(rows)
    print(out.pivot(index="method", columns="window", values="f1").round(3).to_string())
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
