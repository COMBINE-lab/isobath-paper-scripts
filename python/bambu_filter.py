"""Filter Bambu's extended annotation to transcripts with count > 0 (discovery output).

Usage: uv run python bambu_filter.py BAMBU_DIR   # writes BAMBU_DIR/bambu.expressed.gtf
"""

import sys

import pandas as pd


def main(d):
    c = pd.read_csv(f"{d}/counts_transcript.txt", sep="\t")
    cnt = c.set_index("TXNAME").iloc[:, 1]
    keep = set(cnt[cnt > 0].index)
    n = 0
    with open(f"{d}/extended_annotations.gtf") as f, open(f"{d}/bambu.expressed.gtf", "w") as o:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.split("\t")
            if len(a) < 9:
                continue
            tid = a[8].split('transcript_id "')[1].split('"')[0]
            if tid in keep:
                o.write(line)
                n += a[2] == "transcript"
    print(f"{d}: {len(keep)} transcripts with count>0 ({sum(1 for t in keep if t.startswith('Bambu'))} novel), {n} written")


if __name__ == "__main__":
    main(sys.argv[1])
