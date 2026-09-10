"""Decoy over-annotation control: add unexpressed, plausible isoforms to the annotation.

For every gene with at least one expressed multi-exon annotated transcript, add up to two decoys:
  * skip:  an expressed transcript (>= 3 exons) with one internal exon removed;
  * combo: the 5' part of one annotated transcript of the gene joined to the 3' part of another at
           a shared internal junction (a novel combination of annotated junctions);
  * trunc5 / trunc3: an expressed transcript (>= 3 exons) starting at an internal exon (5' end
           moved downstream to an exon start) or ending at an internal exon (3' end moved upstream
           to an exon end): the structure of a truncation-derived false isoform.
A decoy is kept only if its intron chain occurs neither in the annotation nor in the truth. Decoys
carry the gene's gene_id, transcript ids DECOYSKIP_<n> / DECOYCOMBO_<n>, and tag "decoy". Choices
are deterministic (hash of the transcript id).

Usage: uv run python make_decoy_annotation.py --annotation annotation.gtf --truth truth_expressed.gtf \
         --out annotation.decoy.gtf --ids-out decoy_ids.tsv
"""

import argparse
import collections
import gzip
import zlib


def load(path):
    ex = collections.defaultdict(list)
    meta = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 9 or a[2] != "exon":
                continue
            tid = a[8].split('transcript_id "')[1].split('"')[0]
            gid = a[8].split('gene_id "')[1].split('"')[0] if 'gene_id "' in a[8] else tid
            ex[tid].append((int(a[3]) - 1, int(a[4])))
            meta[tid] = (a[0], a[6], gid)
    for t in ex:
        ex[t].sort()
    return ex, meta


def chain(exons):
    return tuple((exons[k][1], exons[k + 1][0]) for k in range(len(exons) - 1))


def h(s):
    return zlib.crc32(s.encode())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ids-out", required=True)
    a = ap.parse_args()
    ann, ameta = load(a.annotation)
    truth, tmeta = load(a.truth)
    existing = {(ameta[t][0], ameta[t][1], chain(e)) for t, e in ann.items() if len(e) > 1}
    existing |= {(tmeta[t][0], tmeta[t][1], chain(e)) for t, e in truth.items() if len(e) > 1}
    by_gene = collections.defaultdict(list)
    for t, e in ann.items():
        if len(e) > 1:
            by_gene[ameta[t][2]].append(t)
    expressed = {t for t in truth if t in ann and len(ann[t]) > 1}
    decoys = []  # (tid, kind, gene, chrom, strand, exons, source)
    n_skip = n_combo = n_t5 = n_t3 = 0
    for gene, tids in sorted(by_gene.items()):
        exp = sorted(t for t in tids if t in expressed)
        if not exp:
            continue
        chrom, strand, _ = ameta[exp[0]]
        # skip decoy
        cands = [t for t in exp if len(ann[t]) >= 3]
        cands.sort(key=lambda t: h(t))
        for t in cands:
            e = ann[t]
            internal = list(range(1, len(e) - 1))
            k = internal[h(t + "skip") % len(internal)]
            ne = e[:k] + e[k + 1 :]
            key = (chrom, strand, chain(ne))
            if key not in existing:
                existing.add(key)
                n_skip += 1
                decoys.append((f"DECOYSKIP_{n_skip}", "skip", gene, chrom, strand, ne, t))
                break
        # truncation decoys: drop leading (5') or trailing (3') exons of an expressed transcript.
        for kind in ["trunc5", "trunc3"]:
            for t in cands:
                e = ann[t]
                k = 1 + h(t + kind) % (len(e) - 2)  # number of exons removed, 1..len-2
                ne = e[k:] if (kind == "trunc5") == (strand == "+") else e[:-k]
                key = (chrom, strand, chain(ne))
                if len(ne) > 1 and key not in existing:
                    existing.add(key)
                    if kind == "trunc5":
                        n_t5 += 1
                        decoys.append((f"DECOYTRUNC5_{n_t5}", kind, gene, chrom, strand, ne, t))
                    else:
                        n_t3 += 1
                        decoys.append((f"DECOYTRUNC3_{n_t3}", kind, gene, chrom, strand, ne, t))
                    break
        # combo decoy: A's exons up to a shared junction donor, then B's exons after the acceptor
        tids_sorted = sorted(tids, key=lambda t: h(t + "combo"))
        done = False
        for i, ta in enumerate(tids_sorted):
            if done:
                break
            ca = chain(ann[ta])
            for tb in tids_sorted[i + 1 :]:
                cb = chain(ann[tb])
                shared = [j for j in ca if j in cb]
                if not shared:
                    continue
                j = shared[h(ta + tb) % len(shared)]
                ia, ib = ca.index(j), cb.index(j)
                for (x, ix), (y, iy) in [((ta, ia), (tb, ib)), ((tb, ib), (ta, ia))]:
                    ne = ann[x][: ix + 1] + ann[y][iy + 1 :]
                    if any(ne[k][1] > ne[k + 1][0] for k in range(len(ne) - 1)):
                        continue
                    key = (chrom, strand, chain(ne))
                    if key not in existing and len(ne) > 1:
                        existing.add(key)
                        n_combo += 1
                        decoys.append((f"DECOYCOMBO_{n_combo}", "combo", gene, chrom, strand, ne, f"{x}|{y}"))
                        done = True
                        break
                if done:
                    break
    op = gzip.open if a.annotation.endswith(".gz") else open
    with op(a.annotation, "rt") as f, open(a.out, "w") as o:
        for line in f:
            o.write(line)
        for tid, kind, gene, chrom, strand, exons, src in decoys:
            attrs = f'gene_id "{gene}"; transcript_id "{tid}"; transcript_type "decoy"; tag "decoy"; decoy_kind "{kind}"; decoy_source "{src}";'
            o.write(f"{chrom}\tdecoy\ttranscript\t{exons[0][0] + 1}\t{exons[-1][1]}\t.\t{strand}\t.\t{attrs}\n")
            for s, e in exons:
                o.write(f"{chrom}\tdecoy\texon\t{s + 1}\t{e}\t.\t{strand}\t.\t{attrs}\n")
    with open(a.ids_out, "w") as o:
        o.write("transcript\tkind\tgene\tsource\tn_exons\n")
        for tid, kind, gene, chrom, strand, exons, src in decoys:
            o.write(f"{tid}\t{kind}\t{gene}\t{src}\t{len(exons)}\n")
    print(f"genes with expressed multi-exon transcripts: {sum(1 for g, ts in by_gene.items() if any(t in expressed for t in ts))}; decoys: skip {n_skip} combo {n_combo} trunc5 {n_t5} trunc3 {n_t3}")


if __name__ == "__main__":
    main()
