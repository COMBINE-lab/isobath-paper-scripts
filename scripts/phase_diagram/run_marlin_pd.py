#!/usr/bin/env python3
"""Marlin phase-diagram runner (r3dev_17b, PacBio preset = recipe B).

Builds are per (T,E,anchor) because the annotation (E) and the read-anchored end admission enter the
graph. Build end-anchor only branches on "read-anchored" in the builder (build_loci.rs:719); legacy
and ont-anchored produce an IDENTICAL graph, so two graphs per cell suffice:
  G_leg : --platform pacbio --end-anchor legacy      -> served to legacy AND ont-anchored solves
  G_ra  : --platform pacbio  (read-anchored default) -> served to read-anchored solve

Solves (PacBio preset in all arms; only the end rule differs, as Part C specifies):
  legacy : --platform pacbio --end-anchor legacy
  ont    : --platform pacbio --end-anchor ont-anchored --ont-novel-ends graph
  ra     : --platform pacbio                      (preset default = read-anchored)

Usage:
  run_marlin_pd.py build --T T0 --E E0 --anchor {legacy,ra}
  run_marlin_pd.py solve --T T0 --E E0 --arm {legacy,ont,ra}
"""
import argparse, os, subprocess, time, hashlib, json
from pathlib import Path

ROOT = Path('/scratch1/txp-discovery-recomb2027')
BIN = ROOT / 'experiments/revision_r3/builds/r3dev_17b_candidate/marlin'
BIN_SHA = '85b5659cc790f9b101628717054a6489654ad4d6cc3357e1f006ba8857b69d7d'
GENOME = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
PD = ROOT / 'cache/revision_r3/phase_diagram'
BAMS = {'T0': PD / 'reads/T0_native.bam', 'T1': PD / 'reads/T1_realont.bam', 'T2': PD / 'reads/T2_simont.bam'}
GTFS = {e: PD / f'annotations/annot_{e}.gtf' for e in ['E0', 'E10', 'E25', 'E50']}
THREADS = 16

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(8 << 20), b''):
            h.update(b)
    return h.hexdigest()

def timed(cmd, logf, env):
    with open(logf, 'w') as f:
        return subprocess.run(['/usr/bin/time', '-v'] + list(map(str, cmd)),
                              stdout=f, stderr=subprocess.STDOUT, cwd=ROOT, env=env).returncode

def env():
    e = os.environ.copy()
    e['RAYON_NUM_THREADS'] = str(THREADS); e['RUST_LOG'] = 'info'
    e['OMP_NUM_THREADS'] = '1'; e['OPENBLAS_NUM_THREADS'] = '1'; e['MKL_NUM_THREADS'] = '1'
    return e

def do_build(T, E, anchor):
    d = PD / 'marlin' / T / E / ('build_leg' if anchor == 'legacy' else 'build_ra')
    d.mkdir(parents=True, exist_ok=True)
    loci = d / 'loci.jsonl'
    if (d / 'DONE').exists():
        print(f'SKIP build {T}/{E}/{anchor}'); return
    args = ['--platform', 'pacbio']
    if anchor == 'legacy':
        args += ['--end-anchor', 'legacy']
    t0 = time.time()
    rc = timed([BIN, '--threads', THREADS, 'build-loci', '--bam', BAMS[T], '--gtf', GTFS[E],
                '--genome', GENOME, '--out', loci, '--stats', d / 'loci.stats.tsv'] + args,
               d / 'build.log', env())
    if rc != 0 or not loci.exists():
        (d / 'FAILED').write_text(f'build rc={rc}\n'); print(f'FAILED build {T}/{E}/{anchor}'); return
    g = sha(loci)
    (d / 'DONE').write_text(json.dumps(dict(T=T, E=E, anchor=anchor, wall_s=round(time.time() - t0, 1),
                                            graph_sha256=g)) + '\n')
    print(f'DONE build {T}/{E}/{anchor} {time.time()-t0:.0f}s graph={g[:12]}', flush=True)

def do_solve(T, E, arm):
    build = 'build_ra' if arm == 'ra' else 'build_leg'
    loci = PD / 'marlin' / T / E / build / 'loci.jsonl'
    d = PD / 'marlin' / T / E / f'solve_{arm}'
    d.mkdir(parents=True, exist_ok=True)
    rep = d / 'solve.lambda64.g0-rep.gtf'
    if (d / 'DONE').exists():
        print(f'SKIP solve {T}/{E}/{arm}'); return
    if not loci.exists():
        (d / 'FAILED').write_text('missing graph\n'); print(f'FAILED solve {T}/{E}/{arm} no graph'); return
    args = ['--platform', 'pacbio']
    if arm == 'legacy':
        args += ['--end-anchor', 'legacy']
    elif arm == 'ont':
        args += ['--end-anchor', 'ont-anchored', '--ont-novel-ends', 'graph']
    t0 = time.time()
    rc = timed([BIN, '--threads', THREADS, 'solve-loci', '--loci', loci, '--out', d / 'solve'] + args,
               d / 'solve.log', env())
    if rc != 0 or not rep.exists():
        (d / 'FAILED').write_text(f'solve rc={rc}\n'); print(f'FAILED solve {T}/{E}/{arm}'); return
    r = sha(rep)
    (d / 'DONE').write_text(json.dumps(dict(T=T, E=E, arm=arm, wall_s=round(time.time() - t0, 1),
                                            rep_sha256=r, rep=str(rep))) + '\n')
    print(f'DONE solve {T}/{E}/{arm} {time.time()-t0:.0f}s rep={r[:12]}', flush=True)

if __name__ == '__main__':
    assert sha(BIN) == BIN_SHA, 'binary sha mismatch'
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='mode', required=True)
    b = sub.add_parser('build'); b.add_argument('--T', required=True); b.add_argument('--E', required=True); b.add_argument('--anchor', required=True, choices=['legacy', 'ra'])
    s = sub.add_parser('solve'); s.add_argument('--T', required=True); s.add_argument('--E', required=True); s.add_argument('--arm', required=True, choices=['legacy', 'ont', 'ra'])
    a = ap.parse_args()
    if a.mode == 'build':
        do_build(a.T, a.E, a.anchor)
    else:
        do_solve(a.T, a.E, a.arm)
