#!/usr/bin/env python3
"""Bayes end-rule runner for the phase diagram (r3dev_19_bayesend, `--end-anchor bayes`).

Part A: bayes is a solve-time per-chain end re-decision (B1 corroborated = read-anchored N1;
B2 refuted = ont-anchored N2; B3 unreached = self-calibrated posterior). It is the read-anchored/
ont-anchored family with a prior, so it needs the read-end clusters in the graph. We build a
dedicated bayes graph per (T,E) with `--platform pacbio --end-anchor bayes` (the bayes binary's own
builder termini emission — matching the "build end-anchor must match solve end-anchor" contract), and
solve with `--end-anchor bayes --end-prior-err <pi> --ont-novel-ends graph` for each pi in the grid.

If the bayes binary's build does NOT special-case bayes (i.e. treats it like legacy for termini),
the graph equals G_leg; if it emits read-anchored termini, it equals G_ra. Either way this runner
builds it explicitly so the successor need not decide. Set --bin to the shipped bayes binary.

Usage:
  run_marlin_bayes.py build --T T0 --E E0 --bin <path>
  run_marlin_bayes.py solve --T T0 --E E0 --pi 0.25 --bin <path>
"""
import argparse, os, subprocess, time, hashlib, json
from pathlib import Path

ROOT = Path('/scratch1/txp-discovery-recomb2027')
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

def do_build(T, E, BIN):
    d = PD / 'marlin' / T / E / 'build_bayes'
    d.mkdir(parents=True, exist_ok=True)
    loci = d / 'loci.jsonl'
    if (d / 'DONE').exists():
        print(f'SKIP build_bayes {T}/{E}'); return
    t0 = time.time()
    rc = timed([BIN, '--threads', THREADS, 'build-loci', '--bam', BAMS[T], '--gtf', GTFS[E],
                '--genome', GENOME, '--out', loci, '--stats', d / 'loci.stats.tsv',
                '--platform', 'pacbio', '--end-anchor', 'bayes'], d / 'build.log', env())
    if rc != 0 or not loci.exists():
        (d / 'FAILED').write_text(f'build rc={rc}\n'); print(f'FAILED build_bayes {T}/{E}'); return
    (d / 'DONE').write_text(json.dumps(dict(T=T, E=E, wall_s=round(time.time() - t0, 1),
                                            graph_sha256=sha(loci))) + '\n')
    print(f'DONE build_bayes {T}/{E} {time.time()-t0:.0f}s', flush=True)

def do_solve(T, E, pi, BIN):
    loci = PD / 'marlin' / T / E / 'build_bayes' / 'loci.jsonl'
    tag = f'p{pi}'
    d = PD / 'marlin' / T / E / f'solve_bayes_{tag}'
    d.mkdir(parents=True, exist_ok=True)
    rep = d / 'solve.lambda64.g0-rep.gtf'
    if (d / 'DONE').exists():
        print(f'SKIP solve_bayes {T}/{E}/{tag}'); return
    if not loci.exists():
        (d / 'FAILED').write_text('missing bayes graph\n'); print(f'FAILED solve_bayes {T}/{E}/{tag} no graph'); return
    t0 = time.time()
    # PacBio preset (catalog off) + bayes end rule; novel-chain ends default to read-anchored
    # (--bayes-novel-ends read-anchored = what the PacBio preset does today, per the design).
    rc = timed([BIN, '--threads', THREADS, 'solve-loci', '--loci', loci, '--out', d / 'solve',
                '--platform', 'pacbio', '--end-anchor', 'bayes', '--end-prior-err', str(pi),
                '--bayes-novel-ends', 'read-anchored'], d / 'solve.log', env())
    if rc != 0 or not rep.exists():
        (d / 'FAILED').write_text(f'solve rc={rc}\n'); print(f'FAILED solve_bayes {T}/{E}/{tag}'); return
    (d / 'DONE').write_text(json.dumps(dict(T=T, E=E, pi=pi, wall_s=round(time.time() - t0, 1),
                                            rep_sha256=sha(rep), rep=str(rep))) + '\n')
    print(f'DONE solve_bayes {T}/{E}/{tag} {time.time()-t0:.0f}s', flush=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='mode', required=True)
    b = sub.add_parser('build'); b.add_argument('--T', required=True); b.add_argument('--E', required=True); b.add_argument('--bin', required=True)
    s = sub.add_parser('solve'); s.add_argument('--T', required=True); s.add_argument('--E', required=True); s.add_argument('--pi', required=True); s.add_argument('--bin', required=True)
    a = ap.parse_args()
    BIN = Path(a.bin)
    assert BIN.exists(), f'bayes binary not found: {BIN}'
    if a.mode == 'build':
        do_build(a.T, a.E, BIN)
    else:
        do_solve(a.T, a.E, a.pi, BIN)
