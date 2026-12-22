#!/usr/bin/env python3
"""Competitor phase-diagram runner (Bambu, IsoQuant, StringTie3). EXACT R1 PacBio command vectors
(identical to cache/revision_r3/end_jitter/run_competitors_ej.py), fed a phase-diagram truncation BAM
(T0/T1/T2, chr1-8) and a jittered annotation (E0/E10/E25/E50, chr1-8). All PacBio mode.
Output: cache/revision_r3/phase_diagram/competitors/<T>/<E>/<method>/
"""
import argparse, os, subprocess, time, shutil, json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path('/scratch1/txp-discovery-recomb2027')
PD = ROOT / 'cache/revision_r3/phase_diagram'
COMP = PD / 'competitors'
GENOME = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
BAMS = {'T0': PD / 'reads/T0_native.bam', 'T1': PD / 'reads/T1_realont.bam', 'T2': PD / 'reads/T2_simont.bam'}
GTFS = {e: PD / f'annotations/annot_{e}.gtf' for e in ['E0', 'E10', 'E25', 'E50']}
BAMBU_RSCRIPT = ROOT / 'env/mm/bambu/bin/Rscript'
THREADS = 16
DTYPE = 'pacbio_ccs'

def timed(cmd, jobdir, log='time.log'):
    (jobdir / 'cmd.txt').write_text(' '.join(map(str, cmd)) + '\n')
    with (jobdir / log).open('w') as f:
        return subprocess.run(['/usr/bin/time', '-v'] + list(map(str, cmd)),
                              stdout=f, stderr=subprocess.STDOUT, cwd=ROOT).returncode

def run_stringtie(bam, gtf, jobdir):
    out = jobdir / 'stringtie3.gtf'
    cmd = ['stringtie', '-L', '-p', str(THREADS), '-G', str(gtf), '-o', str(out), str(bam)]
    return timed(cmd, jobdir), out

def run_isoquant(bam, gtf, jobdir):
    gtf_local = jobdir / Path(gtf).name
    if not gtf_local.exists():
        shutil.copy2(gtf, gtf_local)
    outdir = jobdir / 'OUT'
    cmd = ['isoquant', '--reference', str(GENOME), '--genedb', str(gtf_local), '--complete_genedb',
           '--bam', str(bam), '--data_type', DTYPE, '--threads', str(THREADS), '-o', str(outdir)]
    rc = timed(cmd, jobdir)
    # select the COMBINED model (basename exactly OUT.transcript_models.gtf), NOT per-chr
    # OUT_chrN.transcript_models.gtf files; prefer the shallowest such path.
    cands = [h for h in outdir.rglob('*.transcript_models.gtf') if h.name == 'OUT.transcript_models.gtf']
    out = min(cands, key=lambda p: len(p.parts)) if cands else (outdir / 'OUT' / 'OUT.transcript_models.gtf')
    return rc, out

def run_bambu(bam, gtf, jobdir):
    bdir = jobdir / 'bambu'; bdir.mkdir(exist_ok=True)
    rscript = f'''suppressMessages(library(bambu))
ann <- prepareAnnotations("{gtf}")
se <- bambu(reads = "{bam}", annotations = ann, genome = "{GENOME}", ncore = {THREADS}, discovery = TRUE, quant = TRUE, verbose = FALSE)
writeBambuOutput(se, path = "{bdir}")
'''
    (jobdir / 'bambu.R').write_text(rscript)
    (jobdir / 'cmd.txt').write_text(f'{BAMBU_RSCRIPT} - < bambu.R\n')
    with (jobdir / 'time.log').open('w') as f:
        rc = subprocess.run(['/usr/bin/time', '-v', str(BAMBU_RSCRIPT), '-'], stdout=f,
                            stderr=subprocess.STDOUT, cwd=ROOT, input=rscript, text=True).returncode
    out = bdir / 'bambu.expressed.gtf'
    if rc == 0:
        r = subprocess.run(['uv', 'run', '--no-sync', 'python', str(ROOT / 'python/bambu_filter.py'), str(bdir)],
                           cwd=ROOT / 'python', capture_output=True, text=True)
        (jobdir / 'bambu_filter.log').write_text(r.stdout + r.stderr)
        if r.returncode != 0:
            rc = r.returncode
    return rc, out

RUNNERS = {'stringtie3': run_stringtie, 'isoquant': run_isoquant, 'bambu': run_bambu}

def job(T, E, method):
    jobdir = COMP / T / E / method; jobdir.mkdir(parents=True, exist_ok=True)
    if (jobdir / 'DONE').exists():
        return f'SKIP {T}/{E}/{method}'
    for m in ('DONE', 'FAILED'):
        (jobdir / m).unlink(missing_ok=True)
    t0 = time.time()
    try:
        rc, out = RUNNERS[method](BAMS[T], GTFS[E], jobdir)
        ok = rc == 0 and Path(out).exists() and Path(out).stat().st_size > 0
        (jobdir / ('DONE' if ok else 'FAILED')).write_text(json.dumps(dict(method=method, T=T, E=E,
            rc=rc, pred=str(out), wall_s=round(time.time() - t0, 1))) + '\n')
        return f'{"DONE" if ok else "FAILED"} {T}/{E}/{method} rc={rc} {time.time()-t0:.0f}s -> {out}'
    except Exception as e:
        (jobdir / 'FAILED').write_text(f'exception: {e}\n'); return f'FAILED {T}/{E}/{method} {e}'

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--spec', required=True)
    ap.add_argument('--max-parallel', type=int, default=4)
    a = ap.parse_args()
    jobs = json.loads(Path(a.spec).read_text())
    order = {'stringtie3': 0, 'bambu': 1, 'isoquant': 2}
    jobs.sort(key=lambda j: order.get(j['method'], 9))
    print(f'{time.strftime("%FT%T")} launching {len(jobs)} jobs max_parallel={a.max_parallel}', flush=True)
    with ThreadPoolExecutor(max_workers=a.max_parallel) as ex:
        futs = [ex.submit(job, j['T'], j['E'], j['method']) for j in jobs]
        for f in as_completed(futs):
            print(f'{time.strftime("%FT%T")} {f.result()}', flush=True)
    print(f'{time.strftime("%FT%T")} ALL COMPETITOR JOBS FINISHED', flush=True)

if __name__ == '__main__':
    main()
