#!/usr/bin/env python3
"""Collect the self-calibrated p_hat(L) the bayes run estimated per cell, next to the achieved
FL5/FL3 of that cell's truncation profile. p_hat is pi-independent (estimated from B1-corroborated
chains), read from solve_bayes_p0.25/solve.bayes_phat.txt. Achieved FL from the read verify json."""
import json
from pathlib import Path

PD = Path('/scratch1/txp-discovery-recomb2027/cache/revision_r3/phase_diagram')
TS = ['T0', 'T1', 'T2']; ES = ['E0', 'E10', 'E25', 'E50']
VER = {'T0': None, 'T1': PD / 'reads/T1_realont.verify.json', 'T2': PD / 'reads/T2_simont.verify.json'}
BINS = ['<=1kb', '1-2kb', '2-3kb', '3-5kb', '>5kb']

def read_phat(T, E):
    f = PD / 'marlin' / T / E / 'solve_bayes_p0.25' / 'solve.bayes_phat.txt'
    if not f.exists():
        return None
    d = {'5prime': {}, '3prime': {}}
    for line in f.read_text().splitlines():
        if line.startswith('#') or line.startswith('end_prior') or line.startswith('side'):
            continue
        p = line.split('\t')
        if len(p) < 5:
            continue
        d[p[0]][p[1]] = float(p[4])
    return d

def main():
    L = []
    L.append('### Self-calibrated p_hat(L) per cell (from bayes solve, pi-independent) + profile achieved FL')
    L.append('cell     | phat5 pooled/by-bin(<=1/1-2/2-3/3-5/>5) | phat3 pooled/by-bin | profile FL5/FL3')
    for T in TS:
        # profile-level achieved FL (T-only)
        if VER[T] is None:
            fl = 'T0 native (FL5~0.86/FL3~0.98 sim-PacBio)'
        else:
            v = json.load(open(VER[T])); fl = f'FL5 {v["achieved_FL5"]:.3f} / FL3 {v["achieved_FL3"]:.3f}'
        for E in ES:
            ph = read_phat(T, E)
            if ph is None:
                L.append(f'{T}/{E:<4} | (no bayes phat)'); continue
            p5 = ph['5prime']; p3 = ph['3prime']
            s5 = f'{p5.get("pooled",0):.3f} (' + '/'.join(f'{p5.get(b,0):.2f}' for b in BINS) + ')'
            s3 = f'{p3.get("pooled",0):.3f} (' + '/'.join(f'{p3.get(b,0):.2f}' for b in BINS) + ')'
            L.append(f'{T}/{E:<4} | {s5} | {s3} | {fl}')
    txt = '\n'.join(L); print(txt)
    (PD / 'scores' / 'PHAT_FL.txt').write_text(txt + '\n')

if __name__ == '__main__':
    main()
