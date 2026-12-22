#!/usr/bin/env python3
"""Bayes-aware aggregation: extends aggregate.py with the bayes pi arms and the two Bayes-optimality
checks from Part C:
  (1) is bayes pi=E the best Marlin setting in each cell?
  (2) is bayes at the default pi=0.25 within 0.01 of the best tool (best competitor) in each cell?
Reads scores/<T>_<E>/rows.jsonl. Writes scores/AGGREGATE_BAYES.txt.
"""
import json
from pathlib import Path

PD = Path('/scratch1/txp-discovery-recomb2027/cache/revision_r3/phase_diagram')
TS = ['T0', 'T1', 'T2']; ES = ['E0', 'E10', 'E25', 'E50']
COMPET = ['isoquant', 'bambu', 'stringtie3']
MARLIN_FIX = ['marlin_legacy', 'marlin_ont', 'marlin_ra']
BAYES = ['marlin_bayes_p0', 'marlin_bayes_p0.1', 'marlin_bayes_p0.25', 'marlin_bayes_p0.5', 'marlin_bayes_p0.9']
EPI = {'E0': 'marlin_bayes_p0', 'E10': 'marlin_bayes_p0.1', 'E25': 'marlin_bayes_p0.25', 'E50': 'marlin_bayes_p0.5'}
ALL = COMPET + MARLIN_FIX + BAYES

def load():
    data = {}
    for T in TS:
        for E in ES:
            f = PD / 'scores' / f'{T}_{E}' / 'rows.jsonl'; cell = {}
            if f.exists():
                for line in f.read_text().splitlines():
                    r = json.loads(line); cell[r['tag']] = r
            data[(T, E)] = cell
    return data

def g(c, t, k='full_f1'):
    return c.get(t, {}).get(k)

def main():
    data = load()
    L = []
    L.append('### full-50 F1 (all methods incl. bayes pi grid)')
    hdr = 'cell     | ' + ' | '.join(f'{t.replace("marlin_",""):>12}' for t in ALL)
    L.append(hdr); L.append('-' * len(hdr))
    for T in TS:
        for E in ES:
            c = data[(T, E)]
            L.append(f'{T}/{E:<4} | ' + ' | '.join((f'{g(c,t):.4f}' if g(c, t) is not None else '  --  ').rjust(12) for t in ALL))
    # Bayes-optimality (1): is pi=E best Marlin setting per cell?
    L.append('\n### Check 1: is bayes pi=E the best Marlin setting in each cell?')
    L.append('cell     | pi=E tag            f1(piE)  | best Marlin setting     f1   | piE optimal?')
    marlin_all = MARLIN_FIX + BAYES
    for T in TS:
        for E in ES:
            c = data[(T, E)]
            piE = EPI[E]; f_piE = g(c, piE)
            ms = {t: g(c, t) for t in marlin_all if g(c, t) is not None}
            if not ms or f_piE is None:
                L.append(f'{T}/{E:<4} | (missing data)'); continue
            best = max(ms, key=ms.get)
            opt = 'YES' if abs(ms[best] - f_piE) < 1e-9 or f_piE >= ms[best] - 1e-9 else f'no (-{ms[best]-f_piE:.4f})'
            L.append(f'{T}/{E:<4} | {piE:<16} {f_piE:.4f}  | {best.replace("marlin_",""):>16} {ms[best]:.4f} | {opt}')
    # Bayes-optimality (2): bayes pi=0.25 within 0.01 of best competitor?
    L.append('\n### Check 2: is bayes default pi=0.25 within 0.01 of the best competitor per cell?')
    L.append('cell     | bayes_p0.25 f1 | best competitor    f1   | gap (bestcomp - bayes025) | within 0.01?')
    for T in TS:
        for E in ES:
            c = data[(T, E)]
            b025 = g(c, 'marlin_bayes_p0.25')
            comp = {t: g(c, t) for t in COMPET if g(c, t) is not None}
            if b025 is None or not comp:
                L.append(f'{T}/{E:<4} | (missing data)'); continue
            bc = max(comp, key=comp.get); gap = comp[bc] - b025
            L.append(f'{T}/{E:<4} | {b025:.4f}        | {bc:>14} {comp[bc]:.4f} | {gap:>+10.4f}              | {"YES" if gap <= 0.01 else "no"}')
    # regret to best competitor including bayes
    L.append('\n### Worst-case regret to best competitor over 12 cells (incl. bayes arms)')
    L.append('method              | worst regret | mean regret | (cell)')
    for t in ALL:
        rs = []
        for T in TS:
            for E in ES:
                c = data[(T, E)]; v = g(c, t)
                comp = {x: g(c, x) for x in COMPET if g(c, x) is not None}
                if v is not None and comp:
                    rs.append((T, E, max(comp.values()) - v))
        if not rs:
            L.append(f'{t:<20}| (no data)'); continue
        w = max(rs, key=lambda x: x[2]); mean = sum(x[2] for x in rs) / len(rs)
        L.append(f'{t:<20}| {w[2]:>+11.4f}  | {mean:>+10.4f}  | {w[0]}/{w[1]}')
    txt = '\n'.join(L); print(txt)
    (PD / 'scores' / 'AGGREGATE_BAYES.txt').write_text(txt + '\n')

if __name__ == '__main__':
    main()
