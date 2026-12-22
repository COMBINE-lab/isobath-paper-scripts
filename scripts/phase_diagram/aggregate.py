#!/usr/bin/env python3
"""Aggregate the phase-diagram scores into per-cell tables, winner map, and regret tables.

Reads scores/<T>_<E>/rows.jsonl. Metrics reported per cell per tool: full_f1, known_recall, dic_f1.
Winner (per cell) = tool with max full_f1 among ALL competing methods (the 3 competitors + the 3
Marlin end-rule arms are reported; the 'best tool' for regret is defined per the task as the best
of the 3 competitors AND each Marlin arm's regret is measured to that best tool). We report:
  - full 12-cell x method table (full_f1 / known_recall / dic_f1)
  - winner map (best full_f1 per cell, over all 6 methods)
  - regret of every method to the best-tool (max full_f1 over the 3 competitors) per cell
  - worst-case regret per method over the 12 cells
"""
import json, sys
from pathlib import Path

PD = Path('/scratch1/txp-discovery-recomb2027/cache/revision_r3/phase_diagram')
TS = ['T0', 'T1', 'T2']; ES = ['E0', 'E10', 'E25', 'E50']
COMPET = ['isoquant', 'bambu', 'stringtie3']
MARLIN = ['marlin_legacy', 'marlin_ont', 'marlin_ra']
ALL = COMPET + MARLIN

def load():
    data = {}
    for T in TS:
        for E in ES:
            f = PD / 'scores' / f'{T}_{E}' / 'rows.jsonl'
            cell = {}
            if f.exists():
                for line in f.read_text().splitlines():
                    r = json.loads(line); cell[r['tag']] = r
            data[(T, E)] = cell
    return data

def fmt(x):
    return f'{x:.4f}' if isinstance(x, (int, float)) else '  --  '

def main():
    data = load()
    metrics = [('full_f1', 'full-50 F1'), ('known_recall', 'known recall'), ('dic_f1', 'distinct-chain F1')]
    lines = []
    for mkey, mlabel in metrics:
        lines.append(f'\n### {mlabel}')
        hdr = 'cell     | ' + ' | '.join(f'{t:>12}' for t in ALL)
        lines.append(hdr); lines.append('-' * len(hdr))
        for T in TS:
            for E in ES:
                c = data[(T, E)]
                row = f'{T}/{E:<4} | ' + ' | '.join(f'{fmt(c.get(t,{}).get(mkey)):>12}' for t in ALL)
                lines.append(row)
    # winner map (over all 6) + best-tool (over 3 competitors) + regret
    lines.append('\n### Winner map (max full-50 F1 over all 6 methods) + best competitor')
    lines.append('cell     | winner(all6)     f1   | best_competitor    f1')
    regret = {t: [] for t in ALL}
    besttool_cells = {}
    for T in TS:
        for E in ES:
            c = data[(T, E)]
            f1s = {t: c.get(t, {}).get('full_f1') for t in ALL if c.get(t, {}).get('full_f1') is not None}
            if not f1s:
                lines.append(f'{T}/{E:<4} | (no data)'); continue
            win = max(f1s, key=f1s.get)
            comp_f1 = {t: c[t]['full_f1'] for t in COMPET if t in c and c[t].get('full_f1') is not None}
            best_comp = max(comp_f1, key=comp_f1.get); bc = comp_f1[best_comp]
            besttool_cells[(T, E)] = (best_comp, bc)
            lines.append(f'{T}/{E:<4} | {win:>14} {f1s[win]:.4f} | {best_comp:>14} {bc:.4f}')
            for t in ALL:
                v = c.get(t, {}).get('full_f1')
                if v is not None:
                    regret[t].append((T, E, bc - v))
    lines.append('\n### Regret to best competitor (best_competitor_f1 - method_f1), per cell')
    hdr = 'cell     | ' + ' | '.join(f'{t:>12}' for t in ALL)
    lines.append(hdr); lines.append('-' * len(hdr))
    for T in TS:
        for E in ES:
            c = data[(T, E)]
            if (T, E) not in besttool_cells:
                continue
            bc = besttool_cells[(T, E)][1]
            row = f'{T}/{E:<4} | '
            vals = []
            for t in ALL:
                v = c.get(t, {}).get('full_f1')
                vals.append(f'{bc - v:>+12.4f}' if v is not None else f'{"--":>12}')
            lines.append(row + ' | '.join(vals))
    lines.append('\n### Worst-case regret to best competitor over the 12 cells')
    lines.append('method            | worst-case regret | mean regret | (cell)')
    for t in ALL:
        rs = regret[t]
        if not rs:
            lines.append(f'{t:<18}| (no data)'); continue
        worst = max(rs, key=lambda x: x[2]); mean = sum(x[2] for x in rs) / len(rs)
        lines.append(f'{t:<18}| {worst[2]:>+16.4f}  | {mean:>+10.4f}  | {worst[0]}/{worst[1]}')
    txt = '\n'.join(lines)
    print(txt)
    (PD / 'scores' / 'AGGREGATE.txt').write_text(txt + '\n')

if __name__ == '__main__':
    main()
