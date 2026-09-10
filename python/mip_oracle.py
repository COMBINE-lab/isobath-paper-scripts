"""Exact penalized path-mixture oracle (Gurobi MIP) for exported problems.

    max  sum_c n_c * log(y_c) - sum_p pen_p * z_p
    s.t. y_c = sum_p L_cp * theta_p,  sum_p theta_p = 1,  0 <= theta_p <= z_p,  z_p binary.

Usage: uv run python mip_oracle.py PROBLEM_DIR [--time-limit S] [--gap G]
Prints one line per problem comparing the heuristic solution to the MIP optimum and writes
PROBLEM_DIR/mip_results.tsv.
"""

import argparse
import json
import math
import sys
from pathlib import Path

import gurobipy as gp
from gurobipy import GRB


def solve(problem, time_limit=120.0, gap=1e-6, threads=4):
    lik = problem["lik"]
    C, P = lik["n_classes"], lik["n_paths"]
    counts = lik["counts"]
    pen = problem["penalties"]
    rows = [[] for _ in range(C)]
    supported = set()
    for c, p, l in lik["entries"]:
        rows[c].append((p, l))
        supported.add(p)
    supported = sorted(supported)
    eps = lik.get("noise_eps", 0.0)
    q = lik.get("noise_q", [0.0] * C)

    m = gp.Model("path_mixture")
    m.Params.OutputFlag = 0
    m.Params.TimeLimit = time_limit
    m.Params.MIPGap = gap
    m.Params.Threads = threads
    m.Params.FuncNonlinear = 1  # spatial branch and bound on the log constraints
    theta = {p: m.addVar(lb=0.0, ub=1.0, name=f"th{p}") for p in supported}
    z = {p: m.addVar(vtype=GRB.BINARY, name=f"z{p}") for p in supported}
    m.addConstr(gp.quicksum(theta.values()) == 1.0)
    for p in supported:
        m.addConstr(theta[p] <= z[p])
    obj = gp.LinExpr()
    for c in range(C):
        n = counts[c]
        if n <= 0 or not rows[c]:
            continue
        y = m.addVar(lb=1e-12, ub=1.0, name=f"y{c}")
        ly = m.addVar(lb=math.log(1e-12), ub=0.0, name=f"ly{c}")
        m.addConstr(y == (1.0 - eps) * gp.quicksum(l * theta[p] for p, l in rows[c]) + eps * q[c])
        m.addGenConstrLog(y, ly)
        obj += n * ly
    obj -= gp.quicksum(pen[p] * z[p] for p in supported)
    m.setObjective(obj, GRB.MAXIMIZE)
    m.optimize()
    status = m.Status
    if m.SolCount == 0:
        return {"status": status, "support": [], "theta": [0.0] * P, "loglik": float("-inf"), "penalized": float("-inf"), "bound": float("nan")}
    th = [0.0] * P
    for p in supported:
        th[p] = theta[p].X
    support = [p for p in supported if z[p].X > 0.5 and th[p] > 1e-9]
    # Recompute the log-likelihood exactly from theta, including classes that only the background
    # component explains (a constant the optimizer skipped but the Rust objective includes).
    ll = 0.0
    for c in range(C):
        n = counts[c]
        if n <= 0:
            continue
        y = (1.0 - eps) * sum(l * th[p] for p, l in rows[c]) + eps * q[c]
        ll += n * math.log(max(y, 1e-300))
    penalized = ll - sum(pen[p] for p in support)
    const = sum(counts[c] * math.log(max(eps * q[c], 1e-300)) for c in range(C) if counts[c] > 0 and not rows[c])
    return {"status": status, "support": support, "theta": th, "loglik": ll, "penalized": penalized, "bound": m.ObjBound + const, "gap": m.MIPGap}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("--time-limit", type=float, default=120.0)
    ap.add_argument("--gap", type=float, default=1e-6)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    d = Path(a.dir)
    out = open(d / "mip_results.tsv", "w")
    print("problem\tn_classes\tn_paths\tn_supported\tstatus\tmip_penalized\tmip_bound\theur_penalized\tdelta\tsame_support\tmip_support\theur_support\ttruth_in_mip\ttruth_in_heur\tn_truth", file=out)
    for f in sorted(d.glob("*.json")):
        j = json.load(open(f))
        prob, heur, truth = j["problem"], j["heuristic"], j["truth"]
        r = solve(prob, a.time_limit, a.gap, a.threads)
        paths = prob["paths"]
        truth_set = {tuple(t) for t in truth}
        mip_paths = {tuple(paths[p]) for p in r["support"]}
        heur_paths = {tuple(paths[p]) for p in heur["support"]}
        hp = heur["penalized"] if heur["penalized"] is not None else float("-inf")
        delta = r["penalized"] - hp
        line = "\t".join(
            str(x)
            for x in [
                f.name, prob["lik"]["n_classes"], prob["lik"]["n_paths"], len({p for _, p, _ in prob["lik"]["entries"]}),
                r["status"], f"{r['penalized']:.4f}", f"{r['bound']:.4f}", f"{hp:.4f}", f"{delta:.4f}",
                mip_paths == heur_paths, ",".join(map(str, r["support"])), ",".join(map(str, heur["support"])),
                len(truth_set & mip_paths), len(truth_set & heur_paths), len(truth_set),
            ]
        )
        print(line, file=out)
        print(line)
    out.close()


if __name__ == "__main__":
    sys.exit(main())
