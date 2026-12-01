"""Cost-utility core of the valuation engine vs a published cost-effectiveness analysis.

Reproduces Alarid-Escudero F, Krijkamp EM, Enns EA, et al. An Introductory Tutorial on Cohort
State-Transition Models in R Using a Cost-Effectiveness Analysis Example. Med Decis Making.
2023;43(1):3-20. doi:10.1177/0272989X221103163 (Tables 3, 4 and 5), from the inputs the paper prints.
Match rule declared in BASELINE-REGISTRY.md (APPEND 2026-11-30) before this script ran.
Deterministic arithmetic; no data download. numpy only.
"""
import json
import pathlib

import numpy as np

OUT = pathlib.Path(__file__).parent / "results" / "cea_repro.json"

PRINTED = {
    "trace_soc": [  # Table 3, cycles 0-5, H S1 S2 D
        ["1.000", "0.000", "0.000", "0.000"],
        ["0.859", "0.139", "0.000", "0.002"],
        ["0.792", "0.189", "0.014", "0.005"],
        ["0.755", "0.206", "0.032", "0.008"],
        ["0.729", "0.208", "0.052", "0.011"],
        ["0.707", "0.206", "0.072", "0.015"],
    ],
    "cost": {"SoC": "151,580", "A": "284,805", "B": "259,100", "AB": "378,875"},  # Table 4
    "qaly": {"SoC": "20.711", "A": "21.499", "B": "22.184", "AB": "23.137"},
    "inc_cost": {"B": "107,521", "AB": "119,775"},  # Table 5
    "inc_qaly": {"B": "1.473", "AB": "0.952"},
    "icer": {"B": "72,988", "AB": "125,764"},
    "status": {"SoC": "ND", "A": "D", "B": "ND", "AB": "ND"},
}


def run(c_trtB=13000.0):
    n_cycles = 75
    d_e = d_c = 0.03
    r_HD, r_HS1, r_S1H, r_S1S2 = 0.002, 0.15, 0.5, 0.105
    hr_S1, hr_S2, hr_B = 3.0, 10.0, 0.6
    c = dict(H=2000.0, S1=4000.0, S2=15000.0, D=0.0)
    u = dict(H=1.0, S1=0.75, S2=0.5, D=0.0)
    c_trtA, u_trtA = 12000.0, 0.95
    p = lambda r: 1.0 - np.exp(-r)
    p_HD, p_S1D, p_S2D = p(r_HD), p(r_HD * hr_S1), p(r_HD * hr_S2)
    p_HS1, p_S1H = p(r_HS1), p(r_S1H)

    def P(p_S1S2):
        m = np.zeros((4, 4))
        m[0] = [(1 - p_HD) * (1 - p_HS1), (1 - p_HD) * p_HS1, 0, p_HD]
        m[1] = [(1 - p_S1D) * p_S1H, (1 - p_S1D) * (1 - p_S1H - p_S1S2), (1 - p_S1D) * p_S1S2, p_S1D]
        m[2] = [0, 0, 1 - p_S2D, p_S2D]
        m[3] = [0, 0, 0, 1]
        assert np.allclose(m.sum(1), 1)
        return m

    def trace(m):
        M = np.zeros((n_cycles + 1, 4))
        M[0] = [1, 0, 0, 0]
        for t in range(n_cycles):
            M[t + 1] = M[t] @ m
        return M

    M_soc, M_B = trace(P(p(r_S1S2))), trace(P(p(r_S1S2 * hr_B)))
    t = np.arange(n_cycles + 1)
    wcc = np.where((t + 1) % 2 == 0, 2 / 3, 4 / 3)
    wcc[0] = wcc[-1] = 1 / 3
    dwe, dwc = 1 / (1 + d_e) ** t, 1 / (1 + d_c) ** t
    vec = lambda d: np.array([d["H"], d["S1"], d["S2"], d["D"]])
    uA = dict(u, S1=u_trtA)
    cA = dict(c, S1=c["S1"] + c_trtA, S2=c["S2"] + c_trtA)
    cB = dict(c, S1=c["S1"] + c_trtB, S2=c["S2"] + c_trtB)
    cAB = dict(c, S1=c["S1"] + c_trtA + c_trtB, S2=c["S2"] + c_trtA + c_trtB)
    spec = {"SoC": (M_soc, u, c), "A": (M_soc, uA, cA), "B": (M_B, u, cB), "AB": (M_B, uA, cAB)}
    res = {k: {"cost": float((M @ vec(cc)) @ (dwc * wcc)), "qaly": float((M @ vec(uu)) @ (dwe * wcc))}
           for k, (M, uu, cc) in spec.items()}
    # efficient frontier (strong then extended dominance), as dampack::calculate_icers
    order = sorted(res, key=lambda k: (res[k]["cost"], -res[k]["qaly"]))
    status = {k: "ND" for k in order}
    best_q = -1e18
    for k in order:  # strong dominance
        if res[k]["qaly"] <= best_q:
            status[k] = "D"
        best_q = max(best_q, res[k]["qaly"])
    while True:  # extended dominance
        nd = [k for k in order if status[k] == "ND"]
        icers = [(res[b]["cost"] - res[a]["cost"]) / (res[b]["qaly"] - res[a]["qaly"]) for a, b in zip(nd, nd[1:])]
        bad = [nd[i + 1] for i in range(len(icers) - 1) if icers[i] > icers[i + 1]]
        if not bad:
            break
        status[bad[0]] = "ED"
    nd = [k for k in order if status[k] == "ND"]
    inc = {}
    for a, b in zip(nd, nd[1:]):
        dc, dq = res[b]["cost"] - res[a]["cost"], res[b]["qaly"] - res[a]["qaly"]
        inc[b] = {"inc_cost": dc, "inc_qaly": dq, "icer": dc / dq}
    return M_soc, res, status, inc


def fmt_dollar(x):
    return f"{round(x):,}"


def compare():
    M, res, status, inc = run(13000.0)
    rows, hit, n = [], 0, 0

    def chk(name, ours, printed):
        nonlocal hit, n
        n += 1
        ok = ours == printed
        hit += ok
        rows.append({"quantity": name, "ours": ours, "printed": printed, "match": ok})

    for t in range(6):
        for j, s in enumerate(["H", "S1", "S2", "D"]):
            chk(f"Table3 cycle{t} {s}", f"{M[t, j]:.3f}", PRINTED["trace_soc"][t][j])
    for k in ["SoC", "A", "B", "AB"]:
        chk(f"Table4 cost {k}", fmt_dollar(res[k]["cost"]), PRINTED["cost"][k])
        chk(f"Table4 QALY {k}", f"{res[k]['qaly']:.3f}", PRINTED["qaly"][k])
        chk(f"Table5 status {k}", status[k], PRINTED["status"][k])
    for k in ["B", "AB"]:
        chk(f"Table5 inc cost {k}", fmt_dollar(inc[k]["inc_cost"]), PRINTED["inc_cost"][k])
        chk(f"Table5 inc QALY {k}", f"{inc[k]['inc_qaly']:.3f}", PRINTED["inc_qaly"][k])
        chk(f"Table5 ICER {k}", fmt_dollar(inc[k]["icer"]), PRINTED["icer"][k])
    _, res12, status12, inc12 = run(12000.0)
    out = {
        "source": "Alarid-Escudero et al., Med Decis Making 2023;43(1):3-20, doi:10.1177/0272989X221103163",
        "registry": "BASELINE-REGISTRY.md APPEND 2026-11-30",
        "matched": hit, "declared": n, "rows": rows,
        "ours_unrounded": {"results": res, "status": status, "incremental": inc},
        "table2_ctrtB_12000_reading": {"results": res12, "status": status12, "incremental": inc12,
                                       "note": "Table 2 prints $12,000 for treatment B; text and code use $13,000"},
        "interval": "n/a — deterministic arithmetic",
    }
    OUT.write_text(json.dumps(out, indent=1))
    print(f"matched {hit}/{n}")
    for r in rows:
        if not r["match"]:
            print("MISS", r)
    for k in ["B", "AB"]:
        print(k, {kk: round(v, 3) for kk, v in inc[k].items()})
    print("c_trtB=12000 reading:", {k: round(v["icer"]) for k, v in inc12.items()}, status12)


if __name__ == "__main__":
    compare()
