"""Builds Tables 4-7 from the CSV files.
Usage: python3 make_tables.py RESULTS_DIR OUT_DIR"""
import collections
import csv
import statistics as st
import sys

RES, OUT = sys.argv[1], sys.argv[2]


def med(fname):
    g = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{RES}/{fname}.csv")):
        g[(r["label"], r["method"], int(r["queries_per_update"]), int(r["updates_done"]))].append(r)
    return {k: {c: st.median(float(x[c]) for x in rs) for c in rs[0]
                if c not in ("label", "family", "method", "dist_checksum")} for k, rs in g.items()}


def f(x, d=2):
    return f"{x:,.{d}f}"


e1, e2, e3, e4 = med("e1_synthetic"), med("e2_roads"), med("e3_updates"), med("e4_queries")

# Table 4: synthetic graphs
rows = []
for fam, sizes in (("Random", [1000, 2000, 5000, 10000, 20000, 50000]),
                   ("Grid", [1024, 2025, 5041, 10000, 19881, 50176])):
    for n in sizes:
        L = f"{fam.lower()}_{n}"
        D, R, T = (e1[(L, m, 0, 2000)] for m in ("dijkstra", "rr", "ett"))
        rows.append(f"{fam} & {n:,} & {f(D['update_us'])} & {f(R['update_us'])} & {f(T['update_us'])} & "
                    f"{f(T['layer1_us'])} & {f(T['layer2_us'])} & {f(T['affected_k'], 1)} & "
                    f"{f(D['update_us'] / T['update_us'], 1)}$\\times$ \\\\")
open(f"{OUT}/tab_synthetic.tex", "w").write("\n".join(rows) + "\n")

# Table 5: road networks
ROADS = [("OSM-road-d.Vellore", "Vellore"), ("OSM-road-d.Chennai", "Chennai"),
         ("OSM-road-d.Bengaluru", "Bengaluru"), ("USA-road-d.NY", "New York")]
rows = []
for lab, name in ROADS:
    D, R, T = (e2[(lab, m, 0, 1000)] for m in ("dijkstra", "rr", "ett"))
    rows.append(f"{name} & {int(T['n']):,} & {int(T['m']):,} & {f(D['update_us'] / 1000)} & {f(R['update_us'], 1)} & "
                f"{f(T['update_us'], 1)} & {f(T['layer1_us'], 1)} & {f(T['layer2_us'], 1)} & {f(T['affected_k'], 1)} & "
                f"{int(T['cutoffs'])} & {f(D['update_us'] / T['update_us'], 1)}$\\times$ \\\\")
open(f"{OUT}/tab_roads.tex", "w").write("\n".join(rows) + "\n")

# Table 6: connectivity questions on New York
rows = []
for q in (0, 1, 10, 100):
    if q == 0:
        R, T = e2[("USA-road-d.NY", "rr", 0, 1000)], e2[("USA-road-d.NY", "ett", 0, 1000)]
    else:
        R, T = e4[(f"ny_q{q}", "rr", q, 1000)], e4[(f"ny_q{q}", "ett", q, 1000)]
    ratio = R["total_us"] / T["total_us"]
    who = f"ours {f(ratio, 1)}$\\times$ faster" if ratio >= 1 else f"RR {f(1 / ratio, 1)}$\\times$ faster"
    rows.append(f"{q} & {f(R['update_us'], 1)} & {f(R['query_us'], 1)} & {f(R['total_us'], 1)} & "
                f"{f(T['update_us'], 1)} & {f(T['query_us'], 1)} & {f(T['total_us'], 1)} & {who} \\\\")
open(f"{OUT}/tab_queries.tex", "w").write("\n".join(rows) + "\n")

# Table 7: growing number of updates on New York
rows = []
prev = 0
for c in (1000, 5000, 10000, 20000):
    D = e3.get(("ny_updates", "dijkstra", 0, c))
    R, T = e3[("ny_updates", "rr", 0, c)], e3[("ny_updates", "ett", 0, c)]
    dt = f(D["window_update_us"], 1) if D else "--"
    dm = f(D["peak_mb"], 1) if D else "--"
    rows.append(f"{prev + 1:,}--{c:,} & {dt} & {f(R['window_update_us'], 1)} & {f(T['window_update_us'], 1)} & "
                f"{dm} & {f(R['peak_mb'], 1)} & {f(T['peak_mb'], 1)} & {f(T['affected_k'], 1)} \\\\")
    prev = c
open(f"{OUT}/tab_updates.tex", "w").write("\n".join(rows) + "\n")
print("tables written to", OUT)
