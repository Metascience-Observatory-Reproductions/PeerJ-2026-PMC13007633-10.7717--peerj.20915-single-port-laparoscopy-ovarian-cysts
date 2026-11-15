"""Consistency checks for the PMC13007633 reproduction.  Needs numpy and scipy; run `python checks.py`.

1  where each block sits in the seed-123 stream, and what lies between the blocks
2  the rule "draws below 0 are skipped" (needed for four columns) and what happens without it
3  the clipping of the tumour diameter at 5 and 10 cm
4  how tightly the cells fix the (a, b) of each normal block (integers fix them loosely)
5  how tightly the cells fix the probabilities of the categorical blocks
6  Total satisfaction against satisfaction; the group order of the two supplements
7  the paper's own tables (means, SDs, p-values, counts, mean differences, odds ratios) recomputed
8  Supplemental Information 2 (complications) against Table 3 and the shoulder-pain column
9  columns that share stream positions are perfectly correlated patient by patient
10 Table 7 standardized mean differences recomputed
"""
import csv
import itertools
import sys
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.optimize import linprog

import replay as R

HERE = Path(__file__).resolve().parent
ROWS = list(csv.DictReader(open(R.DATA, encoding="utf-8")))
GROUP = np.array([r["Group"] for r in ROWS])
SING, MULTI = GROUP == "Single-port", GROUP == "Multi-port"
SAT, SHO = R.SAT, R.SHOULDER


def col(name):
    return np.array([float(r[name]) for r in ROWS])


def head(s):
    print(f"\n=== {s}")


# ---------------------------------------------------------------------------------------- 1
head("1. Stream layout (positions are indexes into runif(); normal k = uniforms 2k, 2k+1; 0-based, end exclusive)")
blocks = [("Age", "both", 0, 428), ("Pathology type", "single", 1574, 1704), ("Pathology type", "multi", 1704, 1834),
          (SHO, "single", 5502, 5632), (SHO, "multi", 5632, 5762), (SAT, "single", 9134, 9264), (SAT, "multi", 9264, 9394)]
for c, (d, a_start, a, b) in R.UNIFORM.items():
    blocks.append((c, "both", a_start, a_start + 260))
t0, t1 = R.normal_block(0, 260, 7.5, 1.5)[1], None
blocks.append(("Tumor diameter (cm)", "both", 0, 2 * t0))
for c, (d, blk) in R.NORMAL.items():
    for g, (s, a, b, neg) in zip(("single", "multi"), blk):
        end = R.normal_block(s, R.G, a, b, neg)[1]
        blocks.append((c, g, 2 * s, 2 * end))
blocks.sort(key=lambda x: (x[2], x[3]))
print(f"{'column':45s} {'group':7s} {'first uniform':>13s} {'end':>6s}")
for c, g, s, e in blocks:
    print(f"{c[:45]:45s} {g:7s} {s:13d} {e:6d}")
# the stream positions overlap at the start (tumour/CRP, BMI/IL6): list the gaps in the union of all blocks
covered = np.zeros(9400, bool)
for _, _, s, e in blocks:
    covered[s:e] = True
gaps, i = [], 0
while i < 9394:
    if not covered[i]:
        j = i
        while j < 9394 and not covered[j]:
            j += 1
        gaps.append((i, j))
        i = j
    else:
        i += 1
print("uniforms not used by any column of the sheet (start, end, length):", [(s, e, e - s) for s, e in gaps])
print(f"total {sum(e - s for s, e in gaps)} of 9394 uniforms; every gap length is "
      f"{'even' if all((e - s) % 2 == 0 for s, e in gaps) else 'not always even'}")
print("consecutive blocks (end of one = start of the next):")
for (c1, g1, s1, e1), (c2, g2, s2, e2) in zip(blocks, blocks[1:]):
    if e1 == s2:
        print(f"   {c1[:30]} {g1} -> {c2[:30]} {g2} at {s2}")

# ---------------------------------------------------------------------------------------- 2
head("2. Draws below 0 are skipped (bleeding, procalcitonin, three-month AMH)")
for c in ("Intraoperative bleeding(ml)", "Procalcitonin", "Three months after surgeryAMH"):
    d, blk = R.NORMAL[c]
    pub = col(c)
    for g, (s, a, b, neg), sel in zip(("single", "multi"), blk, (SING, MULTI)):
        vals, k = R.normal_block(s, R.G, a, b, True)
        raw = a + b * R.Z[s:k]
        skipped = raw[raw < 0]
        keep = R.normal_block(s, R.G, a, b, False)[0]         # same stream, nothing skipped
        n_keep = int((pub[sel] == np.round(keep, d)).sum())
        first_bad = next((i + 1 for i in range(R.G) if pub[sel][i] != round(keep[i], d)), None)
        n_with = int((pub[sel] == np.round(vals, d)).sum())
        print(f"{c[:32]:32s} {g:6s}: {len(skipped):2d} negative draws skipped (min {skipped.min():9.3f}), "
              f"cells reproduced with the rule {n_with}/130, without it {n_keep}/130 (first mismatch at row {first_bad})")
    print(f"{'':32s} smallest published value {pub.min()}")

# ---------------------------------------------------------------------------------------- 3
head("3. Tumour diameter held at 5 and 10 cm")
raw, _ = R.normal_block(0, 260, 7.5, 1.5)
pub = col("Tumor diameter (cm)")
lo, hi = raw < 4.95, raw >= 10.05
print(f"draws below 5: {int(lo.sum())} (published 5.0 in {int((pub[lo] == 5).sum())}); "
      f"above 10: {int(hi.sum())} (published 10.0 in {int((pub[hi] == 10).sum())}); "
      f"published values < 5 or > 10: {int(((pub < 5) | (pub > 10)).sum())}; cells at exactly 5 or 10: {int(((pub == 5) | (pub == 10)).sum())}")

# ---------------------------------------------------------------------------------------- 4
head("4. Range of (a, b) that reproduces every cell of a normal block (published = round(a + b*z, d)); LP bounds")
print(f"{'column':45s} {'group':6s} {'d':>1s} {'a range':>22s} {'b range':>22s}")
for c, (d, blk) in R.NORMAL.items():
    pub = col(c)
    for g, (s, a, b, neg), sel in zip(("single", "multi"), blk, (SING, MULTI)):
        vals, k = R.normal_block(s, R.G, a, b, neg)
        z = (vals - a) / b
        tol = 0.5 * 10 ** -d
        M = np.c_[np.ones_like(z), z]
        A = np.vstack([M, -M])
        B = np.r_[pub[sel] + tol, -(pub[sel] - tol)]
        out = []
        for cvec in ([1, 0], [-1, 0], [0, 1], [0, -1]):
            r = linprog(cvec, A_ub=A, b_ub=B, bounds=[(None, None)] * 2)
            out.append(r.x[0] if cvec[0] else r.x[1])
        print(f"{c[:45]:45s} {g:6s} {d:1d} [{out[0]:9.4f},{out[1]:9.4f}] [{out[2]:9.4f},{out[3]:9.4f}]   "
              f"used a={a}, b={b}")

# ---------------------------------------------------------------------------------------- 5
head("5. Categorical blocks: the uniform draws sort the categories (the cut points the probabilities must hit)")
for c, (codes, blk) in R.CATEGORICAL.items():
    pub = col(c)
    for g, (s, p), sel in zip(("single", "multi"), blk, (SING, MULTI)):
        u = R.U[s:s + R.G]
        ps, perm = R.revsort(np.asarray(p) / np.sum(p), range(len(p)))
        order = [codes[i] for i in perm]
        cum = np.cumsum(ps)
        cats = []
        for code in order:
            m = u[pub[sel] == code]
            cats.append((code, int(len(m)), float(m.min()), float(m.max())))
        gaps_ok = all(cats[i][3] < cum[i] < cats[i + 1][2] for i in range(len(cats) - 1))
        print(f"{c[:30]:30s} {g:6s} p={p} -> sorted order {order}; per category (code, n, min u, max u): "
              + "; ".join(f"({a}, {n}, {lo:.4f}, {hi:.4f})" for a, n, lo, hi in cats)
              + f"; cut points {np.round(cum[:-1], 3).tolist()} fall in the gaps: {gaps_ok}")
print("(any probability vector whose cut points fall in the same gaps gives the same cells; "
      "the vectors used are the first two-decimal solutions, not known values)")

# ---------------------------------------------------------------------------------------- 6
head("6. Derived column and group order")
sat, tot = col(SAT), col("Total satisfaction")
print(f"Total satisfaction == (satisfaction >= 2): {int((tot == (sat >= 2)).sum())} of 260 rows")
print(f"Group order: rows 2-131 {sorted(map(str, set(GROUP[:130])))}, rows 132-261 {sorted(map(str, set(GROUP[130:])))}")

# ---------------------------------------------------------------------------------------- 7
head("7. The paper's tables recomputed from the sheet (Welch t-test for means; printed value in brackets)")


def ms(name, sel):
    x = col(name)[sel]
    return x.mean(), x.std(ddof=1)


T = [  # name, (multi mean, sd), (single mean, sd) as printed in Tables 1, 2, 4, 5 and the decimals printed
    ("Age", (37, 11), (38, 10), 0), ("BMI", (29.5, 3.8), (29.1, 3.8), 1),
    ("Tumor diameter (cm)", (7.43, 1.38), (7.50, 1.26), 2),
    ("Operation time(min)", (101, 9), (100, 9), 0), ("Intraoperative bleeding(ml)", (29, 15), (31, 13), 0),
    ("VAS score at 24 h after surgery", (3.72, 1.30), (2.36, 0.86), 2),
    ("Time to the first exhaust after surgery(h)", (21.1, 4.1), (15.1, 2.9), 1),
    ("Time to the first ambulation after surgery(h)", (20.9, 3.2), (13.6, 2.4), 1),
    ("Postoperative hospital stay(day)", (5.33, 1.50), (3.99, 0.60), 2),
    ("Total inpatient costs (yuan)", (19036, 4403), (17130, 3793), 0),
    ("CRP", (27.9, 5.9), (22.0, 4.4), 1), ("IL6", (31, 6), (26, 5), 0),
    ("Procalcitonin", (0.24, 0.14), (0.07, 0.04), 2),
    ("PreoperativeAMH", (3.77, 0.73), (3.66, 0.72), 2), ("Postoperative 1 monthAMH", (3.72, 0.71), (3.72, 0.66), 2),
    ("Three months after surgeryAMH", (3.10, 1.38), (3.18, 1.44), 2)]
n_ok = 0
for name, pm, ps_, d in T:
    (m1, s1), (m2, s2) = ms(name, MULTI), ms(name, SING)
    tol = 0.5 * 10 ** -d + 1e-9
    ok = all(abs(x - y) <= tol for x, y in ((m1, pm[0]), (s1, pm[1]), (m2, ps_[0]), (s2, ps_[1])))
    n_ok += ok
    p = stats.ttest_ind(col(name)[MULTI], col(name)[SING], equal_var=False).pvalue
    print(f"{name[:42]:42s} multi {m1:10.4g} ± {s1:8.4g} [{pm[0]} ± {pm[1]}]  single {m2:10.4g} ± {s2:8.4g} "
          f"[{ps_[0]} ± {ps_[1]}]  p = {p:.3g}  {'ok' if ok else 'DIFFERS'}")
print(f"{n_ok} of {len(T)} mean ± SD pairs equal the printed Tables 1, 2, 4, 5 values at their printed precision")

path = col("Pathology type")
print("Table 1 pathology counts, multi 1-4:", [int(((path == k) & MULTI).sum()) for k in range(1, 5)],
      "[33, 27, 33, 37]; single:", [int(((path == k) & SING).sum()) for k in range(1, 5)], "[34, 30, 35, 31]")
sh = col(SHO)
print("Table 3 shoulder pain 0/1, multi:", [int(((sh == k) & MULTI).sum()) for k in (0, 1)], "[93, 37]; single:",
      [int(((sh == k) & SING).sum()) for k in (0, 1)], "[31, 99]")
print("Table 6 satisfaction 1/2/3, multi:", [int(((sat == k) & MULTI).sum()) for k in (1, 2, 3)], "[37, 70, 23]; single:",
      [int(((sat == k) & SING).sum()) for k in (1, 2, 3)], "[3, 46, 81]; total satisfaction 0/1, multi:",
      [int(((tot == k) & MULTI).sum()) for k in (0, 1)], "[37, 93]; single:", [int(((tot == k) & SING).sum()) for k in (0, 1)], "[3, 127]")

print("\nTable 8 mean difference (single - multi) with 95% CI (pooled-variance t interval; printed in brackets):")
T8 = {"VAS score at 24 h after surgery": (-1.35, -1.62, -1.09), "Time to the first exhaust after surgery(h)": (-5.91, -6.77, -5.04),
      "Time to the first ambulation after surgery(h)": (-7.32, -8.01, -6.63), "Postoperative hospital stay(day)": (-1.34, -1.62, -1.07),
      "Total inpatient costs (yuan)": (-1906.18, -2905.20, -907.17), "CRP": (-5.86, -7.13, -4.58), "IL6": (-4.62, -5.96, -3.29),
      "Procalcitonin": (-0.17, -0.19, -0.14)}
for name, (md, lo, hi) in T8.items():
    s, m = col(name)[SING], col(name)[MULTI]
    d = s.mean() - m.mean()
    sp2 = ((len(s) - 1) * s.var(ddof=1) + (len(m) - 1) * m.var(ddof=1)) / (len(s) + len(m) - 2)
    se = np.sqrt(sp2 * (1 / len(s) + 1 / len(m)))
    t = stats.t.ppf(0.975, len(s) + len(m) - 2)
    print(f"  {name[:42]:42s} {d:9.3f} ({d - t * se:9.3f}, {d + t * se:9.3f})   [{md} ({lo}, {hi})]")

print("\nTable 9 odds ratios (single-port vs multi-port; Wald 95% CI; printed in brackets):")
for lab, (a, b, c_, d_), pr in (("shoulder pain", (99, 31, 37, 93), "8.03 (4.61, 14.0)"),
                                ("total satisfaction", (127, 3, 93, 37), "16.8 (5.04, 56.3)")):
    OR = a * d_ / (b * c_)
    se = np.sqrt(1 / a + 1 / b + 1 / c_ + 1 / d_)
    print(f"  {lab:20s} OR {OR:.2f} ({np.exp(np.log(OR) - 1.96 * se):.2f}, {np.exp(np.log(OR) + 1.96 * se):.2f})   [{pr}]")

print("\nTable 7 ('before' and 'after matching' columns are identical in the paper), mean (SD), multi vs single, from all 260 rows:")
T7 = {"Age": "36.93 (10.78) 37.63 (10.12)", "BMI": "29.51 (3.78) 29.10 (3.77)", "Tumor diameter (cm)": "7.43 (1.38) 7.50 (1.26)",
      "Operation time(min)": "100.96 (9.00) 99.73 (8.76)", "Intraoperative bleeding(ml)": "29.32 (15.34) 31.15 (13.16)",
      "Pathology type": "2.57 (1.15) 2.48 (1.12)"}
for name, pr in T7.items():
    (m1, s1), (m2, s2) = ms(name, MULTI), ms(name, SING)
    print(f"  {name[:30]:30s} {m1:.2f} ({s1:.2f}) {m2:.2f} ({s2:.2f})   [{pr}]")

# ---------------------------------------------------------------------------------------- 8
head("8. Supplemental Information 2 (complications; not reproduced)")
s2 = HERE / "supplement-2-complications.csv"
if not s2.exists():
    print("supplement-2-complications.csv not found (run transcribe.py after placing the workbook in sources/)")
else:
    rows2 = list(csv.DictReader(open(s2, encoding="utf-8")))
    g2 = np.array([r["group"] for r in rows2])
    print("same group order as supplement 1:", bool((g2 == GROUP).all()), "; patient_id 1-260:",
          [int(r["patient_id"]) for r in rows2] == list(range(1, 261)))
    printed = {"Lower extremity venous thrombosis": (3, 2), "surgical_infection": (1, 1),
               "intra_abdominal_bleeding": (0, 1), "postoperative_fever": (3, 3)}      # Table 3: multi, single events
    u40 = R.unif_rand(R.r_set_seed(R.SEED), 40000)
    for name, (pm, ps_) in printed.items():
        x = np.array([float(r[name]) for r in rows2])
        em, es = int(x[g2 == "Multi-port"].sum()), int(x[g2 == "Single-port"].sum())
        seps = []
        for lab, sel in (("single", g2 == "Single-port"), ("multi", g2 == "Multi-port")):
            y = x[sel]
            n_sep = 0
            if 0 < y.sum() < len(y):
                for s in range(0, 40000 - 130):
                    w = u40[s:s + 130]
                    a_, b_ = w[y == 1], w[y == 0]
                    if a_.max() < b_.min() or a_.min() > b_.max():
                        n_sep += 1
            seps.append(f"{lab}: no events" if y.sum() == 0 else
                        f"{lab}: {int(y.sum())} events, {n_sep} start positions in 40,000 where one cut point on the uniforms separates them")
        print(f"  {name:34s} events multi {em} [Table 3: {pm}], single {es} [{ps_}]; " + "; ".join(seps))
    print("  shoulder pain in supplement 1 vs Table 3 counts: see section 7 (identical).")
    print("  Rare events are separable by one cut point at many positions by chance, so this scan neither "
          "supports nor excludes a stream origin for these four columns.")

# ---------------------------------------------------------------------------------------- 9
head("9. Columns that share stream positions are perfectly correlated patient by patient")
print("tumour diameter and CRP both start at normal 0; BMI and IL6 both start at normal 260 (see section 1).")
for a, b in (("Tumor diameter (cm)", "CRP"), ("BMI", "IL6")):
    xa, xb = col(a), col(b)
    rs = [np.corrcoef(xa[sel], xb[sel])[0, 1] for sel in (SING, MULTI)]
    print(f"  Pearson r between {a} and {b} over the 130 patients of each group: single {rs[0]:.4f}, multi {rs[1]:.4f}")
for a, b in (("Age", "BMI"), ("BMI", "CRP"), ("CRP", "IL6"), ("Tumor diameter (cm)", "IL6")):
    xa, xb = col(a), col(b)
    rs = [np.corrcoef(xa[sel], xb[sel])[0, 1] for sel in (SING, MULTI)]
    print(f"  (for comparison) r between {a} and {b}: single {rs[0]:.3f}, multi {rs[1]:.3f}")

# ---------------------------------------------------------------------------------------- 10
head("10. Table 7 standardized mean differences (single - multi, pooled-SD formula; printed in brackets)")
for name, pr in (("Age", 0.069), ("BMI", -0.110), ("Tumor diameter (cm)", 0.062), ("Operation time(min)", -0.139),
                 ("Intraoperative bleeding(ml)", 0.139), ("Pathology type", -0.075)):
    (m1, s1), (m2, s2) = ms(name, MULTI), ms(name, SING)
    print(f"  {name[:30]:30s} {(m2 - m1) / np.sqrt((s1 ** 2 + s2 ** 2) / 2):7.3f}   [{pr}]")
