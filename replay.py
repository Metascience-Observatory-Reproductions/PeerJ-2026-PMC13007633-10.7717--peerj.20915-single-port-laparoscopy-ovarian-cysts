"""Regenerate the supplementary dataset of PMC13007633 from R's set.seed(123).

Paper: "Comparative analysis of the efficacy of single-port versus traditional multi-port laparoscopic
surgery for ovarian cysts : a retrospective cohort study", PeerJ 14, e20915 (2026).
https://doi.org/10.7717/peerj.20915

The supplementary workbook (Supplemental Information 1, "Raw clinical data comparing single-hole and
multi-hole groups", transcribed in the .csv next to this file) has 260 rows (rows 2-131 "Single-port",
rows 132-261 "Multi-port") and 20 data columns. This script regenerates all 20 columns, 5,200 cells,
from the default random number generator of R (Mersenne-Twister, "Inversion" normals, "Rejection"
sampling) seeded with 123, using NumPy only:

    set.seed(123)
    Age       <- sample(18:55, 260, replace = TRUE)
    OpTime    <- round(runif(260, 85, 115), 1)            # one draw per row, both groups together
    PreAMH    <- round(runif(260, 2.5, 5), 2)
    Post1AMH  <- round(runif(260, 2.5, 5), 2)
    # ... and for every other column one block per group, each block read from the same
    # set.seed(123) stream at a fixed position (the POSITION tables below), for example
    #   CRP (single-port)  <- round(rnorm(130, 22, 5), 2)       # normals 0-129
    #   bleeding           <- round(x[x >= 0][1:130])           # x = rnorm(...) from normal 1177, negatives dropped
    #   Pathology type     <- sample(1:4, 130, TRUE, prob = c(.27, .24, .27, .22))   # uniforms 1574-1703

Every column is a different slice of the SAME stream (seed 123); the slices overlap in places (CRP and the
tumour diameter both start at normal 0). What the original program did between slices is not known, so the
start of each slice is given explicitly. See README.md for the full position table.

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne Twister,
two uniforms per normal, Wichura's AS241 inverse normal, R's rejection sampling and its prob-weighted
sampling with revsort); `Rscript replay.R` gives the same numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PeerJ-2026-PMC13007633-10.7717--peerj.20915-single-port-laparoscopy-ovarian-cysts.csv"
SEED = 123
N_UNIF = 9400            # uniforms needed: the last block (satisfaction) ends at 9394
G = 130                  # patients per group


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def normals_from_uniforms(u):
    """R's default rnorm(): normal k uses uniforms 2k and 2k+1 ('Inversion', BIG = 2^27)."""
    big = 134217728.0
    n = len(u) // 2
    return np.array([qnorm((float(int(big * u[2 * k])) + u[2 * k + 1]) / big) for k in range(n)])


def revsort(a, ib):
    """R's revsort(): heapsort a[] into descending order, permuting ib[] alongside (tie order matters)."""
    a = [None] + list(a)
    ib = [None] + list(ib)
    n = len(a) - 1
    if n <= 1:
        return a[1:], ib[1:]
    l, ir = (n >> 1) + 1, n
    while True:
        if l > 1:
            l -= 1
            ra, ii = a[l], ib[l]
        else:
            ra, ii = a[ir], ib[ir]
            a[ir], ib[ir] = a[1], ib[1]
            ir -= 1
            if ir == 1:
                a[1], ib[1] = ra, ii
                return a[1:], ib[1:]
        i, j = l, l << 1
        while j <= ir:
            if j < ir and a[j] > a[j + 1]:
                j += 1
            if ra > a[j]:
                a[i], ib[i] = a[j], ib[j]
                i = j
                j += i
            else:
                j = ir + 1
        a[i], ib[i] = ra, ii


# ---------------------------------------------------------------- the recipe ---------------
U = unif_rand(r_set_seed(SEED), N_UNIF)          # set.seed(123); runif(9400)
Z = normals_from_uniforms(U[: 2 * 4567])          # set.seed(123); rnorm(4567)


def r_sample_int(start, n, dn):
    """sample.int(dn, n, replace = TRUE) from uniform `start`: rejection on 16-bit draws (R >= 3.6)."""
    bits = int(np.ceil(np.log2(dn)))
    out, k = [], start
    while len(out) < n:
        v = int(np.floor(U[k] * 65536)) & ((1 << bits) - 1)
        k += 1
        if v < dn:
            out.append(v)
    return np.array(out) + 1, k


def r_sample_prob(start, n, codes, p):
    """sample(codes, n, replace = TRUE, prob = p) from uniform `start` (fewer than 200 categories)."""
    p = np.asarray(p, float)
    p = p / p.sum()
    ps, perm = revsort(p, range(len(p)))
    cum = np.cumsum(ps)
    out = []
    for r in U[start:start + n]:
        j = 0
        while j < len(p) - 1 and not r <= cum[j]:
            j += 1
        out.append(codes[perm[j]])
    return np.array(out), start + n


def normal_block(start, n, a, b, drop_negative=False):
    """a + b * z for n values from normal `start`; with drop_negative, draws below 0 are skipped."""
    vals, k = [], start
    while len(vals) < n:
        v = a + b * Z[k]
        k += 1
        if not drop_negative or v >= 0:
            vals.append(v)
    return np.array(vals), k


def uniform_block(start, n, a, b):
    return a + b * U[start:start + n], start + n


# (column, [(group, start, params)]) in the order of the workbook.  Positions: `u` = index into the
# runif stream, `z` = index into the rnorm stream (normal k = uniforms 2k and 2k+1).  d = decimals printed.
NORMAL = {
    # column: (decimals, [(z start, a, b, drop_negative), single-port, then multi-port])
    "BMI": (1, [(260, 28.76, 3.71, False), (390, 29.46, 3.86, False)]),
    "Intraoperative bleeding(ml)": (0, [(1177, 30.3, 14.97, True), (1311, 27.32, 17.01, True)]),
    "VAS score at 24 h after surgery": (0, [(1451, 2.28, 0.96, False), (1581, 3.66, 1.05, False)]),
    "Time to the first exhaust after surgery(h)": (0, [(1711, 15.094, 2.984, False), (1841, 20.715, 3.646, False)]),
    "Time to the first ambulation after surgery(h)": (0, [(1971, 13.839, 2.606, False), (2101, 21.22, 3.51, False)]),
    "Postoperative hospital stay(day)": (1, [(2231, 4.06, 0.67, False), (2361, 5.33, 1.44, False)]),
    "CRP": (2, [(0, 22.0, 5.0, False), (130, 28.0, 6.0, False)]),
    "IL6": (2, [(260, 26.0, 5.0, False), (390, 31.0, 6.0, False)]),
    "Procalcitonin": (2, [(3458, 0.06, 0.04, True), (3600, 0.17, 0.22, True)]),
    "Three months after surgeryAMH": (2, [(4301, 3.09, 1.4, True), (4433, 3.07, 1.51, True)]),
    "Total inpatient costs (yuan)": (0, [(2491, 16807.6, 3667.26, False), (2621, 19544.23, 4616.71, False)]),
}
UNIFORM = {   # one block of 260 over both groups: column: (decimals, u start, a, b)
    "Operation time(min)": (1, 428, 85.0, 30.0),
    "PreoperativeAMH": (2, 688, 2.5, 2.5),
    "Postoperative 1 monthAMH": (2, 948, 2.5, 2.5),
}
SAT = "Subjective satisfaction with scars (not satisfied, 2 satisfied, 3 very satisfied, full Intent = Very satisfied rate + Satisfaction rate"
SHOULDER = "The incidence of postoperative shoulder pain (1 To have, 0 For no)"
CATEGORICAL = {   # column: (codes, [(u start, p), single-port, then multi-port])
    "Pathology type": ([1, 2, 3, 4], [(1574, [.27, .24, .27, .22]), (1704, [.28, .27, .24, .21])]),
    SHOULDER: ([0, 1], [(5502, [.22, .78]), (5632, [.64, .36])]),
    SAT: ([1, 2, 3], [(9134, [.07, .30, .63]), (9264, [.33, .49, .18])]),
}


def generate():
    """Return {column: (decimals, generated values (260,), kind)} for all 20 data columns."""
    gen = {}
    age, _ = r_sample_int(0, 260, 38)
    gen["Age"] = (0, 17 + age.astype(float), "int")
    tumour, _ = normal_block(0, 260, 7.5, 1.5)
    gen["Tumor diameter (cm)"] = (1, np.clip(tumour, 5.0, 10.0), "num")      # held at 5 and 10
    for col, (d, a_start, a, b) in UNIFORM.items():
        gen[col] = (d, uniform_block(a_start, 260, a, b)[0], "num")
    for col, (d, blocks) in NORMAL.items():
        gen[col] = (d, np.concatenate([normal_block(s, G, a, b, neg)[0] for s, a, b, neg in blocks]), "num")
    for col, (codes, blocks) in CATEGORICAL.items():
        gen[col] = (None, np.concatenate([r_sample_prob(s, G, codes, p)[0] for s, p in blocks]).astype(float), "cat")
    gen["Total satisfaction"] = (None, (gen[SAT][1] >= 2).astype(float), "cat")   # 1 = satisfied or very satisfied
    return gen


def fmt_diff(d):
    return "0" if d == 0 else f"{d:.2e}"


def main():
    rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
    assert len(rows) == 260 and rows[0]["Group"] == "Single-port" and rows[-1]["Group"] == "Multi-port"
    gen = generate()
    cols = [c for c in rows[0] if c not in ("sheet_row", "Group")]
    assert set(cols) == set(gen), set(cols) ^ set(gen)

    out = [{"sheet_row": r["sheet_row"], "Group": r["Group"]} for r in rows]
    tally = {}
    bad = []
    for col in cols:
        d, vals, kind = gen[col]
        ok_n = 0
        for i, r in enumerate(rows):
            pub, g = float(r[col]), float(vals[i])
            ok = (pub == round(g, d)) if d is not None else (pub == g)
            ok_n += ok
            if not ok:
                bad.append((r["sheet_row"], col, pub, g))
            out[i][f"{col}_published"] = r[col]
            out[i][f"{col}_generated"] = repr(g)
            out[i][f"{col}_diff"] = fmt_diff(pub - g) if kind == "num" else ""
        tally[col] = ok_n

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)

    for col in cols:
        print(f"{tally[col]:3d} / 260  {col}")
    ok, n = sum(tally.values()), 260 * len(cols)
    print(f"\n{ok} of {n} published cells reproduced exactly ({len(cols)} columns x 260 rows; "
          f"numeric cells equal round(generated, printed decimals), categorical cells equal the generated category).")
    for b in bad[:20]:
        print("MISMATCH", b)
    sys.exit(0 if ok == n else 1)


if __name__ == "__main__":
    main()
