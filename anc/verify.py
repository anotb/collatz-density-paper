"""Consolidated verification for paper.md (fixed-binary-time propagation, K = 116 row B / K = 117 row A).

Run (light, about a minute, well under 1 GB):
    PYTHONIOENCODING=utf-8 python verify.py > verify_out.txt

Rigour model.
  * Every schedule quantity (S_0, B_j, r_j, k_j, dmax_j, dmin_j, q, the seed schedule) is an exact integer.
  * Every real quantity that decides K (log2 3, the mixing profiles, the deficits, the sums, the mean, the
    tail, the clock and count constants, a_1) is an mpmath `iv` interval at 200 digits with outward rounding.
    Reported "<=" values are upper endpoints rounded up in decimal, reported ">=" values are lower
    endpoints rounded down (helpers up/dn below; never nearest rounding). Every inequality that paper.md
    advertises is asserted before the corresponding line is printed (referee A, item 3).
  * Floors such as floor((S_J - 40)/log2 3) are certified: both interval endpoints must have the same floor.
  * r_j is the exact integer ceil(sqrt(kappa_j B_j / 2)), certified by r^2 >= upper endpoint and
    (r - 1)^2 < lower endpoint. The script also re-runs the float choice of r_j used in the earlier
    close_iv.py and reports whether it always satisfies r_j >= sqrt(kappa_j B_j / 2).
  * Floats are used only for printing.

Sections:
  [1] conductors q (rows A, B), exact integers
  [2] mean 6561 (F8 - 2 e^-16)
  [3] budget: packing (F2), terminal packing with integer Q, (G1), (G2), X' >= 3^k_J margin, offset tail,
      no-reserve check T_J <= E_J + E_{J+1} + (3/4 + 2^-39) 2^-98, sum_{j<1500} E_j, analytic tail, slack
  [4] all-J bounds of paper Section 7.4 (repair 3.6), evaluated at B = B_2
  [5] seed: Lean's elementary vdC schedule generalised from a = 155, exact integers
  [6] K arithmetic through the parametric chain, Lean-shaped and paper-shaped constraints
  [7] clock, census and count constants
  [8] sanity: validity = congruence and the exact clock identity (3x+1), reflection (3x-1), 5x+1 exponents
"""
import math
from decimal import Decimal
from mpmath import iv, mp

iv.dps = 200
mp.dps = 200


def lo(x):
    return mp.make_mpf(x._mpi_[0])


def hi(x):
    return mp.make_mpf(x._mpi_[1])


def fl(x):
    return float(hi(x))


def lg2(n):
    return float(mp.log(mp.mpf(n), 2))


def _outward(v, upward, sig=None, places=None):
    """Decimal string of v rounded toward +inf (upward) or -inf, at `places` decimals or `sig` significant digits."""
    v = mp.mpf(v)
    if v == 0:
        return "0"
    if places is None:
        places = sig - 1 - int(mp.floor(mp.log10(abs(v))))
    s = v * mp.mpf(10) ** places
    n = int(mp.ceil(s) if upward else mp.floor(s))
    return str(Decimal(n).scaleb(-places))


def up(x, sig=None, places=None):
    """Upper endpoint of x (interval or number), rounded up."""
    return _outward(hi(x) if hasattr(x, "_mpi_") else x, True, sig, places)


def dn(x, sig=None, places=None):
    """Lower endpoint of x (interval or number), rounded down."""
    return _outward(lo(x) if hasattr(x, "_mpi_") else x, False, sig, places)


def log2_iv(x):
    return iv.log(x) / iv.log(2)


def ceil_sqrt_int(n):
    r = math.isqrt(n)
    return r if r * r == n else r + 1


def ceil_sqrt_iv(x):
    """Exact ceil(sqrt(x)) for an interval x: r^2 >= hi(x) and (r-1)^2 < lo(x)."""
    h = int(mp.ceil(hi(x)))
    r = math.isqrt(h)
    if r * r < h:
        r += 1
    assert (r - 1) ** 2 < lo(x), "ceil_sqrt ambiguous"
    return r


def floor_iv(x):
    a, b = int(mp.floor(lo(x))), int(mp.floor(hi(x)))
    assert a == b, "floor ambiguous"
    return a


L3 = iv.log(3) / iv.log(2)
LN2 = iv.log(2)
MU = 1 - L3 / 2
AB = iv.mpf(29) / 20
FAC = iv.mpf(3) / 4 + iv.mpf(2) ** -39
# Lean-proved constants of the exact bootstrap profile (upper bounds; every term is positive for x >= 2^80)
LOG2BF = iv.mpf('88.1188851177')    # logb_two_fourierPrefactor_mem_b
CB = iv.mpf('8.5794562')            # bootU_mem_Ioo
DB = iv.mpf('6.24902664')           # bootV_mem_Ioo
SS = iv.mpf(15000000) / 164241      # bootW_eq: 15/(1.079^2 - 1)


def M_env(x):  # mxProfile_b_le_two_pow_mul: 2^96 x^-1.45 ln x
    x = iv.mpf(x)
    lx = iv.log(x)
    return iv.exp(96 * LN2) * iv.exp(-AB * lx) * lx


def M_exact(x):  # mxProfile .b = Lau (4.3) at iota = b, with the Lean bounds on its constants
    x = iv.mpf(x)
    lx = iv.log(x)
    return 18 * iv.exp(LOG2BF * LN2) * iv.exp(-AB * lx) * (CB * lx + DB) + SS * iv.exp(-2 * lx)


ROWS = {
    "A": dict(S0=2 ** 123, M=M_env, prof="envelope 2^96 x^-1.45 ln x", a=116),
    "B": dict(S0=11 * 2 ** 119, M=M_exact, prof="exact profile (4.3), Lean bounds", a=115),
}
# Inequalities advertised in paper.md (asserted before printing). Strings are exact decimals.
ADV = {
    "A": dict(sum_le="0.802847634352", tail_le="1.3e-63", slack_ge="0.07349635135",
              a1_log2_lt="120.933", beta_log2_ge="-180.77", cnt_log2_ge="-182.77", seed_margin_ge="0.610",
              # Section 5.2 table: log2 upper bounds of rows 1-3, upper bound of row 4, lower bound of row 5
              allJ=("-53.29", "-53.83", "-53.82", "0.87966", "0.2632")),
    "B": dict(sum_le="0.75315012538", tail_le="1.9e-63", slack_ge="0.12319386032",
              a1_log2_lt="120.393", beta_log2_ge="-180.03", cnt_log2_ge="-182.03", seed_margin_ge="0.137",
              allJ=("-53.02", "-53.56", "-53.55", "0.87966", "0.2632")),
}
F8 = iv.mpf(617014680840434) / iv.mpf(2) ** 62
MEAN = 6561 * (F8 - 2 * iv.exp(-16))
Z0_LB = iv.mpf("0.8763439857073")   # mean bound of (F4) = Z_0 hypothesis of Prop. 7.1 (exact decimal)
QSTAR = 632239220553191787820523 * 10 ** 25 + 3964253799528824016493120   # Lean conductor_value


def conductor(S0):
    r0 = ceil_sqrt_int(8 * S0)
    k0 = 45 * S0 // 1000
    return S0 // 2 + r0 + k0, r0, k0


# ---------------------------------------------------------------- [3] budget
def budget(S0, M, G=1500):
    q, r0, k0 = conductor(S0)
    B1 = 15 * S0 // 100
    S, dmax, dmin, R, B, k = S0, S0 // 2 + r0, (S0 + 1) // 2 - r0, r0, B1, k0
    Bprev = None
    tot, tot_ci = iv.mpf(0), iv.mpf(0)
    E, T = [], {}
    worst = dict(prop_pack=None, term_pack=None, G1=0.0, G2ratio=0.0, G2low=10.0, Xmargin=None,
                 offtail=None, Nstar=None, ci_bad=0, ci_worst=0, ci_high=0, ci_high_worst=0)
    a1 = None
    for j in range(G):          # generation J = j; next block has length B = B_{J+1}
        kap = 53 + 2 * iv.log(iv.mpf(B) / B1)
        x = kap * B / 2
        r = ceil_sqrt_iv(x)
        r_ci = math.isqrt(int((53 + 2 * math.log(B / B1)) * B / 2)) + 2     # close_iv.py's float choice
        if r_ci ** 2 < hi(x):                     # r_ci < sqrt(kappa B/2): violates the stated r_j definition
            worst["ci_bad"] += 1
            worst["ci_worst"] = max(worst["ci_worst"], r - r_ci)
            worst.setdefault("ci_first", j + 1)
        if r_ci > r + 2:                          # r_ci > sqrt(kappa B/2) + 3 fails the all-J bound's input
            worst["ci_high"] += 1
            worst["ci_high_worst"] = max(worst["ci_high_worst"], r_ci - r)
        dmaxV, dminV = B // 2 + r, (B + 1) // 2 - r
        knext = floor_iv((S - 40) / L3) - dmax - dmaxV          # k_{J+1}, maximal under (F2)
        pk = hi((knext + dmaxV + dmax) * L3) - (S - 40)          # (F2): must be <= 0
        assert pk <= 0 and knext >= 2 ** 80
        assert knext + dmaxV >= k        # Q_J >= k_J, needed for m = k_J in Lemma 0 (referee A, item 1)
        worst["prop_pack"] = pk if worst["prop_pack"] is None else max(worst["prop_pack"], pk)
        W = dmax - dmin + 1
        assert W <= 2 * R + 1
        # offset tail: log2( wt(prefix) * off(next block) ) <= dmax_J L3 - S_J + B_{J+1} log2(3/2)
        ot = hi(dmax * L3 - S + B * (L3 - 1))
        worst["offtail"] = ot if worst["offtail"] is None else max(worst["offtail"], ot)
        if j == 1:
            a1 = S - dmin * L3 + 1                                # a_1 - log2 t
        if j >= 1:
            # (G1), (G2) for J >= 1
            worst["G1"] = max(worst["G1"], B / S)
            assert 10000 * B <= 1448 * S
            assert 100 * knext <= 121 * k and 100 * k >= 37 * Bprev
            worst["G2ratio"] = max(worst["G2ratio"], knext / k)
            worst["G2low"] = min(worst["G2low"], k / Bprev)
            # terminal constants and terminal packing with Q = k_J + ceil(dT_J)
            Rn = R + r
            ellmax = MU * B + L3 * (2 * R + 2 * Rn) + 4
            m = (W - 1).bit_length() + 100                        # = ceil(log2 W_J) + 100
            Nstar = 2 * ellmax / MU
            zeta = (MU + m + L3 * iv.sqrt(m * LN2 * Nstar / 2)) / MU
            nr = hi(zeta) / lo(ellmax / MU)                       # need <= 1 (N <= N*)
            worst["Nstar"] = nr if worst["Nstar"] is None else max(worst["Nstar"], nr)
            assert nr <= 1
            dT = (ellmax * (1 / MU - 1) + zeta) / L3
            dTc = int(mp.ceil(hi(dT)))                            # >= ceil(dT_J)
            tp = hi((k + dTc + dmax) * L3) - (S - 40)
            assert tp <= 0
            worst["term_pack"] = tp if worst["term_pack"] is None else max(worst["term_pack"], tp)
            # X' >= 3^{k_J}: log2(X/t) >= S_J - dmax_J L3 + 1, compare with k_J L3 (+1 covers 1 - 2/t)
            xm = lo(S - dmax * L3 + 1 - k * L3) - 1
            assert xm > 0
            worst["Xmargin"] = xm if worst["Xmargin"] is None else min(worst["Xmargin"], xm)
            T[j] = FAC * (2 * W * M(k) + iv.mpf(2) ** -98)
        Ej = FAC * W * (M(k) + M(knext) + 2 * iv.exp(-2 * iv.mpf(r) ** 2 / B))
        tot += Ej
        tot_ci += FAC * W * (M(k) + M(knext) + 2 * iv.exp(-2 * iv.mpf(r_ci) ** 2 / B))
        E.append(Ej)
        Bprev = B
        S += B; R += r; dmax += dmaxV; dmin += dminV; k = knext
        B = -(-B * 111 // 100)
    # after the loop: S = S_G, R = R_G, k = k_G, B = B_{G+1}, Bprev = B_G
    # no-reserve check (paper Section 7.3): T_J <= E_J + E_{J+1} + FAC 2^-98 for 1 <= J <= G-2
    nores = max(fl(T[J] - E[J] - E[J + 1] - FAC * iv.mpf(2) ** -98) for J in range(1, G - 1))
    assert nores <= 0
    acc = iv.mpf(0)
    best = None
    for J in range(G):
        if J >= 1:
            v = acc + T[J]
            best = v if best is None or hi(v) > hi(best) else best
        acc += E[J]
    # ---- analytic tail for j >= G (paper Section 7.5)
    # invariant c_J := B_{J+1}/S_J <= cstar for all J >= G-1, with cstar = B_G / S_{G-1}
    S_prev = S - Bprev
    cstar = iv.mpf(Bprev) / S_prev
    assert hi(iv.mpf(111) / 100 * cstar / (1 + cstar) + iv.mpf(1) / S_prev) <= lo(cstar)   # f(c*) + 1/S <= c*
    # the same invariant in exact integers (b = B_G, S = S_{G-1}): 100 b^2 - 11 b S >= 100 (S + b)
    assert 100 * Bprev * Bprev - 11 * Bprev * S_prev >= 100 * (S_prev + Bprev)
    # 0.11 < c* < 0.1101 exactly (c* <= 0.1100 is false; referee A, item 3)
    assert 100 * Bprev > 11 * S_prev and 10000 * Bprev < 1101 * S_prev
    # k_j >= (1/L3 - 1/2) S_{j-1} - B_j/2 - R_j - 27 and B_{j+1} <= 1.11 B_j + 1, R_j <= 2^-50 B_j:
    # k_j >= 0.37 B_{j+1} for every j >= G as soon as (1/L3 - 1/2)/c* - 1/2 - 2^-50 - 0.37*1.11 > 0 (B_j huge)
    kk = (1 / L3 - iv.mpf(1) / 2) / cstar - iv.mpf(1) / 2 - iv.mpf(2) ** -50 - iv.mpf(37) / 100 * iv.mpf(111) / 100
    assert lo(kk) > 0 and 100 * k >= 37 * B
    # W_j <= 2 R_j + 1 <= 2 r_0 + 2 j + 1 + 2*19.68 sqrt(kappa_j B_j / 2) <= 50 sqrt(kappa_{j+1} B_{j+1})
    GEO = 1 / (1 - 1 / iv.sqrt(iv.mpf(111) / 100))
    kapG = 53 + 2 * iv.log(iv.mpf(Bprev) / B1)
    assert hi(2 * r0 + 2 * G + 1 + 2 * GEO * iv.sqrt(kapG * Bprev / 2)) <= lo(50 * iv.sqrt(kapG * Bprev))
    assert 2 * R + 1 <= 50 * math.isqrt(int(lo(kapG * Bprev)))

    def f(b):  # bound for E_j with b = B_{j+1}; decreasing in b
        kb = 53 + 2 * iv.log(b / B1)
        return FAC * 50 * iv.sqrt(kb * b) * (2 * M_env(iv.mpf(37) / 100 * b) + 2 * iv.exp(-kb))

    b0 = iv.mpf(B)
    rhoA = iv.sqrt(1 + 2 * iv.log(iv.mpf(111) / 100) / 53) * iv.exp((iv.mpf(1) / 2 - AB) * iv.log(iv.mpf(111) / 100)) \
        * (1 + iv.log(iv.mpf(111) / 100) / iv.log(iv.mpf(37) / 100 * b0))
    rhoB = iv.sqrt(1 + 2 * iv.log(iv.mpf(111) / 100) / 53) * iv.exp((iv.mpf(1) / 2 - 2) * iv.log(iv.mpf(111) / 100))
    rho = max(hi(rhoA), hi(rhoB))
    assert rho < 0.91
    tail, b = iv.mpf(0), b0
    NT = 400
    for _ in range(NT):
        tail += f(b)
        b = b * iv.mpf(111) / 100
    tail += f(b) / (1 - iv.mpf(rho))
    return dict(q=q, r0=r0, k0=k0, B1=B1, tot=tot, tot_ci=tot_ci, tail=tail, worst=worst, a1=a1,
                maxterm=max(E, key=lambda e: hi(e)), best=best, nores=nores, cstar=cstar, rho=rho, G=G)


# ---------------------------------------------------------------- [4] all-J bounds (repair 3.6)
def allJ(S0):
    B1 = 15 * S0 // 100
    r0 = ceil_sqrt_int(8 * S0)
    B2 = -(-B1 * 111 // 100)
    B = iv.mpf(B2)
    GEO = 1 / (1 - 1 / iv.sqrt(iv.mpf(111) / 100))
    jB = 2 + iv.log(B / B1) / iv.log(iv.mpf(111) / 100)          # >= J + 1
    kap = 53 + 2 * iv.log(B / B1)                                 # >= kappa_j for j <= J + 1
    g = r0 + GEO * iv.sqrt(kap * B / 2) + 3 * jB                  # >= R_{J+1} >= R_J  (r_j <= sqrt(.) + 3)
    m = iv.log(2 * g + 1) / LN2 + 101                             # >= m_J
    ellmax = MU * B + 4 * L3 * g + 4                              # >= ellmax_J
    Nstar = 2 * ellmax / MU
    muzeta = MU + m + L3 * iv.sqrt(m * LN2 * Nstar / 2)          # >= mu zeta_J
    zeta = muzeta / MU
    BJ = (B - 1) / (iv.mpf(111) / 100)                            # <= B_J
    logst = MU * B / iv.mpf('0.1448') - L3 * g                    # <= log2(s/t), via (G1)
    Delta = g + muzeta / L3                                       # >= Delta_J
    out = [
        ("R_J / B_J", g / BJ, "<= 2^-50 (proof of (G2))"),
        ("mu zeta_J / ellmax_J", muzeta / (MU * B), "<= 1 (N <= N*)"),
        ("Delta_J / log2(s/t)", Delta / logst, "<= 2^-53 gives factor 1 + 2^-52 in (T3)"),
        ("(dT_J + 1) L3 / B_J", ((1 - MU) * B + (4 * L3 * g + 4) * (1 / MU - 1) + zeta + L3) / BJ,
         "<= 1 (terminal packing with integer Q)"),
        ("[log2(s_w/t) - log2 off(v)] / B_{J+1}", (logst - 1 - (L3 - 1) * 2 * ellmax / MU) / B,
         "> 0 (window lower end)"),
    ]
    # needs of paper Section 5.2, asserted (each row is an extremum of a bounding function at B = B_2)
    assert hi(out[0][1]) <= mp.mpf(2) ** -50 and hi(out[1][1]) <= 1 and hi(out[2][1]) <= mp.mpf(2) ** -53
    assert hi(out[3][1]) <= 1 and lo(out[4][1]) > 0
    assert lo(logst / B) > 0           # the denominator mu/0.1448 - L3 g/B is positive at B_2
    return B2, out


# ---------------------------------------------------------------- [5] seed (Lean elementary schedule)
def admissible(q, a):
    """Lean Level/FormA/Elementary.lean generalised from a = 155: l = s = 2^a; base saving 2^(a-1) up to
    T_0 = l + 2 - 2^(a-1) (norm_window_le_period); a vdC level takes saving 2c up to T to saving c up to
    T + l + 1 - 2c if 2c + 1 <= T and 2c <= l (winLe_step); after i levels hcov q + s - 1 <= T_i and
    hcrit q + 2 <= (2^(a-1-i) - 2)(s - 2); also l <= q + s - 1."""
    l = s = 2 ** a
    T, sav, ok = l + 2 - 2 ** (a - 1), 2 ** (a - 1), []
    for i in range(1, a - 2):
        if not (sav + 1 <= T and sav <= l):
            break
        T += l + 1 - sav
        sav //= 2
        assert T == l + 2 + i * (l + 1) + 2 ** (a - i) - 2 ** a - 2 ** (a - 1)
        if q + s - 1 <= T and q + 2 <= (sav - 2) * (s - 2) and l <= q + s - 1:
            ok.append(i)
    return (min(ok), max(ok)) if ok else None


def min_a(q):
    for a in range(20, 400):
        if admissible(q, a):
            return a, admissible(q, a)


def max_q_for(a):
    lo_, hi_ = 1, 2 ** (a + 8)
    while lo_ < hi_:
        mid = (lo_ + hi_ + 1) // 2
        if admissible(mid, a):
            lo_ = mid
        else:
            hi_ = mid - 1
    return lo_


def main():
    print("=" * 100)
    print("[1] conductors q = floor(S0/2) + ceil(sqrt(8 S0)) + floor(0.045 S0)")
    for name, row in ROWS.items():
        q, r0, k0 = conductor(row["S0"])
        print("  row %s: S0 = %s = 2^%.4f, r0 = %d, k0 = %d" % (name, row["S0"], lg2(row["S0"]), r0, k0))
        print("         q = %d = 2^%.4f" % (q, lg2(q)))
    print("\n[2] mean: 6561 (F8 - 2 e^-16), F8 = 617014680840434 * 2^-62 (Lau Lemma 6.5)")
    print("  6561 F8 in [%s, %s]" % (dn(6561 * F8, places=13), up(6561 * F8, places=13)))
    assert lo(MEAN) >= mp.mpf("0.8763439857073")
    print("  mean >= %s" % dn(MEAN, places=13))

    res = {}
    for name, row in ROWS.items():
        print("\n[3] budget, row %s (S0 = 2^%.4f, %s)" % (name, lg2(row["S0"]), row["prof"]))
        b = budget(row["S0"], row["M"])
        res[name] = b
        w = b["worst"]
        print("  q = %d (same integer as [1]: %s)" % (b["q"], b["q"] == conductor(row["S0"])[0]))
        adv = ADV[name]
        print("  (F2) packing, max over j < %d of (k_{j+1}+dmax(V_{j+1})+dmax_j) L3 - (S_j - 40) <= %s  (<= 0, tight by"
              " construction)" % (b["G"], up(w["prop_pack"], sig=6)))
        print("  Q_J = k_{J+1} + dmax(V_{J+1}) >= k_J for every J < %d (exact integers)" % b["G"])
        print("  terminal packing with Q = k_J + ceil(dT_J), max over 1 <= J < %d: <= %s bits  (<= 0)"
              % (b["G"], up(w["term_pack"], sig=6)))
        print("  zeta_J / (ellmax_J / mu), max: <= %s  (<= 1)" % up(w["Nstar"], sig=6))
        print("  (G1) max B_{J+1}/S_J (J >= 1) = %.6f  (<= 0.1448)" % w["G1"])
        print("  (G2) max k_{J+1}/k_J (J >= 1) = %.6f (<= 1.21);  min k_J/B_J (J >= 1) = %.6f (>= 0.37)"
              % (w["G2ratio"], w["G2low"]))
        print("  X' >= 3^k_J: min over J of log2(X'/t) - k_J L3 >= %s bits" % dn(w["Xmargin"], sig=6))
        print("  offset tail: max_j log2(wt(prefix) off(next block)) <= %s" % up(w["offtail"], sig=6))
        print("  r_j = ceil(sqrt(kappa_j B_j/2)) exact (used here). close_iv.py's float r_j: below sqrt(kappa_j B_j/2) at"
              " %d of %d blocks (first at block %s, max shortfall 2^%.1f); above sqrt(.)+3 at %d (max excess 2^%.1f)"
              % (w["ci_bad"], b["G"], w.get("ci_first"), math.log2(max(w["ci_worst"], 1)), w["ci_high"],
                 math.log2(max(w["ci_high_worst"], 1))))
        print("  largest E_j <= %s" % up(b["maxterm"], sig=8))
        print("  no-reserve check: max_J [T_J - E_J - E_{J+1} - (3/4+2^-39) 2^-98] <= %s  (<= 0)"
              % up(b["nores"], sig=4))
        print("  max_{1<=J<%d} [sum_{j<J} E_j + T_J] <= %s" % (b["G"], up(b["best"], places=12)))
        assert hi(b["tot"]) <= mp.mpf(adv["sum_le"])
        print("  sum_{j<%d} E_j <= %s   (with close_iv.py's r_j: <= %s)"
              % (b["G"], up(b["tot"], places=12), up(b["tot_ci"], places=12)))
        assert b["rho"] <= mp.mpf("0.9078") and hi(b["tail"]) <= mp.mpf(adv["tail_le"])
        print("  tail j >= %d: invariant c* = B_G/S_{G-1} with 0.11 < c* < 0.1101 (exact integers), ratio bound"
              " rho <= %s; tail <= %s" % (b["G"], up(b["rho"], places=4), up(b["tail"], sig=4)))
        slack = Z0_LB - b["tot"] - b["tail"]
        b["slack"] = slack
        assert lo(slack) >= mp.mpf(adv["slack_ge"])
        print("  certified slack = 0.8763439857073 - sum E - tail >= %s" % dn(slack, places=11))
        print("  tolerance: slack / sum E ~ %.4f" % (fl(slack) / fl(b["tot"])))
        a1l = log2_iv(b["a1"])
        assert hi(a1l) < mp.mpf(adv["a1_log2_lt"])
        print("  a_1 = S_1 - dmin_1 L3 + 1 (no log2 t) <= 2^%s  (< 2^%s)" % (up(a1l, places=5), adv["a1_log2_lt"]))

    print("\n[4] all-J bounds (extrema over J >= 1 of the bounding functions, attained at B = B_2; paper Section 5.2)")
    for name, row in ROWS.items():
        B2, out = allJ(row["S0"])
        tab = ADV[name]["allJ"]
        print("  row %s, B_2 = 2^%.4f" % (name, lg2(B2)))
        for idx, (lab, v, need) in enumerate(out):
            if idx < 3:
                assert hi(log2_iv(v)) <= mp.mpf(tab[idx])
            if idx == 3:
                assert hi(v) <= mp.mpf(tab[idx])
            if idx == 4:
                assert lo(v) >= mp.mpf(tab[idx])
                print("    %-40s >= %-14s (>= 2^%s)   need %s" % (lab, dn(v, sig=7), dn(log2_iv(v), places=3), need))
                continue
            print("    %-40s <= %-14s (<= 2^%s)   need %s" % (lab, up(v, sig=7), up(log2_iv(v), places=3), need))

    print("\n[5] seed: Lean elementary schedule generalised from a = 155 (exact integers)")
    print("  sanity, Lean's own case: q* = %d = 2^%.5f, i = 145 admissible at a = 155: %s; minimal (a, i-range) = %s"
          % (QSTAR, lg2(QSTAR), (lambda r: r is not None and r[0] <= 145 <= r[1])(admissible(QSTAR, 155)),
             min_a(QSTAR)))
    print("  final saving at a = 155, i = 145: 2^(a-1-i) - 2 = %d (Lean hcrit uses 510)" % (2 ** 9 - 2))
    for name, row in ROWS.items():
        q = conductor(row["S0"])[0]
        a, rng = min_a(q)
        mq, mq1 = max_q_for(a), max_q_for(a - 1)
        print("  row %s: minimal a = %d, admissible i in %s; a - 1 = %d admissible: %s" % (name, a, rng, a - 1,
                                                                                          admissible(q, a - 1)))
        margin = log2_iv(iv.mpf(mq) / q)
        assert lo(margin) >= mp.mpf(ADV[name]["seed_margin_ge"])
        print("         largest q for a: %d = 2^%.4f (margin >= %s bits); largest q for a - 1: 2^%.4f"
              % (mq, lg2(mq), dn(margin, places=3), lg2(mq1)))
        s = l = 2 ** a
        hm = (2 ** (a + 1) - 2) - hi(iv.log(iv.mpf(s + 1)) / LN2 + 1 + l * L3)
        print("         height (s+1) 2 3^l <= 2^(2^(a+1)-2): margin >= %s bits;  16544 < s: %s;  s <= 2^320: %s;"
              "  l <= q + s - 1: %s" % (dn(hm, sig=5), 16544 < s, s <= 2 ** 320, l <= q + s - 1))
        assert hm > 0 and a == row["a"]

    print("\n[6] K arithmetic: e = 2^(a+1), H = 2^(2^(a+1)-2), so 2^e = 4H; density 1/2^2^e, K = a + 1")
    Cs = (1 + iv.mpf(2) ** -52) / iv.log(iv.mpf(4) / 3)
    Cc = 1 / LN2 + iv.log(6) * Cs / LN2
    gs, gc = iv.mpf('3.4881') - Cs, iv.mpf('10.46') - Cc
    for name, row in ROWS.items():
        a = row["a"]
        hexp = 2 ** (a + 1) - 2
        r = 2 ** a
        a1 = res[name]["a1"]
        print("  row %s: a = %d, e = 2^%d, H = 2^(2^%d - 2), K = %d" % (name, a, a + 1, a + 1, a + 1))
        covExp = 2 ** 352
        for R, lab in ((r, "R = s = 2^%d" % a), (2 ** 320, "R = 2^320")):
            c = covExp
            print("    Lean-shaped, c = covExp = 2^352, %s: c >= covExp %s; 3e10 R <= 693 c %s; 5 + c + H <= 2^e %s;"
                  " 212 + 3H <= 2^e %s" % (lab, c >= covExp, 30000000000 * R <= 693 * c,
                                           (5 + c).bit_length() <= hexp, hexp >= 8))
        for c, lab in ((2 ** (a + 9), "c = 2^%d" % (a + 9)), (2 ** 352, "c = 2^352")):
            syr = lo(gs * c * LN2) >= r + 1
            col = lo(gc * c * LN2) >= 3 * r + 1
            one = lo(iv.mpf('0.012') * c * LN2) >= 3 * r + 1
            reach = c + 1 >= hi(a1)
            print("    paper, %s, r <= 2^%d: Syracuse clock %s, Collatz clock %s, 0.012 c ln2 >= 3r+1 %s, c+1 >= a_1 %s,"
                  " c + 3 + H <= 2^e %s, 184 + 3H <= 2^e %s" % (lab, a, syr, col, one, reach,
                                                              (c + 3).bit_length() <= hexp, hexp >= 8))
            assert syr and col and one and reach
        cmin = log2_iv((3 * r + 1) / (iv.mpf('0.012') * LN2))
        print("    least c for 0.012 c ln2 >= 3r + 1: <= 2^%s;  for Lean's 3e10 R <= 693c with R = 2^320: <= 2^%s"
              % (up(cmin, places=3), up(log2_iv(iv.mpf(30000000000) * iv.mpf(2) ** 320 / 693), places=3)))

    print("\n[7] constants")
    inv43 = 1 / iv.log(iv.mpf(4) / 3)
    assert hi(Cs) <= mp.mpf("3.476059497") and lo(gs) >= mp.mpf("0.012040")
    print("  1/ln(4/3) in [%s, %s];  (1+2^-52)/ln(4/3) <= %s  (< 3.4881, gap >= %s)"
          % (dn(inv43, places=10), up(inv43, places=10), up(Cs, places=9), dn(gs, places=6)))
    assert hi(Cc) <= mp.mpf("10.428178491") and lo(gc) >= mp.mpf("0.031821")
    print("  1/ln2 + ln6 (1+2^-52)/(ln2 ln(4/3)) <= %s  (< 10.46, gap >= %s)" % (up(Cc, places=9), dn(gc, places=6)))
    cen = iv.mpf(20) / 3 * (iv.mpf(2) ** -47 + iv.mpf(2) ** -419 + iv.mpf(2) ** -39)
    assert hi(cen) < mp.mpf(2) ** -36
    print("  census error (20/3)(2^-47 + 2^-419 + 2^-39) <= 2^%s  (< 2^-36)" % up(log2_iv(cen), places=4))
    print("  (Prop. 7.1 assumes Z_0(t) >= 0.8763439857073, the mean bound, so step 2 uses the certified slack)")
    for name in ROWS:
        beta = (res[name]["slack"] - iv.mpf(2) ** -36 - iv.mpf(2) ** -97) / iv.mpf(2) ** 177
        cnt = beta / 4 * (1 - iv.mpf(2) / 1024)
        bl, cl = log2_iv(beta), log2_iv(cnt)
        assert lo(bl) >= mp.mpf(ADV[name]["beta_log2_ge"]) and lo(cl) >= mp.mpf(ADV[name]["cnt_log2_ge"])
        assert lo(cnt) >= mp.mpf(2) ** -184
        print("  row %s: beta^term >= 2^%s t^-14/11;  #Src >= (Y/4)(1-2/t) beta/t >= 2^%s t^-25/11 Y  (t >= 2^10)"
              % (name, dn(bl, places=4), dn(cl, places=4)))

    print("\n[8] sanity checks")
    bad = 0
    nchk = 0
    for Bl in range(1, 10):
        for bits in range(2 ** Bl):
            eps = [(bits >> i) & 1 for i in range(Bl)]
            d = sum(eps)
            # off * 2^B as an integer: sum over ones of 3^{c_{i-1}} 2^{B-i}
            c, offn = 0, 0
            for i, e in enumerate(eps, 1):
                if e:
                    offn += 3 ** c * 2 ** (Bl - i)
                    c += 1
            for n in range(1, 301):
                nchk += 1
                # 3x+1, map T: backward x -> 2x or (2x-1)/3
                x, ok, orbit = n, True, [n]
                for e in eps:
                    if e == 0:
                        x = 2 * x
                    else:
                        if (2 * x - 1) % 3:
                            ok = False
                            break
                        x = (2 * x - 1) // 3
                    orbit.append(x)
                cong = (2 ** Bl * n - offn) % 3 ** d == 0
                if ok != cong:
                    bad += 1
                if ok:
                    # forward T-orbit, parities, exact identity n = 3^d 2^-B src + off
                    for i in range(Bl, 0, -1):
                        y = orbit[i]
                        ty = y // 2 if y % 2 == 0 else (3 * y + 1) // 2
                        if ty != orbit[i - 1] or (y % 2) != eps[i - 1]:
                            bad += 1
                    if 2 ** Bl * n != 3 ** d * orbit[-1] + offn:
                        bad += 1
                # 3x-1: backward x -> 2x or (2x+1)/3; validity iff n = -off (mod 3^d)
                x, ok = n, True
                for e in eps:
                    if e == 0:
                        x = 2 * x
                    else:
                        if (2 * x + 1) % 3:
                            ok = False
                            break
                        x = (2 * x + 1) // 3
                if ok != ((2 ** Bl * n + offn) % 3 ** d == 0):
                    bad += 1
    print("  binary words of length <= 9, n <= 300 (%d pairs): validity <=> n = off (mod 3^d) for 3x+1,"
          " forward parities, n = wt src + off; validity <=> n = -off (mod 3^d) for 3x-1: %d failures" % (nchk, bad))
    assert bad == 0
    print("  5x+1: weight exponent per bit at d = S/2 is log2(5)/2 - 1 = %+.4f > 0, so 5^(Q+d) 2^-S <= 2^-40 fails;"
          " offset terms 5^(c_(i-1)) 2^-i = 2^((%+.4f + o(1)) i) grow a.s., so off_5 -> infinity a.s. and"
          " P(off_5 <= A') -> 0 for every fixed A' (no A')" % ((math.log2(5) / 2 - 1,) * 2))
    print("  3x+1: weight exponent per bit at d = S/2 is log2(3)/2 - 1 = %+.4f (= -mu)" % (math.log2(3) / 2 - 1))
    print("\nALL ASSERTIONS PASSED")


if __name__ == "__main__":
    main()
