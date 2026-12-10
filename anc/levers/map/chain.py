"""Parametric fixed-binary-time chain (paper.md of ideas/k116), as a function of the mixing profile.

Two evaluators of the same chain:
  * slack_float(design, M, gate): double-precision model, used for searches and sensitivity curves;
  * certify(design, prof): exact integers + mpmath interval arithmetic, a generalisation of
    k116/verify.py budget() to (a) a general design (k0 fraction, B1 fraction, growth g, kappa base, r0 width)
    and (b) a profile given as a finite sum of terms C x^-alpha (u ln x + v) (all >= 0), with the analytic
    tail j >= G bounded through the envelope C_env x^-a_env ln x.

Design (paper row B: S0 = 11*2^119, kf = 0.045, bf = 0.15, g = 1.11, kap0 = 53, r0c = 8):
  r0 = ceil(sqrt(r0c S0)), k0 = floor(kf S0), B1 = floor(bf S0), B_{j+1} = ceil(g B_j),
  kappa_j = kap0 + 2 ln(B_j/B1), r_j = ceil(sqrt(kappa_j B_j/2)), k_{J+1} = floor((S_J-40)/L3) - dmax_{J+1},
  E_J = (3/4+2^-39) W_J (M(k_J) + M(k_{J+1}) + 2 exp(-2 r_{J+1}^2/B_{J+1})),
  T_J = (3/4+2^-39)(2 W_J M(k_J) + 2^-98),  mean Z0 = 6561 (F8 - 2 exp(-2 r0^2/S0)),
  slack = Z0 - max(sum_j E_j, max_J [sum_{j<J} E_j + T_J]) - tail.
Every k_J must be >= gate (the range n0 <= m of Prop. 4.1); Q_J >= k_J is asserted (Lemma 0 needs m <= Q).
"""
import math
from mpmath import iv, mp

L3F = math.log2(3)
MUF = 1 - L3F / 2
FACF = 0.75 + 2.0 ** -39
F8F = 617014680840434 / 2.0 ** 62

# Lean-proved constants of Lau's exact bootstrap profile (4.3) at iota = b (upper bounds)
LOG2BF = 88.1188851177
CB, DB = 8.5794562, 6.24902664
SS = 15000000 / 164241


def Mb_float(x, scale=1.0):
    lx = math.log(x)
    return scale * (18 * 2.0 ** LOG2BF * x ** -1.45 * (CB * lx + DB) + SS * x ** -2)


def env_float(C_log2, a):
    """envelope 2^C x^-a ln x"""
    return lambda x: 2.0 ** C_log2 * x ** -a * math.log(x)


def zero(x):
    return 0.0


PAPER = dict(kf=0.045, bf=0.15, g=1.11, kap0=53.0, r0c=8.0)
# same design with kappa_j = kap0 + ln(2 r0 + 1) + 2 ln(B_j/B_1) (scale-free; equals PAPER at S0 = 11*2^119)
PAPER_REL = dict(kf=0.045, bf=0.15, g=1.11, kap0=53.0 - math.log(2 * 7647616087025832027 + 1), r0c=8.0, rel=True)


def slack_float(S0, d, M, gate=2.0 ** 80, G=900, Z0=None, want=False):
    """Double-precision slack of the chain. Returns (slack, info) or (-inf, reason)."""
    kf, bf, g, kap0, r0c = d["kf"], d["bf"], d["g"], d["kap0"], d["r0c"]
    r0 = math.sqrt(r0c * S0)
    if Z0 is None:
        Z0 = 6561 * (F8F - 2 * math.exp(-2 * r0c))
    B1 = bf * S0
    S, dmax, dmin, R, B, k = S0, S0 / 2 + r0, S0 / 2 - r0, r0, B1, kf * S0
    if k < gate:
        return -math.inf, "k0 < gate"
    acc, best, Elist = 0.0, 0.0, []
    kbase = kap0 + (math.log(2 * r0 + 1) if d.get("rel", False) else 0.0)
    for j in range(G):
        kap = kbase + 2 * math.log(B / B1)
        r = math.sqrt(kap * B / 2)
        dmaxV = B / 2 + r
        knext = (S - 40) / L3F - dmax - dmaxV
        if knext < gate:
            return -math.inf, "k_%d < gate" % (j + 1)
        if knext + dmaxV < k:
            return -math.inf, "Q_J < k_J at %d" % j
        W = 2 * R + 1          # = dmax - dmin + 1 up to rounding (avoids float cancellation)
        Mk = M(k)
        if j >= 1:
            T = FACF * (2 * W * Mk + 2.0 ** -98)
            best = max(best, acc + T)
            # terminal packing (dT_J + 1) L3 <= B_J (paper 6.3), needed only for J >= J_term = 1 here
        E = FACF * W * (Mk + M(knext) + 2 * math.exp(-kap))
        acc += E
        Elist.append(E)
        S += B; R += r; dmax += dmaxV; dmin += B / 2 - r; k = knext; B *= g
        if (j > 60 and E < 1e-30 * max(acc, 1e-300)) or S > 1e290:
            break
    used = max(acc, best)
    if want:
        return Z0 - used, dict(sum=acc, best=best, Z0=Z0, E=Elist)
    return Z0 - used, None


def q_of(S0, d):
    return S0 / 2 + math.sqrt(d["r0c"] * S0) + d["kf"] * S0


def min_S0(d, M, gate=2.0 ** 80, lo=4.0, hi=230.0, Z0=None, tol=1e-6):
    """smallest log2 S0 with slack >= 0 (slack is increasing in S0 for nonincreasing M); None if none."""
    def ok(l):
        s, _ = slack_float(2.0 ** l, d, M, gate, Z0=Z0)
        return s >= 0
    if not ok(hi):
        return None
    if ok(lo):
        return lo
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if ok(mid):
            hi = mid
        else:
            lo = mid
    return hi


def min_log2q(d, M, gate=2.0 ** 80, Z0=None):
    l = min_S0(d, M, gate, Z0=Z0)
    if l is None:
        return None, None
    return math.log2(q_of(2.0 ** l, d)), l


def optimise(M, gate=2.0 ** 80, start=None, Z0=None, iters=400, bounds=None, fixed=()):
    """Nelder-Mead over (kf, bf, g, kap0, r0c) minimising log2 q at zero slack (float model)."""
    from scipy.optimize import minimize
    keys = ["kf", "bf", "g", "kap0", "r0c"]
    bounds = bounds or dict(kf=(0.002, 0.13), bf=(0.005, 0.30), g=(1.02, 1.25), kap0=(-10.0, 120.0),
                            r0c=(3.0, 30.0))
    d0 = dict(start or PAPER)
    free = [k for k in keys if k not in fixed]

    def f(x):
        d = dict(d0)
        for kk, v in zip(free, x):
            lo, hi = bounds[kk]
            if not lo <= v <= hi:
                return 1e9
            d[kk] = v
        lq, _ = min_log2q(d, M, gate, Z0=Z0)
        return 1e9 if lq is None else lq

    x0 = [d0[k] for k in free]
    res = minimize(f, x0, method="Nelder-Mead", options=dict(maxiter=iters, xatol=1e-4, fatol=1e-5))
    d = dict(d0)
    for kk, v in zip(free, res.x):
        d[kk] = float(v)
    return res.fun, d


# ====================================================================== certified evaluator
iv.dps = 130
mp.dps = 130
L3 = iv.log(3) / iv.log(2)
LN2 = iv.log(2)
FAC = iv.mpf(3) / 4 + iv.mpf(2) ** -39
F8 = iv.mpf(617014680840434) / iv.mpf(2) ** 62


def lo_(x):
    return mp.make_mpf(x._mpi_[0])


def hi_(x):
    return mp.make_mpf(x._mpi_[1])


def floor_iv(x):
    a, b = int(mp.floor(lo_(x))), int(mp.floor(hi_(x)))
    assert a == b, "floor ambiguous"
    return a


def ceil_sqrt_iv(x):
    h = int(mp.ceil(hi_(x)))
    r = math.isqrt(h)
    if r * r < h:
        r += 1
    assert (r - 1) ** 2 < lo_(x), "ceil_sqrt ambiguous"
    return r


def ceil_sqrt_int(n):
    r = math.isqrt(n)
    return r if r * r == n else r + 1


def frac_int(num, den, S0):
    return num * S0 // den


class Profile:
    """M(x) = sum_i C_i x^-alpha_i (u_i ln x + v_i), all coefficients >= 0 (so M is a sum of
    nonincreasing terms for x >= gate when alpha_i ln x >= u_i/(u_i ln x + v_i), true for huge x).
    Envelope for the tail: M(x) <= 2^Ce x^-ae ln x for x >= gate (asserted at the gate and in the
    tail via term-wise domination)."""

    def __init__(self, terms, Ce, ae, name):
        self.terms = terms  # list of (log2 C, alpha (rational str), u, v) as strings
        self.Ce, self.ae, self.name = Ce, ae, name

    def __call__(self, x):
        x = iv.mpf(x)
        lx = iv.log(x)
        tot = iv.mpf(0)
        for (lc, al, u, v) in self.terms:
            tot += iv.exp(iv.mpf(lc) * LN2) * iv.exp(-iv.mpf(al) * lx) * (iv.mpf(u) * lx + iv.mpf(v))
        return tot

    def env(self, x):
        x = iv.mpf(x)
        lx = iv.log(x)
        return iv.exp(iv.mpf(self.Ce) * LN2) * iv.exp(-iv.mpf(self.ae) * lx) * lx


def Mb_profile(scale_log2=0):
    """c * M_b with c = 2^scale_log2 and Lean constants; tail envelope c * 2^96 x^-1.45 ln x
    (Lean theorem mxProfile_b_le_two_pow_mul, x >= 2^80)."""
    return _Mb(scale_log2)


class _Mb(Profile):
    def __init__(self, scale_log2):
        Profile.__init__(self, [], 96 + scale_log2, "1.45", "2^%g * M_b (Lean consts)" % scale_log2)
        self.sc = scale_log2

    def __call__(self, x):
        x = iv.mpf(x)
        lx = iv.log(x)
        c = iv.exp(iv.mpf(self.sc) * LN2)
        return c * (18 * iv.exp(iv.mpf('88.1188851177') * LN2) * iv.exp(-iv.mpf(29) / 20 * lx)
                    * (iv.mpf('8.5794562') * lx + iv.mpf('6.24902664')) + iv.mpf(15000000) / 164241
                    * iv.exp(-2 * lx))


class _Env(Profile):
    def __init__(self, Ce, ae):
        Profile.__init__(self, [], Ce, ae, "2^%g x^-%s ln x" % (Ce, ae))

    def __call__(self, x):
        return self.env(x)


def certify(S0, kf_num, kf_den, bf_num, bf_den, g_num, g_den, kap0, r0c, prof, gate=2 ** 80, G=1500, NT=400, rb_max=None):
    """Certified slack for the design. Returns dict; raises AssertionError if a structural check fails."""
    r0 = ceil_sqrt_int(r0c * S0)
    k0 = frac_int(kf_num, kf_den, S0)
    B1 = frac_int(bf_num, bf_den, S0)
    q = S0 // 2 + r0 + k0
    Z0 = 6561 * (F8 - 2 * iv.exp(-2 * iv.mpf(r0) ** 2 / S0))
    S, dmax, dmin, R, B, k = S0, S0 // 2 + r0, (S0 + 1) // 2 - r0, r0, B1, k0
    assert k0 >= gate
    tot = iv.mpf(0)
    E, T = [], {}
    worst_tp = None
    Bprev = None
    for j in range(G):
        kap = kap0 + 2 * iv.log(iv.mpf(B) / B1)
        r = ceil_sqrt_iv(kap * B / 2)
        dmaxV, dminV = B // 2 + r, (B + 1) // 2 - r
        knext = floor_iv((S - 40) / L3) - dmax - dmaxV
        assert hi_((knext + dmaxV + dmax) * L3) - (S - 40) <= 0
        assert knext >= gate and knext + dmaxV >= k
        W = dmax - dmin + 1
        if j >= 1:
            # terminal packing with integer Q = k_J + ceil(dT_J) (paper 6.1, 6.3)
            Rn = R + r
            MU = 1 - L3 / 2
            ellmax = MU * B + L3 * (2 * R + 2 * Rn) + 4
            m = (W - 1).bit_length() + 100
            Nstar = 2 * ellmax / MU
            zeta = (MU + m + L3 * iv.sqrt(m * LN2 * Nstar / 2)) / MU
            assert hi_(zeta) <= lo_(ellmax / MU)
            dT = (ellmax * (1 / MU - 1) + zeta) / L3
            dTc = int(mp.ceil(hi_(dT)))
            tp = hi_((k + dTc + dmax) * L3) - (S - 40)
            worst_tp = tp if worst_tp is None else max(worst_tp, tp)
            T[j] = FAC * (2 * W * prof(k) + iv.mpf(2) ** -98)
        Ej = FAC * W * (prof(k) + prof(knext) + 2 * iv.exp(-2 * iv.mpf(r) ** 2 / B))
        tot += Ej
        E.append(Ej)
        Bprev = B
        S += B; R += r; dmax += dmaxV; dmin += dminV; k = knext
        B = -(-B * g_num // g_den)
    acc, best = iv.mpf(0), iv.mpf(0)
    for J in range(G):
        if J >= 1:
            v = acc + T[J]
            if hi_(v) > hi_(best):
                best = v
        acc += E[J]
    # analytic tail j >= G: invariant c_J = B_{J+1}/S_J <= c* := B_G/S_{G-1} for J >= G-1
    S_prev = S - Bprev
    cstar = iv.mpf(Bprev) / S_prev
    gq = iv.mpf(g_num) / g_den
    # if the ratio approaches the fixed point g - 1 from below, use c* = g - 1 + 10^-6 (still invariant)
    cfix = gq - 1 + iv.mpf(10) ** -6
    if hi_(cstar) < lo_(cfix):
        cstar = cfix
    assert hi_(gq * cstar / (1 + cstar) + iv.mpf(1) / S_prev) <= lo_(cstar)
    # levels: k_j >= lam * b for b = B_{j+1}, j >= G, with lam from c* (Section 7.2)
    lam = iv.mpf(37) / 100
    rb = iv.mpf(R) / Bprev if rb_max is None else iv.mpf(rb_max)
    kk = ((1 / L3 - iv.mpf(1) / 2) / cstar - iv.mpf(1) / 2 - rb - iv.mpf(27) / Bprev - lam * (gq + iv.mpf(1) / Bprev))
    assert lo_(kk) > 0 and 100 * k >= 37 * B
    GEO = 1 / (1 - 1 / iv.sqrt(gq))
    kapG = kap0 + 2 * iv.log(iv.mpf(Bprev) / B1)
    CW = iv.mpf(50)
    assert hi_(2 * r0 + 2 * G + 1 + 2 * GEO * iv.sqrt(kapG * Bprev / 2) + 3 * G) <= lo_(CW * iv.sqrt(kapG * Bprev))
    # tail uses prof.env, an upper bound for prof on [gate, inf) (Lean theorem for c*M_b; identity for _Env)

    def f(b):
        kb = kap0 + 2 * iv.log(b / B1)
        return FAC * CW * iv.sqrt(kb * b) * (2 * prof.env(lam * b) + 2 * iv.exp(-kb))

    ae = iv.mpf(prof.ae)
    b0 = iv.mpf(B)
    rhoA = iv.sqrt(1 + 2 * iv.log(gq) / kap0) * iv.exp((iv.mpf(1) / 2 - ae) * iv.log(gq)) * \
        (1 + iv.log(gq) / iv.log(lam * b0))
    rhoB = iv.sqrt(1 + 2 * iv.log(gq) / kap0) * iv.exp((iv.mpf(1) / 2 - 2) * iv.log(gq))
    rho = max(hi_(rhoA), hi_(rhoB))
    assert rho < 1
    tail, b = iv.mpf(0), b0
    for _ in range(NT):
        tail += f(b)
        b = b * gq
    tail += f(b) / (1 - iv.mpf(rho))
    used = best if hi_(best) > hi_(tot) else tot
    slack = Z0 - used - tail
    return dict(q=q, S0=S0, r0=r0, k0=k0, Z0=Z0, tot=tot, best=best, tail=tail, slack=slack,
                term_pack=worst_tp, ok=lo_(slack) > 0)
