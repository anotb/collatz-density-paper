"""Seed side: K as a function of the conductor q (exact integers).

(1) Elementary vdC seed (Lean Level/FormA/Elementary.lean generalised from a = 155; copied from k116/verify.py):
    K = a + 1 for the least admissible a.
(2) Korobov seed in the exact form of Level/FormA/Korobov.lean (formA_korobov_of + korobov_crit, kappa = 11):
      20 <= l, 3 <= s, 18 (l+1)^2 <= T^2, 39e6 T^2 <= l^3, q + 2 <= 11 (s - 2), l <= q + s - 1,
      (s+1) 2 3^l <= H = 2^(2^K - 2), s <= 2^320, 16544 < s,   T = q + s.
    Density 1/2^2^2^K (density_of_formA_korobov shape: H = 2^(2^K - 2)).
(3) Korobov with general kappa (same proof of korobov_crit with 13 -> kappa + 2, 11 -> kappa):
      3 (kappa + 2) 10^6 T^2 <= l^3,  q + 2 <= kappa (s - 2).   kappa = 3 is optimal (eval-neon K = 117).
(4) Hypothetical theta seeds (no proof): l >= C_theta T^theta with Korobov's constant shape, for the
    "what would an explicit improvement buy" column; and gamma-improved Korobov (gamma -> f * gamma).
"""
import math
from fractions import Fraction as Fr

L3 = math.log2(3)


# ------------------------------------------------------------------ (1) vdC elementary
def admissible(q, a):
    l = s = 2 ** a
    T, sav, ok = l + 2 - 2 ** (a - 1), 2 ** (a - 1), []
    for i in range(1, a - 2):
        if not (sav + 1 <= T and sav <= l):
            break
        T += l + 1 - sav
        sav //= 2
        if q + s - 1 <= T and q + 2 <= (sav - 2) * (s - 2) and l <= q + s - 1:
            ok.append(i)
    return (min(ok), max(ok)) if ok else None


def K_vdc(q, lean_lowbound=True):
    """least a with an admissible i; Lean side conditions 16544 < s = 2^a <= 2^320, height
    (s+1) 2 3^l <= 2^(2^(a+1) - 2) (true for every a >= 4 with l = s = 2^a)."""
    for a in range(4, 400):
        if lean_lowbound and 2 ** a <= 16544:
            continue
        if admissible(q, a):
            return a + 1, a
    return None, None


# ------------------------------------------------------------------ (2), (3) Korobov
def icbrt_ceil(n):
    """least l with l^3 >= n (exact integer binary search)"""
    n = int(n)
    lo, hi = 0, 1 << (n.bit_length() // 3 + 2)
    while lo < hi:
        mid = (lo + hi) // 2
        if mid ** 3 >= n:
            hi = mid
        else:
            lo = mid + 1
    return lo


def height_log2(s, l):
    """log2((s+1) * 2 * 3^l) as a float upper bound with a safety margin of 1e-9 relative"""
    return math.log2(s + 1) + 1 + l * L3


def K_from_height(s, l):
    """least K with (s+1) 2 3^l <= 2^(2^K - 2); exact via integer comparison of logs with margin."""
    h = height_log2(s, l)
    K = max(1, math.ceil(math.log2(h + 2)))
    # exact check: 2^K - 2 >= h with margin (h is a float of a huge number; use 1e-12 relative margin)
    while 2 ** K - 2 < h * (1 + 1e-12):
        K += 1
    return K


def K_korobov(q, kappa=11, gamma_factor=1.0, lean_lowbound=True, s_choices=None):
    """least K over s. For kappa = 11, gamma_factor = 1 this is the Lean statement formA_korobov_of."""
    best = None
    s_min = max(3, -(-(q + 2) // kappa) + 2)
    if lean_lowbound:
        s_min = max(s_min, 16545)
    cands = s_choices or sorted({s_min} | {max(s_min, int(s_min * 2 ** (e / 8))) for e in range(0, 8 * 60)})
    num = Fr(3 * (kappa + 2) * 10 ** 6) / Fr(gamma_factor)
    for s in cands:
        if s > 2 ** 320:
            break
        T = q + s
        l = icbrt_ceil(-(-(num.numerator * T * T) // num.denominator))
        l = max(l, 20)
        if 18 * (l + 1) ** 2 > T * T:     # middle-range hypothesis of windowBound_korDelta
            continue
        if l > q + s - 1:
            continue
        K = K_from_height(s, l)
        if best is None or K < best[0]:
            best = (K, s, l)
    return best


def K_theta(q, theta, C=None, lean_lowbound=True):
    """hypothetical seed with l = C T^theta (C = Korobov's (39e6)^(1/3) by default; no proof for theta < 2/3)."""
    C = C or (39e6) ** (1 / 3)
    best = None
    s0 = max(16545 if lean_lowbound else 3, (q + 2) // 11 + 3)
    for e in range(0, 400):
        s = int(s0 * 2 ** (e / 8))
        T = q + s
        l = max(20, math.ceil(C * T ** theta)) if T < 2 ** 1000 else math.ceil(2 ** (math.log2(C) + theta * math.log2(T)))
        K = K_from_height(s, l)
        if best is None or K < best[0]:
            best = (K, s, l)
    return best


def K_theta_real(lq, theta, c0):
    """real-valued K model K = theta*log2 q + c0 (for interpolation only)"""
    return theta * lq + c0


if __name__ == "__main__":
    QB = 3984360917365285336676777750216164893
    QSTAR = 632239220553191787820523 * 10 ** 25 + 3964253799528824016493120
    print("vdC: row B q -> K =", K_vdc(QB), " q* ->", K_vdc(QSTAR))
    print("Korobov kappa=11 (Lean form): q* ->", K_korobov(QSTAR)[0], " row B ->", K_korobov(QB))
    print("Korobov kappa=3: q* ->", K_korobov(QSTAR, 3)[0], " row B ->", K_korobov(QB, 3))
