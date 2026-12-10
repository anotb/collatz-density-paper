"""Exact hybrid conductor, Korobov covering, count, and preceding-height obstruction."""
from fractions import Fraction
from math import isqrt

from rational_budget import log_series


def check(label, condition):
    if not condition:
        raise ArithmeticError(label)
    print("PASS", label)


def main():
    s0 = 753595998914975242344841871360
    q = s0 // 2 + isqrt(8 * s0 - 1) + 1 + 45 * s0 // 1000
    check("hybrid conductor", q == 410709819408663962432901207164)
    r, ell = q // 2, 2**74
    E, c = 2**75, 2**121
    B, T = 3_000_000, q + r
    A = (q + 2) * T
    print(f"q={q}, r={r}, ell={ell}, common endpoint={T}, c={c}")
    check("Korobov beta=1", 2 % 3 == 2 and 2**2 - 1 == 3)
    check("window and cover domain", 20 <= ell <= T - 1 and 3 <= r <= 2**320)
    check("uniform lemma at every endpoint", 18 * (ell + 1)**2 <= (q + 2)**2)
    margin = (r - 2) * (ell**3 - 2 * B * A) - B * A * (q + 1 - ell)
    check("blockwise criterion", margin > 0)
    print(f"BLK integer margin={margin}")
    check("common endpoint gives delta < 1/81", ell**3 > 5 * B * T**2)
    check("single-window product < L/(6*3^q)", 3 * (r - 2) >= q + 2)
    check("seed above 2^66176", 4 * r > 66176)
    check("height (r+1)*L < H", 3**5 < 2**8 and
          2 * (r + 1) < 2**100 and 100 + Fraction(8, 5)*ell < E - 2)
    log2_lo, log2_hi = log_series(Fraction(2))
    log43_lo, _ = log_series(Fraction(4, 3))
    _, log32_hi = log_series(Fraction(3, 2))
    cs_upper = (1 + Fraction(1, 2**37)) / log43_lo
    cc_upper = (1 + cs_upper * (2 * log2_hi + log32_hi)) / log2_lo
    check("Syracuse clock", (Fraction("3.4881") - cs_upper) * c * log2_lo > r + 1)
    check("ordinary clock", (Fraction("10.46") - cc_upper) * c * log2_lo > 3*r + 1)
    check("cutoff and common clock allowance", c >= 2**121 and c >= 125 * (3*r + 1))
    check("cutoff fits under 4H and 186+3H <= 4H",
          E - 2 >= 122 and c + 3 <= 3 * 2**122 and 186 <= 2**122)
    check("hybrid count prefactor and seed exponent",
          (1-Fraction(2,1024))*(Fraction(16,1000)-Fraction(1,2**36))
          / (4*2**177) > Fraction(1,2**186) and 25 < 3*11)

    # U bounds log_3 L for every height-admissible window at K <= 74.
    U = Fraction(2 * 2**74, 3)
    check("log_2(3)>3/2 and log_3 L < q/2", 3**2 > 2**3 and 2*U < q)
    check("saving coefficient strictly below 4", U**3 < 4*B*q*q)
    print(f"K=74 upper bound on (log_3 L)^3/(B*q^2)={U**3/(B*q*q)}")
    # n=r-2, x=n/q. Sum 1/T_m^2 < n/(q*(q+n)) by upper telescoping.
    # Thus log_3(product)/q >= 2*x-4*x/(1+x) > -1/2:
    # multiply by 2*(1+x) and use 4*x^2-3*x+1>0.
    check("positive quadratic for every real x", 4 > 0 and 3**2 < 4*4*1)
    print("K=75 certified; at K<=74 the blockwise product exceeds "
          "3^(-q/2) while L/(6*3^q) is smaller.")


if __name__ == "__main__":
    main()
