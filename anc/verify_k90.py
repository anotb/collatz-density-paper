"""Row B substitution into the covering and fixed-time count theorems.
Run with Python 3. All tests compare integers or fractions. H, L and the
density denominator appear only through bounds on their exponents.
"""
from fractions import Fraction
from math import isqrt


def check(label, condition):
    if not condition:
        raise ArithmeticError(label)
    print("PASS", label)


def main():
    S0 = 11 * 2**119
    r0 = 1 + isqrt(8 * S0 - 1)
    q = S0 // 2 + r0 + 45 * S0 // 1000
    check("row B conductor", q == 3984360917365285336676777750216164893)
    ell, r = 5 * 2**87, 2**120
    E, c = 2**90, 2**129
    T = q + r
    print(f"q={q}, ell={ell}, r={r}, T={T}")
    check("beta=1: ord_3(2)=2 and v_3(2^2-1)=1", 2 % 3 != 1 and 2**2 - 1 == 3)
    check("window and cover domain, including 6 | 2*3^ell",
          20 <= ell <= T - 1 and 3 <= r <= 2**320 and q >= 1)
    check("uniform window lemma for every block endpoint",
          18 * (ell + 1)**2 <= (q + 2)**2 and q + 2 <= T - 1)
    B = 3_000_000
    A = (q + 2) * T
    margin = (r - 2) * (ell**3 - 2 * B * A) - B * A * (q + 1 - ell)
    check("strict BLK product inequality", margin > 0)
    print(f"BLK integer margin={margin}")
    ratio = Fraction(ell**3, 5 * B * T**2)
    check("common delta <= 1/81", ratio > Fraction(1093, 1000))
    print(f"ell^3/(15000000*T^2)={ratio}")
    check("uniform product <= 3^(-q-2)", 3 * (r - 2) >= q + 2)
    check("strict seed lower bound via r*(L-2) >= 4r", 4 * r > 66176)
    check("3^80 < 2^127", 3**80 < 2**127)
    check("(r+1)*L <= H by exponent comparison",
          2 * (r + 1) <= 2**122 and ell == 80 * 2**83
          and 122 + 127 * 2**83 <= E - 2)
    check("fixed-time cutoff c >= 2^121", c >= 2**121)
    # ln(2) = 2 atanh(1/3) > 2/3 by the positive series.
    check("0.012*c*ln(2) >= 3r+1 via ln(2)>2/3",
          Fraction(12, 1000) * c * Fraction(2, 3) >= 3 * r + 1)
    # 2^E = 4H. Compare c+3 and 184 to a modest lower bound on H.
    check("c+3+H <= 2^E and 184+3H <= 2^E",
          E - 2 >= 130 and c + 3 <= 3 * 2**130 and 184 <= 2**130)
    check("fixed-time lower cutoff and count exponent", 66176 >= 10 and 25 < 3 * 11)

    # For any height-admissible window at K=89, log_3 L < (2/3)*2^89.
    # With T_m >= q each 3*delta_K = 3^(2-u_m) > 1, whereas L/(6*3^q)<1.
    U = Fraction(2 * 2**89, 3)
    check("log_2(3)>3/2", 3**2 > 2**3)
    check("K=89: height forces log_3 L < q", U < q)
    upper = U**3 / (B * q**2)
    check("K=89: saving exponent < 2 in EVERY block", upper < 2)
    print(f"K=89 saving exponent upper bound={upper}")
    print("K=90 certified; K=89 excluded for this Korobov product criterion.")


if __name__ == "__main__":
    main()
