"""Verify the parameter arithmetic for the finite-window density theorems.
The final section uses small numerical examples as supplementary checks only.
Run with Python 3 (standard library). A failed check returns a nonzero status.
"""
from fractions import Fraction as F
from math import factorial, gcd
import cmath, itertools, random

ok = True
checks = 0
def check(label, cond):
    global ok, checks
    checks += 1
    print(("PASS " if cond else "FAIL ") + label)
    ok &= bool(cond)

def ilog2_floor(x):  # floor(log2 x) for positive int
    return x.bit_length() - 1

# Bound log2(3) by exact integer comparison.
t = pow(3, 1000000)
check("log2(3) > 1.584962 (via 3^1e6 bitlength)", t.bit_length() - 1 >= 1584962)
check("log2(3) < 1.584963", t.bit_length() <= 1584963)
L23_lo = F(1584962, 10**6)

qB = 3984360917365285336676777750216164893
qH = 410709819408663962432901207164
rows = [
    ("B", 90, qB, 2**120, 5*2**87, "q4"),
    ("B", 88, qB, 2**120, 5*2**85, "q4"),
    ("B", 87, qB, 2**120, 5*2**84, "q3"),
    ("H", 75, qH, qH//2, 2**74, "q4"),
    ("H", 73, qH, qH//2, 5*2**70, "q4"),
    ("H", 72, qH, qH//2, 5*2**69, "q3"),
]
expected = {
    ("B", 90): (27470610825, 256320), ("B", 88): (109882443300, 4005),
    ("B", 87): (164823664951, 1186), ("H", 75): (130456780, 277476),
    ("H", 73): (417461698, 8467), ("H", 72): (626192547, 2509),
}
check("height: 3^80 < 2^127", 3**80 < 2**127)
print(f"height comparison: {3**80} < {2**127}")
check("hybrid q even", qH % 2 == 0)
c0 = 5*2**41
print("\n== table ==")
for name, K, q, s, ell, mode in rows:
    b = ell//4 if mode == "q4" else (ell-12)//3
    if mode == "q4": assert ell % 4 == 0
    T = q + s
    N = (T-2)//b
    print(f"{name}{K}: b={b} N={N} b//N^2={b//N**2}")
    check(f"{name}{K} b>=2^69", b >= 2**69)
    check(f"{name}{K} N<2^38", N < 2**38)
    check(f"{name}{K} 3b+12<=ell<T", 3*b+12 <= ell < T)
    check(f"{name}{K} ell>3c0+1 and 2c0<=ell+1", ell > 3*c0+1 and 2*c0 <= ell+1)
    check(f"{name}{K} published degree and quotient", (N, b//N**2) == expected[name,K])
    c, loss = (2**129, 184) if name == "B" else (2**121, 186)
    check(f"{name}{K} cutoff and clock (using log(2)>2/3)",
          c >= 2**121 and F(12,1000)*F(2,3)*c >= 3*s+1)
    check(f"{name}{K} both endpoint budgets", 2**K-2 >= 130
          and c+3 <= 3*2**130 and loss <= 2**130 and F(25,11) < 3)
    check(f"{name}{K} covering length and lower seed height", ell >= 20 and 4*s > 66176)
    big = b >= 1176*N**2
    check(f"{name}{K} b>=1176 N^2  (needed for n>=10000 branch)", big)
    # The high-conductor estimate starts at n >= 120.
    nmin = (40*ell)//b
    check(f"{name}{K} n_min=floor(40ell/b)>=120", nmin >= 120)
    # U_41
    U = ell + 2 - c0
    c = c0
    for i in range(41):
        assert 2*(c//2)+1 <= U and c <= ell
        c //= 2
        U = U + ell + 1 - 2*c
    check(f"{name}{K} U41 = 42ell+53-3c0 > 40 ell, c41=5", U == 42*ell+53-3*c0 and U > 40*ell and c == 5)
    # covering product and interface hypotheses
    check(f"{name}{K} q+2<=3(s-2)", q+2 <= 3*(s-2))
    check(f"{name}{K} ell<=q+s-1, 16544<s<=2^320", ell <= q+s-1 and 16544 < s <= 2**320)
    # height: (s+1)*2*3^ell <= 2^(2^K-2) via y=2^(K-7), ell=80y, 3^80<2^127
    y = 2**(K-7)
    check(f"{name}{K} ell=5*2^(K-3)=80y or below (orig H75)", ell <= 80*y)
    check(f"{name}{K} 2(s+1)<=2^122 & 122+127y<=128y-2", 2*(s+1) <= 2**122 and 122+127*y <= 128*y-2)
    # mean-value numerics at worst n=N
    n = N
    Xbits_lo = b * L23_lo           # log2 X lower bound
    check(f"{name}{K} b > 100 n log2(6n)", b > 100*n*(ilog2_floor(6*n)+1))
    check(f"{name}{K} log2(n!) < 38n < b", n*(ilog2_floor(n)+1) <= 38*n < b)
    k, r = 4*n*n, 3*n
    lp = 10*k*r*(ilog2_floor(16*n)+1) + n*(ilog2_floor(k+1)+1)
    check(f"{name}{K} prefactor log2 <= n^2 log2X/10000 at k=4n^2", lp <= F(n*n)*Xbits_lo/10000)

print("\n== constants ==")
def taylor_exp(x, deg=9):
    return sum(F(x)**i / factorial(i) for i in range(deg+1))
check("e^3 > 20 (Taylor deg 9)", taylor_exp(3) > 20)
check("480/119 < 9/2", F(480,119) < F(9,2))
# e^{9/2} < 100: use e < 2.7183 => e^4.5 < 2.7183^4.5 ; check (2.7183^9) < 100^2
check("e < 2.7183 (degree 9 plus geometric tail)", taylor_exp(1) + F(11, 10*factorial(10)) < F(27183,10000))
check("uniform prefactor: b/n >= 2^31 dominates 120*42 + 80/n^2", 10000*(120*42+F(80,120**2)) < 2**31)
check("e^(9/2) < 100 (via e<2.7183, e^9<10^4)", F(27183,10000)**9 < 10**4)
check("121/240/20 < 0.0253", F(121,240)/20 < F(253,10000))
sv = lambda n: F(1,12) - F(2,n) - F(253,10000) - F(1,10000)
check("saving at n=120 > 16/400", sv(120) > F(16,400))
check("saving at n=10000 > 16/280", sv(10000) > F(16,280))
check("2^69 > (21/5)*400*10000^2", 2**69 > F(21,5)*400*10000**2)
check("1176 = 280*21/5", F(280*21,5) == 1176)
check("3^(1/5) > 11/10", 11**5 < 3*10**5)
check("10/11 + 3^-8 < 1", F(10,11) + F(1,3**8) < 1)
check("endpoint coefficient <= 1", F(2,3) <= 1)
# Sample the prefactors at both ends of the moment range used in the iteration.
for n in (120, 121, 200):
    for h in (n*n+n, 4*n*n):
        lhs = h**(2*n) * factorial(n)
        ns = lhs * 4**(n*n)
        sg = 2 * n**h * 4**(2*n)
        check(f"(2) consts n={n} h={h}: nonsing<=(16n)^3h, sing<=(16n)^3h, sum<=(16n)^5h",
              ns <= (16*n)**(3*h) and sg <= (16*n)**(3*h) and ns+sg <= (16*n)**(5*h))
check("singular exponent: n^2+n >= (n^2+3n-2)/2 for n>=1", all(2*(n*n+n) >= n*n+3*n-2 for n in range(1,1000)))
# recurrence exponent identity, symbolic check over a grid
good = True
for n in range(2, 60):
    D = F(n*(n+1), 2); rho = 1 - F(1, n)
    for r in range(1, 3*n+1):
        h = n*n + r*n
        Eh = F(2*h, n) + F(3*n-5, 2)
        a = 2*(h-n) - D + D*rho**(r-1)
        good &= (Eh + rho*a == 2*h - D + D*rho**r) and (0 <= a <= 2*(h-n))
check("E_h + rho*a = 2h - D + D rho^r and a in [0,2(h-n)] (n<60, 1<=r<=3n)", good)
# g integral and product bound, exact for many n
good = True
for n in range(3, 400):
    def g(z): return max(F(0), min(F(3*z-n, 2), F(n-z, 2)))
    sg = sum(g(j) for j in range(1, n+1))
    good &= sg >= F(n*n, 12) - F(3*n, 4)
check("sum_j g(j) >= n^2/12 - 3n/4 (3<=n<400)", good)
# B_j bound: min(kX^j, X^((n-j+2)/2) + k X^(j-(n-j)/2)) <= (k+1) X^(j-g(j)+1), exponent-level check
good = True
for n in range(3, 200):
    for j in range(1, n+1):
        gj = max(F(0), min(F(3*j-n, 2), F(n-j, 2)))
        e = min(F(j), max(F(n-j+2, 2), F(3*j-n, 2)))
        good &= e <= j - gj + 1
check("B_j exponent bound <= j-g(j)+1", good)

print("\n== failure of K-1 for the fixed step counts and the b>=1176N^2 criterion ==")
for name, K, q, s in [("B", 86, qB, 2**120), ("H", 71, qH, qH//2)]:
    # any ell with (s+1)*2*3^ell <= 2^(2^K-2) has ell*log2 3 < 2^K
    ell_max = int(F(2**K) / L23_lo)
    b = (ell_max - 12)//3
    N = (q + s - 2)//b
    check(f"{name}{K} failure quotient", b//N**2 == (152 if name == "B" else 322))
    check(f"{name} K={K}: even ell_max fails b>=1176N^2 (b//N^2={b//N**2})", b < 1176*N**2)

print("\n== hybrid K=72 end tests ==")
E = 2**72; c = 2**121
check("H72: E-2 >= 122, c+3 <= 3*2^122, 186 <= 2^122 (so c+3+H<=4H, 186+3H<=4H)",
      E-2 >= 122 and c+3 <= 3*2**122 and 186 <= 2**122)
check("B87 Lean route: 5+2^352+H<=4H and 212+3H<=4H need H>=2^353: 2^87-2 >= 354", 2**87-2 >= 354)
check("B87 paper route: c=2^129 needs H>=2^130: true", 2**87-2 >= 130)

print("\n== brute-force sanity ==")
# lifting lemma
def lift_count(p, n):
    mod = p**n
    from collections import Counter
    cnt = Counter()
    for z in itertools.product(range(mod), repeat=n):
        if len({x % p for x in z}) < n: continue
        key = tuple(sum(x**j for x in z) % p**j for j in range(1, n+1))
        cnt[key] += 1
    return max(cnt.values())
for p, n in [(3, 2), (5, 2), (7, 2), (5, 3)]:
    m = lift_count(p, n)
    bound = factorial(n) * p**(n*(n-1)//2)
    check(f"lifting p={p} n={n}: max count {m} <= n! p^(n(n-1)/2) = {bound}", m <= bound)

# Fourier inequality (1), tiny
def e(x): return cmath.exp(2j*cmath.pi*x)
random.seed(1)
good = True
for trial in range(40):
    X = random.choice([2,3,4]); n = random.choice([1,2]); k = random.choice([1,2])
    xi = []
    for j in range(n):
        Q = random.choice([1,2,3,4,5,7,9,16,27])
        cc = random.randrange(1, Q+1)
        while gcd(cc, Q) != 1: cc = random.randrange(1, Q+1)
        xi.append(F(cc, Q))
    S = sum(e(sum(float(xi[j])*(y**(j+1))*(z**(j+1)) for j in range(n))) for y in range(1,X+1) for z in range(1,X+1))
    from collections import Counter
    A = Counter(tuple(sum(yy**(j+1) for yy in ys) for j in range(n)) for ys in itertools.product(range(1,X+1), repeat=k))
    J = sum(v*v for v in A.values())
    prodB = 1.0
    for j in range(n):
        U = k*X**(j+1); Q = xi[j].denominator
        prodB *= min(U, Q**0.5 + U/Q**0.5)
    lhs = abs(S)**(k*k); rhs = X**(2*k*(k-1)) * J * prodB
    good &= lhs <= rhs*(1+1e-9)
check("inequality (1) on 40 random tiny instances", good)

# operator norm one axis, including U<Q and Q=1
def opnorm_upper(M):
    # ||M||^2 <= ||(M^H M)^(2^m)||_F^(1/2^m)
    n = len(M[0])
    G = [[sum(M[r][i].conjugate()*M[r][j] for r in range(len(M))) for j in range(n)] for i in range(n)]
    m = 0
    scale = 0.0
    for _ in range(5):
        G = [[sum(G[i][l]*G[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        m += 1
        fro = sum(abs(x)**2 for row in G for x in row)**0.5
        G = [[x/fro for x in row] for row in G]
        scale = 2*scale + __import__("math").log(fro)
    # after normalisation the true quantity is exp(scale) times current (Frobenius 1)
    return __import__("math").exp(scale / 2**m / 2)
good = True
for U in range(1, 19):
    for Q in [1,2,3,5,8,9,13,27,40]:
        for cc in [1, Q-1 if Q > 1 else 1]:
            if gcd(cc, Q) != 1: continue
            for s0 in [0, 3]:
                M = [[e(cc*v*w/Q) for w in range(s0, s0+U)] for v in range(7, 7+U)]
                nrm = opnorm_upper(M)
                good &= nrm <= min(U, Q**0.5 + U/Q**0.5) + 1e-9
check("one-axis operator norm <= min(U, sqrt Q + U/sqrt Q)", good)

# denominators (5): small b, exact
good = True; tested = 0
for b in [3, 4, 5]:
    X = 3**b; tau = 2*3**(b-1); u = (2**tau - 1)//3**b
    assert u % 3 != 0 and (2**tau - 1) % 3**b == 0
    for t in range(b+1, 8*b):
        n = (t-1)//b
        if factorial(n) > X: continue
        # v3(n!) < b
        v3 = lambda m: 0 if m == 0 else (1 + v3(m//3) if m % 3 == 0 else 0)
        assert v3(factorial(n)) < b
        # coefficients of H(W)=sum_i (n!/i!)(u3^b)^i (W)_i
        coeffs = [0]*(n+1)
        for i in range(n+1):
            poly = [1]
            for hh in range(i):
                new = [0]*(len(poly)+1)
                for d, cf in enumerate(poly):
                    new[d+1] += cf; new[d] -= hh*cf
                poly = new
            for d, cf in enumerate(poly):
                coeffs[d] += (factorial(n)//factorial(i)) * (u*3**b)**i * cf
        for w in range(0, 60):
            Hw = sum(coeffs[d]*w**d for d in range(n+1))
            good &= Hw % factorial(n) == 0 and (Hw//factorial(n) - pow(2, tau*w, 3**t)) % 3**t == 0
        for a in [1, 2, 5]:
            for x in [0, 1, 7]:
                for j in range(1, n+1):
                    xi = F(a*2**x*coeffs[j], 3**t*factorial(n))
                    Qj = xi.denominator
                    v = 0; m = Qj
                    while m % 3 == 0: m //= 3; v += 1
                    good &= v == t - b*j + v3(factorial(j))
                    good &= X**(n-j) <= 3**(t-b*j) <= Qj <= factorial(n)*3**(t-b*j) <= X**(n-j+2)
                    tested += 1
check(f"denominator valuation and (5) at small b ({tested} cases)", good)

# low-conductor: period of 2 mod 3^t and complete sum zero
good = True
for t in range(2, 8):
    m = 3**t; o = 1; x = 2
    while x != 1: x = x*2 % m; o += 1
    good &= o == 2*3**(t-1)
    good &= abs(sum(e(pow(2, xx, m)/m) for xx in range(o))) < 1e-7
check("ord_{3^t}2 = 2*3^(t-1), full-period sum 0 (t<8)", good)

# shift-averaging (4) numeric toy: b=1? too small; test identity |V|/L <= 2 tau X^2/L + max|S_x|/X^2
good = True
for (ell, b, t) in [(5, 1, 6), (6, 1, 7), (6, 2, 7), (7, 2, 9)]:
    X = 3**b; L = 2*3**ell; tau = 2*3**(b-1)
    for a in [1, 2, 4]:
        V = sum(e(a*pow(2, x, 3**t)/3**t) for x in range(L))
        Sx = max(abs(sum(e(a*pow(2, x+tau*y*z, 3**t)/3**t) for y in range(1,X+1) for z in range(1,X+1))) for x in range(L))
        good &= abs(V)/L <= F(2,3)*F(3)**(3*b-ell) + Sx/X**2 + 1e-9
check("shift-average inequality (4) on toys", good)

print(f"\n{checks} checks: " + ("ALL PASS" if ok else "FAILED"))
raise SystemExit(0 if ok else 1)
