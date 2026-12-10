"""Independent rational majorants for the fixed-time loss, including its infinite tail."""
from fractions import Fraction as F
from functools import cache
from math import isqrt, factorial

def up(x):
    return -(-x.numerator//x.denominator)

def log_series(y):
    # ln y=2 atanh((y-1)/(y+1)), 1 <= y <= 2.
    z=(y-1)/(y+1)
    s=sum(2*z**(2*i+1)/(2*i+1) for i in range(14))
    return s,s+2*z**29/(29*(1-z*z))

LN2lo,LN2hi=log_series(F(2))
Llo,Lhi=log_series(F(3,2))
L3=F(1584962501,10**9)
assert 1+Lhi/LN2lo < L3
assert LN2hi < F(693147181,10**9)
@cache
def log_grid(j):
    return up(log_series(F(j,1024))[1]*2**32)
def log_upper(x):
    x=F(x)
    t=max(0,x.numerator.bit_length()-x.denominator.bit_length())
    if x < 2**t:
        t-=1
    assert t>=0 and 2**t<=x<2**(t+1)
    return F(t*693147181,10**9)+F(log_grid(up(1024*x/2**t)),2**32)

def iroot(n,k):
    x=1<<((n.bit_length()+k-1)//k)
    while True:
        y=((k-1)*x+n//x**(k-1))//k
        if y>=x:
            assert x**k<=n<(x+1)**k
            return x
        x=y

def exp_neg_upper(t):
    return 1/sum(F(t**i,factorial(i)) for i in range(130))

def check(S0,r0):
    # Exact logarithmic bounds for the advertised Fourier constants.
    logB=F('60.019667286694656')
    A=F(17,10)
    margin_log=F(1,2**34)/LN2lo
    logD_upper=1+logB/A+margin_log
    logBF_upper=logB+A*(3+log_series(F(15,8))[1]/LN2lo+margin_log)
    assert logD_upper<F('36.305686640')
    assert logBF_upper<F('66.661381300')
    assert 1+logB/A>36 and 200**10>16**17
    print('Rational log bounds: log2 DF < 36.305686640, log2 BF < 66.661381300.')
    # log2 BF < 66.661381300. This majorant uses only a 65th power.
    assert F(661381300,10**9)<F(43,65)
    bf=F(1582,1000)*2**66
    assert (bf/2**66)**65>=2**43
    def M(k):
        return (18*bf*(F(85794562,10**7)*log_upper(k)+F(624902664,10**8))
                 /(k*iroot(k**9,20)) + F(15000000,164241*k*k))
    clip=exp_neg_upper(45)
    B1=S0*15//100
    S,B,R,dmax,k=S0,B1,r0,S0//2+r0,45*S0//1000
    total=0
    for j in range(1500):
        kap=45+2*log_upper(F(B,B1))
        # Integer upper radii, hence integer lower levels. Monotonicity of M is used.
        r=isqrt(up(kap*B/2))+1
        dnext=dmax+B//2+r
        knext=(S-40)*L3.denominator//L3.numerator-dnext
        if j == 0:
            assert knext + B//2 + r >= k  # The upper radius cancels in this lower bound for Q_0.
        assert min(k,knext)>=2**80
        loss=(F(3,4)+F(1,2**39))*(2*R+1)*(M(k)+M(knext)+2*clip*F(B1,B)**2)
        total+=up(loss*2**140)
        S,B,R,dmax,k=S+B,(111*B+99)//100,R+r,dnext,knext
    # See report.md for the two power majorants from generation 1500 onwards.
    assert B>2**300 and B1<2**98 and r0<isqrt(B)
    assert F(111,100)>F(400,361)   # sum of (1.11)^(-i/2) < 20
    tail=20*(F(2**87,isqrt(B))+F(100*B1**2,B))
    mean=6561*(F(617014680840434,2**62)-2*exp_neg_upper(16))
    available=mean-F(total,2**140)-tail-F(1,2**97)
    assert available>F(16,1000)
    assert (1-F(2,1024))*(F(16,1000)-F(1,2**36))/(4*2**177)>F(1,2**186)
    print('Rational finite loss <',F(up(F(total,2**140)*10**6),10**6))
    assert tail<F(1,2**55), 'rational tail bound'
    print('Rational tail < 2^-55: True')
    print('Rational available mass > 0.016, including terminal reserve.')



def check_compiled_root_source(path):
    """Enclose all 256 roots by integer square roots and interval multiplication."""
    import re
    scale=2**230
    def sqrt_scaled(x):
        return isqrt(x[0]*scale),isqrt(x[1]*scale)+1
    def half(x):
        return x[0]//2,(x[1]+1)//2
    def add(x,y):
        return x[0]+y[0],x[1]+y[1]
    def neg(x):
        return -x[1],-x[0]
    def mul(x,y):
        products=[v*w for v in x for w in y]
        return min(products)//scale,-(-max(products)//scale)
    one=(scale,scale)
    zero=(0,0)
    cosval=zero
    for _ in range(5):
        cosval=sqrt_scaled(half(add(one,cosval)))
    re1=sqrt_scaled(half(add(one,cosval)))
    im1=neg(sqrt_scaled(half(add(one,neg(cosval)))))
    array=path.read_text().split('roots[256] = {',1)[1].split('};',1)[0]
    entries=re.findall(r'\{([^,]+),([^}]+)\}',array)
    assert len(entries)==256
    x,y=one,zero
    for rs,iss in entries:
        for txt,(l,r) in ((rs,x),(iss,y)):
            v=F.from_float(float.fromhex(txt))*scale
            assert max(abs(v-l),abs(v-r))<scale//2**52
        x,y=add(mul(x,re1),neg(mul(y,im1))),add(mul(y,re1),mul(x,im1))
    # Machin: pi/4=4 atan(1/5)-atan(1/239), by the tangent formula and the quadrant.
    def atan_bounds(d):
        v=sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(32))
        return v,v+F(1,65*d**65)
    a0,a1=atan_bounds(5)
    b0,b1=atan_bounds(239)
    pi_lo,pi_hi=16*a0-4*b1,16*a1-4*b0
    literal='0x1.921fb54442d18p-6'
    assert literal in path.read_text()
    value=F.from_float(float.fromhex(literal))
    assert max(abs(value-pi_lo/128),abs(value-pi_hi/128)) < F(1,2**59)
    print('All 512 CUDA root coordinates and the reduced-angle constant passed exact rational enclosures.')


