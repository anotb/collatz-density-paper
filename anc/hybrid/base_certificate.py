"""Verify the stopped-horizon base case for every integer distance using bounded block sums."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, ceil, sqrt
import hashlib
import sys
import re
import numpy as np
from mpmath import iv

here = Path(__file__).resolve().parent
iv.dps = 55
DSTAR = 267725467120047
A = iv.mpf(17)/10
B = 2**iv.mpf('60.019667286694656')
EPS = 2.0**-34
SCALE = 2**40

def maximum_window(T,m):
    periods,remaining=divmod(m,T['P'])
    total=periods*T['tot']
    if remaining==0:
        return total
    j=(remaining+T['b']-1)//T['b']+2
    nb=T['nb']
    if j>=nb:
        return total+((j+nb-1)//nb)*T['tot']
    if j not in T['W']:
        cs=T['cs']
        T['W'][j]=int((cs[j:j+nb]-cs[:nb]).max())
    return total+T['W'][j]

PROB=2**160
Bsmall=F(1013,1000)*2**60

def convolution_bound(T,k,steps):
    # A mode-height bound from Wallis and two exact ratio products.
    scale=2**80
    pi_lower=F(314159,100000)
    root=isqrt((pi_lower*(k-1)*scale**2).__floor__())
    mode=(PROB*scale+2*root-1)//(2*root)
    X=isqrt(32*k*80)+1
    assert X<k and X>640 and X*X>32*k*80
    # Width choices influence tightness only. Check the nesting as integers.
    widths=sorted({ceil(sqrt(2*k)*11*((steps-j)/steps)**1.5)
                   for j in range(1,steps+1)},reverse=True)
    assert widths[-1]==0 and widths[0]+2<=X
    last_width=2*X+1
    last_height=0
    bound=0
    H=2**24
    for h in widths:
        # For x=h(h+1)/(4(k-1+h)), e^-x <= (1+x/H)^(-H).
        numerator=4*(k-1+h)*H
        denominator=numerator+h*(h+1)
        z=(PROB*numerator+denominator-1)//denominator
        for _ in range(24):
            z=(z*z+PROB-1)//PROB
        height=max(last_height,(mode*z+PROB-1)//PROB)
        bound+=(height-last_height)*maximum_window(T,last_width)
        last_width=2*h
        last_height=height
    assert last_height>=mode and last_width==0
    return F(1,2**111)+F(bound,PROB*SCALE)


def certify(folder):
    read = (folder/'run26.log').read_text(encoding='utf-16')
    meta = {int(n):(int(b),int(p),float(f)) for n,b,p,f in
            re.findall(r'n=(\d+) depth=\d+ BLK=(\d+) P=(\d+) Fmax=(\S+)',read)}
    assert set(meta) == set(range(1,27))
    assert meta[26][2] + 2*EPS < 1/200
    for name in ('certified.cu','certified.exe'):
        if (folder/name).exists():
            with (folder/name).open('rb') as f:
                print(name,'SHA256',hashlib.file_digest(f,'sha256').hexdigest(),flush=True)
    print('Level 26 measured maximum', meta[26][2], 'uniform bound < 1/200',flush=True)
    tables = {}
    def table(n):
        if n in tables:
            return tables[n]
        b,P,_ = meta[n]
        assert b <= 2**17 and P == 2*3**(n-1)
        bs = np.fromfile(folder/f'bsum_{n:02}.bin',dtype='<f8')
        print('Level',n,'blocks SHA256',hashlib.sha256(bs).hexdigest(),flush=True)
        nb = (P+b-1)//b
        assert len(bs) == nb and np.all(np.isfinite(bs)) and np.min(bs)>=0
        # Two guard factors dominate summation and the three host roundings.
        bs *= 1 + 2.0**-30
        bs += b*EPS
        bs *= (1+2.0**-45)*SCALE
        np.ceil(bs,out=bs)
        assert bs.max() < 2**60
        I = bs.astype(np.int64)
        # Check overflow BEFORE using an int64 cumulative sum.
        size = min(65536,2**61//max(1,int(I.max())))
        total = sum(int(I[i:i+size].sum()) for i in range(0,nb,size))
        assert 2*total < 2**62
        cs = np.empty(2*nb+1,dtype=np.int64)
        cs[0]=0
        np.cumsum(I,out=cs[1:nb+1])
        cs[nb+1:]=total+cs[1:nb+1]
        tables[n]=dict(b=b,P=P,nb=nb,cs=cs,tot=total,W={})
        return tables[n]
    assert F(1013,1000)**52 < 2 and F(1,52)<F('0.019667286694656')
    assert F(8,3)**80>2**112
    minimum_pi=sum(F((-1)**j, (2*j+1)*5**(2*j+1)) for j in range(8))*16-4*F(1,239)
    assert minimum_pi>F(314159,100000)
    d_hi = DSTAR-1-13
    count = 0
    worst = F(0)
    worst_interval = None
    while (d_hi+13)**17 > Bsmall**10:
        d_lo = max(1, d_hi*15//16)
        power=(d_hi+13)**17
        for n in range(8,27):
            T = table(n)
            if F(T['tot'],T['P']*SCALE)**10*power > Bsmall**10:
                continue
            g = convolution_bound(T,2*d_lo,700 if d_hi>DSTAR//16 else 300)
            if g**10*power <= Bsmall**10:
                break
        else:
            raise ArithmeticError((d_lo,d_hi))
        ratio=g**10*power/Bsmall**10
        if ratio>worst:
            worst,worst_interval=ratio,(d_lo,d_hi,n)
        print(f'd=[{d_lo},{d_hi}] N={n} convolution upper {g.numerator}/{g.denominator}',flush=True)
        d_hi=d_lo-1
        count+=1
    print('Trivial interval 0 through', d_hi, 'verified;',count,'other intervals')
    # A rounded-up certificate of how close the tightest tested slice comes.
    final_ratio=F((d_hi+13)**17,Bsmall**10)
    if final_ratio>worst:
        worst,worst_interval=final_ratio,(0,d_hi,0)
    low,high=0,10**7
    while high-low>1:
        mid=(low+high)//2
        if F(mid,10**7)**10>=worst:
            high=mid
        else:
            low=mid
    assert F(high,10**7)**10>=worst
    print('Largest certified normalized upper bound <=',F(high,10**7),'at',worst_interval)
    DF=2*B**(1/A)*(1+iv.mpf(2)**-34)
    BF=(iv.mpf(15)*DF/2)**A
    assert iv.log(DF)/iv.log(2) < iv.mpf('36.305686640')
    assert iv.log(BF)/iv.log(2) < iv.mpf('66.661381300')
    assert (DF/2**40)**A > iv.mpf(1)/200
    print("log2 DF < 36.305686640, log2 BF < 66.661381300")

if __name__ == '__main__':
    certify(Path(sys.argv[1]) if len(sys.argv)>1 else here/'tables')


