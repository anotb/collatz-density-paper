"""Elementary seed by integers. Propagation budget and clock by outward-rounded intervals.
Run base_certificate.py separately to verify the Fourier input from the binary tables.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, factorial
import sys
from mpmath import iv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'levers/map'))
from chain import certify, L3, LN2, F8, FAC
from seeds import admissible

# Witness against the globally shortened triangle horizon: J=14, h=1.
assert F(1,3**28) < F(37037,10**6)
Dstar=267725467120047
assert F(83,400)*Dstar>13 and (1-F(1,2)-F(1,2048))*Dstar>13
assert F(2**40,2**40-8)<1+F(1,2**34)
u=F(1,2**53)
t=F(13,1000)
assert t**8/factorial(8)<u and t**9/factorial(9)<u
assert ((1+u)**24-1)/(1-t)<26*u
assert 2*(27*u+2*u+54*u*u)+6*u<65*u
assert 2*(65+8)**2<128**2 and 168*u<F(1,2**44)
for depth in range(1,10):
    W=64+48*depth
    assert (W**depth)<<100 < 2**W
assert 26*(F(1,2**43)+F(1,2**100))+10*u < F(1,2**34)
# Bernoulli inequality: (1-u)^b >= 1-b*u.
assert 1/(1-2**17*u) < 1+F(1,2**30)
assert (1+F(1,2**45))*(1-u)**3>1

S0=753595998914975242344841871360
r0=isqrt(8*S0-1)+1
q=S0//2+r0+45*S0//1000
assert q==410709819408663962432901207164
valid=[(a,admissible(q,a)) for a in range(15,94) if admissible(q,a)]
assert valid[0][0]==93
a=93
s=2**a
# 3^5 < 2^8. Bound the height in bits using only rational arithmetic.
assert 3**5 < 2**8 and a+2+F(8,5)*s < 2*s-2
assert 16544<s<=2**320 and s<=q+s-1
c=2**121
assert (c+3).bit_length() < 2*s-2 and 186 < 2**8 and 8 < 2*s-2
print('S0',S0,'r0',r0,'q',q)
print('Admissible seed exponents and step ranges through 93:',valid,'K',a+1)

i=64
v=2**(a-1-i)
T=s+2+i*(s+1)+2**(a-i)-2**a-2**(a-1)
coverage=T-(q+s-1)
product=(v-2)*(s-2)-(q+2)
assert coverage>=0 and product>=0
print('Witness: i = 64, saving',v,'coverage slack',coverage,'product-exponent slack',product)
A=iv.mpf(17)/10
al=A-iv.mpf(1)/4
BF=iv.mpf(2)**iv.mpf('66.661381300')
cb,db=iv.mpf('8.5794562'),iv.mpf('6.24902664')
w=iv.mpf(15000000)/164241
class Profile:
    ae='1.45'
    def __call__(self,x):
        x=iv.mpf(x)
        return 18*BF*x**(-al)*(cb*iv.log(x)+db)+w/x**2
    def env(self,x):
        x=iv.mpf(x)
        return 157*BF*x**(-al)*iv.log(x)
gate=2**80
p=Profile()
assert 18*(cb+db/iv.log(gate))+w/(BF*gate**(2-al)*iv.log(gate)) < 157
b=certify(S0,45,1000,15,100,111,100,45,8,p,rb_max=iv.mpf(2)**-38)
assert b['term_pack'] < 0 and b['q']==q
mean=6561*(F8-2*iv.exp(-16))
assert mean>iv.mpf('0.8763439857073')
assert b['tail'] < iv.mpf('1e-60')
loss=max(b['tot'].b,b['best'].b)+b['tail']+iv.mpf(2)**-97
assert iv.mpf('0.8763439857073')-loss > iv.mpf('0.0166')
print('Finite propagation loss, analytic tail, lower slack:', b['tot'], b['tail'], '0.0166')

# Uniform all-J envelopes (Section 5.2) evaluated at the first endpoint B_2.
B1=15*S0//100
B2=(111*B1+99)//100
B=iv.mpf(B2)
gq=iv.mpf(111)/100
mu=1-L3/2
kappa=45+2*iv.log(B/B1)
j=2+iv.log(B/B1)/iv.log(gq)
geo=1/(1-1/iv.sqrt(gq))
g=r0+geo*iv.sqrt(kappa*B/2)+3*j
m=iv.log(2*g+1)/LN2+101
ell=mu*B+4*L3*g+4
N=2*ell/mu
mz=mu+m+L3*iv.sqrt(m*LN2*N/2)
logst=mu*B/iv.mpf('0.1448')-L3*g
prev=(B-1)/gq
out=(g/prev,mz/(mu*B),(g+mz/L3)/logst,
     ((1-mu)*B+(4*L3*g+4)*(1/mu-1)+mz/mu+L3)/prev,
     (logst-1-(L3-1)*N)/B)
for i,v in enumerate(out):
    print('All-generation endpoint',i+1,iv.nstr(v,12))
assert out[0]<iv.mpf(2)**-38 and out[1]<1 and out[2]<iv.mpf(2)**-38
assert out[3]<1 and out[4]>0
assert iv.mpf('0.13092')/iv.mpf('.15')-iv.mpf('.5')-iv.mpf(2)**-38-27/iv.mpf(B1)>iv.mpf('.37')
assert B2<=F(1448,10000)*(S0+B1)
assert F(111,100)*F(1448,11448)+F(1,S0)<F(1448,10000)
assert 1/L3-iv.mpf('1.11')/2+iv.mpf(2)/B1 < iv.mpf('.076')
assert F(1)+F(76,370)<F(121,100)
assert -mu+iv.mpf('.1448')*(L3-1)+L3*iv.mpf(2)**-38 < -iv.mpf('.12')
assert (S0//2+r0)*L3-S0+B1*(L3-1) < -iv.mpf('.11')*S0
assert F(11,100)*S0>2**90
assert S0+B1+1<c
assert 2**80 < min(45*S0//1000,F(37,100)*B1)
Cs=(1+iv.mpf(2)**-37)/iv.log(iv.mpf(4)/3)
Cc=(1+iv.log(6)*Cs)/LN2
assert (iv.mpf('3.4881')-Cs)*c*LN2>s+1 and (iv.mpf('10.46')-Cc)*c*LN2>3*s+1
cnt=(iv.mpf('0.016')-iv.mpf(2)**-36)*(1-iv.mpf(2)/1024)/(4*2**177)
assert cnt>iv.mpf(2)**-186
print('Clock coefficients',iv.nstr(Cs,14),iv.nstr(Cc,14),'count factor > 2^-186')
print('All chain and seed checks passed.')


from rational_budget import check, check_compiled_root_source
check_compiled_root_source(here/'tables/certified.cu')
check(S0,r0)




