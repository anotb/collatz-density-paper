"""Generate and build the certified variant of the archived CUDA sweep."""
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
source = (here.parent / 'levers/exact-fourier/fourier2.cu').read_text()
old = 'sincospi(-2.0*((double)r[i]/(double)M[i]), &s, &co);'
assert source.count(old) == 1
# Reduce to a table of 256 roots and an angle smaller than pi/256.
# Generate table entries with outward-rounded precision, verifying binary64 error.
from mpmath import iv
iv.dps = 80
assert abs(iv.pi / 128 - float.fromhex('0x1.921fb54442d18p-6')) < iv.mpf(2)**-59
roots = []
for j in range(256):
    angle = -2 * iv.pi * j / 256
    pair = []
    for z in (iv.cos(angle), iv.sin(angle)):
        v = float(z.mid)
        assert abs(z - v).b < iv.mpf(2)**-52
        pair.append(v.hex())
    roots.append('{' + ','.join(pair) + '}')
helper = '__device__ const double2 roots[256] = {' + ',\n'.join(roots) + '};\n' + r'''
__device__ void phase(double r, double m, double* s, double* c){
    double z = (r / m) * 256;
    int j = __double2int_rn(z);
    double x = (z-j)*(-0x1.921fb54442d18p-6);
    double a = x*x;
    double sx = x + x*a*(-1./6 + a*(1./120 - a/5040));
    double cx = 1 + a*(-1./2 + a*(1./24 - a/720));
    double2 v = roots[j & 255];
    *s = v.y*cx + v.x*sx;
    *c = v.x*cx - v.y*sx;
}
'''
source = source.replace('template<int DEPTH>',helper+'\ntemplate<int DEPTH>',1)
source = source.replace(old,'phase((double)r[i], (double)M[i], &s, &co);')
tmp = here / 'tables'
tmp.mkdir(exist_ok=True)
(tmp / 'certified.cu').write_text(source)
vc = r'C:\Program Files (x86)\Microsoft Visual Studio\2019\BuildTools\VC\Auxiliary\Build\vcvars64.bat'
build = tmp / 'build.bat'
build.write_text('@echo off\ncall "'+vc+'" >nul\nnvcc --prec-div=true --prec-sqrt=true -O3 -std=c++17 -arch=sm_120 -allow-unsupported-compiler -o certified.exe certified.cu\n')
subprocess.run(['cmd','/d','/c',str(build)],cwd=tmp,check=True)
with subprocess.Popen([str(tmp/'certified.exe'),'17','26',str(tmp)],stdout=subprocess.PIPE,text=True) as proc:
    with (tmp/'run26.log').open('w',encoding='utf-16',buffering=1) as log:
        for line in proc.stdout:
            print(line,end='',flush=True)
            log.write(line)
    assert proc.wait() == 0




