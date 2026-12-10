// Unit-orbit Fourier recursion for the Syracuse offset law mu_n on Z/3^n (see fourier.cu for the recursion).
// Levels 1..BASE are computed and stored (double2). Each level n > BASE is computed by DEPTH = n-BASE coupled
// backward IIR filters run in lockstep on the same index u (no storage of levels > BASE):
//   at index u: h_k(u) = e(-[2^{-u}]_k/3^k) g_{k-1}(u),  g_k(u-1) = (h_k(u) + g_k(u))/2,  k = BASE+1..n.
// All filters start at g=0 at u_top = t0+len+WARM; the start error after s steps is <= s^DEPTH 2^-s.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cuda_runtime.h>
#define CK(x) do{cudaError_t e=(x); if(e!=cudaSuccess){fprintf(stderr,"CUDA %s at %d\n",cudaGetErrorString(e),__LINE__); exit(1);} }while(0)
typedef unsigned long long u64;



__device__ u64 mulmod(u64 a, u64 b, u64 m){ /* m < 2^62: Russian peasant */ a%=m; b%=m; u64 r=0; while(b){ if(b&1){ r+=a; if(r>=m) r-=m; } a+=a; if(a>=m) a-=m; b>>=1; } return r; }
__device__ u64 modpow(u64 b, u64 e, u64 m){ u64 r=1%m; b%=m; while(e){ if(e&1) r=mulmod(r,b,m); b=mulmod(b,b,m); e>>=1;} return r; }

__device__ const double2 roots[256] = {{0x1.0000000000000p+0,0x0.0p+0},
{0x1.ffd886084cd0cp-1,-0x1.92155f7a3667dp-6},
{0x1.ff621e3796d7dp-1,-0x1.91f65f10dd813p-5},
{0x1.fe9cdad01883ap-1,-0x1.2d52092ce19f5p-4},
{0x1.fd88da3d12525p-1,-0x1.917a6bc29b42bp-4},
{0x1.fc26470e19fd3p-1,-0x1.f564e56a9730ep-4},
{0x1.fa7557f08a516p-1,-0x1.2c8106e8e613ap-3},
{0x1.f8764fa714ba9p-1,-0x1.5e214448b3fc6p-3},
{0x1.f6297cff75cb0p-1,-0x1.8f8b83c69a60ap-3},
{0x1.f38f3ac64e588p-1,-0x1.c0b826a7e4f62p-3},
{0x1.f0a7efb9230d7p-1,-0x1.f19f97b215f1ap-3},
{0x1.ed740e7684963p-1,-0x1.111d262b1f677p-2},
{0x1.e9f4156c62ddap-1,-0x1.294062ed59f05p-2},
{0x1.e6288ec48e111p-1,-0x1.4135c94176601p-2},
{0x1.e212104f686e4p-1,-0x1.58f9a75ab1fdcp-2},
{0x1.ddb13b6ccc23cp-1,-0x1.7088530fa459ep-2},
{0x1.d906bcf328d46p-1,-0x1.87de2a6aea962p-2},
{0x1.d4134d14dc939p-1,-0x1.9ef7943a8ed8ap-2},
{0x1.ced7af43cc772p-1,-0x1.b5d1009e15cc0p-2},
{0x1.c954b213411f4p-1,-0x1.cc66e9931c45ep-2},
{0x1.c38b2f180bdb0p-1,-0x1.e2b5d3806f63bp-2},
{0x1.bd7c0ac6f9529p-1,-0x1.f8ba4dbf89ab9p-2},
{0x1.b728345196e3dp-1,-0x1.073879922ffedp-1},
{0x1.b090a581501ffp-1,-0x1.11eb3541b4b22p-1},
{0x1.a9b66290ea1a3p-1,-0x1.1c73b39ae68c8p-1},
{0x1.a29a7a0462781p-1,-0x1.26d054cdd12dep-1},
{0x1.9b3e047f38740p-1,-0x1.30ff7fce17034p-1},
{0x1.93a22499263fbp-1,-0x1.3affa292050b9p-1},
{0x1.8bc806b151740p-1,-0x1.44cf325091dd6p-1},
{0x1.83b0e0bff976dp-1,-0x1.4e6cabbe3e5e9p-1},
{0x1.7b5df226aafaep-1,-0x1.57d69348cec9fp-1},
{0x1.72d0837efff96p-1,-0x1.610b7551d2cdep-1},
{0x1.6a09e667f3bccp-1,-0x1.6a09e667f3bccp-1},
{0x1.610b7551d2cdep-1,-0x1.72d0837efff96p-1},
{0x1.57d69348cec9fp-1,-0x1.7b5df226aafaep-1},
{0x1.4e6cabbe3e5e9p-1,-0x1.83b0e0bff976dp-1},
{0x1.44cf325091dd6p-1,-0x1.8bc806b151740p-1},
{0x1.3affa292050b9p-1,-0x1.93a22499263fbp-1},
{0x1.30ff7fce17034p-1,-0x1.9b3e047f38740p-1},
{0x1.26d054cdd12dep-1,-0x1.a29a7a0462781p-1},
{0x1.1c73b39ae68c8p-1,-0x1.a9b66290ea1a3p-1},
{0x1.11eb3541b4b22p-1,-0x1.b090a581501ffp-1},
{0x1.073879922ffedp-1,-0x1.b728345196e3dp-1},
{0x1.f8ba4dbf89ab9p-2,-0x1.bd7c0ac6f9529p-1},
{0x1.e2b5d3806f63bp-2,-0x1.c38b2f180bdb0p-1},
{0x1.cc66e9931c45ep-2,-0x1.c954b213411f4p-1},
{0x1.b5d1009e15cc0p-2,-0x1.ced7af43cc772p-1},
{0x1.9ef7943a8ed8ap-2,-0x1.d4134d14dc939p-1},
{0x1.87de2a6aea962p-2,-0x1.d906bcf328d46p-1},
{0x1.7088530fa459ep-2,-0x1.ddb13b6ccc23cp-1},
{0x1.58f9a75ab1fdcp-2,-0x1.e212104f686e4p-1},
{0x1.4135c94176601p-2,-0x1.e6288ec48e111p-1},
{0x1.294062ed59f05p-2,-0x1.e9f4156c62ddap-1},
{0x1.111d262b1f677p-2,-0x1.ed740e7684963p-1},
{0x1.f19f97b215f1ap-3,-0x1.f0a7efb9230d7p-1},
{0x1.c0b826a7e4f62p-3,-0x1.f38f3ac64e588p-1},
{0x1.8f8b83c69a60ap-3,-0x1.f6297cff75cb0p-1},
{0x1.5e214448b3fc6p-3,-0x1.f8764fa714ba9p-1},
{0x1.2c8106e8e613ap-3,-0x1.fa7557f08a516p-1},
{0x1.f564e56a9730ep-4,-0x1.fc26470e19fd3p-1},
{0x1.917a6bc29b42bp-4,-0x1.fd88da3d12525p-1},
{0x1.2d52092ce19f5p-4,-0x1.fe9cdad01883ap-1},
{0x1.91f65f10dd813p-5,-0x1.ff621e3796d7dp-1},
{0x1.92155f7a3667dp-6,-0x1.ffd886084cd0cp-1},
{-0x1.f78671cbfb221p-271,-0x1.0000000000000p+0},
{-0x1.92155f7a3667dp-6,-0x1.ffd886084cd0cp-1},
{-0x1.91f65f10dd813p-5,-0x1.ff621e3796d7dp-1},
{-0x1.2d52092ce19f5p-4,-0x1.fe9cdad01883ap-1},
{-0x1.917a6bc29b42bp-4,-0x1.fd88da3d12525p-1},
{-0x1.f564e56a9730ep-4,-0x1.fc26470e19fd3p-1},
{-0x1.2c8106e8e613ap-3,-0x1.fa7557f08a516p-1},
{-0x1.5e214448b3fc6p-3,-0x1.f8764fa714ba9p-1},
{-0x1.8f8b83c69a60ap-3,-0x1.f6297cff75cb0p-1},
{-0x1.c0b826a7e4f62p-3,-0x1.f38f3ac64e588p-1},
{-0x1.f19f97b215f1ap-3,-0x1.f0a7efb9230d7p-1},
{-0x1.111d262b1f677p-2,-0x1.ed740e7684963p-1},
{-0x1.294062ed59f05p-2,-0x1.e9f4156c62ddap-1},
{-0x1.4135c94176601p-2,-0x1.e6288ec48e111p-1},
{-0x1.58f9a75ab1fdcp-2,-0x1.e212104f686e4p-1},
{-0x1.7088530fa459ep-2,-0x1.ddb13b6ccc23cp-1},
{-0x1.87de2a6aea962p-2,-0x1.d906bcf328d46p-1},
{-0x1.9ef7943a8ed8ap-2,-0x1.d4134d14dc939p-1},
{-0x1.b5d1009e15cc0p-2,-0x1.ced7af43cc772p-1},
{-0x1.cc66e9931c45ep-2,-0x1.c954b213411f4p-1},
{-0x1.e2b5d3806f63bp-2,-0x1.c38b2f180bdb0p-1},
{-0x1.f8ba4dbf89ab9p-2,-0x1.bd7c0ac6f9529p-1},
{-0x1.073879922ffedp-1,-0x1.b728345196e3dp-1},
{-0x1.11eb3541b4b22p-1,-0x1.b090a581501ffp-1},
{-0x1.1c73b39ae68c8p-1,-0x1.a9b66290ea1a3p-1},
{-0x1.26d054cdd12dep-1,-0x1.a29a7a0462781p-1},
{-0x1.30ff7fce17034p-1,-0x1.9b3e047f38740p-1},
{-0x1.3affa292050b9p-1,-0x1.93a22499263fbp-1},
{-0x1.44cf325091dd6p-1,-0x1.8bc806b151740p-1},
{-0x1.4e6cabbe3e5e9p-1,-0x1.83b0e0bff976dp-1},
{-0x1.57d69348cec9fp-1,-0x1.7b5df226aafaep-1},
{-0x1.610b7551d2cdep-1,-0x1.72d0837efff96p-1},
{-0x1.6a09e667f3bccp-1,-0x1.6a09e667f3bccp-1},
{-0x1.72d0837efff96p-1,-0x1.610b7551d2cdep-1},
{-0x1.7b5df226aafaep-1,-0x1.57d69348cec9fp-1},
{-0x1.83b0e0bff976dp-1,-0x1.4e6cabbe3e5e9p-1},
{-0x1.8bc806b151740p-1,-0x1.44cf325091dd6p-1},
{-0x1.93a22499263fbp-1,-0x1.3affa292050b9p-1},
{-0x1.9b3e047f38740p-1,-0x1.30ff7fce17034p-1},
{-0x1.a29a7a0462781p-1,-0x1.26d054cdd12dep-1},
{-0x1.a9b66290ea1a3p-1,-0x1.1c73b39ae68c8p-1},
{-0x1.b090a581501ffp-1,-0x1.11eb3541b4b22p-1},
{-0x1.b728345196e3dp-1,-0x1.073879922ffedp-1},
{-0x1.bd7c0ac6f9529p-1,-0x1.f8ba4dbf89ab9p-2},
{-0x1.c38b2f180bdb0p-1,-0x1.e2b5d3806f63bp-2},
{-0x1.c954b213411f4p-1,-0x1.cc66e9931c45ep-2},
{-0x1.ced7af43cc772p-1,-0x1.b5d1009e15cc0p-2},
{-0x1.d4134d14dc939p-1,-0x1.9ef7943a8ed8ap-2},
{-0x1.d906bcf328d46p-1,-0x1.87de2a6aea962p-2},
{-0x1.ddb13b6ccc23cp-1,-0x1.7088530fa459ep-2},
{-0x1.e212104f686e4p-1,-0x1.58f9a75ab1fdcp-2},
{-0x1.e6288ec48e111p-1,-0x1.4135c94176601p-2},
{-0x1.e9f4156c62ddap-1,-0x1.294062ed59f05p-2},
{-0x1.ed740e7684963p-1,-0x1.111d262b1f677p-2},
{-0x1.f0a7efb9230d7p-1,-0x1.f19f97b215f1ap-3},
{-0x1.f38f3ac64e588p-1,-0x1.c0b826a7e4f62p-3},
{-0x1.f6297cff75cb0p-1,-0x1.8f8b83c69a60ap-3},
{-0x1.f8764fa714ba9p-1,-0x1.5e214448b3fc6p-3},
{-0x1.fa7557f08a516p-1,-0x1.2c8106e8e613ap-3},
{-0x1.fc26470e19fd3p-1,-0x1.f564e56a9730ep-4},
{-0x1.fd88da3d12525p-1,-0x1.917a6bc29b42bp-4},
{-0x1.fe9cdad01883ap-1,-0x1.2d52092ce19f5p-4},
{-0x1.ff621e3796d7dp-1,-0x1.91f65f10dd813p-5},
{-0x1.ffd886084cd0cp-1,-0x1.92155f7a3667dp-6},
{-0x1.0000000000000p+0,0x1.f78671cbfb221p-270},
{-0x1.ffd886084cd0cp-1,0x1.92155f7a3667dp-6},
{-0x1.ff621e3796d7dp-1,0x1.91f65f10dd813p-5},
{-0x1.fe9cdad01883ap-1,0x1.2d52092ce19f5p-4},
{-0x1.fd88da3d12525p-1,0x1.917a6bc29b42bp-4},
{-0x1.fc26470e19fd3p-1,0x1.f564e56a9730ep-4},
{-0x1.fa7557f08a516p-1,0x1.2c8106e8e613ap-3},
{-0x1.f8764fa714ba9p-1,0x1.5e214448b3fc6p-3},
{-0x1.f6297cff75cb0p-1,0x1.8f8b83c69a60ap-3},
{-0x1.f38f3ac64e588p-1,0x1.c0b826a7e4f62p-3},
{-0x1.f0a7efb9230d7p-1,0x1.f19f97b215f1ap-3},
{-0x1.ed740e7684963p-1,0x1.111d262b1f677p-2},
{-0x1.e9f4156c62ddap-1,0x1.294062ed59f05p-2},
{-0x1.e6288ec48e111p-1,0x1.4135c94176601p-2},
{-0x1.e212104f686e4p-1,0x1.58f9a75ab1fdcp-2},
{-0x1.ddb13b6ccc23cp-1,0x1.7088530fa459ep-2},
{-0x1.d906bcf328d46p-1,0x1.87de2a6aea962p-2},
{-0x1.d4134d14dc939p-1,0x1.9ef7943a8ed8ap-2},
{-0x1.ced7af43cc772p-1,0x1.b5d1009e15cc0p-2},
{-0x1.c954b213411f4p-1,0x1.cc66e9931c45ep-2},
{-0x1.c38b2f180bdb0p-1,0x1.e2b5d3806f63bp-2},
{-0x1.bd7c0ac6f9529p-1,0x1.f8ba4dbf89ab9p-2},
{-0x1.b728345196e3dp-1,0x1.073879922ffedp-1},
{-0x1.b090a581501ffp-1,0x1.11eb3541b4b22p-1},
{-0x1.a9b66290ea1a3p-1,0x1.1c73b39ae68c8p-1},
{-0x1.a29a7a0462781p-1,0x1.26d054cdd12dep-1},
{-0x1.9b3e047f38740p-1,0x1.30ff7fce17034p-1},
{-0x1.93a22499263fbp-1,0x1.3affa292050b9p-1},
{-0x1.8bc806b151740p-1,0x1.44cf325091dd6p-1},
{-0x1.83b0e0bff976dp-1,0x1.4e6cabbe3e5e9p-1},
{-0x1.7b5df226aafaep-1,0x1.57d69348cec9fp-1},
{-0x1.72d0837efff96p-1,0x1.610b7551d2cdep-1},
{-0x1.6a09e667f3bccp-1,0x1.6a09e667f3bccp-1},
{-0x1.610b7551d2cdep-1,0x1.72d0837efff96p-1},
{-0x1.57d69348cec9fp-1,0x1.7b5df226aafaep-1},
{-0x1.4e6cabbe3e5e9p-1,0x1.83b0e0bff976dp-1},
{-0x1.44cf325091dd6p-1,0x1.8bc806b151740p-1},
{-0x1.3affa292050b9p-1,0x1.93a22499263fbp-1},
{-0x1.30ff7fce17034p-1,0x1.9b3e047f38740p-1},
{-0x1.26d054cdd12dep-1,0x1.a29a7a0462781p-1},
{-0x1.1c73b39ae68c8p-1,0x1.a9b66290ea1a3p-1},
{-0x1.11eb3541b4b22p-1,0x1.b090a581501ffp-1},
{-0x1.073879922ffedp-1,0x1.b728345196e3dp-1},
{-0x1.f8ba4dbf89ab9p-2,0x1.bd7c0ac6f9529p-1},
{-0x1.e2b5d3806f63bp-2,0x1.c38b2f180bdb0p-1},
{-0x1.cc66e9931c45ep-2,0x1.c954b213411f4p-1},
{-0x1.b5d1009e15cc0p-2,0x1.ced7af43cc772p-1},
{-0x1.9ef7943a8ed8ap-2,0x1.d4134d14dc939p-1},
{-0x1.87de2a6aea962p-2,0x1.d906bcf328d46p-1},
{-0x1.7088530fa459ep-2,0x1.ddb13b6ccc23cp-1},
{-0x1.58f9a75ab1fdcp-2,0x1.e212104f686e4p-1},
{-0x1.4135c94176601p-2,0x1.e6288ec48e111p-1},
{-0x1.294062ed59f05p-2,0x1.e9f4156c62ddap-1},
{-0x1.111d262b1f677p-2,0x1.ed740e7684963p-1},
{-0x1.f19f97b215f1ap-3,0x1.f0a7efb9230d7p-1},
{-0x1.c0b826a7e4f62p-3,0x1.f38f3ac64e588p-1},
{-0x1.8f8b83c69a60ap-3,0x1.f6297cff75cb0p-1},
{-0x1.5e214448b3fc6p-3,0x1.f8764fa714ba9p-1},
{-0x1.2c8106e8e613ap-3,0x1.fa7557f08a516p-1},
{-0x1.f564e56a9730ep-4,0x1.fc26470e19fd3p-1},
{-0x1.917a6bc29b42bp-4,0x1.fd88da3d12525p-1},
{-0x1.2d52092ce19f5p-4,0x1.fe9cdad01883ap-1},
{-0x1.91f65f10dd813p-5,0x1.ff621e3796d7dp-1},
{-0x1.92155f7a3667dp-6,0x1.ffd886084cd0cp-1},
{0x1.e6935563f1663p-271,0x1.0000000000000p+0},
{0x1.92155f7a3667dp-6,0x1.ffd886084cd0cp-1},
{0x1.91f65f10dd813p-5,0x1.ff621e3796d7dp-1},
{0x1.2d52092ce19f5p-4,0x1.fe9cdad01883ap-1},
{0x1.917a6bc29b42bp-4,0x1.fd88da3d12525p-1},
{0x1.f564e56a9730ep-4,0x1.fc26470e19fd3p-1},
{0x1.2c8106e8e613ap-3,0x1.fa7557f08a516p-1},
{0x1.5e214448b3fc6p-3,0x1.f8764fa714ba9p-1},
{0x1.8f8b83c69a60ap-3,0x1.f6297cff75cb0p-1},
{0x1.c0b826a7e4f62p-3,0x1.f38f3ac64e588p-1},
{0x1.f19f97b215f1ap-3,0x1.f0a7efb9230d7p-1},
{0x1.111d262b1f677p-2,0x1.ed740e7684963p-1},
{0x1.294062ed59f05p-2,0x1.e9f4156c62ddap-1},
{0x1.4135c94176601p-2,0x1.e6288ec48e111p-1},
{0x1.58f9a75ab1fdcp-2,0x1.e212104f686e4p-1},
{0x1.7088530fa459ep-2,0x1.ddb13b6ccc23cp-1},
{0x1.87de2a6aea962p-2,0x1.d906bcf328d46p-1},
{0x1.9ef7943a8ed8ap-2,0x1.d4134d14dc939p-1},
{0x1.b5d1009e15cc0p-2,0x1.ced7af43cc772p-1},
{0x1.cc66e9931c45ep-2,0x1.c954b213411f4p-1},
{0x1.e2b5d3806f63bp-2,0x1.c38b2f180bdb0p-1},
{0x1.f8ba4dbf89ab9p-2,0x1.bd7c0ac6f9529p-1},
{0x1.073879922ffedp-1,0x1.b728345196e3dp-1},
{0x1.11eb3541b4b22p-1,0x1.b090a581501ffp-1},
{0x1.1c73b39ae68c8p-1,0x1.a9b66290ea1a3p-1},
{0x1.26d054cdd12dep-1,0x1.a29a7a0462781p-1},
{0x1.30ff7fce17034p-1,0x1.9b3e047f38740p-1},
{0x1.3affa292050b9p-1,0x1.93a22499263fbp-1},
{0x1.44cf325091dd6p-1,0x1.8bc806b151740p-1},
{0x1.4e6cabbe3e5e9p-1,0x1.83b0e0bff976dp-1},
{0x1.57d69348cec9fp-1,0x1.7b5df226aafaep-1},
{0x1.610b7551d2cdep-1,0x1.72d0837efff96p-1},
{0x1.6a09e667f3bccp-1,0x1.6a09e667f3bccp-1},
{0x1.72d0837efff96p-1,0x1.610b7551d2cdep-1},
{0x1.7b5df226aafaep-1,0x1.57d69348cec9fp-1},
{0x1.83b0e0bff976dp-1,0x1.4e6cabbe3e5e9p-1},
{0x1.8bc806b151740p-1,0x1.44cf325091dd6p-1},
{0x1.93a22499263fbp-1,0x1.3affa292050b9p-1},
{0x1.9b3e047f38740p-1,0x1.30ff7fce17034p-1},
{0x1.a29a7a0462781p-1,0x1.26d054cdd12dep-1},
{0x1.a9b66290ea1a3p-1,0x1.1c73b39ae68c8p-1},
{0x1.b090a581501ffp-1,0x1.11eb3541b4b22p-1},
{0x1.b728345196e3dp-1,0x1.073879922ffedp-1},
{0x1.bd7c0ac6f9529p-1,0x1.f8ba4dbf89ab9p-2},
{0x1.c38b2f180bdb0p-1,0x1.e2b5d3806f63bp-2},
{0x1.c954b213411f4p-1,0x1.cc66e9931c45ep-2},
{0x1.ced7af43cc772p-1,0x1.b5d1009e15cc0p-2},
{0x1.d4134d14dc939p-1,0x1.9ef7943a8ed8ap-2},
{0x1.d906bcf328d46p-1,0x1.87de2a6aea962p-2},
{0x1.ddb13b6ccc23cp-1,0x1.7088530fa459ep-2},
{0x1.e212104f686e4p-1,0x1.58f9a75ab1fdcp-2},
{0x1.e6288ec48e111p-1,0x1.4135c94176601p-2},
{0x1.e9f4156c62ddap-1,0x1.294062ed59f05p-2},
{0x1.ed740e7684963p-1,0x1.111d262b1f677p-2},
{0x1.f0a7efb9230d7p-1,0x1.f19f97b215f1ap-3},
{0x1.f38f3ac64e588p-1,0x1.c0b826a7e4f62p-3},
{0x1.f6297cff75cb0p-1,0x1.8f8b83c69a60ap-3},
{0x1.f8764fa714ba9p-1,0x1.5e214448b3fc6p-3},
{0x1.fa7557f08a516p-1,0x1.2c8106e8e613ap-3},
{0x1.fc26470e19fd3p-1,0x1.f564e56a9730ep-4},
{0x1.fd88da3d12525p-1,0x1.917a6bc29b42bp-4},
{0x1.fe9cdad01883ap-1,0x1.2d52092ce19f5p-4},
{0x1.ff621e3796d7dp-1,0x1.91f65f10dd813p-5},
{0x1.ffd886084cd0cp-1,0x1.92155f7a3667dp-6}};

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

template<int DEPTH>
__global__ void sweep(const double2* __restrict__ gin, double2* __restrict__ gout, u64 Pb,
                      u64 Pn, u64 M0, int WARM, u64 L, u64 BLK, double* bsum, double* tmax, u64* targ, double* tsum, double* tsq, u64 nchunks)
{
  // M0 = 3^(BASE+1); level BASE+i has modulus M0*3^(i-1), period 2*M0*3^(i-1)/3
  u64 c = (u64)blockIdx.x*blockDim.x + threadIdx.x; if(c>=nchunks) return;
  u64 t0 = c*(u64)L; u64 len = (t0+L<=Pn)? L : Pn-t0;
  u64 M[DEPTH], r[DEPTH]; double gr[DEPTH], gi[DEPTH];
  u64 utop = t0+len+WARM;
  { u64 m=M0; for(int i=0;i<DEPTH;i++){ M[i]=m; u64 P=2*m/3; r[i]=modpow((m+1)/2, utop % P, m); gr[i]=0; gi[i]=0; m*=3; } }
  double lmax=0, lsum=0, lsq=0, bs=0; u64 larg=0;
  for(u64 u=utop; u>t0; --u){
    u64 idx = (u % Pn) % Pb;
    double ar = gin[idx].x, ai = gin[idx].y;   // g_BASE(u)
    #pragma unroll
    for(int i=0;i<DEPTH;i++){
      double s, co; phase((double)r[i], (double)M[i], &s, &co);
      double hr = co*ar - s*ai, hi = co*ai + s*ar;   // h_{BASE+1+i}(u)
      ar = gr[i]; ai = gi[i];                         // g_{BASE+1+i}(u) feeds next level
      gr[i] = 0.5*(hr+gr[i]); gi[i] = 0.5*(hi+gi[i]); // -> g(u-1)
      r[i] = 2*r[i]; if(r[i]>=M[i]) r[i]-=M[i];
    }
    u64 t=u-1;
    if(t < t0+len){
      double x=gr[DEPTH-1], y=gi[DEPTH-1]; double ab = sqrt(x*x+y*y);
      if(ab>lmax){lmax=ab; larg=t;}
      lsum+=ab; lsq+=x*x+y*y; bs+=ab;
      if(gout){ gout[t].x=x; gout[t].y=y; }
      if(t % BLK == 0){ bsum[t/BLK]=bs; bs=0; }
    }
  }
  tmax[c]=lmax; targ[c]=larg; tsum[c]=lsum; tsq[c]=lsq;
}

template<int D> void launch(const double2* gin,double2* gout,u64 Pb,u64 Pn,u64 M0,int W,u64 L,u64 BLK,double* b,double* tm,u64* ta,double* ts,double* tq,u64 nc){
  int TB=128; u64 GB=(nc+TB-1)/TB; sweep<D><<<GB,TB>>>(gin,gout,Pb,Pn,M0,W,L,BLK,b,tm,ta,ts,tq,nc); }

int main(int argc, char** argv){
  int BASE = atoi(argv[1]); int NMAX = atoi(argv[2]); const char* outdir = argv[3];
  u64 Pp=1; double2* gprev; CK(cudaMalloc(&gprev,16)); double2 one={1.0,0.0}; CK(cudaMemcpy(gprev,&one,16,cudaMemcpyHostToDevice));
  for(int n=1;n<=NMAX;n++){
    int depth = (n<=BASE)? 1 : n-BASE;
    u64 Mn=1; for(int i=0;i<n;i++) Mn*=3; u64 Pn=2*Mn/3;
    u64 M0 = Mn; for(int i=1;i<depth;i++) M0/=3;   // modulus of the first filter level
    u64 L = (n<=21)? 8192 : (n<=23? 65536 : (1ULL<<20)), BLK = (n<=21)? 1024 : (n<=23? 16384 : (1ULL<<17));
    u64 nchunks=(Pn+L-1)/L, nblk=(Pn+BLK-1)/BLK;
    double2* gout=nullptr; if(n<BASE) CK(cudaMalloc(&gout,Pn*16)); else if(n==BASE) CK(cudaMalloc(&gout,Pn*16));
    double *bsum,*tmax,*tsum,*tsq; u64* targ;
    CK(cudaMalloc(&bsum,nblk*8)); CK(cudaMalloc(&tmax,nchunks*8)); CK(cudaMalloc(&tsum,nchunks*8)); CK(cudaMalloc(&tsq,nchunks*8)); CK(cudaMalloc(&targ,nchunks*8));
    int W = 64 + 48*depth;
    const double2* gin = gprev; u64 Pb = Pp;
    switch(depth){
      case 1: launch<1>(gin,gout,Pb,Pn,M0,W,L,BLK,bsum,tmax,targ,tsum,tsq,nchunks); break;
      case 2: launch<2>(gin,gout,Pb,Pn,M0,W,L,BLK,bsum,tmax,targ,tsum,tsq,nchunks); break;
      case 3: launch<3>(gin,gout,Pb,Pn,M0,W,L,BLK,bsum,tmax,targ,tsum,tsq,nchunks); break;
      case 4: launch<4>(gin,gout,Pb,Pn,M0,W,L,BLK,bsum,tmax,targ,tsum,tsq,nchunks); break;
      case 5: launch<5>(gin,gout,Pb,Pn,M0,W,L,BLK,bsum,tmax,targ,tsum,tsq,nchunks); break;
      case 6: launch<6>(gin,gout,Pb,Pn,M0,W,L,BLK,bsum,tmax,targ,tsum,tsq,nchunks); break;
      case 7: launch<7>(gin,gout,Pb,Pn,M0,W,L,BLK,bsum,tmax,targ,tsum,tsq,nchunks); break;
      case 8: launch<8>(gin,gout,Pb,Pn,M0,W,L,BLK,bsum,tmax,targ,tsum,tsq,nchunks); break;
      case 9: launch<9>(gin,gout,Pb,Pn,M0,W,L,BLK,bsum,tmax,targ,tsum,tsq,nchunks); break;
      case 10: launch<10>(gin,gout,Pb,Pn,M0,W,L,BLK,bsum,tmax,targ,tsum,tsq,nchunks); break;
      default: fprintf(stderr,"depth\n"); return 1;
    }
    CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
    std::vector<double> hmax(nchunks),hsum(nchunks),hsq(nchunks),hb(nblk); std::vector<u64> harg(nchunks);
    CK(cudaMemcpy(hmax.data(),tmax,nchunks*8,cudaMemcpyDeviceToHost)); CK(cudaMemcpy(hsum.data(),tsum,nchunks*8,cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(hsq.data(),tsq,nchunks*8,cudaMemcpyDeviceToHost)); CK(cudaMemcpy(harg.data(),targ,nchunks*8,cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(hb.data(),bsum,nblk*8,cudaMemcpyDeviceToHost));
    double F=0,S=0,Q=0; u64 arg=0; for(u64 i=0;i<nchunks;i++){ if(hmax[i]>F){F=hmax[i];arg=harg[i];} S+=hsum[i]; Q+=hsq[i]; }
    printf("n=%d depth=%d BLK=%llu P=%llu Fmax=%.17e argt=%llu sumabs=%.17e sumsq=%.17e Fbar=%.17e\n", n, depth, BLK, Pn, F, arg, S, Q, S/(double)Pn); fflush(stdout);
    char fn[512]; sprintf(fn,"%s/bsum_%02d.bin",outdir,n); FILE* f=fopen(fn,"wb"); fwrite(hb.data(),8,nblk,f); fclose(f);
    CK(cudaFree(bsum)); CK(cudaFree(tmax)); CK(cudaFree(tsum)); CK(cudaFree(tsq)); CK(cudaFree(targ));
    if(n<=BASE){ CK(cudaFree(gprev)); gprev=gout; Pp=Pn; }
  }
  return 0;
}

