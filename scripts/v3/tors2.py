# ratio 2: common roots of x_k - c and x_j - d, c,d in {0,1,-1}, j<k<=K  (mod two large primes)
from flint import nmod_poly
import sys
K=int(sys.argv[1])
def run(p):
    lam=nmod_poly([0,1],p); inv2=pow(2,-1,p)
    x={1:nmod_poly([2,(-inv2)%p],p),2:nmod_poly([2,p-1],p)}; x[3]=x[1]*x[2]-2
    for k in range(3,K): x[k+1]=x[k]*x[k-1]-x[k-2]
    out={}
    for k in range(2,K+1):
        for j in range(1,k):
            for c in (0,1,-1):
                for d in (0,1,-1):
                    g=(x[k]-c).gcd(x[j]-d)
                    if g.degree()>0: out[(k,c,j,d)]=(g.degree(), str(g) if g.degree()<=2 else '')
    return out
o1=run(2**61-1); o2=run(2**31-1)
for key in sorted(o1):
    if key in o2 and o1[key][0]==o2[key][0]: print(key,o1[key])
