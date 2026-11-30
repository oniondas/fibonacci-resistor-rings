# ratio 2: common roots of x_k (order 4) with x_j^2-2, x_j^2-3, x_j^2-x_j-1, x_j^2+x_j-1 (orders 8, 12, 10, 5), j<k<=K; also x_k=+-1 with those
from flint import nmod_poly
import sys
K=int(sys.argv[1])
def run(p):
    inv2=pow(2,-1,p)
    x={1:nmod_poly([2,(-inv2)%p],p),2:nmod_poly([2,p-1],p)}; x[3]=x[1]*x[2]-2
    for k in range(3,K): x[k+1]=x[k]*x[k-1]-x[k-2]
    out={}
    conds={'sq2':lambda t:t*t-2,'sq3':lambda t:t*t-3,'g+':lambda t:t*t-t-1,'g-':lambda t:t*t+t-1}
    for k in range(2,K+1):
        for j in range(1,K+1):
            if j==k: continue
            for nm,f in conds.items():
                for c in (0,1,-1):
                    g=(x[k]-c).gcd(f(x[j]))
                    if g.degree()>0: out[(k,c,j,nm)]=g.degree()
    return out
o1=run(2**61-1); o2=run(2305843009213693907)
print('K=',K,'coincidences:',{k:v for k,v in o1.items() if k in o2})
