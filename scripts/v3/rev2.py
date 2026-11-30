from flint import nmod_poly
K=23
def run(p):
    inv2=pow(2,-1,p)
    x={0:nmod_poly([2],p),1:nmod_poly([2,(-inv2)%p],p),2:nmod_poly([2,p-1],p)}; x[3]=x[1]*x[2]-2
    for k in range(3,K+1): x[k+1]=x[k]*x[k-1]-x[k-2]
    return {k:(x[k+1]-x[k-1]).gcd(x[k-1]*x[k-2]-1).degree() for k in range(3,K+1)}
a=run(2**61-1); b=run(2305843009213693907)
print({k:(a[k],b[k]) for k in a if a[k]>0 and b[k]>0} or 'ratio 2: no common root of x_{k+1}-x_{k-1} and x_{k-1}x_{k-2}-1 for 3<=k<=%d'%K)
