# exact gcd G_n(u,v) of the entries of Phi(P_n)(u,v) - I (and + I) in Z[u,v]: G_n != 1 <=> a whole curve of double eigenvalues
import sys,time
from flint import fmpz_mpoly_ctx, Ordering
ctx=fmpz_mpoly_ctx.get(('u','v'),Ordering.lex)
u,v=ctx.gens(); one=ctx.from_dict({(0,0):1}); zero=0*u
def R(t): return [[one-t,-t],[one,one]]
def mul(X,Y): return [[X[i][0]*Y[0][j]+X[i][1]*Y[1][j] for j in range(2)] for i in range(2)]
def fw(n):
    a,b='A','AB'
    while len(b)<n: a,b=b,b+a
    return b[:n]
N=int(sys.argv[1]); W=fw(N); M=[[one,zero],[zero,one]]; t0=time.time()
A,B=R(u),R(v)
for n in range(1,N+1):
    M=mul(A if W[n-1]=='A' else B,M)
    if n<3: continue
    for sgn in (1,-1):
        g=(M[0][1]).gcd(M[1][0])
        if g.total_degree()>0: g=g.gcd(M[0][0]-sgn)
        if g.total_degree()>0: g=g.gcd(M[1][1]-sgn)
        if g.total_degree()>0: print(n,'%+d'%sgn,'curve of degree',g.degrees(), g if g.total_degree()<4 else '',flush=True)
    if n%20==0: print('progress',n,round(time.time()-t0),flush=True)
