# Double-torsion points: solve x_k(u,v)=0 and x_j(u,v)=c (c may be algebraic: give polynomial in x_j), list n with Phi(P_n)=+-I there.
import sys
from flint import fmpz_mpoly_ctx, Ordering, fmpz_poly
import mpmath as mp
mp.mp.dps=110
ctx=fmpz_mpoly_ctx.get(('u','v'),Ordering.lex)
u,v=ctx.gens()
tr={0:2+0*u,1:2-v,2:2-u}; tr[3]=tr[1]*tr[2]-2
for k in range(3,12): tr[k+1]=tr[k]*tr[k-1]-tr[k-2]
def uni(p):
    d=p.to_dict(); deg=max(int(k[0]) for k in d); c=[0]*(deg+1)
    for k,val in d.items(): assert int(k[1])==0; c[int(k[0])]=int(val)
    return fmpz_poly(c)
def ev(p,u0,v0):
    return sum(int(c)*u0**int(i)*v0**int(j) for (i,j),c in p.to_dict().items())
def solve(p1,p2):
    h=uni(p1.resultant(p2,'v')); sols=[]
    for f,m in h.factor()[1]:
        cs=[int(c) for c in f.coeffs()]
        if len(cs)<2: continue
        for u0 in mp.polyroots(cs[::-1],maxsteps=2000,extraprec=3000):
            dv=int(p1.degrees()[1]); co=[mp.mpc(0)]*(dv+1)
            for (i,j),c in p1.to_dict().items(): co[int(j)]+=int(c)*u0**int(i)
            while len(co)>1 and abs(co[-1])<1e-80: co.pop()
            if len(co)<2: continue
            for v0 in mp.polyroots(co[::-1],maxsteps=2000,extraprec=3000):
                if abs(ev(p2,u0,v0))<mp.mpf(10)**-60 and abs(u0-v0)>1e-20 and abs(u0)>1e-20 and abs(v0)>1e-20: sols.append((u0,v0,f.degree()))
    return sols
def fw(n):
    a,b='A','AB'
    while len(b)<n: a,b=b,b+a
    return b[:n]
def R(t): return mp.matrix([[1-t,-t],[1,1]])
def hits(u0,v0,N):
    P=mp.eye(2); A=R(u0); B=R(v0); W=fw(N); out=[]
    for n in range(1,N+1):
        P=(A if W[n-1]=='A' else B)*P
        if n>=3 and abs(P[0,1])+abs(P[1,0])<1e-40:
            if abs(P[0,0]-1)+abs(P[1,1]-1)<1e-40: out.append(n)
            elif abs(P[0,0]+1)+abs(P[1,1]+1)<1e-40: out.append(-n)
    return out
k=int(sys.argv[1]); j=int(sys.argv[2]); cond=sys.argv[3]; N=int(sys.argv[4])
X=tr[j]
p2={'1':X-1,'-1':X+1,'0':X,'sq2':X*X-2,'sq3':X*X-3,'gold':X*X-X-1,'gold2':X*X+X-1,'2':X-2,'-2':X+2}[cond]
S=solve(tr[k],p2)
print('k=%d: x_%d=0 and x_%d: %s ; %d solutions'%(k,k,j,cond,len(S)))
for (u0,v0,d) in S:
    real=abs(mp.im(u0))<1e-40 and abs(mp.im(v0))<1e-40
    pos=real and mp.re(u0)>0 and mp.re(v0)>0
    if real: u0,v0=mp.re(u0),mp.re(v0)
    h=hits(u0,v0,N) 
    print('  deg',d,'(u,v)=',mp.nstr(u0,10),mp.nstr(v0,10),'POS ratio b/a=%s'%mp.nstr(u0/v0,10) if pos else ('real' if real else 'complex'),' Phi=+I at',[n for n in h if n>0],' -I at',[-n for n in h if n<0],flush=True)
