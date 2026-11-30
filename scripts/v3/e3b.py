import sys
from flint import fmpz_mpoly_ctx, Ordering, fmpz_poly, fmpq_poly
import mpmath as mp
mp.mp.dps=120
ctx=fmpz_mpoly_ctx.get(('u','v'),Ordering.lex)
u,v=ctx.gens()
one=ctx.from_dict({(0,0):1}); zero=0*u
def R(t): return [[one-t,-t],[one,one]]
def mul(X,Y): return [[X[i][0]*Y[0][j]+X[i][1]*Y[1][j] for j in range(2)] for i in range(2)]
def fw(n):
    a,b='A','AB'
    while len(b)<n: a,b=b,b+a
    return b[:n]
N=int(sys.argv[1]); START=int(sys.argv[2]); NP=int(sys.argv[3]); RES=int(sys.argv[4]); W=fw(N)
# trace polys
tr={1:2-v,2:2-u}; tr[3]=tr[1]*tr[2]-2
for k in range(3,9): tr[k+1]=tr[k]*tr[k-1]-tr[k-2]
def uni(p):  # mpoly in u only -> fmpz_poly
    d=p.to_dict(); deg=max(int(k[0]) for k in d) if d else 0
    c=[0]*(deg+1)
    for k,val in d.items():
        assert k[1]==0; c[int(k[0])]=int(val)
    return fmpz_poly(c)
def evalm(p,u0,v0,rel=False):
    s=mp.mpc(0); a=mp.mpf(0)
    for (i,j),c in p.to_dict().items():
        t=int(c)*u0**int(i)*v0**int(j); s+=t; a+=abs(t)
    return (abs(s)/a if a>0 else mp.mpf(0)) if rel else s
M=[[one,zero],[zero,one]]
for n in range(1,N+1):
    M=mul(R(u) if W[n-1]=='A' else R(v),M)
    if n<START or n%NP!=RES: continue
    for sgn in (1,-1):
        E=[M[0][0]-sgn,M[0][1],M[1][0],M[1][1]-sgn]
        G=E[0].gcd(E[1]).gcd(E[2]).gcd(E[3])
        Gs=str(G) if G.total_degree()<=3 else f'deg{G.total_degree()}'
        E=[e//G if not e.is_zero() else e for e in E]  # exact division
        E=[e for e in E if not e.is_zero()]
        # remove u-v factor trick not needed; compute resultants wrt v
        h=None
        for i in range(len(E)):
            for j in range(i+1,len(E)):
                r=E[i].resultant(E[j],'v')
                if r.is_zero(): continue
                r=uni(r)
                h=r if h is None else h.gcd(r)
        if h is None or h.degree()==0:
            if G.total_degree()>0: print(n,sgn,'curve',Gs,'no isolated'); 
            continue
        out=[]
        for f,m in h.factor()[1]:
            # roots numerically
            cs=[int(c) for c in f.coeffs()]
            try: rts=mp.polyroots(cs[::-1],maxsteps=500,extraprec=1500)
            except Exception as ex: out.append(('rootfail',f.degree())); continue
            good=[]
            for u0 in rts:
                # find v: roots of E[0](u0,v)
                best=None; vr=[]
                for e in E:
                    dv=int(e.degrees()[1])
                    if dv==0: continue
                    co=[mp.mpc(0)]*(dv+1)
                    for (i,j),c in e.to_dict().items(): co[int(j)]+=int(c)*u0**int(i)
                    mxc=max(abs(t) for t in co)
                    while len(co)>1 and abs(co[-1])<mxc*mp.mpf(10)**-60: co.pop()
                    if len(co)<2: continue
                    try: vr=mp.polyroots(co[::-1],maxsteps=800,extraprec=2500)
                    except Exception: vr=[]; print('   polyroots failed',n,sgn)
                    if vr: break
                for v0 in vr:
                    if all(evalm(e,u0,v0,True)<mp.mpf(10)**-75 for e in E):
                        good.append((u0,v0))
            for (u0,v0) in good:
                if abs(u0-v0)<1e-15 or abs(u0)<1e-15 or abs(v0)<1e-15: continue
                ks=[k for k in tr if evalm(tr[k],u0,v0,True)<1e-40]; ks=str(ks)+' tr='+','.join(mp.nstr(mp.re(evalm(tr[k],u0,v0)),5) if abs(mp.im(evalm(tr[k],u0,v0)))<1e-30 else 'c' for k in range(1,9))
                real=abs(mp.im(u0))<1e-25 and abs(mp.im(v0))<1e-25
                out.append((f.degree(), mp.nstr(u0,8), mp.nstr(v0,8), 'x_k=0:%s'%ks, 'REALPOS' if real and mp.re(u0)>0 and mp.re(v0)>0 else ('real' if real else '')))
        if out or G.total_degree()>0:
            print(n,sgn,'G=',Gs,'#iso',len(out)); 
            for o in out: print('    ',o)
        sys.stdout.flush()
