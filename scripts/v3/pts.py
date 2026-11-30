import sympy as sp, mpmath as mp, numpy as np
mp.mp.dps=50
u,v,r=sp.symbols('u v r')
def traces(K):
    x={0:sp.Integer(2),1:2-v,2:2-u}
    x[3]=sp.expand(x[1]*x[2]-2)
    for j in range(3,K): x[j+1]=sp.expand(x[j]*x[j-1]-x[j-2])
    return x
x=traces(7)
def fw(n):
    a,b='A','AB'
    while len(b)<n: a,b=b,b+a
    return b[:n]
def eiggap(a,b,n,lam):
    w=[a if c=='A' else b for c in fw(n)]
    L=np.zeros((n,n))
    for i in range(n):
        j=(i+1)%n; L[i,i]+=w[i]; L[j,j]+=w[i]; L[i,j]-=w[i]; L[j,i]-=w[i]
    ev=np.linalg.eigvalsh(L); d=np.sort(np.abs(ev-lam))
    return d[0],d[1],d[2]
def study(k,j,c,lens):
    p1=x[k]; p2=sp.expand(x[j]-c)
    # ratio r=b/a=u/v: put u=r v
    R=sp.resultant(p1.subs(u,r*v), p2.subs(u,r*v), v)
    R=sp.factor_list(sp.Poly(R,r))
    print('k',k,'x_%d=%s'%(j,c))
    for f,m in R[1]:
        if f.degree()<1: continue
        for rr in sp.Poly(f,r).real_roots():
            rv=float(rr)
            if rv<=0 or abs(rv-1)<1e-12: continue
            # find v
            pv=sp.Poly(sp.gcd(sp.Poly(p1.subs(u,rr*v),v), sp.Poly(p2.subs(u,rr*v),v)),v) if False else None
            g=lambda V: [sp.lambdify(v,p1.subs(u,rv*v))(V)]
            # numeric solve in (u,v)
            sols=[]
            for v0 in np.linspace(0.05,8,160):
                try:
                    s=mp.findroot([sp.lambdify((u,v),p1,'mpmath'),sp.lambdify((u,v),p2,'mpmath')],(mp.mpf(rv)*v0,v0))
                    if s[1]>0 and abs(s[0]/s[1]-rv)<1e-8: sols.append((s[0],s[1]))
                except Exception: pass
            if not sols: continue
            U,V=sols[0]
            print('  minpoly of b/a deg',f.degree(),': ', f.as_expr() if f.degree()<=6 else '(deg>6)')
            print('  b/a=',mp.nstr(U/V,15),' u=',mp.nstr(U,15),' v=',mp.nstr(V,15))
            for n in lens:
                print('    n=%d gaps to lambda=u (a=1,b=u/v):'%n, ['%.1e'%t for t in eiggap(1.0,float(U/V),n,float(U))])
study(7,4,1,[35,52,87,139,278])
study(6,5,-1,[32,126,158,220,252,284,331,346,425,472])
