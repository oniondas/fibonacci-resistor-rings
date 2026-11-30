# Checks for paper v3 (A401899): Prop (ratios), SL2(Z) offsets, real points, gap 7/9 counterexamples.
import sympy as sp, mpmath as mp
mp.mp.dps=60
u,v=sp.symbols('u v')
def traces(K):
    x={0:sp.Integer(2),1:2-v,2:2-u}
    x[3]=sp.expand(x[1]*x[2]-2)
    for j in range(3,K): x[j+1]=sp.expand(x[j]*x[j-1]-x[j-2])
    return x
x=traces(6)
# Proposition: k=5 (x5=0, x2=eps) and k=6 (x6=0, x3=eps)
for k in (5,6):
    for e in (1,-1):
        print('k',k,'eps',e, sp.solve([x[k],x[k-3]-e],[u,v],dict=True))
# Zeckendorf offsets
F=[0,1]
while len(F)<60: F.append(F[-1]+F[-2])
def zeck(n):
    out=[]
    for j in range(len(F)-1,1,-1):
        if F[j]<=n: out.append(j); n-=F[j]
    return out
lens={'4F_k':lambda k:4*F[k],'4F_{k+4}':lambda k:4*F[k+4],'6F_{k+2}':lambda k:6*F[k+2],'6F_{k+2}+4F_k':lambda k:6*F[k+2]+4*F[k],
 '12F_{k+2}':lambda k:12*F[k+2],'12F_{k+2}+4F_k':lambda k:12*F[k+2]+4*F[k],'4F_{k+4}+6F_{k+2}':lambda k:4*F[k+4]+6*F[k+2],
 '4F_{k+4}+12F_{k+2}':lambda k:4*F[k+4]+12*F[k+2],'9F_{k+2}':lambda k:9*F[k+2],'21F_{k+2}':lambda k:21*F[k+2],
 '15F_{k+2}+2F_k':lambda k:15*F[k+2]+2*F[k],'21F_{k+2}-2F_k':lambda k:21*F[k+2]-2*F[k],
 '3L_k':lambda k:3*(F[k-1]+F[k+1]),'3L_k+4F_k':lambda k:3*(F[k-1]+F[k+1])+4*F[k],'3L_k+2F_k':lambda k:3*(F[k-1]+F[k+1])+2*F[k],
 'F_{k+2}+F_{k-5}':lambda k:F[k+2]+F[k-5],'F_k+6F_{k-1}':lambda k:F[k]+6*F[k-1],'6L_k+8F_k':lambda k:6*(F[k-1]+F[k+1])+8*F[k]}
for name,f in lens.items():
    offs={tuple(j-k for j in zeck(f(k))) for k in range(7,40)}
    print(name, offs)
