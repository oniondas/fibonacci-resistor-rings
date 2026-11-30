# Verify Theorem S numerically: on x_k=0, Phi(P_n) = -Z^3 (n=3L_k, 3L_k+4F_k), +Z^3 (n=3L_k+2F_k), and
# Phi(P_{6L_k+8F_k}) = -Z X Y^2 Z^2 Y Z ;  Z = M_{k-3}
import mpmath as mp
mp.mp.dps=60
F=[0,1]
while len(F)<60: F.append(F[-1]+F[-2])
L=lambda k: F[k-1]+F[k+1]
def fw(n):
    a,b='A','AB'
    while len(b)<n: a,b=b,b+a
    return b[:n]
def R(t): return mp.matrix([[1-t,-t],[1,1]])
def Ms(u,v,K):
    M={1:R(v),2:R(u)}
    for j in range(2,K): M[j+1]=M[j-1]*M[j]
    return M
def Phi(u,v,n):
    P=mp.eye(2); A=R(u); B=R(v)
    for c in fw(n): P=(A if c=='A' else B)*P
    return P
def xk(u,v,k):
    M=Ms(u,v,k); return M[k][0,0]+M[k][1,1]
mx=lambda A: max(abs(A[i,j]) for i in range(2) for j in range(2))
for k in range(5,12):
    # point on x_k=0: fix v, solve for u
    for v0 in (mp.mpf('0.7'),mp.mpf('1.3')+mp.mpf('0.4')*1j):
        u0=mp.findroot(lambda u: xk(u,v0,k), mp.mpf('1.1')+0.3j, tol=1e-50, maxsteps=200)
        M=Ms(u0,v0,k+7); Z=M[k-3]; Z3=Z*Z*Z
        e=[mx(Phi(u0,v0,3*L(k))+Z3), mx(Phi(u0,v0,3*L(k)+4*F[k])+Z3), mx(Phi(u0,v0,3*L(k)+2*F[k])-Z3), mx(M[k+3]-M[k-3]), mx(M[k+1]+M[k-2]**-1), mx(Phi(u0,v0,4*F[k])-mp.eye(2))]
        X=M[k-1];Q=M[k];Y=Q*X*Q**-1
        e.append(mx(Phi(u0,v0,6*L(k)+8*F[k])+Z*X*Y*Y*Z*Z*Y*Z))
        print(k,3*L(k),3*L(k)+4*F[k],3*L(k)+2*F[k],6*L(k)+8*F[k],[mp.nstr(t,3) for t in e])
