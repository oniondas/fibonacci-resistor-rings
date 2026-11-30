# Universal identity lists from torsion models.  Model: M_k -> Q (Q^2=-1), M_{k-1} -> X with X^3 = -e (e=+1: order 6, tr 1; e=-1: order 3, tr -1)
import sys
def mul(A,B): return (A[0]*B[0]+A[1]*B[2], A[0]*B[1]+A[1]*B[3], A[2]*B[0]+A[3]*B[2], A[2]*B[1]+A[3]*B[3])
def inv(A): return (A[3],-A[1],-A[2],A[0])
I=(1,0,0,1); mI=(-1,0,0,-1)
k=int(sys.argv[1]); e=int(sys.argv[2]); N=int(sys.argv[3])
Q=(0,-1,1,0)
X=(1,-1,1,0) if e==1 else (-1,1,-1,0)     # tr = 1 or -1
M={k:Q,k-1:X}
for j in range(k,1,-1):
    if j-2>=1: M[j-2]=mul(M[j],inv(M[j-1]))
F=[0,1,1]
while F[-1]<=N: F.append(F[-1]+F[-2])
for j in range(k,len(F)): M[j+1]=mul(M[j-1],M[j])
plus=[];minus=[]
for n in range(3,N+1):
    m=n; P=I
    for j in range(len(F)-1,1,-1):
        if F[j]<=m: P=mul(M[j],P); m-=F[j]
    if P==I: plus.append(n)
    elif P==mI: minus.append(n)
print('k=%d e=%+d: #(+I)=%d #(-I)=%d up to %d'%(k,e,len(plus),len(minus),N))
print('+I:',plus[:60]); print('-I:',minus[:40])
import bisect
for T in (10**3,10**4,10**5,10**6):
    if T<=N: print('  count +I up to',T,':',bisect.bisect_right(plus,T))
