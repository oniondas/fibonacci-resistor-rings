# Exact scan: for each ring length n <= N, the double eigenvalues of the (1,2) Fibonacci ring
# are the roots of gcd(entries of Phi(P_n) - I). Prints n, number of doubles, and the gcd if small.
# usage: python3 scan_doubles.py N   (needs python-flint)
import flint, sys
from flint import fmpq_poly, fmpq
x=fmpq_poly([0,1])
def fw(n):
    a,b='A','AB'
    while len(b)<n: a,b=b,b+a
    return b[:n]
N=int(sys.argv[1]); W=fw(N)
def T(w):
    return [[1-x/w, fmpq_poly([fmpq(-1,w)])],[x, fmpq_poly([1])]]
def mul(X,Y): return [[X[i][0]*Y[0][j]+X[i][1]*Y[1][j] for j in range(2)] for i in range(2)]
M=[[fmpq_poly([1]),fmpq_poly([0])],[fmpq_poly([0]),fmpq_poly([1])]]
for n in range(1,N+1):
    M=mul(T(1 if W[n-1]=='A' else 2),M)
    if n<3: continue
    g=(M[0][0]-1).gcd(M[0][1]).gcd(M[1][0]).gcd(M[1][1]-1)
    d=g.degree()
    if d>0: print(n,d, g if d<=2 else '', flush=True)
