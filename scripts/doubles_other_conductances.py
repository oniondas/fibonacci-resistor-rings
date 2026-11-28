# Exact search for double eigenvalues of the Fibonacci ring with conductances (a,b):
# A -> a, B -> b.  Prints n, number of doubles, and the gcd polynomial if small degree.
# usage: python3 doubles_other_conductances.py N a b
import sys
from flint import fmpq_poly, fmpq
x = fmpq_poly([0, 1])
def fw(n):
    u, v = 'A', 'AB'
    while len(v) < n: u, v = v, v + u
    return v[:n]
N = int(sys.argv[1]); a = fmpq(sys.argv[2]); b = fmpq(sys.argv[3])
W = fw(N)
def T(w): return [[1 - x / w, fmpq_poly([-1 / w])], [x, fmpq_poly([1])]]
TA, TB = T(a), T(b)
def mul(X, Y): return [[X[i][0]*Y[0][j] + X[i][1]*Y[1][j] for j in range(2)] for i in range(2)]
M = [[fmpq_poly([1]), fmpq_poly([0])], [fmpq_poly([0]), fmpq_poly([1])]]
def isF4(n):
    f1, f2 = 1, 1
    while 4*f2 <= n:
        if 4*f2 == n and f2 >= 3: return True
        f1, f2 = f2, f1 + f2
    return False
for n in range(1, N + 1):
    M = mul(TA if W[n-1] == 'A' else TB, M)
    if n < 3: continue
    g = (M[0][0] - 1).gcd(M[0][1]).gcd(M[1][0]).gcd(M[1][1] - 1)
    d = g.degree()
    if d > 0:
        print(n, d, '4F(k)' if isF4(n) else 'EXCEPTIONAL', g if d <= 3 else '', flush=True)
