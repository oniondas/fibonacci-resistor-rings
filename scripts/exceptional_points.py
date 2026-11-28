# Phi(P_n) depends only on (u_A, u_B) = (lambda/a, lambda/b): T_w(lambda) ~ R(lambda/w), R(u) = [[1-u,-u],[1,1]].
# Lists n <= N with Phi(P_n) = +I or -I at the three exceptional (u_A,u_B) points found.
from fractions import Fraction as Fr
def R(u): return ((1-u, -u), (Fr(1), Fr(1)))
def mul(X, Y): return tuple(tuple(X[i][0]*Y[0][j] + X[i][1]*Y[1][j] for j in range(2)) for i in range(2))
I2 = ((Fr(1),Fr(0)),(Fr(0),Fr(1))); mI2 = ((Fr(-1),Fr(0)),(Fr(0),Fr(-1)))
N = 2000
u, v = 'A', 'AB'
while len(v) < N: u, v = v, v + u
W = v[:N]
for name, uA, uB in [('(1,2) lam=1', Fr(1), Fr(1,2)), ('(7,6) lam=21', Fr(3), Fr(7,2)), ('(8,7) lam=28', Fr(7,2), Fr(4))]:
    P = I2; plus = []; minus = []
    for n in range(1, N+1):
        P = mul(R(uA) if W[n-1] == 'A' else R(uB), P)
        if P == I2: plus.append(n)
        if P == mI2: minus.append(n)
    print(name, '(uA,uB)=', (str(uA), str(uB)), ' +I at', plus, ' -I at', minus)
