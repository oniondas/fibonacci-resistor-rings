from fractions import Fraction as Fr
class Q2:
    def __init__(s,a,b=0): s.a=Fr(a); s.b=Fr(b)
    def __add__(s,o): o=o if isinstance(o,Q2) else Q2(o); return Q2(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return Q2(-s.a,-s.b)
    def __sub__(s,o): return s+(-(o if isinstance(o,Q2) else Q2(o)))
    def __mul__(s,o): o=o if isinstance(o,Q2) else Q2(o); return Q2(s.a*o.a+2*s.b*o.b,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def inv(s): d=s.a*s.a-2*s.b*s.b; return Q2(s.a/d,-s.b/d)
    def __repr__(s): return f"{s.a}+{s.b}r2"
lam=Q2(2,Fr(-1,2)); b=Q2(Fr(3,2),Fr(1,2)); a=Q2(1)
def T(w): wi=w.inv(); return [[Q2(1)-lam*wi, -wi],[lam,Q2(1)]]
def mul(P,Q): return [[P[i][0]*Q[0][j]+P[i][1]*Q[1][j] for j in range(2)] for i in range(2)]
s="A"
while len(s)<146: s=s.replace("A","x").replace("B","A").replace("x","AB")
M=[[Q2(1),Q2(0)],[Q2(0),Q2(1)]]
for c in s[:146]: M=mul(T(a if c=="A" else b),M)
print(M)
