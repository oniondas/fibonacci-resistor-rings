# Remark (second family): if x_{k+1}=x_{k-1} and x_{k-1}x_{k-2}=1 then Phi(P_{3L_k}) = I.
# With X=M_{k-1}, Q=M_k:  Phi(P_{3L_k}) = M_{k-3}M_{k-1}M_{k+1}M_{k+3} = X^2 Q^{-1} . X . XQ . XQ^2XQ.
# Traces (x,y,z)=(tr X, tr Q, tr XQ); hypotheses: z = x and x(xy - z) = 1, i.e. y = 1 + 1/x^2.
# Normal form X=[[x,-1],[1,0]], Q=[[0,t],[-1/t,y]] (tr XQ = t+1/t), reduce modulo t^2 - x t + 1.
import sympy as sp
x,t=sp.symbols('x t')
y=1+1/x**2
X=sp.Matrix([[x,-1],[1,0]]); Q=sp.Matrix([[0,t],[-1/t,y]])
assert sp.simplify((X*Q).trace()-(t+1/t))==0
W=X**2*Q.inv()*X*X*Q*X*Q**2*X*Q - sp.eye(2)
for e in W:
    num=sp.numer(sp.together(sp.expand(e)))
    r=sp.rem(sp.Poly(num,t),sp.Poly(t**2-x*t+1,t))
    assert sp.simplify(r.as_expr())==0, r
print("Phi(P_{3L_k}) = I on x_{k+1}=x_{k-1}, x_{k-1}x_{k-2}=1: verified")
