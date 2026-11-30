"""Certificate for gaps g = 8, 10 in Theorem 7.2 (and a check of gaps 2-10) (two-term lengths n = F_k + F_j, gap g = k - j).

With U = M_j, V = M_{j+1} and (x, y, z) = (tr U, tr V, tr UV), write
M_{j+i} = alpha_i I + beta_i U + gamma_i V + delta_i UV, using
M_{i+1} = x_i M_{i-1} + M_{i-2} - x_{i-2} I. Then M_j M_k = I iff
gamma_g = delta_g = 0, beta_g = -1, alpha_g = x.

For each gap g this script asks Singular (free, https://www.singular.uni-kl.de) for
  * a Groebner basis of that ideal (unit ideal => no solution at all), and
  * the elimination polynomial p(t) of (ideal saturated by I) + (I - t), where
    I = x^2+y^2+z^2-xyz-4 is the Fricke invariant.
If every coefficient of p is positive, p has no root in [0, oo), while a real eigenvalue lambda != 0 has I > 0.
Usage: python3 twoterm_certificate.py 2 3 4 5 6 7 8 9 10
"""
import subprocess, sys, sympy as sp

x, y, z = sp.symbols('x y z')

def relation(g):
    W = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    tr = [x, y, z]
    for i in range(2, g):
        tr.append(sp.expand(tr[i] * tr[i - 1] - tr[i - 2]))
        c = [sp.expand(tr[i] * W[i - 1][r] + W[i - 2][r]) for r in range(4)]
        c[0] = sp.expand(c[0] - tr[i - 2])
        W.append(tuple(c))
    a, b, gm, d = W[g]
    return [gm, d, b + 1, a - x]

def singular(g):
    eqs = ','.join(str(e).replace('**', '^') for e in relation(g))
    script = f'''LIB "elim.lib"; ring r=0,(x,y,z,t),dp; short=0; option(redSB);
ideal J={eqs};
ideal G=std(J); if (G[1]==1) {{ print("UNIT"); quit; }}
poly Fr=x^2+y^2+z^2-x*y*z-4;
def S=sat(J,Fr); ideal K; if(typeof(S)=="list"){{K=S[1];}}else{{K=S;}}
ideal E=eliminate(K+ideal(Fr-t),x*y*z); print(E); quit;'''
    out = subprocess.run(['Singular', '-q'], input=script, capture_output=True, text=True).stdout
    return '\n'.join(l for l in out.splitlines() if 'redefining' not in l).strip()

t = sp.Symbol('t')
for g in map(int, sys.argv[1:] or ['2', '3', '4', '5', '6', '7', '8', '9', '10']):
    res = singular(g)
    if res == 'UNIT':
        print(f'gap {g}: unit ideal -> no solution'); continue
    if res in ('', '0', '_[1]=0'):
        print(f'gap {g}: elimination ideal is zero -> positive-dimensional solution set (method fails)'); continue
    p = sp.Poly(sp.sympify(res.replace('^', '**')), t)
    pos = all(c > 0 for c in p.all_coeffs()) or all(c < 0 for c in p.all_coeffs())
    print(f'gap {g}: I satisfies {p.as_expr()}; coefficients of one sign: {pos}',
          '-> no solution with I > 0' if pos else '-> inconclusive')
