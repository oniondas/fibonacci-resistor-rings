import sys, time
from flint import nmod_poly
p=int(sys.argv[1]); JMAX=int(sys.argv[2])
inv2=pow(2,-1,p)
L=nmod_poly([0,1],p); one=nmod_poly([1],p)
x=[2*one, 2*one - L*inv2, 2*one - L, L*L*inv2 - 3*L + 2*one]
need=JMAX+5
while len(x)<=need: x.append(x[-1]*x[-2]-x[-3])
def deg(f): return f.degree()
for j in range(2,JMAX+1):
    t=time.time()
    X,Y,Z=x[j],x[j+1],x[j+2]
    g7=(Z-one).gcd(x[j+5])
    # gap 9: elements of the saturated ideal J (x,y,z traces at j,j+1,j+2)
    e1=4*Z**6+X*X*Z*Z-20*Z**4-3*X*Y*Z+2*Y*Y+29*Z*Z-12*one
    e2=X*Y*Z**3-X*X*Z*Z-Y*Y*Z*Z+4*Z**4+X*Y*Z-10*Z*Z+6*one
    g9=e1.gcd(e2)
    print(j, "gap7 n=F%d+F%d"%(j+7,j), "deg gcd", deg(g7), "| gap9 n=F%d+F%d"%(j+9,j), "deg gcd", deg(g9), "%.1fs"%(time.time()-t), flush=True)
