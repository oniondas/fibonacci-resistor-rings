import numpy as np, itertools
from scipy.optimize import fsolve
def orbit(u,v,N):
    x=[2,2-v,2-u,u*v-2*u-2*v+2]
    while len(x)<N: x.append(x[-1]*x[-2]-x[-3])
    return x
def F(p,j):
    u,v=p; x=orbit(u,v,j+5)
    X,Y,Z=x[j],x[j+1],x[j+2]
    return [Z*Z-2, 3*X*Y*Z-2*X*X-2*Y*Y+2]
def fibword(n):
    s="A"
    while len(s)<n: s=s.replace("A","a").replace("B","A").replace("a","AB")
    return s[:n]
def mingap(n,a,b):
    w=[a if c=="A" else b for c in fibword(n)]
    L=np.zeros((n,n))
    for i in range(n):
        k=(i+1)%n; L[i,i]+=w[i]; L[k,k]+=w[i]; L[i,k]-=w[i]; L[k,i]-=w[i]
    e=np.sort(np.linalg.eigvalsh(L)); return min(np.diff(e))
F_=[0,1,1]
while len(F_)<20: F_.append(F_[-1]+F_[-2])
for j in [2,3]:
  sols=set()
  for u0,v0 in itertools.product(np.linspace(0.05,4,25),repeat=2):
    s,info,ier,msg=fsolve(F,[u0,v0],args=(j,),full_output=True)
    if ier==1 and s[0]>0 and s[1]>0 and max(abs(np.array(F(s,j))))<1e-10: sols.add((round(s[0],7),round(s[1],7)))
  n=F_[j+9]+F_[j]
  for u,v in sorted(sols):
    r=u/v  # b/a
    print("j",j,"n",n,"u,v",u,v,"b/a",r,"mingap",mingap(n,1,r))
