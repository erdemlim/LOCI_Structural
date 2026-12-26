import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
"""Q9 reference values quoted in the report (cantilever tip and stress, plate Kt)."""
import numpy as np; from fem_ref import *
for n in (40,80,160):
    X,u,S=solve([(lambda s,t:(s,.2*t),5*n//4,n//4)],lambda x,y:(x<1e-9,x<1e-9),[(lambda x,y:x>1-1e-9,(0,1e6))])
    i=np.argmin(np.hypot(X[:,0]-.5,X[:,1]-.2)); e=X[:,0]>1-1e-9; T=1e6*.2/(3*E/(1-NU**2)*.2**3/12)+1e6/(5/6*MU)
    print('cant',n,'tip/Timo',u[e,1].mean()/T,'sxx(.5,H)/beam',S[i,0]/(-1e6*.2*.5*.1/(.2**3/12)),flush=True)
def plate(W,nt,nr):
    q=(30*W/10)**(1/max(nr-1,1)); r=lambda s:(q**(s*nr)-1)/(q**nr-1)
    def blk(a0,out):
        def f(s,t):
            th=a0+t*np.pi/4; R=r(s); ox,oy=out(t); return ((1-R)*np.cos(th)+R*ox,(1-R)*np.sin(th)+R*oy)
        return f
    return [(blk(0,lambda t:(W+0*t,W*t)),nr,nt),(blk(np.pi/4,lambda t:(W*(1-t),W+0*t)),nr,nt)]
for W in(10,40):
  for k in(1,2,3):
    X,u,S=solve(plate(W,8*k,int(20*k*np.log10(W))),lambda x,y:(x<1e-9,y<1e-9),[(lambda x,y,W=W:x>W-1e-7,(1e6,0))])
    f=lambda a,b:S[np.argmin(np.hypot(X[:,0]-a,X[:,1]-b))]/1e6
    print('plate',W,k,len(X),'Kt',f(0,1)[0],'min',f(1,0)[1],flush=True)
