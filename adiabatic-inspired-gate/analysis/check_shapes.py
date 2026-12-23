from core import *
from scipy.optimize import fsolve,least_squares
rng=np.random.default_rng(1)
# theorem: random symmetric pulses
N=2000;t=(np.arange(N)+.5)/N;m=0;mb=0
for _ in range(200):
    c=rng.normal(size=(2,6));O=20*sum(c[0,j]*np.cos(2*np.pi*j*(t-.5)) for j in range(6));D=20*sum(c[1,j]*np.cos(2*np.pi*j*(t-.5)) for j in range(6))
    r,g=prop(O,D,1/N);rm,gm=prop(O[:N//2],D[:N//2],1/N);m=max(m,abs(abs(r)**2-(2*(np.conj(rm)*gm).imag)**2))
print("theorem max dev",m)
def res(O,D,dt):
    k=np.array([1,2**.5]);n=len(O)
    R,G=prop(O[:,None]*k,np.repeat(D[:,None],2,1),dt,True)
    y=2*(np.conj(R[n//2])*G[n//2]).imag
    e=np.angle(G[-1][1]*np.conj(G[-1][0])**2); 
    Tr=(np.abs(R)**2).sum(0)*dt
    F=abs(1+2*abs(G[-1][0])+abs(G[-1][1])*np.exp(1j*(abs(e)-np.pi/2)))**2/16
    return y,e,(2*Tr[0]+Tr[1])/4,F
t=(np.arange(N)+.5)/N
O,D=wave(P50,1.,t); y,e,Tr,F=res(O,D,1/N); print("T pulse: y",y,"ent/pi",e/np.pi,"Tr",Tr,"1-F",1-F, "echo loss est tau50", 2*Tr/50)
e0=np.sign(e)*np.pi/2
x=2*t-1
fam={"T parabolas":(None,None),
"sin2/cos2":(np.cos(np.pi*x/2)**2,)*2,"sech":(1/np.cosh(3*x),1/np.cosh(3*x)),"sech/sech2":(1/np.cosh(3*x),1/np.cosh(2.5*x)**2),
"gauss":(np.exp(-4*x*x),np.exp(-4*x*x)),"triangle/parab":(1-abs(x),1-x*x),"lorentz":(1/(1+6*x*x),1/(1+6*x*x)),"cos/cos":(np.cos(np.pi*x/2),np.cos(np.pi*x/2))}
for nm,(a,b) in fam.items():
    if a is None: continue
    a=(a-a[0])/(a.max()-a[0]);b=(b-b[0])/(b.max()-b[0])
    def f(p):
        y,e,_,_=res(2*np.pi*p[0]*a,2*np.pi*(p[1]-(p[1]-p[2])*b),1/N); return [y[0],y[1],np.sin((e-e0)/1)]
    best=[]
    for g in [(3.8,3.8,.95),(3,3,1),(4.5,4,.8),(5,4,1.5),(6,5,1),(5,3,.5),(4,6,1)]:
        s=least_squares(f,g,bounds=([.5,.5,-2],[9,12,6]),max_nfev=40)
        if s.cost<1e-16:
            y,e,Tr,F=res(2*np.pi*s.x[0]*a,2*np.pi*(s.x[1]-(s.x[1]-s.x[2])*b),1/N)
            if F>.999999 and not any(np.allclose(s.x,q[0],atol=.02) for q in best): best.append((s.x,Tr,1-F))
    print(nm,[(np.round(q[0],3).tolist(),"TrΩ/2π %.3f"%(q[1]*q[0][0]),"1-F %.0e"%q[2]) for q in sorted(best,key=lambda q:q[0][0])])
