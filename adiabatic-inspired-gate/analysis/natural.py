"""Natural-clock form of the hyperbolic sqrt(CZ): alpha = pulse area/A, any Omega(t), Delta=(Omega/A)(sig sec a - del cos a)."""
from core import *
A,S,DD=4.446763362493907,2.0481189488699156,.9357418664512275
def natural(OmMHz,DmaxMHz,n=12000,L=11):
    Om,M=2*np.pi*OmMHz,2*np.pi*DmaxMHz
    u=(np.arange(n)+.5)*2*L/n-L;h=1/np.cosh(u);f=A*h/(S-DD*h*h);O=np.minimum(Om,M*f);dt=A*h*(2*L/n)/O
    return O,O/f,dt
def ev(Om,De,dt):
    k=np.array([1,2**.5]);r=np.zeros(2,complex);g=np.ones(2,complex);Tr=np.zeros(2)
    for O,D,h in zip(Om,De,dt):
        O=O*k;E=np.sqrt(O*O+D*D);c=np.cos(E*h/2);s=np.sin(E*h/2)/E;ph=np.exp(1j*D*h/2)
        r,g=ph*((c+1j*D*s)*r-1j*O*s*g),ph*((c-1j*D*s)*g-1j*O*s*r);Tr+=abs(r)**2*h
    e=np.angle(g[1]*np.conj(g[0])**2)
    return abs(r)**2,1-abs(1+2*abs(g[0])+abs(g[1])*np.exp(1j*(e-np.pi/2)))**2/16,(2*Tr[0]+Tr[1])/4
def shapes(N=4000):
    t=(np.arange(N)+.5)/N;x=2*t-1
    fam={"sech":(1/np.cosh(3*x),1/np.cosh(2.5*x)**2,4.502,2.594,1.036),"cos":(np.cos(np.pi*x/2),)*2+(3.029,4.22,.646),"triangle":(1-abs(x),1-x*x,3.981,4.388,.926),
     "cos2":(np.cos(np.pi*x/2)**2,)*2+(4.044,3.92,1.019),"lorentz":(1/(1+6*x*x),)*2+(4.979,2.542,1.232),"gauss":(np.exp(-4*x*x),)*2+(5.258,4.897,1.44)}
    out={"repo":(t,*wave(P50,1.,t))}
    for n,(a,b,o,d0,dm) in fam.items():
        a=(a-a[0])/(a.max()-a[0]);b=(b-b[0])/(b.max()-b[0]);out[n]=(t,2*np.pi*o*a,2*np.pi*(d0-(d0-dm)*b))
    return out
def angle(t,O,D):
    w=np.hypot(O,D)*(t[1]-t[0]);e=np.cumsum(w)-w/2;return (e-e.mean()*0-np.sum(w)/2)/2/np.pi,np.arctan2(O,D)
if __name__=="__main__":
    for M in (20,10,6,3.8):
        O,D,dt=natural(3.8,M);t=np.cumsum(dt)-dt/2;t-=t.mean()*0+dt.sum()/2
        for T in (.7,.8,.9,1.,1.2,1.5):
            m=abs(t)<T/2;P,F,Tr=ev(O[m],D[m],dt[m]);print("Dmax",M,"window",T,"1-F %.1e"%F,"TR %.4f"%Tr,"P",P,"Om at cut %.3f"%(O[m][0]/2/np.pi))
    ref=None;g=np.linspace(-1.3,1.3,200)
    for n,(t,O,D) in shapes().items():
        e,th=angle(t,O,D);y=np.interp(g,e,th)/np.pi; ref=y if ref is None else ref
        print(n,"max |dtheta|/pi vs repo %.3f rms %.3f"%(abs(y-ref).max(),np.sqrt(np.mean((y-ref)**2))), "peak O",O.max()/2/np.pi)
    O,D,dt=natural(3.8,1e9);th=np.arctan2(O,D);w=np.hypot(O,D)*dt;e=(np.cumsum(w)-w.sum()/2)/2/np.pi;y=np.interp(g,e,th)/np.pi;print("exact sech max %.3f rms %.3f"%(abs(y-ref).max(),np.sqrt(np.mean((y-ref)**2))))
