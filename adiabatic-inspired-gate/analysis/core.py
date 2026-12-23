import numpy as np
def pulse(Q0,Qp,C,F,T,t):
    tau=F*T/2; d=Qp-Q0; a=2*C*d/(tau*T); b=2*(2*d-a*tau*T)/(T+2*tau); c=4*(d+a*tau**2)/(T**2-4*tau**2)
    u=np.minimum(t,T-t)
    return np.where(u<tau, a*u*u+b*u+Q0, -c*(t-T/2)**2+d+Q0)
P50=(3.806927933381587,.07587876895380835,.8708899216559495,3.783943333991161,.9496338783098235,.1946027878901747,.3099871050545291)
def wave(p,T,t):
    O,CO,FO,D0,Dm,CD,FD=p
    return 2*np.pi*pulse(0,O,CO,FO,T,t),2*np.pi*pulse(D0,Dm,CD,FD,T,t)
def prop(Om,De,dt,traj=False):
    """H=Om/2 sx - De/2 (1+sz) , ground=lower. basis (r,g): H=[[-De,Om/2],[Om/2,0]]; midpoint-exp. Om,De (n,...)"""
    r=np.zeros(np.shape(Om)[1:],complex); g=np.ones_like(r); out=[(r,g)]
    for O,D in zip(Om,De):
        E=np.sqrt(O*O+D*D); c=np.cos(E*dt/2); s=np.sin(E*dt/2)/E; ph=np.exp(1j*D*dt/2)
        # H=-D/2 + (O sx - D sz)/2
        r,g=ph*((c+1j*D*s)*r-1j*O*s*g), ph*((c-1j*D*s)*g-1j*O*s*r)
        if traj: out.append((r,g))
    return (r,g) if not traj else (np.array([o[0] for o in out]),np.array([o[1] for o in out]))
