from core import *
N=3000
Ts=np.linspace(.3,4,371); t=(np.arange(N)+.5)/N
O,D=wave(P50,1.,t)
# scale: H(t/T): multiply by T
O1=O[:,None]*Ts*1; D1=D[:,None]*Ts
o0=(O[0]-0)/(t[0]); D0=2*np.pi*P50[3]
print("Omdot0/D0^2 (T=1)",o0/D0**2)
for k in (1,2**.5):
    r,g=prop(k*O1,D1,1/N); P=abs(r)**2
    # first order integral
    th=np.arctan2(k*O,D); E=np.hypot(k*O,D); h=N//2
    dth=np.gradient(th,t); ph=(np.cumsum(E[:h][::-1])[::-1]-E[:h]/2)/N
    y1=np.array([np.sum(dth[:h]*np.sin(ph*T))/N for T in Ts]); env=np.array([abs(np.sum(dth[:h]*np.exp(1j*ph*T))/N) for T in Ts])
    edge=k*o0/D0**2/Ts
    for T in (.6,.8,1,1.2,1.5,2,2.5,3,3.5,4):
        i=np.argmin(abs(Ts-T)); w=slice(max(0,i-15),i+16)
        print(round(k,2),T,"P %.2e first-order %.2e | local max P %.2e edge² %.2e env1² %.2e"%(P[i],y1[i]**2,P[w].max(),edge[i]**2,env[i]**2))
