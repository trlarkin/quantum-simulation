from hyperbolic import *; from core import *
# max over A of P vs sech^2(pi s/2)
for s in (1,2,3,4):
    for fr in (0,.3,.45,.7,.9):
        d=s*fr; As=np.linspace(max(3,2*np.sqrt(d*s)*1.0+.3),14,600); P=np.array([gate(A,s,d)[1]**2 for A in As])
        print(s,fr,"ratio max P / sech^2: %.2f"%(P.max()*np.cosh(np.pi*s/2)**2),"Amin %.1f"%As[0], "last-third %.2f"%(P[400:].max()*np.cosh(np.pi*s/2)**2))
x=(4.4468,2.0481,.9357)
r=least_squares(lambda x:[*two(*x)[:2],two(*x)[2]-np.pi/2],x,xtol=1e-15,ftol=1e-15,gtol=1e-15); print(r.x.tolist(),two(*r.x))
x=r.x
L=14;N=40000;u=(np.arange(N)+.5)*2*L/N-L;h=1/np.cosh(u)
for k in(1,2**.5): R,G=prop(k*x[0]*h,x[1]-x[2]*h*h,2*L/N); print("num P",abs(R)**2,np.angle(G)/np.pi)
# truncation in tau
for L in (3,4,5,6):
    u=(np.arange(8000)+.5)*2*L/8000-L;h=1/np.cosh(u);z=[prop(k*x[0]*h,x[1]-x[2]*h*h,2*L/8000) for k in(1,2**.5)]
    e=np.angle(z[1][1]*np.conj(z[0][1])**2);print("cut",L,"T(us)@3.8",2*L*x[0]/(2*np.pi*3.8),"P",[abs(q[0])**2 for q in z],"1-F",1-abs(1+2*abs(z[0][1])+abs(z[1][1])*np.exp(1j*(e-np.pi/2)))**2/16)
# best RZ
