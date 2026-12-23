import numpy as np
from scipy.optimize import least_squares
def half(A,s,d,z=.5,n=140):
    """g(1/2), g'(1/2) of z(1-z)g''+[c - z + 2i d z(1-z)]g' + A^2/4 g=0, c=1/2-i s/2, g(0)=1"""
    c=.5-.5j*s; gm=0;g=1+0j;S=g;dS=0
    for k in range(n):
        gn=((k*k-A*A/4-2j*d*k)*g+2j*d*(k-1)*gm)/((k+1)*(k+c)); gm,g=g,gn
        S=S+g*z**(k+1); dS=dS+(k+1)*g*z**k
    return S,dS
def gate(A,s,d):
    S,dS=half(A,s,d); a=S**2-dS**2/A**2; y=-2/A*np.real(np.conj(dS)*S)
    return a,y
def two(A,s,d):
    a1,y1=gate(A,s,d);a2,y2=gate(2**.5*A,s,d); return y1,y2,np.angle(a2*np.conj(a1)**2)
def branch(A,s,d):
    """Im of int_0^uc E du for nearest transition points"""
    out=[]
    xs=[1j*s/A,-1j*s/A] if d==0 else [ (sg*1j*A+q*np.sqrt(complex(-A*A+4*d*s)))/(2*d) for sg in(1,-1) for q in (1,-1)]
    for x in xs:
        u=np.arccosh(1/x); 
        for u in (u,-u):
            if u.imag<=0: u=u.conjugate() if False else u
            if u.imag<=1e-9 or u.imag>np.pi/2+1e-6 and False: continue
            m=20000; v=(np.arange(m)+.5)/m; 
            p=np.concatenate([u.real*v,u.real+1j*u.imag*v]); w=np.concatenate([np.full(m,u.real/m),np.full(m,1j*u.imag/m)])
            h=1/np.cosh(p); q=np.sqrt(A*A*h*h+(s-d*h*h)**2)
            sgn=np.cumprod(np.concatenate([[1],np.where(np.real(q[1:]*np.conj(q[:-1]))<0,-1,1)])); q=q*sgn
            out.append((np.sum(q*w),u))
    return out
if __name__=="__main__":
    from core import *
    from rz import amp
    print("RZ limit",gate(4.135,1.278,0),amp(4.135,1.278,-1))
    A,s,d=4.3,3.,1.8;L=14;N=40000;u=(np.arange(N)+.5)*2*L/N-L;h=1/np.cosh(u)
    print("Heun",gate(A,s,d)[0],"num",prop(A*h,s-d*h*h,2*L/N)[1])
    sols=[]
    for A in np.arange(1.5,9,.75):
        for s in (1,2,3.5,5):
            for fr in (.2,.6,.9,1.1):
                f=lambda x:[*two(*x)[:2],np.angle(np.exp(1j*(two(*x)[2]-np.pi/2)))]
                r=least_squares(f,(A,s,s*fr),bounds=([.3,.05,-3],[12,12,14]),max_nfev=60)
                if r.cost<1e-20 and not any(np.allclose(r.x,q,atol=1e-3) for q in sols): sols.append(r.x)
    # physical: Omega0/2pi=3.8 -> tau=A/(2pi 3.8)
    for A,s,d in sorted(sols,key=lambda q:q[0]):
        h=1/np.cosh(u);R=[np.mean(abs(prop(k*A*h,s-d*h*h,2*L/N,True)[0])**2)*2*L for k in(1,2**.5)] if A<7 else [0,0]
        br=[(np.round(i.imag,2),np.round(q,2)) for i,q in branch(A,s,d)]
        print("A %.4f s %.4f d %.4f  D/D0 %.2f Dmin/Om %.2f  sech halfw(us)@3.8MHz %.3f TrOm/2pi %.3f"%(A,s,d,d/s,(s-d)/A,A/(2*np.pi*3.8),(2*R[0]+R[1])/4*A/2/np.pi),br[:4])
    # T scoring check with decay tau=50 , echo: 2 pulses, code's F vs amplitude F
    N=3000;t=(np.arange(N)+.5)/N;O,D=wave(P50,1.,t)
    def dec(k,G):
        psi=np.array([0,1],complex)
        from scipy.linalg import expm
        for o,q in zip(O,D): psi=expm(-1j*np.array([[-q-.5j*G,k*o/2],[k*o/2,0]])/N)@psi
        return psi[1]
    for tau in (50,100,500):
        a,b=dec(1,1/tau),dec(2**.5,1/tau); # echo sequence: 00->11,11->00:b ; 01: a^2
        aa=[b,a*a,b]; e=np.angle(aa[0]*aa[2]*np.conj(aa[1])**2); 
        F=abs(sum(np.array([abs(aa[0]),2*abs(aa[1]),abs(aa[2])*np.exp(1j*(abs(e)-np.pi))])))**2/16
        Fc=abs(sum(np.array([abs(aa[0])**2,2*abs(aa[1])**2,abs(aa[2])**2*np.exp(1j*(abs(e)-np.pi))])))**2/16
        print("tau",tau,"1-F amp %.5f code %.5f  phase-only %.2e"%(1-F,1-Fc,(1+np.cos(e))/2))
