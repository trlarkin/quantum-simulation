from core import *
from scipy.special import loggamma
from scipy.optimize import brentq,fsolve
def amp(A,sg,sign=1):
    c=.5+sign*.5j*sg
    # 1/(G(c-a)G(c+a)) entire
    return np.exp(2*loggamma(c)-loggamma(c-A/2+0j)-loggamma(c+A/2+0j))
def ent(A,sg): return np.angle(amp(2**.5*A,sg)/amp(A,sg)**2)
if __name__=="__main__":
    # numerics check, const detuning 1 in s
    for A,sg in ((4.95,1.),(3.3,.6)):
        L=40*sg;N=40000;s=(np.arange(N)+.5)*2*L/N-L
        r,g=prop(A/sg/np.cosh(s/sg),np.ones(N),2*L/N)
        print(A,sg,"num",g,"an+",amp(A,sg),"an-",amp(A,sg,-1),"P",abs(r)**2,np.sin(np.pi*A/2)**2/np.cosh(np.pi*sg/2)**2)
    # sqrtCZ: |ent|=pi/2 curves; list leak minima along curve
    As=np.linspace(.5,12,2301); sgs=np.linspace(.05,4,1600)
    AA,SS=np.meshgrid(As,sgs,indexing='ij'); E=ent(AA,SS)
    P1=np.sin(np.pi*AA/2)**2/np.cosh(np.pi*SS/2)**2; P2=np.sin(np.pi*AA/2**.5)**2/np.cosh(np.pi*SS/2)**2
    # Bell/entanglement infidelity of single sqrtCZ with local Z free: F=|1+2a+b e^{..}|^2/16 (amplitudes)
    for tgt in (np.pi/2,-np.pi/2):
        a=np.sqrt(1-P1);b=np.sqrt(1-P2)
        F=abs(1+2*a+b*np.exp(1j*(E-tgt)))**2/16
        I=1-F
        m=(I[1:-1,1:-1]<I[:-2,1:-1])&(I[1:-1,1:-1]<I[2:,1:-1])&(I[1:-1,1:-1]<I[1:-1,:-2])&(I[1:-1,1:-1]<I[1:-1,2:])
        for i,j in sorted(zip(*np.where(m)),key=lambda q:As[q[0]+1])[:14]:
            i+=1;j+=1; print("tgt",round(tgt,2),"A",round(As[i],3),"sig",round(sgs[j],3),"kappa",round(As[i]/sgs[j],2),"P01 %.1e P11 %.1e 1-F %.1e"%(P1[i,j],P2[i,j],I[i,j]))
