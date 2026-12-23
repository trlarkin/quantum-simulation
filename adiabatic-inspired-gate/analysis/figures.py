from manim import *
import numpy as np
from core import prop, wave, P50
config.background_color="#FFFFFF"
INK="#1f2430"; C1="#1f6fb4"; C2="#d1622b"; GR="#7a7f8a"
Text.set_default(color=INK,font_size=26); MathTex.set_default(color=INK,font_size=34); Tex.set_default(color=INK,font_size=32)
AX=dict(color=INK,stroke_width=2,include_tip=False)
A0,S0,D0=4.446763362493907,2.0481189488699156,.9357418664512275
def curve(ax,x,y,c,w=4): return VMobject(stroke_color=c,stroke_width=w).set_points_as_corners([ax.c2p(a,b) for a,b in zip(x,y)])
def legend(items):
    return VGroup(*[VGroup((DashedLine if d else Line)(ORIGIN,RIGHT*.6,color=c,stroke_width=5),MathTex(t,font_size=30)).arrange(RIGHT,buff=.15) for t,c,d in items]).arrange(RIGHT,buff=.6)

class Envelope(Scene):
    def construct(self):
        s=1.278
        ax=Axes(x_range=[0,8.3,1],y_range=[0,.08,.02],x_length=11,y_length=4.9,axis_config=AX,x_axis_config=dict(include_numbers=True,font_size=28),y_axis_config=dict(include_numbers=True,font_size=28,decimal_number_config=dict(num_decimal_places=2,color=INK)))
        for a in (ax.x_axis,ax.y_axis): a.numbers.set_color(INK)
        ax.shift(DOWN*.25+RIGHT*.2)
        x=np.linspace(0,8.2,800); e=1/np.cosh(np.pi*s/2)**2
        env=DashedLine(ax.c2p(0,e),ax.c2p(8.2,e),color=GR,stroke_width=4)
        v=DashedLine(ax.c2p(4.135,0),ax.c2p(4.135,.0755),color=INK,stroke_width=2.5)
        self.add(ax,env,v,curve(ax,x,e*np.sin(np.pi*x/2)**2,C1),curve(ax,x,e*np.sin(np.pi*x/2**.5)**2,C2),
          Tex("Both zeros nearly line up here",font_size=30).next_to(ax.c2p(4.135,.0755),UP,buff=.08),
          MathTex(r"\Omega_0\tau").next_to(ax,DOWN,buff=.15), Tex("Rydberg population left").rotate(PI/2).next_to(ax,LEFT,buff=.15),
          legend([(r"|01\rangle",C1,0),(r"|11\rangle",C2,0),(r"\mathrm{sech}^2(\pi\Delta_0\tau/2)",GR,1)]).to_edge(UP,buff=.3))
class Length(Scene):
    def construct(self):
        N=1500;Ts=np.linspace(.4,4,900);t=(np.arange(N)+.5)/N;O,D=wave(P50,1.,t); od=O[0]/t[0]; d0=2*np.pi*P50[3]
        ax=Axes(x_range=[0,4.05,.5],y_range=[-6,0,1],x_length=11,y_length=4.9,axis_config=AX,x_axis_config=dict(include_numbers=True,font_size=28,decimal_number_config=dict(num_decimal_places=1,color=INK)),y_axis_config=dict(scaling=LogBase(custom_labels=True),include_numbers=True,font_size=30))
        for a in (ax.x_axis,): a.numbers.set_color(INK)
        ax.y_axis.set_color(INK); ax.shift(DOWN*.25+RIGHT*.2)
        self.add(ax)
        for k,c in ((1,C1),(2**.5,C2)):
            r,_=prop(k*O[:,None]*Ts,D[:,None]*Ts,1/N); P=np.clip(abs(r)**2,1e-6,1)
            self.add(curve(ax,Ts,P,c,3.5)); q=Ts>1.5
            pts=[ax.c2p(a,(k*od/d0**2/a)**2) for a in Ts[q]]
            self.add(DashedVMobject(VMobject(stroke_color=c,stroke_width=3).set_points_as_corners(pts),num_dashes=40))
        self.add(DashedLine(ax.c2p(1,1e-6),ax.c2p(1,1),color=INK,stroke_width=2.5),Tex(r"optimized 1 $\mu$s pulse",font_size=28).next_to(ax.c2p(1,.55),RIGHT,buff=.12),
          Tex(r"Pulse length $T$ ($\mu$s), fixed shape").next_to(ax,DOWN,buff=.15),Tex("Rydberg population left").rotate(PI/2).next_to(ax,LEFT,buff=.15),
          legend([(r"|01\rangle",C1,0),(r"|11\rangle",C2,0),(r"\text{ramp-edge envelope}",GR,1)]).to_edge(UP,buff=.3))
az,el=np.radians(22),np.radians(16)
ex=np.array([np.cos(el)*np.cos(az),np.cos(el)*np.sin(az),np.sin(el)]) # to viewer
eh=np.array([-np.sin(az),np.cos(az),0]); ev=np.cross(ex,eh)
class Midpoint(Scene):
    def construct(self):
        L=4.6;N=4000;u=(np.arange(N)+.5)*2*L/N-L;h=1/np.cosh(u); Om=A0*h;De=S0-D0*h*h
        ue=np.linspace(-L,L,N+1); B=[]
        for k in (1,2**.5):
            r,g=prop(k*Om,De,2*L/N,True); c=np.conj(r)*g
            # y = <sigma_y> in the (r,g) basis
            B.append(np.stack([2*c.real,2*c.imag,abs(r)**2-abs(g)**2],1)[::20])
        us=ue[::20]
        title=Tex(r"The second half of the pulse mirrors the first",font_size=38).to_edge(UP,buff=.3)
        def axes(y0,yr,lab,pos):
            a=Axes(x_range=[-L,L,1],y_range=yr,x_length=4.6,y_length=2.1,axis_config=dict(**AX,include_ticks=False),x_axis_config=dict(stroke_width=1.5)).move_to(pos)
            return a
        a1=axes(0,[0,4.8,1],"",LEFT*4.4+UP*1.55); a2=axes(0,[-1,1,1],"",LEFT*4.4+DOWN*1.75)
        cO=curve(a1,us,A0/np.cosh(us),"#6b3fa0");cD=curve(a1,us,S0-D0/np.cosh(us)**2,"#2f8f5b")
        cy=[curve(a2,us,b[:,1],c) for b,c in zip(B,(C1,C2))]
        labs=VGroup(MathTex(r"\Omega",color="#6b3fa0").next_to(a1.c2p(1.1,3.2),RIGHT,buff=.1),MathTex(r"\Delta",color="#2f8f5b").next_to(a1.c2p(3.6,2.05),UP,buff=.1),
          MathTex(r"y=\langle\hat\sigma_y\rangle",font_size=30).next_to(a2,UP,buff=.05),Tex("time",font_size=26).next_to(a2,DOWN,buff=.1))
        mids=VGroup(*[DashedLine(a.c2p(0,lo),a.c2p(0,hi),color=GR,stroke_width=2) for a,lo,hi in((a1,0,4.8),(a2,-1,1))])
        self.add(title,a1,a2,labs,mids,cO,cD)
        trails=[];R=1.75;ms=[];pt=[]
        for b,c,cx,nm in zip(B,(C1,C2),(.6,4.75),(r"|01\rangle",r"|11\rangle")):
            o=np.array([cx,-.2,0]); P=lambda v,o=o:o+R*np.array([np.dot(v,eh),np.dot(v,ev),0])
            q=np.linspace(0,2*np.pi,121)
            ring=lambda f,**k:VMobject(**k).set_points_as_corners([P(np.array(f(a))) for a in q])
            plane=ring(lambda a:(np.cos(a),0,np.sin(a)),stroke_color=GR,stroke_width=2,fill_color=GR,fill_opacity=.22)
            self.add(Circle(R,color=INK,stroke_width=2).move_to(o),plane,ring(lambda a:(np.cos(a),np.sin(a),0),stroke_color=GR,stroke_width=1))
            self.add(MathTex(nm,color=c).move_to(o+UP*2.35),MathTex(r"g",font_size=30).move_to(P(np.array([0,0,-1.17]))),MathTex(r"r",font_size=30).move_to(P(np.array([0,0,1.17]))))
            tr=VMobject(stroke_color=c,stroke_width=5).set_points_as_corners([P(v) for v in b]); trails.append(tr); pt.append([P(v) for v in b]); 
            ms.append(Dot(P(b[len(b)//2]),radius=.1,color=INK))
        self.add(Tex(r"grey disc: the plane $y=0$",font_size=28).move_to([2.7,-2.75,0]))
        n=len(us)-1; tk=ValueTracker(0)
        def dot(f,c): 
            d=Dot(radius=.08,color=c); d.add_updater(lambda m:m.move_to(f(tk.get_value()))); d.move_to(f(0)); return d
        def at(P): return lambda x:P[min(n,int(round(x*n)))]
        dots=[dot(at([a1.c2p(a,A0/np.cosh(a)) for a in us]),INK),dot(at([a1.c2p(a,S0-D0/np.cosh(a)**2) for a in us]),INK)]+[dot(at(p),INK) for p in pt]
        parts=trails+cy
        gr=[VMobject(stroke_color=p.get_stroke_color(),stroke_width=p.get_stroke_width()) for p in parts]
        for m,p in zip(gr,parts): m.add_updater(lambda m,p=p:m.pointwise_become_partial(p,0,max(tk.get_value(),1e-4)))
        self.add(*gr,*dots); self.wait(.6)
        self.play(tk.animate.set_value(.5),run_time=5,rate_func=linear)
        cap=Tex(r"Mid-pulse: both states sit on $y=0$, so both return",font_size=32).to_edge(DOWN,buff=.2)
        self.add(*ms); self.play(FadeIn(cap),run_time=.5); self.wait(2)
        self.play(tk.animate.set_value(1),run_time=5,rate_func=linear); self.wait(2)
