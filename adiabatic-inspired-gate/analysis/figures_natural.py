from figures import *
from natural import *
PAL={"repo":"#1f2430","sech":"#1f6fb4","cos":"#d1622b","triangle":"#2f8f5b","cos2":"#6b3fa0","lorentz":"#b8860b","gauss":"#c2387a"}
NM={"repo":"repository","sech":r"sech, sech$^2$","cos":"cos","triangle":"triangle","cos2":r"cos$^2$","lorentz":"Lorentzian","gauss":"Gaussian"}
def ax_(xr,yr,pos,xl=5.4,yl=4.2,nd=0,ndy=0):
    a=Axes(x_range=xr,y_range=yr,x_length=xl,y_length=yl,axis_config=AX,x_axis_config=dict(include_numbers=True,font_size=26,decimal_number_config=dict(num_decimal_places=nd,color=INK)),y_axis_config=dict(include_numbers=True,font_size=26,decimal_number_config=dict(num_decimal_places=ndy,color=INK)))
    for q in(a.x_axis,a.y_axis): q.numbers.set_color(INK)
    return a.move_to(pos)
class Collapse(Scene):
    def construct(self):
        a=ax_([0,1.05,.5],[0,5.5,1],LEFT*3.4+DOWN*.35,nd=1);
        b=Axes(x_range=[-1.6,1.6,.8],y_range=[0,.5,.1],x_length=5.4,y_length=4.2,axis_config=AX,x_axis_config=dict(include_numbers=False),y_axis_config=dict(include_numbers=False)).move_to(RIGHT*3.4+DOWN*.35)
        b=Axes(x_range=[0,3.2,.8],y_range=[0,.5,.1],x_length=5.4,y_length=4.2,axis_config=AX,x_axis_config=dict(include_numbers=False),y_axis_config=dict(include_numbers=True,font_size=26,decimal_number_config=dict(num_decimal_places=1,color=INK))).move_to(RIGHT*3.5+DOWN*.35); b.y_axis.numbers.set_color(INK)
        self.add(a,b)
        for v in (-1.6,-.8,0,.8,1.6): self.add(MathTex(f"{v:g}",font_size=26).next_to(b.c2p(v+1.6,0),DOWN,buff=.15))
        for n,(t,O,D) in shapes(800).items():
            self.add(curve(a,t,O/2/np.pi,PAL[n],3)); e,th=angle(t,O,D);m=abs(e)<1.6
            self.add(curve(b,e[m]+1.6,th[m]/np.pi,PAL[n],3))
        self.add(Tex(r"Lab picture: $\Omega/2\pi$ (MHz)",font_size=30).next_to(a,UP,buff=.2),Tex(r"Natural picture: tilt $\theta/\pi$ of $\vec{\Omega}_{\mathrm{eff}}$",font_size=30).next_to(b,UP,buff=.2),
         Tex(r"time ($\mu$s)",font_size=28).next_to(a,DOWN,buff=.15),Tex(r"turns of $\vec{\Omega}_{\mathrm{eff}}$ precession from mid-pulse",font_size=28).next_to(b,DOWN,buff=.42))
        lg=VGroup(*[VGroup(Line(ORIGIN,RIGHT*.4,color=PAL[n],stroke_width=5),Tex(NM[n],font_size=24)).arrange(RIGHT,buff=.1) for n in PAL]).arrange(RIGHT,buff=.3).to_edge(UP,buff=.25);self.add(lg)
class Natural(Scene):
    def construct(self):
        hd=[(r"$\Omega$ ramps to 3.8 MHz, $|\Delta|\le 10$ MHz",10,LEFT*3.4),(r"$\Omega$ ramps to 3.8 MHz, $|\Delta|\le 6$ MHz",6,RIGHT*3.5)]
        for tx,M,pos in hd:
            O,D,dt=natural(3.8,M);t=np.cumsum(dt)-dt/2;t=t-dt.sum()/2;m=abs(t)<.6;q=slice(None,None,8)
            a=ax_([0,1.2,.6],[0,10.5,2],pos+DOWN*.2,nd=1)
            self.add(a,curve(a,t[m][q]+.6,O[m][q]/2/np.pi,"#6b3fa0"),curve(a,t[m][q]+.6,D[m][q]/2/np.pi,"#2f8f5b"),Tex(tx,font_size=30).next_to(a,UP,buff=.2),Tex(r"time ($\mu$s)",font_size=28).next_to(a,DOWN,buff=.15))
        self.add(legend([(r"\Omega/2\pi\ (\mathrm{MHz})","#6b3fa0",0),(r"\Delta/2\pi\ (\mathrm{MHz})","#2f8f5b",0)]).to_edge(UP,buff=.3))
