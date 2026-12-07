#!/usr/bin/env python3
"""Late-time tail on three domains (R = 30, 100, 300), 2026-12-07. Deficit D = 1 - C_L/C_L,steady(own R) after the
T_p = 0.5, 0.5 deg ramp; u from mid-ramp. Tests the form of the domain correction and extrapolates D to R = inf,
compared with the exact Wagner deficit D_W = 1 - phi(2u). Run from moving_airfoil/: PYTHONPATH=analysis python3 analysis/tail_R300.py"""
import numpy as np, math, sys
import plunge_data as P
from wagner_exact import phi
CLS={30:0.0430566706,100:0.0434261437,300:0.0435320953}
REC={30:'matrix/plunge_da0.5_Tp0.5/postProcessing',100:'domain/plunge_da0.5_Tp0.5_R100/postProcessing',300:'domain/plunge_da0.5_Tp0.5_R300/postProcessing'}
D={}
for R,s in REC.items():
    t,cd,cl=P.raw(s); th=np.arctan(math.tan(math.radians(.5))*P.s_sd(t,.5)[0])
    L=(cl*np.cos(th)-cd*np.sin(th))*np.cos(th)**2; u=t-0.35; D[R]=(u,1-L/CLS[R])
    print(R,'t_end',t[-1],'n',len(t),'mean last 5', (L[t>=95].mean()/CLS[R]-1))
DW=lambda u:1-phi(2*np.asarray(u,float))
print(f"{'u':>5} {'D30':>9} {'D100':>9} {'D300':>9} {'DW':>8} {'uD300':>7} {'uDW':>6} {'b100':>6} {'b300':>6} {'p300':>6} {'pW':>5}")
def lexp(x,u,d,e=1.1):
    lo,hi=np.interp(x/e,u,d),np.interp(x*e,u,d); return -math.log(hi/lo)/(2*math.log(e)) if lo>0 and hi>0 else float('nan')
ww=np.geomspace(.3,300,3000);dw=DW(ww)
for x in (1,2,3,5,10,20,30,40,50,60,70,80,90):
    d=[np.interp(x,*D[R]) for R in (30,100,300)]; w=float(DW(x))
    b100=d[1]/(w*(1-(x/100)**2)); b300=d[2]/(w*(1-(x/300)**2))
    print(f"{x:5} {d[0]:9.2e} {d[1]:9.2e} {d[2]:9.2e} {w:8.4f} {x*d[2]:7.3f} {x*w:6.3f} {b100:6.3f} {b300:6.3f} {lexp(x,*D[300]):6.2f} {lexp(x,ww,dw):5.2f}")
from scipy.optimize import least_squares
print("\nratio D_R1/D_R2 and implied kappa for F=1-k u/R")
for (r1,r2) in ((30,300),(100,300),(30,100)):
    for x in (3,5,10,15,20,30,45,60,80):
        if x/r1>0.8: continue
        q=np.interp(x,*D[r1])/np.interp(x,*D[r2]); a,b=x/r1,x/r2
        k=(1-q)/(a-q*b)
        kq=None
        print(f" R{r1}/R{r2} u={x:3} ratio={q:.4f} kappa_lin={k:.3f}  (quadratic would give ratio {(1-a*a)/(1-b*b):.4f})")
# fit F(x)=1-k x - l x^2 jointly
pts=[]
for (r1,r2,umax) in ((30,300,22),(100,300,75),(30,100,22)):
    for x in np.geomspace(2,umax,25): pts.append((x,r1,r2,np.interp(x,*D[r1])/np.interp(x,*D[r2])))
def res(p,lin=False):
    k,l=p[0],(0 if lin else p[1]); F=lambda z:1-k*z-l*z*z
    return [np.log(F(x/r1)/F(x/r2))-np.log(q) for x,r1,r2,q in pts]
for lin in (True,False):
    s=least_squares(res,[0.8,0] if not lin else [0.8],args=(lin,) if lin else ()) if lin else least_squares(res,[0.8,0])
    print('fit',('linear' if lin else 'quad'),s.x,'rms log err',np.sqrt(np.mean(np.array(res(s.x,lin) if lin else res(s.x))**2)))
print("\nextrapolation to R=inf")
Fq=lambda z:1-0.5975*z-0.2814*z*z; Fl=lambda z:1-0.7865*z
print(f"{'u':>4} {'Rich(100,300)':>13} {'D300/Fq':>9} {'D300/Fl':>9} {'3pt 1/R,1/R2':>12} | {'u*Dinf':>7} {'beta_inf':>8} {'uD_W':>6} | 3pt using R30")
for x in (2,3,5,7,10,15,20,25,30,40,50,60,70,80,90):
    d30,d100,d300=[np.interp(x,*D[R]) for R in (30,100,300)]
    rich=1.5*d300-0.5*d100; q=d300/Fq(x/300); l=d300/Fl(x/300)
    M=np.array([[1,1/R,1/R**2] for R in (30,100,300)]); t3=np.linalg.solve(M,[d30,d100,d300])[0]
    w=float(DW(x))
    print(f"{x:4} {rich:13.4e} {q:9.4e} {l:9.4e} {t3:12.4e} | {x*q:7.3f} {q/w:8.3f} {x*w:6.3f} | {x*t3:6.3f}")
