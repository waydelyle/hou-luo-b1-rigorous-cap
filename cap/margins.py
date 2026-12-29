"""Arb inequalities for the origin interval, grid and infinite ray."""
from constants import *
d=json.loads(Path('center.json').read_text())
c=R(d['c'])
a=R('1e-5')
r=R('1e-6')
ell=lh
lam=c-2
w=R(d['Wnorm'])
Z=cd*(w+r)
lo,hi=R('.44'),R('.45')
vl=R('.22')
assert w<5 and R(d['Vmin'])-r*ah>0
assert lo<lam-ell*r and lam+ell*r<hi and 1/(c+ell*r)>be
assert Z<R('3.82') and (lam-ell*r)/2-Z*a>vl
qq=2*Z/vl
# q=(2+error)*exp(log(P/X)), with both errors <= qq X.
qerr=qq*(2+qq*a)*(qq*a).exp()+qq
assert qerr<106 and 2+106*a<R('2.002')
g0=4/(c-ell*r)
assert g0<R('1.64')
gerr=(106+g0*Z)/(1+vl)
assert gerr<95
gserr=(106+95+g0*Z)/vl
assert gserr<943
merr=(ell*Z+hi*cd)/vl**2
assert merr<245 and Z/vl**2<100 and hi*cd/vl**2<20
# ell/lambda-v/V = (ell Z-lambda z)/(lambda V).
forcing=R('2.002')*(245+merr*vl/lo)+943*ell/2+(g0+943*a)*cd+4*ell*Z/(c-ell*r)**2
assert forcing<5000
assert abs((1+lam)*4/c-4)<4
de=106/lo+95+((1+hi)*95+2*106)/(2*vl)+4*Z/(2*vl**2)+4*Z/(c-ell*r)**2
dz=((1+hi)*(g0+95*a)+2*R('2.002'))*cd/vl
assert de<5000 and dz<200 and 3*merr<1000
# d=f-Gm, |d|/X for hats of norm at most 3.
dhat=3*(4*ell/(c-ell*r)**2+5000*a+(g0+95*a)*245*a)
assert dhat<1000 and one.exp()<3
aa=ell/2+cd*a
assert merr<500 and 2*aa*merr/vl<10000
cc=500*a+ell*(1/lo+1/vl)+2*cd*a/vl
Qo=(2+106*a)*a/omega(a)
assert Qo<3 and (3*aa/vl+Qo*cc)<500
Nleft=2*500*aa/vl+6*aa**2/vl**2+Qo*(cc**2+ell**2/lo**2+2*aa**2/vl**2+10000*a)
assert Nleft<50000
assert 2*R(-32).exp()/(1-R(-32).exp())<R('4e-14')
assert k*R(-60).exp()/(2*(1-R(-60).exp()))<R('1e-24')
s=json.loads(Path('mesh.json').read_text())
assert all(type(e)==int for e in s)
assert R(-64)<-32<-24<R(s[0])/1000 and (R(s[0])/1000).exp()<a
assert R(100)<R(s[-1])/1000<R(d['U'])-one/d['rate']
assert all(1<=b-u<=1000 for u,b in zip(s,s[1:]))
assert all(R(b-u)/1000<R('.351') and b-u<=350 for u,b in zip(s,s[1:]) if b>=0 and u<=35000)
vr=R('2.4')
vh=R('2.45')
xmin=(R(s[-1])/1000).exp()
right_lo=c-r*ell-kbeta*(5+r)*R(2)**(-1-be)*xmin**(-be)
right_hi=c+r*ah
dec=R('.55')
assert right_lo>vr and right_hi<vh
assert 1/vh-be>R('.15') and hi/vr-1+be < -dec
assert 1/(dec*one.exp())<1 and (2/(dec*one.exp()))**2<2
assert ell/vr+hi*ah/vr**2<2 and 4*ah/vr<5
assert ell/lo+2*ah/vr<10 and ell**2/lo**2+2*ah**2/vr**2<60
out=dict(Z_over_X=Z,q_error=qerr,g_error=gerr,gs_error=gserr,m_error=merr,f_forcing=forcing,
         delta_ell_error=de,delta_z=dz,Nleft=Nleft,dhat=dhat,right_lo=right_lo,right_hi=right_hi,
         right_decay=1/vh-be,Q_exponent=hi/vr-1+be,bb=ell/vr+hi*ah/vr**2,
         m2prime=4*ah/vr,cc_offset=ell/lo+2*ah/vr)
save('margins',out)
print(show(out))
