"""Export conservative decimal bounds and recheck the public certificate."""
from constants import *

doc=json.loads(Path('matrix_bounds.json').read_text())
center=json.loads(Path('center.json').read_text())
def get(name):return R(doc[name])

def decimal_bound(x,digits,upper=True):
    """Outward conversion with an extra decimal ulp, checked by Arb."""
    assert x.is_finite()
    unit=10**digits
    y=(x if upper else -x)*unit
    n=int(y.upper().ceil().unique_fmpz())+1
    if not upper:n=-n
    sign='-' if n<0 else ''
    i,j=divmod(abs(n),unit)
    s=f'{sign}{i}.{j:0{digits}d}'
    assert (R(s)>x if upper else R(s)<x)
    return s

radius='1.3e-16'
r=R(radius)
rstar='1e-6'
rs=R(rstar)
assert get('rstar').contains(rs) and 0<r<rs
c=R(center['c'])
vm=R(center['Vmin'])-rs*ah
lmin=c-2-rs*lh
gap=1/(c+rs*lh)-be
assert vm>0 and lmin>0 and gap>0
assert get('Z1').overlaps(sum(get(t) for t in ('Zfinite','Zsmooth','Zlog','Zleft','Zright')))
assert get('Y').overlaps(get('Ylocal')) and get('Y')<get('A')*R(center['F'])
parts={
    'Z1_finite':decimal_bound(get('Zfinite'),24),
    'Z1_truncation_tail':decimal_bound(get('Zsmooth'),24),
    'Z1_exterior_or_weight_tail':decimal_bound(get('Zleft')+get('Zright'),24),
    'Z1_nonlocal_hilbert':decimal_bound(get('Zlog'),24),
}
z0=decimal_bound(get('Z0'),48)
z1=decimal_bound(R(z0)+sum(map(R,parts.values())),22)
y=decimal_bound(get('Y'),34)
z2=decimal_bound(get('Z2'),15)
lo=decimal_bound(c-lh*r,23,False)
hi=decimal_bound(c+lh*r,23)
assert 0<R(y)<R('1e-14') and 0<R(z1)<R('.55') and R(z2)>0
assert R(z0)>0 and all(R(t)>0 for t in parts.values())
assert R(z1)>get('Z0')+get('Z1')
assert R(lo)<c-lh*r and c+lh*r<R(hi)
assert R(hi)-R(lo)<R('1e-12')
p=R(y)+(R(z1)-1)*r+R(z2)*r*r
contraction=R(z1)+R(z2)*r
assert p<0 and contraction<1
invariants=dict(inf_V_lower=decimal_bound(vm,21,False),
    lambda_lower=decimal_bound(lmin,21,False),
    inverse_c_minus_beta_lower=decimal_bound(gap,21,False),
    r0_le_r_star=True)
assert all(R(t)>0 for t in list(invariants.values())[:3])
flags=dict(directed_rounding_used=True,no_unbounded_tail_dropped=True,
    hilbert_operator_rigorously_bounded=True,origin_singularity_rigorously_handled=True,
    far_field_tail_rigorously_bounded=True,whole_line_R_not_just_periodic_box=True)
cert=dict(branch='B1',banach_space='L^infinity(R, ds) with norm ess sup |W(s)|/omega(s), omega=exp(s)/(1+4 exp(2s))^(5/8)',
    Y0=y,Z0=z0,Z1_components=parts,Z1_total=z1,Z2=z2,r0=radius,r_star=rstar,
    c_enclosure=[lo,hi],domain_invariants=invariants,rigorous_flags=flags,
    p_r0_upper=decimal_bound(p,34),contraction_upper=decimal_bound(contraction,21),
    c_width_upper=decimal_bound(R(hi)-R(lo),25))
assert R(cert['p_r0_upper'])<0 and R(cert['contraction_upper'])<1
save('b1_cap_certificate',cert)
print(json.dumps(cert,indent=2))
