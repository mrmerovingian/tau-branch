"""Scale and exterior-only null test. No images, fitted data or interior solver."""
from math import sqrt, pi, asin, isclose
from pathlib import Path
import json,sys
# Planck 2018 VI, table 2, TT,TE,EE+lowE+lensing+BAO, flat LCDM.
H0, Omega_L = 67.66, 0.6889
mpc_km = 3.0856775814913673e19
year_s = 365.25 * 86400
scale_ly = mpc_km / (H0*sqrt(3*Omega_L)*year_s)
# Kottler exterior in units m=1, lambda=Lambda*m^2, R=r_obs/m>3.
# For fixed static observers the maximum of F(r)/r^2 occurs at r=3.
rows = []
for lam in (1e-12, .001, .01, .04):
    def F(r):
        return 1-2/r-lam*r*r/3
    for R in (4., 6., 10., 30.):
        if F(R)<=0:
            continue
        low,high=2.8,3.3
        # Numerical check using the extremum of the effective potential.
        V=lambda r: F(r)/r**2
        for _ in range(70):
            a=(2*low+high)/3
            b=(low+2*high)/3
            if V(a)>V(b):high=b
            else:low=a
        rph=(low+high)/2
        q=V(R)/V(rph)
        expected=27*F(R)/(R*R*(1-9*lam))
        assert abs(rph-3)<1e-6 and 0<q<1 and isclose(q,expected,rel_tol=3e-14)
        rows.append(dict(lambda_m2=lam,R_over_m=R,rph_over_m=rph,
                         angular_radius_deg=asin(sqrt(q))*180/pi))
payload=dict(assumptions="Flat LCDM for scale only. Synthetic static Kottler observers outside 3m for angle.",
    sources=["https://arxiv.org/pdf/1807.06209#page=16","https://arxiv.org/pdf/1804.04898#page=4"],
    H0_km_s_Mpc=H0,Omega_L=Omega_L,length_lightyears=scale_ly,
    length_at_cap_x_half_G2_lightyears=scale_ly*1.166241926047327,synthetic_angles=rows)
path=Path(__file__).with_suffix('.json')
if '--write' in sys.argv:
    path.write_text(json.dumps(payload,indent=2)+'\n')
else:
    stored=json.loads(path.read_text())
    assert isclose(stored['length_lightyears'],scale_ly,rel_tol=1e-12)
    assert len(stored['synthetic_angles'])==len(rows)
    for a,b in zip(stored['synthetic_angles'],rows):
        assert abs(a['angular_radius_deg']-b['angular_radius_deg'])<1e-10
print(scale_ly,len(rows),"synthetic static observers")
