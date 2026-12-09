"""Geometry-free c-axis / in-plane test: R = [(1/rho0) drho/dT]_zz / [(1/rho0) drho/dT]_xx, with the T-linear rate's
angular profile from the lattice (profiles json) on the Nd-LSCO ADMR band and elastic rate (Grissonnanche et al.):
G_el = 8.6 + 63.8 |cos 2phi|^12 ps^-1.  Only the SHAPE of the T-linear rate enters (its size cancels).  Same model as
ramshaw_R/k4_profile.py.  usage: python3 -I r_prediction.py profiles.json"""
import sys, json, numpy as np
t=1.0; tp=-0.1364; tpp=0.0682; tz=0.0651; mu=-0.8243; N=160; Nz=24
k=(np.arange(N)+0.5)/N*2*np.pi-np.pi; kz=(np.arange(Nz)+0.5)/Nz*2*np.pi-np.pi
KX,KY,KZ=np.meshgrid(k,k,kz,indexing='ij'); dd=(np.cos(KX)-np.cos(KY))
E=(-2*t*(np.cos(KX)+np.cos(KY))-4*tp*np.cos(KX)*np.cos(KY)-2*tpp*(np.cos(2*KX)+np.cos(2*KY))-2*tz*np.cos(KX/2)*np.cos(KY/2)*np.cos(KZ)*dd**2-mu)
vx=np.gradient(E,k,axis=0); vz=np.gradient(E,kz,axis=2); W=np.exp(-(E/0.03)**2); c2=np.abs(np.cos(2*np.arctan2(KY,KX)))
Gel=8.6+63.8*c2**12
def R(Gin):
    s=[(W*v**2*Gin/Gel**2).sum()/(W*v**2/Gel).sum() for v in (vx,vz)]; return s[1]/s[0]
print(f"isotropic T-linear rate: R = {R(np.ones_like(c2)):.3f}")
for lab,(x,g) in json.load(open(sys.argv[1])).items():
    print(f"{lab:40s}  R = {R(np.interp(c2, np.array(x), np.array(g))):.3f}")
for a in (1,2,4): print(f"nodal-enhanced 1+{a}(1-|cos2phi|)^4: R = {R(1+a*(1-c2)**4):.3f}")
