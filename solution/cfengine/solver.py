import numpy as np
import mpmath as mp
from scipy.optimize import brentq
from .families import Family
from .collocation import nodes,bary_weights,interp_row

M=30; J=16; HEAD=70

_D_CACHE={}
def _taylor_matrix(xs,J):
    key=(len(xs),J)
    if key in _D_CACHE: return _D_CACHE[key]
    n=len(xs)
    with mp.workdps(90):
        V=mp.matrix(n,n)
        for i,x in enumerate(xs):
            xx=mp.mpf(str(float(x)))
            v=mp.mpf(1)
            for j in range(n):
                V[i,j]=v; v*=xx
        Vi=mp.inverse(V)
        D=np.array([[float(Vi[j,k]) for k in range(n)] for j in range(J+1)],dtype=float)
    _D_CACHE[key]=D
    return D

def _edge_matrix(fam,s,xs,bw,D):
    n=len(xs); B=np.zeros((n,n))
    rows={d:[interp_row(1.0/(d+x),xs,bw) for x in xs] for d in fam.head}
    for i,x in enumerate(xs):
        row=np.zeros(n)
        for d in fam.head:
            row+=(d+x)**(-2*s)*rows[d][i]
        if fam.tail is not None:
            T=np.array([fam.tail_sum(2*s+j,x) for j in range(D.shape[0])])
            row += T @ D
        B[i]=row
    return B

def _assemble(case,s,return_edges=False):
    q=int(case["states"]); xs=nodes(M); bw=bary_weights(M); D=_taylor_matrix(xs,J)
    mats=[]; A=np.zeros((q*M,q*M))
    for e in case["edges"]:
        B=_edge_matrix(Family(e["family"],HEAD),s,xs,bw,D)
        mats.append(B)
        i,j=int(e["src"]),int(e["dst"])
        A[i*M:(i+1)*M,j*M:(j+1)*M]+=B
    return (A,mats) if return_edges else A

def _dominant(A):
    vals,vr=np.linalg.eig(A)
    k=int(np.argmax(np.abs(vals))); rho=float(np.real(vals[k])); r=np.real(vr[:,k])
    if r.sum()<0:r=-r
    vals2,vl=np.linalg.eig(A.T)
    j=int(np.argmin(np.abs(vals2-rho))); l=np.real(vl[:,j])
    if np.dot(l,r)<0:l=-l
    den=float(np.dot(l,r)); l=l/den
    return rho,l,r

def _logrho(case,s):
    rho,_,_=_dominant(_assemble(case,s)); return float(np.log(rho))

def solve_case(case):
    f=lambda s:_logrho(case,s)
    kinds={e["family"]["kind"] for e in case["edges"]}
    if "ap" in kinds:
        lo=0.500001
    elif "square" in kinds:
        lo=0.250001
    else:
        lo=0.03
    s=brentq(f,lo,0.995,xtol=3e-12,rtol=3e-12,maxiter=100)
    A,mats=_assemble(case,s,True); rho,l,r=_dominant(A)
    flux=[]
    for e,B in zip(case["edges"],mats):
        i,j=int(e["src"]),int(e["dst"])
        li=l[i*M:(i+1)*M]; rj=r[j*M:(j+1)*M]
        flux.append(float(li @ (B @ rj) / rho))
    z=sum(flux); flux=[max(0.0,x/z) for x in flux]; z=sum(flux); flux=[x/z for x in flux]
    h=2e-5
    lyap=-0.5*(_logrho(case,s+h)-_logrho(case,s-h))/(2*h)
    return {"dimension":f"{s:.15f}","lyapunov":f"{lyap:.15f}","edge_flux":[f"{x:.15f}" for x in flux]}

def log_rho(case, s):
    return _logrho(case, float(s))
