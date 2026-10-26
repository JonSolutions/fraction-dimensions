import json, math, sys
import numpy as np
import mpmath as mp
from scipy.optimize import brentq
from scipy.special import zeta
from numpy.polynomial.legendre import leggauss

M=38; J=20; HEAD=110

def nodes(n=M):
    k=np.arange(n)
    return (1.0-np.cos(np.pi*k/(n-1)))/2.0

def bary_weights(xs):
    n=len(xs);w=np.ones(n);w[1::2]=-1.0;w[[0,-1]]*=0.5;return w

def interp_row(y,xs,w):
    j=np.where(np.abs(xs-y)<2e-15)[0]
    if len(j):
        r=np.zeros(len(xs));r[j[0]]=1;return r
    t=w/(y-xs);return t/t.sum()

_D_CACHE={}
def taylor_matrix(xs,J):
    key=(len(xs),J)
    if key in _D_CACHE:return _D_CACHE[key]
    n=len(xs)
    with mp.workdps(90):
        V=mp.matrix(n,n)
        for i,x in enumerate(xs):
            xx=mp.mpf(str(float(x)));v=mp.mpf(1)
            for j in range(n):V[i,j]=v;v*=xx
        Vi=mp.inverse(V)
        D=np.array([[float(Vi[j,k]) for k in range(n)] for j in range(J+1)],dtype=float)
    _D_CACHE[key]=D
    return D

class Fam:
    def __init__(self,spec):
        self.kind=spec['kind'];self.head=[];self.tail=None
        if self.kind=='finite': self.head=list(map(int,spec['values']))
        elif self.kind=='ap':
            a,d=int(spec['first']),int(spec['step']);n=a
            while n<=HEAD:self.head.append(n);n+=d
            self.tail=('ap',n,d)
        elif self.kind=='square':
            m,dm,off=int(spec['m0']),int(spec['mstep']),int(spec['offset'])
            while m*m+off<=HEAD:self.head.append(m*m+off);m+=dm
            self.tail=('square',m,dm,off)
        else: raise ValueError
    def tail_sum(self,t,x):
        if self.tail is None:return 0.0
        if self.tail[0]=='ap':
            _,a,d=self.tail; return d**(-t)*zeta(t,(a+x)/d)
        _,m0,dm,off=self.tail;q=m0/dm;c=(off+x)/(dm*dm);acc=0.0;coeff=1.0
        for p in range(36):
            if p: coeff*=(-t-(p-1))/p
            term=coeff*c**p*zeta(2*t+2*p,q);acc+=term
            if p>10 and abs(term)<3e-16*max(1.0,abs(acc)):break
        return dm**(-2*t)*acc

def edge_matrix(fam,s,xs,bw,D):
    n=len(xs);B=np.zeros((n,n));rows={d:[interp_row(1/(d+x),xs,bw) for x in xs] for d in fam.head}
    for i,x in enumerate(xs):
        row=np.zeros(n)
        for d in fam.head:row+=(d+x)**(-2*s)*rows[d][i]
        if fam.tail is not None:
            T=np.array([fam.tail_sum(2*s+j,x) for j in range(D.shape[0])]);row+=T@D
        B[i]=row
    return B

def assemble(case,s,details=False):
    q=case['states'];xs=nodes();bw=bary_weights(xs);D=taylor_matrix(xs,J);A=np.zeros((q*M,q*M));mats=[]
    for e in case['edges']:
        B=edge_matrix(Fam(e['family']),s,xs,bw,D);mats.append(B);i,j=e['src'],e['dst'];A[i*M:(i+1)*M,j*M:(j+1)*M]+=B
    return (A,mats) if details else A

def dominant(A):
    vals,vr=np.linalg.eig(A);k=int(np.argmax(np.abs(vals)));rho=float(np.real(vals[k]));r=np.real(vr[:,k]);
    if r.sum()<0:r=-r
    vals2,vl=np.linalg.eig(A.T);j=int(np.argmin(np.abs(vals2-rho)));l=np.real(vl[:,j]);
    if np.dot(l,r)<0:l=-l
    l/=float(np.dot(l,r));return rho,l,r

def logrho(case,s):return float(np.log(dominant(assemble(case,s))[0]))
def solve(case):
    kinds={e['family']['kind'] for e in case['edges']};lo=.500001 if 'ap' in kinds else (.250001 if 'square' in kinds else .01)
    f=lambda s:logrho(case,s)
    if not (f(lo)>0 and f(.995)<0): raise ValueError('unbracketed')
    s=brentq(f,lo,.995,xtol=8e-13,rtol=8e-13)
    A,mats=assemble(case,s,True);rho,l,r=dominant(A);flux=[]
    for e,B in zip(case['edges'],mats):
        i,j=e['src'],e['dst'];flux.append(float(l[i*M:(i+1)*M]@(B@r[j*M:(j+1)*M])/rho))
    z=sum(flux);flux=[max(0,x/z) for x in flux];z=sum(flux);flux=[x/z for x in flux]
    h=8e-6;ly=-.5*(logrho(case,s+h)-logrho(case,s-h))/(2*h)
    return {'dimension':s,'lyapunov':ly,'edge_flux':flux}

if __name__=='__main__':
    data=json.load(sys.stdin); ans=[solve(c) for c in data] if isinstance(data,list) else solve(data);json.dump(ans,sys.stdout)
