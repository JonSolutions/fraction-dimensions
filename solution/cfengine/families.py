import numpy as np
from scipy.special import zeta

class Family:
    def __init__(self, spec, head_limit=70):
        self.spec=spec; self.kind=spec["kind"]; self.head=[]; self.tail=None
        if self.kind=="finite":
            self.head=[int(x) for x in spec["values"]]
        elif self.kind=="ap":
            a,d=int(spec["first"]),int(spec["step"])
            n=a
            while n<=head_limit:
                self.head.append(n); n+=d
            self.tail=("ap",n,d)
        elif self.kind=="square":
            m,dm,off=int(spec["m0"]),int(spec["mstep"]),int(spec["offset"])
            while m*m+off<=head_limit:
                self.head.append(m*m+off); m+=dm
            self.tail=("square",m,dm,off)
        else: raise ValueError("bad family")

    def tail_sum(self,t,x):
        if self.tail is None: return 0.0
        if self.tail[0]=="ap":
            _,a,d=self.tail
            return d**(-t)*zeta(t,(a+x)/d)
        _,m0,dm,off=self.tail
        q=m0/dm; c=(off+x)/(dm*dm)
        acc=0.0
        # (dm^2)^-t * sum (j+q)^-2t (1+c/(j+q)^2)^-t
        coeff=1.0
        for p in range(28):
            if p==0: coeff=1.0
            elif p>0: coeff*=(-t-(p-1))/p
            term=coeff*(c**p)*zeta(2*t+2*p,q)
            acc+=term
            if p>8 and abs(term)<2e-15*max(1.0,abs(acc)): break
        return dm**(-2*t)*acc
