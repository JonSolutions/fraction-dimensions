"""A fast legacy approximation.

It was written for finite alphabets and later extended by truncating infinite
families.  It deliberately keeps that model: a production repair must preserve
the public API while replacing the uncontrolled approximation where needed.
"""
import numpy as np
from scipy.optimize import brentq
from .families import explicit_digits
from .collocation import nodes, bary_weights, interp_row


def _matrix(case, s, npts=18, cutoff=5000):
    q = case["states"]
    xs = nodes(npts); bw = bary_weights(npts)
    A = np.zeros((q*npts, q*npts), float)
    for e in case["edges"]:
        i, j = e["src"], e["dst"]
        for n in explicit_digits(e["family"], cutoff):
            for p, x in enumerate(xs):
                row = interp_row(1.0/(n+x), xs, bw)
                A[i*npts+p, j*npts:(j+1)*npts] += (n+x)**(-2*s)*row
    return A


def _rho(A):
    vals = np.linalg.eigvals(A)
    return float(np.max(np.abs(vals)))


def solve_case(case):
    f = lambda s: np.log(_rho(_matrix(case, s)))
    s = brentq(f, 0.05, 0.995, xtol=2e-11)
    A = _matrix(case, s)
    vals, vr = np.linalg.eig(A)
    k = int(np.argmax(np.abs(vals)))
    r = np.abs(vr[:, k].real)
    # Legacy reporting estimates edge mass from the right vector only.
    flux = []
    npts = len(r)//case["states"]
    for e in case["edges"]:
        flux.append(float(r[e["dst"]*npts:(e["dst"]+1)*npts].sum()))
    z = sum(flux) or 1.0
    flux = [x/z for x in flux]
    h = 2e-4
    lyap = -0.5*(f(s+h)-f(s-h))/(2*h)
    return {
        "dimension": f"{s:.15f}",
        "lyapunov": f"{lyap:.15f}",
        "edge_flux": [f"{x:.15f}" for x in flux],
    }

def log_rho(case, s):
    return float(np.log(_rho(_matrix(case, float(s)))))
