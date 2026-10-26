import numpy as np


def nodes(n=18):
    k = np.arange(n)
    return (1.0 - np.cos(np.pi * k / (n - 1))) / 2.0


def bary_weights(n=18):
    w = np.ones(n)
    w[1::2] = -1.0
    w[[0, -1]] *= 0.5
    return w


def interp_row(y, xs, w):
    j = np.where(np.abs(xs-y) < 1e-15)[0]
    if len(j):
        r = np.zeros(len(xs)); r[j[0]] = 1.0; return r
    t = w / (y-xs)
    return t / t.sum()
