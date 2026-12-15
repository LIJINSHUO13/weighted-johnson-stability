"""Recompute the numerical tables and figure. Only NumPy is required."""
from math import sqrt, sin, cos
from itertools import combinations
import numpy as np
from verify import constant


def problem(n,k):
    states = list(map(frozenset, combinations(range(n),k)))
    pos = {s:i for i,s in enumerate(states)}
    i,j,a,b = np.array([(idx,pos[(s-{p})|{q}],p,q)
                        for idx,s in enumerate(states)
                        for p in s for q in set(range(n))-s]).T
    M = k*(n-k)/n
    e = np.ones(n)/sqrt(n)

    def rho(x):
        L = np.zeros((len(states),len(states)))
        L[i,j] = x[a]*x[b]
        return np.linalg.eigvalsh(L)[-1]

    def quotient(s,t=0.):
        x = np.r_[np.ones(s),np.full(n-s,t)]
        x /= np.linalg.norm(x)
        if t == 1:
            return 4*M*M/(n-1)
        return (M-rho(x))/np.sum((x-e)**2)
    return rho,quotient


if __name__=='__main__':
    print('Table 1: n k Q1 Q2 Q(n-1) C* support')
    for n,k in [(6,2),(6,3),(10,4),(12,6)]:
        rho,Q = problem(n,k)
        row = [Q(s) for s in (1,2,n-1)]
        C,s = constant(n,k)
        assert abs(min(row)-C)<1e-10
        print(n,k,*[f'{x:.6f}' for x in row+[C]],s)
    rho,Q = problem(6,2)
    print('Table 2: h estimate absolute_error ratio')
    e = np.ones(6)/sqrt(6)
    v = np.array([1,-1,0,0,0,0])/sqrt(2)
    last = None
    for h in [.2,.1,.05,.025,.0125]:
        avg = sum(rho(e*cos(h)+sign*v*sin(h)) for sign in (-1,1))/2
        est = (4/3-avg)/h**2
        err = abs(est-64/45)
        print(f'{h:.4f} {est:.8f} {err:.4e}', '-' if last is None else f'{last/err:.4f}')
        last = err
    print('Figure 1: coordinates by support')
    for s in [1,2,5]:
        print(s,' '.join(f'({t:.3f},{Q(s,t):.8f})' for t in np.linspace(0,1,41)))
