"""Deterministic numerical checks. Run with Python 3 and NumPy."""
from itertools import combinations, product
from math import sqrt, cos, sin
import numpy as np

rng = np.random.default_rng(501495)


def subsets(n, k):
    return list(map(frozenset, combinations(range(n), k)))


def constant(n, k):
    m = min(k, n-k)
    M = m*(n-m)/n
    values = {1: 0}
    if n > 2:
        values[2] = .5
    if n > 2:
        values[n-1] = m*(n-1-m)/(n-1)
    return min(((M-r)/(2*(1-sqrt(s/n))), s) for s, r in values.items())


def graph_tests():
    count = local = 0
    worst = 0.
    for n in range(2, 10):
        e = np.ones(n)/sqrt(n)
        for k in range(1, n):
            M = k*(n-k)/n
            C, size = constant(n, k)
            states = subsets(n, k)
            # Build the matrix by pairwise symmetric differences.
            pairs = [(i,j,*sorted(a^b)) for i,a in enumerate(states)
                     for j,b in enumerate(states) if len(a^b)==2]
            i,j,p,q = np.array(pairs).T

            def rho(x):
                L = np.zeros((len(states),)*2)
                L[i,j] = x[p]*x[q]
                return np.linalg.eigvalsh(L)[-1]

            for s in range(1, n+1):
                x = np.r_[np.ones(s),np.zeros(n-s)]/sqrt(s)
                gap = M-rho(x)-C*np.sum((x-e)**2)
                assert gap >= -1e-11
                if s in (size,n):
                    assert abs(gap) < 1e-11
                count += 1
            for z in [*rng.random((24,n)), *rng.exponential(size=(12,n)),
                      *[np.r_[np.ones(n-1), t] for t in np.linspace(0,1,17)]]:
                x = z/np.linalg.norm(z)
                assert M-rho(x) >= C*np.sum((x-e)**2)-1e-11
                count += 1
            for v in rng.normal(size=(3,n)):
                v -= v.mean()
                v /= np.linalg.norm(v)
                h = 0.001
                avg = (rho(e*cos(h)+v*sin(h))+rho(e*cos(h)-v*sin(h)))/2
                err = abs((M-avg)/h**2 - 4*M*M/(n-1))
                assert err < 1e-5
                worst = max(worst, err)
                local += 1
    print(f'Graph inequalities: {count}. Local expansions: {local}. Max error: {worst:.2e}.')


def geometry_tests():
    # Build the full exterior action using site order and integer bit masks.
    # Complex conjugation swaps the two slots at every site.
    count = 0
    for n in range(1, 6):
        for p,q in product(range(n+1), repeat=2):
            r = max(0,p+q-n)
            a,b = p-r,q-r
            d = a+b
            K = .5+a*b/d if d else 0
            states = [sum(1<<(2*i) for i in I)+sum(2<<(2*i) for i in J)
                      for I in subsets(n,p) for J in subsets(n,q)]

            def conj(s):
                return sum((((s>>(2*i))&1)*2+((s>>(2*i+1))&1))<<(2*i)
                           for i in range(n))

            def real_part(coeff):
                out = {}
                for s,z in coeff.items():
                    sign = (-1)**sum((s>>(2*i))&3==3 for i in range(n))
                    out[s] = out.get(s,0)+z
                    out[conj(s)] = out.get(conj(s),0)+sign*z.conjugate()
                return out

            def ratio(x,w):
                out = {}
                for s,z in w.items():
                    for i in range(n):
                        if (s>>(2*i))&3 == 1:
                            j = s^(3<<(2*i))
                            out[j] = out.get(j,0)-x[i]*z
                return sum(abs(z)**2 for z in out.values())/sum(abs(z)**2 for z in w.values())

            for _ in range(5):
                x = rng.random(n)
                w = real_part({s:complex(*rng.normal(size=2)) for s in states})
                assert ratio(x/np.linalg.norm(x),w) <= K+1e-11
                count += 1
            x = np.r_[np.zeros(r),np.ones(d),np.zeros(n-r-d)]/sqrt(d) if d else np.eye(n)[0]
            mask = (1<<(2*r))-1
            active = {s:1j**r for s in states if s&mask==mask and s < (1<<(2*(r+d)))
                      and all(((s>>(2*i))&3) in (1,2) for i in range(r,r+d))}
            if (n,p,q) in [(5,2,3),(4,2,3),(3,2,3),(4,3,3),(4,4,4)]:
                print("Exterior example",n,p,q,r,K,ratio(x,real_part(active)))
            assert abs(ratio(x,real_part(active))-K)<1e-11
            count += 1
    print(f'Exterior action: {count} (including equality cases).')


if __name__ == '__main__':
    graph_tests()
    geometry_tests()
