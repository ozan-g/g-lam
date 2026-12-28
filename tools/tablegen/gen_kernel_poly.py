"""Polynomial coefficients of include/glam/kernel.hpp: kR, kA (time of flight) and kL (logarithm).

Chebyshev interpolation at 50 digits, converted to monomials and rounded to double; each line is printed
with the largest relative error of the rounded polynomial on 302 points.

Usage: python gen_kernel_poly.py           prints the three arrays
       python gen_kernel_poly.py --check   compares them with kernel.hpp
"""
import re
import sys
from pathlib import Path

from mpmath import asin, asinh, cos, log, mp, mpf, pi, sqrt

mp.dps = 50


def R(Q):  # (asin(s) - s sqrt(1 - Q)) / (Q s), s = sqrt(Q); asinh for Q < 0
    if abs(Q)<mpf('1e-8'): return mpf(2)/3+Q/5+3*Q*Q/28
    if Q>0: s=sqrt(Q); return (asin(s)-s*sqrt(1-Q))/(Q*s)
    s=sqrt(-Q); return (s*sqrt(1-Q)-asinh(s))/(-Q*s)


def A(z):  # asin(s) / s, z = s^2
    if z<mpf('1e-20'): return mpf(1)
    s=sqrt(z); return asin(s)/s


def L(z):  # atanh(s) / s, z = s^2
    if z<mpf('1e-20'): return mpf(1)
    s=sqrt(z); return log((1+s)/(1-s))/2/s


def fit(f,a,b,n):
    a,b=mpf(a),mpf(b); N=n+1
    xs=[cos(pi*(k+mpf(1)/2)/N) for k in range(N)]
    fs=[f((a+b)/2+(b-a)/2*x) for x in xs]
    c=[2/mpf(N)*sum(fs[k]*cos(j*pi*(k+mpf(1)/2)/N) for k in range(N)) for j in range(N)]; c[0]/=2
    # chebyshev -> monomial in t, then t=(2z-a-b)/(b-a)
    T=[[mpf(1)],[mpf(0),mpf(1)]]
    for j in range(2,N):
        p=[mpf(0)]+[2*q for q in T[-1]]
        for i,q in enumerate(T[-2]): p[i]-=q
        T.append(p)
    m=[mpf(0)]*N
    for j in range(N):
        for i,q in enumerate(T[j]): m[i]+=c[j]*q
    al,be=2/(b-a),-(a+b)/(b-a)
    out=[mpf(0)]
    for q in reversed(m):
        new=[mpf(0)]*(len(out)+1)
        for i,o in enumerate(out): new[i]+=be*o; new[i+1]+=al*o
        new[0]+=q; out=new
    out=out[:N]
    err=max(abs(sum(q*z**i for i,q in enumerate([mpf(float(o)) for o in out]))/f(z)-1) for z in [a+(b-a)*mpf(k)/301 for k in range(302)])
    return out,err


def main():
    hdr = (Path(__file__).resolve().parents[2] / "include/glam/kernel.hpp").read_text()
    ok = True
    for name, f, a, b, n in (("kR", R, "-0.3", "0.3", 19), ("kA", A, "0", "0.5", 19), ("kL", L, "0", "0.0296", 7)):
        c, e = fit(f, a, b, n)
        v = [float(q) for q in c]
        print(f"// {name} deg {n} rel err {mp.nstr(e, 3)}")
        if "--check" in sys.argv:
            h = re.search(name + r"\[\d+\] = \{([^}]*)\}", hdr)[1]
            same = [float(q) for q in h.split(",")] == v
            ok &= same
            print(name, "matches kernel.hpp" if same else "DIFFERS from kernel.hpp")
        else:
            print(f"inline constexpr double {name}[{n + 1}] = {{{', '.join(map(repr, v))}}};")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
