"""Direct coverage check of the Schneider index in the plane, independent of the s_T formula.

c(S) = min{lam >= 0 : S + lam conv S = (1+lam) conv S}. S is a finite union of convex polygons P_j, so
S + lam conv S is the union of the convex polygons P_j + lam conv S. We sample a fine grid of (1+lam) conv S and look
for a grid point outside every piece. A miss proves c(S) > lam (the point is a witness, checked exactly with fractions).
"All grid points covered" is evidence only, so each case prints the largest lam with a witnessed miss and the
predicted value; a case passes when a miss is witnessed just below the prediction and no miss is seen at it.
"""
from fractions import Fraction as Fr
import numpy as np


def hull(pts):
    pts = sorted(set(pts))
    if len(pts) <= 2:
        return pts
    def cross(o, a, b):
        return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])
    lo, up = [], []
    for p in pts:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0:
            lo.pop()
        lo.append(p)
    for p in reversed(pts):
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0:
            up.pop()
        up.append(p)
    return lo[:-1] + up[:-1]


def msum(P, Q):
    return hull([(p[0]+q[0], p[1]+q[1]) for p in P for q in Q])


def scale(P, s):
    return [(s*p[0], s*p[1]) for p in P]


def inside_np(P, X, Y, tol):
    """Points (X,Y) inside convex polygon P (ccw), with tolerance tol (positive = shrink)."""
    P = [(float(a), float(b)) for a, b in P]
    ok = np.ones(X.shape, bool)
    if len(P) == 1:
        return (np.abs(X-P[0][0]) <= -tol) & (np.abs(Y-P[0][1]) <= -tol)
    if len(P) == 2:  # segment: never contains a 2-D grid point robustly
        return np.zeros(X.shape, bool)
    for i in range(len(P)):
        (x0, y0), (x1, y1) = P[i], P[(i+1) % len(P)]
        nrm = ((x1-x0)**2 + (y1-y0)**2) ** 0.5
        ok &= ((x1-x0)*(Y-y0) - (y1-y0)*(X-x0)) / nrm >= tol
    return ok


def inside_exact(P, x):
    if len(P) == 1:
        return P[0] == x
    if len(P) == 2:
        (a, b) = P
        cr = (b[0]-a[0])*(x[1]-a[1]) - (b[1]-a[1])*(x[0]-a[0])
        return cr == 0 and min(a[0], b[0]) <= x[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= x[1] <= max(a[1], b[1])
    for i in range(len(P)):
        a, b = P[i], P[(i+1) % len(P)]
        if (b[0]-a[0])*(x[1]-a[1]) - (b[1]-a[1])*(x[0]-a[0]) < 0:
            return False
    return True


def missed(pieces, lam, N=500):
    """A witnessed point of (1+lam)H outside every piece + lam H, or None."""
    H = hull([p for P in pieces for p in P])
    big = scale(H, 1+lam)
    cover = [msum(P, scale(H, lam)) for P in pieces]
    xs = [float(p[0]) for p in big]; ys = [float(p[1]) for p in big]
    gx = np.linspace(min(xs), max(xs), N); gy = np.linspace(min(ys), max(ys), N)
    X, Y = np.meshgrid(gx, gy)
    inbig = inside_np(big, X, Y, 1e-9)
    cov = np.zeros(X.shape, bool)
    for C in cover:
        cov |= inside_np(C, X, Y, -1e-9)
    cand = np.argwhere(inbig & ~cov)
    for (i, j) in cand[:50]:
        x = (Fr(X[i, j]).limit_denominator(10**9), Fr(Y[i, j]).limit_denominator(10**9))
        if inside_exact(big, x) and not any(inside_exact(C, x) for C in cover):
            return x
    return None


V = [(Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(0), Fr(1))]
T = hull(V)


def report(name, pieces, pred, below=Fr(1, 50)):
    m_below = missed(pieces, pred - below)
    m_at = missed(pieces, pred)
    m_above = missed(pieces, pred + Fr(1, 1000))
    ok = m_below is not None and m_at is None and m_above is None
    print("%-44s pred %-8s miss at pred-1/50: %-5s miss at pred: %-5s miss at pred+1/1000: %-5s %s" % (
        name, pred, m_below is not None, m_at is not None, m_above is not None, "PASS" if ok else "FAIL"))
    return ok


allok = True
# V + segment of length l (horizontal), s = l: index (2-l)/(1+l) when l <= 1/2
for l, pred in [(Fr(1, 4), Fr(7, 5)), (Fr(1, 2), Fr(1))]:
    seg = [(Fr(0), Fr(0)), (l, Fr(0))]
    allok &= report("V + [0,%s]e1" % l, [msum([v], seg) for v in V], pred)
# V + tT with t = 1: index (2-1)/(1+1) = 1/2 < n-1
allok &= report("V + T (below n-1)", [msum([v], T) for v in V], Fr(1, 2))
# strictness: A = V + T/5 (index 3/2), B = {0, e1/10} (index 1); A + B = V + T/5 + {0, e1/10}
# prediction from the V + B' formula with B' = T/5 + [0, e1/10], s = 3/10: (2 - 3/10)/(1 + 3/10) = 17/13 < 3/2
pieces = [msum([(v[0]+b, v[1])], scale(T, Fr(1, 5))) for v in V for b in (Fr(0), Fr(1, 10))]
allok &= report("V + T/5 + {0,e1/10} (strict, 17/13 < 3/2)", pieces, Fr(17, 13))
allok &= report("A = V + T/5 alone (index 3/2)", [msum([v], scale(T, Fr(1, 5))) for v in V], Fr(3, 2))
# attained at t = n-1 = 1: A = {(0,0),(1,0)} (index 1), B = V + T (index 1/2); u = (0,1) exposes one vertex of T
A = [(Fr(0), Fr(0)), (Fr(1), Fr(0))]
pieces = [msum([(a[0]+v[0], a[1]+v[1])], T) for a in A for v in V]
allok &= report("{0,e1} + (V + T) (attained, index 1)", pieces, Fr(1))
print("ALL PASS" if allok else "NOT ALL PASS")
