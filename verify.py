"""Exact checks accompanying the paper on compact Clifford-Klein forms.

The standard library suffices. Sections 2-4 concern the two incidence counts,
5-10 the Levi projection, 11-12 transitivity and density, and 13-15 the
common witness, higher-rank reductions and graph examples.
Polynomial variables are formal. Numerical examples use exact rational arithmetic.
The loops test the indicated sizes and ranges. They prove no general
existence, topological, asymptotic or group-theoretic statement.
"""
from fractions import Fraction as Q
from itertools import combinations, product


if not __debug__:
    raise SystemExit("Assertions must be enabled.")


class Poly:
    """Sparse polynomial over Q. A sorted tuple lists the factors of a monomial."""
    __slots__ = ("terms",)

    def __init__(self, x):
        if isinstance(x, dict):
            self.terms = {k: a for k, a in x.items() if a}
        elif isinstance(x, str):
            self.terms = {(x,): Q(1)}
        elif isinstance(x, Poly):
            self.terms = x.terms
        else:
            assert isinstance(x, (int, Q))
            self.terms = {(): Q(x)} if x else {}

    def __add__(self, other):
        d = self.terms.copy()
        for k, v in Poly(other).terms.items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -a for k, a in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        d = {}
        b = Poly(other).terms
        for k, u in self.terms.items():
            for l, v in b.items():
                z = tuple(sorted(k + l))
                d[z] = d.get(z, 0) + u * v
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        a = Poly(1)
        for _ in range(n):
            a = a * self
        return a

    def __eq__(self, other):
        return self.terms == Poly(other).terms

    def deriv(self, var):
        out = {}
        for k, a in self.terms.items():
            if var in k:
                j = k.index(var)
                out[k[:j] + k[j+1:]] = k.count(var) * a
        return Poly(out)

    def __repr__(self):
        return repr(self.terms)


def symbols(s):
    return tuple(Poly(x) for x in s.split())


def array(a, b, name):
    return [[Poly("%s_%d_%d" % (name, i, j)) for j in range(b)]
            for i in range(a)]


def mul(values):
    out = 1
    for v in values:
        out *= v
    return out


def dot(x, y):
    assert len(x) == len(y)
    return sum(a*b for a, b in zip(x, y))


def norm2(x):
    return dot(x, x)


def tr(a):
    assert len({len(row) for row in a}) == 1
    return [list(v) for v in zip(*a)]


def mm(a, b):
    bt = tr(b)
    return [[dot(x, y) for y in bt] for x in a]


def mv(a, x):
    return [dot(row, x) for row in a]


def plus(a, b, t=1):
    assert len(a) == len(b) and len(a[0]) == len(b[0])
    return [[x+t*y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def diag(v):
    return [[x if i == j else 0 for j in range(len(v))]
            for i, x in enumerate(v)]


def skew(n, prefix):
    x = array(n, n, prefix)
    return plus(x, tr(x), -1)


def det(a):
    """Small symbolic determinants via Laplace expansion."""
    n = len(a)
    assert all(len(row) == n for row in a)
    if n == 0:
        return 1
    return sum(((-1)**i)*x*det([r[:i]+r[i+1:] for r in a[1:]])
               for i, x in enumerate(a[0]) if x != 0)


def rank(a):
    a = [[Q(x) for x in r] for r in a]
    k = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(k, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        denom = a[k][j]
        a[k] = [x / denom for x in a[k]]
        for i in range(k+1, len(a)):
            c = a[i][j]
            if c:
                a[i] = [x-c*y for x, y in zip(a[i], a[k])]
        k += 1
    return k


def qmul(q, r):
    a, b, c, d = q
    w, x, y, z = r
    return [a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w]


def unit_vector(parameters):
    """Rational stereographic coordinates."""
    s = norm2(parameters)
    return [Q(2*x, 1+s) for x in parameters] + [Q(1-s, 1+s)]


def frame(u):
    """Return the remaining columns of an orthogonal frame starting with u."""
    assert norm2(u) == 1 and u[0] != 1
    w = [1-u[0]] + [-x for x in u[1:]]
    H = plus(diag([1]*len(u)), mm(tr([w]), [w]), -Q(1, 1-u[0]))
    assert tr(H)[0] == u and mm(tr(H), H) == diag([1]*len(u))
    return tr(H)[1:]


def null_slices():
    # In the graph chart, the boost acts by right multiplication on T
    # and a congruence on W. Test the symmetric part symbolically.
    m, r = symbols("m r")
    assert m+(r-1)-1 == (r+m)-2
    slices = 0
    for r, m in ((3, 1), (4, 1), (5, 1), (7, 1), (4, 4), (6, 10)):
        T, B = array(m, r, "T"), skew(r, "B")
        W = plus(B, mm(tr(T), T), Q(-1, 2))
        D = diag(array(1, r, "d")[0])
        Td = mm(T, D)
        Wd = mm(D, mm(W, D))
        assert Wd == plus(mm(D, mm(B, D)), mm(tr(Td), Td), Q(-1, 2))
        assert plus(plus(Wd, tr(Wd)), mm(tr(Td), Td)) == diag([0]*r)

        # Exact nonaxial slices, all coordinates nonzero. Independently
        # construct frames on the two different perpendicular hyperplanes.
        for t in (1, 2, 4):
            u = unit_vector([Q(1, 2*r)]*(r-1))
            v = unit_vector([Q(i+t, 4*r*r) for i in range(1, r)])
            pairs = sorted(zip(u, v), key=lambda pair: pair[1]/pair[0])
            u, v = map(list, zip(*pairs))
            rho = min(a/b for a, b in pairs)/2
            d = [rho*b/a for a, b in pairs]
            assert 0 < d[0] <= d[-1] < 1 and d == sorted(d)
            D = diag(d)
            assert mv(D, u) == [rho*x for x in v]
            E, F = frame(v), frame(u)
            assert all(dot(u, mv(D, e)) == 0 for e in E)
            restricted = mm(F, mm(D, tr(E)))
            assert abs(det(restricted))*rho == mul(d)
            assert rho**m * abs(det(mm(diag([rho]*(r-1)), restricted))) == (
                mul(d)*rho**(m+r-2))
            # The middle block is fixed and the outer blocks are reciprocal.
            boost = diag([1/x for x in d]+[1]*m+d)
            form = [[0]*(2*r+m) for _ in range(2*r+m)]
            for j in range(r):
                form[j][r+m+j] = form[r+m+j][j] = 1
            for j in range(m):
                form[r+j][r+j] = 1
            assert mm(tr(boost), mm(form, boost)) == form
            assert mul(boost[i][i] for i in range(len(boost))) == 1
            slices += 1
    assert slices == 18
    print("PASS  Witt graphs, boost isometries and %d rational slice determinants" % slices)


def positive_lines():
    r = Poly("r")
    p = r+1
    assert p-1 == r and p+r-1 == 2*r
    for r0 in (3, 5, 7):
        assert det(diag([-1]*(r0+1))) == 1
        assert det(skew(r0, "Z")) == 0
        T = array(1, r0, "T")
        D = diag(array(1, r0, "d")[0])
        K = skew(r0, "K")
        W = plus(K, mm(tr(T), T), Q(-1, 2))
        # Formal pairing of (u,1,w) with (v,TDv,DWDv).
        u = array(1, r0, "u")[0]
        v = array(1, r0, "v")[0]
        Dv, Du = mv(D, v), mv(D, u)
        inside = [t+i for t, i in zip(T[0], mv(tr(W), Du))]
        w = [-x for x in mv(D, inside)]
        assert dot(w, v)+dot(T[0], Dv)+dot(u, mv(D, mv(W, Dv))) == 0
        assert 2*dot(v, mv(D, mv(W, Dv)))+dot(T[0], Dv)**2 == 0
        assert det(D) == mul(D[i][i] for i in range(r0))
        # Independent coordinate Jacobian of (u,y) -> (u,-D y).
        # Only the product region is transformed. No derivative of the
        # parametrization t -> W(t) is assumed.
        y = array(1, r0, "y")[0]
        out = u+[-x for x in mv(D, y)]
        names = ["%s_0_%d" % (s, j) for s in ("u", "y") for j in range(r0)]
        J = [[f.deriv(k) for k in names] for f in out]
        assert det(J) == -det(D)
        # Difference of horizontal rows zero implies a pure skew difference.
        K2 = skew(r0, "K2")
        W2 = plus(K2, mm(tr(T), T), Q(-1, 2))
        diff = plus(W2, W, -1)
        assert plus(diff, tr(diff)) == [[0]*r0 for _ in range(r0)]
        assert dot(v, mv(K2, v)) == 0
    # In even size invertible skew examples show the multiplicity step
    # really uses odd parity.
    for n0 in (2, 4, 6, 8):
        J = [[0]*n0 for _ in range(n0)]
        for i in range(0, n0, 2):
            J[i][i+1], J[i+1][i] = 1, -1
        assert det(J) == 1
        assert plus(J, tr(J)) == [[0]*n0 for _ in range(n0)]
    print("PASS  positive-line pairing, product determinant and skew parity")


def central_dimensions():
    ell, u, k, e, m = symbols("ell u k e m")
    d = ell+u+k
    assert d-e-ell == u+(k-e)
    assert d-m-ell == u+(k-e)+(e-m)
    for u, k in product(range(6), repeat=2):
        for e in range(k+1):
            for m in range(e+1):
                assert (u+k <= m) == (u == 0 and k == e == m)
    # A nonprimitive sublattice can require finite index for a retraction.
    inc = [[2, 0], [0, 3], [2, 3]]
    ret = [[Q(1, 2), 0, 0], [0, Q(1, 3), 0]]
    assert mm(ret, inc) == diag([1, 1])
    assert all((6*x).denominator == 1 for row in ret for x in map(Q, row))
    assert rank(inc) == 2 and rank([[2, 4], [3, 6]]) == 1
    print("PASS  central rank constraints and rational retraction")


def cartan_transfer():
    # Scalar identities in each coordinate of the commuting logarithms.
    a, b, t, rad, c, h, error = symbols("A B t R c H err")
    assert -(a+b)+t*b == -(1-t)*b-a
    assert (rad+1)+rad == 2*rad+1
    assert h-(rad+1)+rad == h-1
    assert c*(h-error)-error == c*h-(1+c)*error
    assert c*(h+error)-c*error == c*h
    # Check the abelian boost paths as rational matrices, before taking logs.
    def boosts(pairs):
        ds = [Q(i, j) for i, j in pairs]
        return diag(ds+[1]+[1/x for x in ds])
    for n in range(1, 8):
        A = [(2*i+3, i+1) for i in range(n)]
        B = [(i+5, i+2) for i in range(n)]
        inv = lambda v: [(y, x) for x, y in v]
        g = mm(boosts(A), mm(boosts(B), boosts(B)))
        small = boosts(B)
        tail = mm(boosts(inv(B)), boosts(inv(A)))
        assert mm(g, tail) == small
    # In dimension three, scaling the upper right block preserves the
    # characteristic polynomial. The intertwiner is invertible for b != 0.
    v, w, x, y, z = symbols("v w x y z")
    r, s, f, b, p = symbols("r s f b p")
    # The polynomial identity also covers singular diagonal blocks.
    C = [[v, w, r], [x, y, s], [0, 0, z]]
    for scale in (p, 0, 1):
        T = [[v, w, scale*r], [x, y, scale*s], [0, 0, z]]
        assert det(plus(T, diag([f]*3), -1)) == (z-f)*((v-f)*(y-f)-w*x)
    V = diag([b, b, 1])
    assert mm(V, C) == mm([[v, w, b*r], [x, y, b*s], [0, 0, z]], V)
    print("PASS  Cartan descent, boost products and triangular block scaling")


def comm(a, b):
    return plus(mm(a, b), mm(b, a), -1)


def squaretrace(a, b):
    return sum(dot(i, j) for i, j in zip(a, tr(b)))


def symplectic():
    # Invariant trace pairing, bracket, and compact-dual block change.
    def off(X, sign):
        p, r = len(X), len(X[0])
        return ([[0]*p+row for row in X] +
                [[sign*x for x in row]+[0]*r for row in tr(X)])

    def blk(U, V):
        return ([r+[0]*len(V) for r in U]+[[0]*len(U)+r for r in V])

    for p, r in ((2, 1), (4, 3), (8, 4), (8, 7)):
        n = p+r
        X, Y = array(p, r, "X"), array(p, r, "Y")
        W = blk(skew(p, "U"), skew(r, "V"))
        x, y, xc, yc = off(X, 1), off(Y, 1), off(X, -1), off(Y, -1)
        assert tr(x) == x and tr(xc) == off([[-i for i in row] for row in X], -1)
        assert plus(comm(x, y), comm(xc, yc)) == diag([0]*n)
        assert mm(comm(W, x), diag([1]*p+[-1]*r)) == [
            [-z for z in row] for row in comm(W, xc)]
        assert squaretrace(comm(W, x), y) == squaretrace(W, comm(x, y))
        assert squaretrace(comm(W, x), y) == -squaretrace(x, comm(W, y))
        assert squaretrace(x, x) == 2*sum(norm2(row) for row in X)

    # Normal form for the nondegenerate skew operator (one arbitrary
    # positive frequency per block). Repeated frequencies are allowed.
    for n in (1, 2, 4):
        c = Poly("c")
        lambdas = [c+Poly("gap%d" % i) for i in range(n)]
        S = diag(lambdas*2)
        I = [[0]*(2*n) for _ in range(2*n)]
        for i in range(n):
            I[i][n+i], I[n+i][i] = -1, 1
        D = mm(I, S)
        assert mm(I, I) == diag([-1]*(2*n))
        assert mm(mm(tr(I), S), I) == S and mm(S, I) == D
        assert mm(tr(D), D) == mm(S, S)
        X = array(1, 2*n, "X")[0]
        assert norm2(mv(D, X))-c*dot(mv(S, X), X) == sum(
            v*(v-c)*(X[i]**2+X[i+n]**2) for i, v in enumerate(lambdas))
        v, y, dy = [array(1, n, name)[0] for name in ("v", "y", "dy")]
        zero = [0]*n
        lifted, moving = y+v, dy+zero
        omega = lambda a, b: dot(mv(D, a), b)
        assert omega(y+zero, moving) == 0
        assert omega(lifted, moving) == omega(zero+v, moving)
        assert omega(lifted, mv(D, lifted)) == norm2(mv(D, lifted))
        assert omega(lifted, moving) - norm2(mv(D, lifted)) == omega(
            lifted, [a-b for a, b in zip(moving, mv(D, lifted))])
        # Weighted Cauchy-Schwarz by a sum of squares, before normalizing v.
        assert (dot(mv(S, zero+v), zero+v)*dot(mv(S, y+zero), y+zero)
                - omega(zero+v, y+zero)**2 == sum(
                    lambdas[i]*lambdas[j]*(v[i]*y[j]-v[j]*y[i])**2
                    for i, j in combinations(range(n), 2)))
    # Dimension of a tangent intersection assuming the sum is full.
    # Equality across the family requires the top-degree argument in the text.
    l, g, h, d = symbols("dimL dimG dimH cd")
    assert l+h-g == l-(g-h)
    assert l+(g-d)-g == l-d
    print("PASS  compact dual, invariant bracket, symplectic lift and derivative signs")


def sphere_dual():
    # Arithmetic comparison in the introduction. The recurrence, not
    # this finite range, accounts for the full infinite diagonal.
    def divisor(q):
        return 1 << sum(j % 8 in (0, 1, 2, 4) for j in range(1, q+1))

    assert [divisor(q) for q in range(2, 8)] == [4, 4, 8, 8, 8, 8]
    assert all(divisor(q) > q+2 for q in range(8, 16))
    assert all(divisor(q+8) == 16*divisor(q) for q in range(152))
    assert [(q+2, q) for q in range(2, 160) if (q+2) % divisor(q) == 0] == [
        (4, 2), (8, 6)]

    # In the three exceptional representation dimensions, enumerate
    # the splittings satisfying the real dimension restriction of Section 12.
    candidates = []
    for n in (7, 8, 16):
        for r in range(3, n):
            p = n-r
            if p > r and (p & -p) >= r:
                candidates.append((p, r))
    assert candidates == [(4, 3), (12, 4)]
    p, r, t = symbols("p r t")
    # An invertible map cannot exchange eigenspaces of unequal dimensions.
    assert p+r-2*r == p-r
    # Dimension difference for sp(t+1) and sp(t), compared with 4t+3.
    assert (t+1)*(2*(t+1)+1)-t*(2*t+1) == 4*t+3
    # Check commutation of the left and right quaternionic scalars.
    # Solve the linear constraints on one complex or quaternionic block.
    e = diag([1]*4)
    left = [tr([qmul(u, b) for b in e]) for u in e[1:]]
    right = [tr([qmul(b, u) for b in e]) for u in e[1:]]
    for a in left:
        for b in right:
            assert comm(a, b) == diag([0]*4)
            assert mm(b, b) == diag([-1]*4)
    for actual, generators, dim in [(4, left, 4), (2, [[[0, -1], [1, 0]]], 2)]:
        B = array(actual, actual, "b")
        names = [next(iter(t.terms)) for row in B for t in row]
        rows = [[t.terms.get(j, 0) for j in names]
                for gen in generators for row in comm(gen, B) for t in row]
        assert rank(rows) == actual**2-dim
    # Write d = t+3. For t >= 0 these identities give the numerical
    # bounds dim su(d) >= 8 and dim sp(d) >= 21, both above dim sp(1).
    assert (t+3)**2-1-8 == t*(t+6)
    assert (t+3)*(2*(t+3)+1)-21 == t*(2*t+13)
    print("PASS  diagonal divisibility through q=159, exceptional dimensions and scalar commutants")


def layer_commutators():
    # Semidirect-product identities, with vector layer U_j/U_{j+1}.
    # In a vector semidirect product (a,X)(b,Y)=(a+Xb,XY).
    # Split g=(v,I)h in [g_i,g] and collect the v term twice.
    S, C = array(2, 2, "S"), array(2, 2, "C")
    v, a, b = [array(1, 2, name)[0] for name in ("v", "a", "b")]
    # C is the action of the projected commutator, written independently.
    add = lambda x, y: [l+r for l, r in zip(x, y)]
    sub = lambda x, y: [l-r for l, r in zip(x, y)]
    lhs = sub(add(a, mv(S, add(v, b))), mv(C, add(v, b)))
    rhs = add(mv(plus(S, C, -1), v), sub(add(a, mv(S, b)), mv(C, b)))
    assert lhs == rhs

    # Compute two full commutators as homogeneous affine matrices.
    # Include the action of the noncommuting linear parts on both translations.
    def affine(X, u):
        return [row + [x] for row, x in zip(X, u)] + [[0, 0, 1]]

    def affine_inverse(X, u):
        assert det(X) == 1
        Xi = [[X[1][1], -X[0][1]], [-X[1][0], X[0][0]]]
        return affine(Xi, [-x for x in mv(Xi, u)])

    t, z = symbols("upper lower")
    S, T = [[1, t], [0, 1]], [[1, 0], [z, 1]]
    left, left_inv = affine(S, a), affine_inverse(S, a)
    assert mm(left, left_inv) == diag([1]*3)

    def bracket(u):
        right, right_inv = affine(T, u), affine_inverse(T, u)
        assert mm(right_inv, right) == diag([1]*3)
        return mm(mm(left, right), mm(left_inv, right_inv))

    base, shifted = bracket(b), bracket(add(b, v))
    C = [row[:2] for row in base[:2]]
    assert [row[:2] for row in shifted[:2]] == C
    assert [shifted[i][2]-base[i][2] for i in range(2)] == mv(plus(S, C, -1), v)
    assert C != diag([1, 1])
    # Nonabelian example: upper triangular integral Heisenberg group.
    # Product and inverse in coordinates are checked against matrices.
    H = lambda t: [[1, t[0], t[2]], [0, 1, t[1]], [0, 0, 1]]
    f = lambda u, v: (u[0]+v[0], u[1]+v[1], u[2]+v[2]+u[0]*v[1])
    inv = lambda t: (-t[0], -t[1], t[0]*t[1]-t[2])
    u, v = symbols("x y z"), symbols("X Y Z")
    assert mm(H(u), H(v)) == H(f(u, v))
    assert mm(H(u), H(inv(u))) == diag([1]*3)
    assert f(f(f(u, v), inv(u)), inv(v)) == (0, 0, u[0]*v[1]-v[0]*u[1])
    print("PASS  affine commutator coefficient and Heisenberg layers")


def rank_one_formulas():
    # Center quotient, cancellation and class count. Variables are independent.
    ds, dh, dim, pr, x, t, err = symbols("ds dh dim pr x t err")
    assert (ds+dim)-(dh+pr)-(ds-dh) == dim-pr
    assert x+x+err-2*x == err
    assert x+t-x == t
    n, m, scale, C0, r1, r2 = symbols("n m scale C0 rem1 rem2")
    assert (n*scale+r1)*x+(m*scale+r2)*t-scale*(n*x+m*t) == r1*x+r2*t
    assert (n+m)*scale*C0 == (n*scale+m*scale)*C0
    # Deletion slack for q central axes (b in the paper), excess e and
    # extra deleted dimension. Up to three blocks of sizes two to five.
    h, q, e, extra = symbols("h q e extra")
    assert (h+e+2*q+extra)-(h+q) == e+q+extra
    for count in range(4):
        for vals in product(range(2, 6), repeat=count):
            for q, delta, extra in product(range(4), repeat=3):
                deleted = sum(vals)+delta+2*q+extra
                available = sum(vals)+q
                assert (deleted <= available) == (q == delta == extra == 0)
    print("PASS  Cartan sums, center quotient, deletion slack")


def selection():
    # R(x)=L^t diag(w_+) L x. Check the defining identity symbolically.
    A = array(5, 3, "L")
    x = array(1, 3, "x")[0]
    w = array(1, 5, "wt")[0]
    Ax = mv(A, x)
    R = mv(tr(A), mv(diag(w), Ax))
    assert dot(R, x) == sum(c*b**2 for c, b in zip(w, Ax))
    z, h = symbols("z h")
    assert (z-h)*z-(z-h)**2 == (z-h)*h
    # Five choices of matrix and ray, with all 168 nonzero integer pairs
    # in [-6,6]^2 for each. Check positivity for each pair. A supporting
    # basis is required at some pair per ray, not at every pair.
    samples = 0
    for forms, cones in [
        ([[1, 0], [0, 1], [1, -1]], [[1, 1, 1], [2, 1, 2]]),
        ([[1, 0], [2, 0], [0, 1], [0, 3]], [[3, 1, 4, 5], [1, 2, 1, 4]]),
        ([[1, 0], [0, 1], [1, 1], [1, -1]], [[1, 2, 4, 1]])]:
        for c in cones:
            found = False
            for u in product(range(-6, 7), repeat=2):
                if not any(u):
                    continue
                y = mv(forms, u)
                a = list(map(abs, y))
                nearest = [Q(dot(c, a)*s, norm2(c)) for s in c]
                w = [r-s for r, s in zip(a, nearest)]
                assert dot(w, c) == 0 and dot(w, a) == norm2(w) > 0
                lx = [max(t, 0)*s for s, t in zip(y, w)]
                assert dot(mv(tr(forms), lx), u) > 0
                for J in combinations([i for i, s in enumerate(w) if s > 0], 2):
                    if det([forms[j] for j in J]) != 0:
                        assert any(s > 0 and i not in J for i, s in enumerate(c))
                        found = True
                samples += 1
            assert found
    # Test positive block entries 1,2 and weights -2 through 2 in sizes
    # one through four, subject to the orthogonality equation.
    for n in range(1, 5):
        for a in product((1, 2), repeat=n):
            for w in product(range(-2, 3), repeat=n):
                if dot(a, w) == 0:
                    assert sum(i <= 0 for i in w) >= 1
                    if sum(i <= 0 for i in w) == 1:
                        assert n == 1 or min(w) < 0
    assert samples == 840
    print("PASS  folded projections (%d samples), one supporting basis per ray" % samples)


def gluing():
    # Exhaust the partitions on one to five active coordinates and all
    # representative choices. Selected weights range from 1 to 3, the rest
    # from -2 to 0. The implications below assume positive class sums.
    def parts(n):
        if n == 0:
            yield ()
        else:
            for p in parts(n-1):
                yield p+((n-1,),)
                for j in range(len(p)):
                    yield p[:j]+(p[j]+(n-1,),)+p[j+1:]
    counts = []
    for n in range(1, 6):
        count = 0
        for classes in parts(n):
            count += 1
            mat = [[int(i in c) for i in range(n)] for c in classes]
            assert rank(mat) == len(classes)
            for I in product(*classes):
                assert [[col[i] for i in I] for col in mat] == diag([1]*len(I))
                for w in product(*[(1, 2, 3) if i in I else (-2, -1, 0)
                                   for i in range(n)]):
                    sums = mv(mat, w)
                    if min(sums) > 0:
                        assert all(w[i] > sum(-w[j] for j in c if i != j)
                                   for i, c in zip(I, classes))
                        assert dot(w, mv(tr(mat), list(range(1, len(I)+1)))) > 0
        counts.append(count)
    # Independent Stirling recurrence for coverage of the partition loop.
    row = [1]
    for num in counts:
        row = [0]+[row[k-1]+k*(row+[0])[k] for k in range(1, len(row)+1)]
        assert sum(row) == num
    assert counts == [1, 2, 5, 15, 52]
    a, b, eps, eta, T = symbols("wi other eps eta T")
    assert (a*T+(1-eta)*T*b-eps*(1-eta)*T ==
            T*(a+b-eps)+T*eta*(eps-b))
    # Opposite choices of which factor to keep can work for distinct
    # stabilizers. The two inequalities share the diagonal generator.
    for w in ([1, 0], [0, 1]):
        assert dot(w, [1, 1]) == 1
    assert not any(all(dot(w, v) for w in diag([1, 1])) for v in diag([1, 1]))
    print("PASS  common diagonal supports, all partitions through 5, counting signs")


def group_manifold():
    t, s, m = symbols("t s m")
    U = lambda x: [[1, x], [0, 1]]
    V = lambda x: tr(U(x))
    I = diag([1, 1])
    for M in (U, V):
        assert det(M(t)) == 1
        assert mm(M(t), M(s)) == M(t+s)
        assert mm(M(t), M(-t)) == I
        assert mm(mm(mm(M(t), I), M(-t)), I) == I
        assert (m+1)*t == m*t+t
    u, v = plus(U(1), I, -1), plus(V(1), I, -1)
    h = comm(u, v)
    assert h == diag([1, -1])
    assert comm(h, u) == plus(u, u)
    assert comm(v, h) == plus(v, v)
    assert rank([a[0]+a[1] for a in (u, v, h)]) == 3
    assert 2*(2*m)-2*m == 2*m
    print("PASS  graph deformation matrices, Lie span and defect amplification")


def mixed_rank():
    a, b, c = symbols("center extra stabilizer")
    assert (a+b)-(c+b) == a-c
    # Model a higher-rank simple factor by SL(n,R), 3 <= n <= 6.
    # Examples use successive gaps in {0,1,2}. The adjoint weights
    # are the root differences and zero. For ordered traceless X,
    # q = X_max-X_min, and n*|X|^2 = sum_{i<j} (X_i-X_j)^2.
    for n in range(3, 7):
        x = array(1, n-1, "x")[0]
        x.append(-sum(x))
        assert n*norm2(x) == sum((a-b)**2 for a, b in combinations(x, 2))
        for gaps in product(range(3), repeat=n-1):
            raw = [sum(gaps[i:]) for i in range(n)]
            v = [t-Q(sum(raw), n) for t in raw]
            q = max(a-b for a, b in product(v, repeat=2))
            assert q == sum(gaps)
            op = [-a for a in reversed(v)]
            assert op[0]-op[-1] == q
            assert 2*norm2(v) <= (n-1)*q*q and q*q <= 2*norm2(v)
            # Squared distance on the remaining rank-one coordinates,
            # plus either zero cost or the full higher-rank cost.
            r2 = Q(5, 4)
            for fixed in (0, 1):
                original = r2 + fixed*norm2(v)
                scalar = r2 + fixed*q*q
                assert 2*original <= (n-1)*scalar and scalar <= 2*original
    print("PASS  mixed-rank distance bounds on traceless diagonal chambers")


def opposition():
    # Parallelogram identity for v-w and its opposite. The two vectors
    # can be symbolic, with the equality of their norms applied separately.
    x, y = symbols("x y")
    assert 2*(x**2+y**2)-(x+y)**2 == (x-y)**2
    c, a, b, length, error = symbols("c a b length error")
    assert c*(a*length-error)-b-error == c*a*length-(1+c)*error-b
    # Sizes 2 through 7. Test signed reversal as a formal isometry in
    # type A and every diagonal sign correction in the orthogonal case.
    for n in range(2, 8):
        v = array(1, n, "v")[0]
        invol = lambda w: [-x for x in w[::-1]]
        assert invol(invol(v)) == v
        assert norm2(invol(v)) == norm2(v)
        assert (4*norm2(v)-norm2([x+y for x, y in zip(v, invol(v))]) ==
                norm2([x-y for x, y in zip(v, invol(v))]))
        for signs in product((-1, 1), repeat=n):
            # A spare positive coordinate corrects the rotation determinant.
            corr = mul(signs)
            assert mul(signs+(corr,)) == 1
            assert [s*(s*x) for s, x in zip(signs, v)] == v
    print("PASS  opposition identities and orthogonal sign corrections")


def main():
    null_slices()
    positive_lines()
    central_dimensions()
    layer_commutators()
    cartan_transfer()
    symplectic()
    sphere_dual()
    rank_one_formulas()
    selection()
    gluing()
    mixed_rank()
    opposition()
    group_manifold()
    print("PASS  finite-dimensional identities and exact samples only")


if __name__ == "__main__":
    main()
