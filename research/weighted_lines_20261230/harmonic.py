"""Exact signs for compact matrix-valued zonal expansions in the two packing problems."""
from itertools import product
from math import comb, isqrt, lcm

import numpy as np
from flint import (arb, arb_poly, ctx, fmpq as Q, fmpq_mat as Matrix,
                   fmpq_poly as Poly, fmpz_mpoly_ctx, fmpz_poly)

import compact


def angular(n, blocks, lattice):
    """Expand normalized zonal harmonics in the cosine, keeping rational matrices."""
    degree = (1 + int(lattice)) * (len(blocks) - 1)
    t = Poly([0, 1])
    zonal = [Poly([1]), t]
    for j in range(1, degree):
        zonal.append(((2*j+n-2)*t*zonal[-1] - j*zonal[-2]) / (j+n-2))
    basis = zonal[::1 + int(lattice)]
    m = blocks[0].nrows()
    entries = {}
    for i in range(m):
        for j in range(i, m):
            p = sum(f*A[i, j] for f, A in zip(basis, blocks))
            entries[i, j] = [p[k] for k in range(degree+1)]
    scale = lcm(*(int(x.q) for row in entries.values() for x in row))
    return {ij: [int(x*scale) for x in row] for ij, row in entries.items()}


def inequality(R, powers, coeff, mode, lattice):
    """Return a positive multiple of the negative interaction after clearing denominators."""
    p, q = int(R.p), int(R.q)
    variables = fmpz_mpoly_ctx.get(('x', 'y', 'z'))
    x, y, z = variables.gens()
    one, zero = variables.constant(1), variables.constant(0)
    base = powers[0]
    exps = [k - base for k in powers]
    degree = len(coeff[0, 0])-1
    a = p-(p-q)*x
    b = p-(p-q)*x*y
    if mode == 'triangle':
        c = p-(p-q)*x*y*z
        den = 4*a*b*c
        extra = 2*q
        # Each tuple contains multiplicity, two radial arguments,
        # numerator of cos², numerator of sqrt(v_i v_j) cos.
        pairs = [(one, x, x*y, c*(a+b-c)**2, a+b-c),
                 (z**base, x, x*y*z, b*(a+c-b)**2, a+c-b),
                 ((y*z)**base, x*y, x*y*z, a*(b+c-a)**2, b+c-a)]
    elif mode == 'positive':
        den = 4*a*b
        extra = 2*q
        h = (a+b-p)*z
        pairs = [(one, x, x*y, h**2, h)]
    else:
        assert mode == 'negative' and not lattice
        # Independent length coordinates on [1, upper], including a thin
        # extension past the cutoff. The common taper has already been removed.
        d = 10**7
        upper = isqrt(p*d*d//q)+1
        assert q*upper**2 >= p*d*d
        u, v = d+(upper-d)*x, d+(upper-d)*y
        den = one
        extra = d*d
        width = (p-q)*d*d
        pairs = [(one, p*d*d-q*u*u, p*d*d-q*v*v, z**2, -z*u*v)]

    def features(arg):
        if mode == 'negative':
            return [arg**i * width**(max(exps)-i) for i in exps]
        return [arg**i for i in exps]

    h = degree//2
    den_powers = [den**(h-j) for j in range(h+1)]
    total = zero
    for weight, l, r, num, odd in pairs:
        left, right = features(l), features(r)
        radial = {(i, j): left[i]*right[j]+(left[j]*right[i] if i != j else zero)
                  for i, j in coeff}
        terms = [sum((c[k]*radial[ij] for ij, c in coeff.items()), zero)
                 for k in range(degree+1)]
        if degree % 2 == 0:
            terms.append(zero)
        accum = zero
        for j in range(h, -1, -1):
            accum = accum*num + den_powers[j]*(extra*terms[2*j] + odd*terms[2*j+1])
        total -= weight*accum
    return total


def controls(polynomial):
    """Positive rescaling of exact tensor Bernstein coefficients on the unit cube."""
    degrees = tuple(map(int, polynomial.degrees()))
    assert min(degrees) >= 0
    data = np.zeros(tuple(d+1 for d in degrees), dtype=object)
    for index, value in polynomial.to_dict().items():
        data[tuple(map(int, index))] = int(value)
    for axis, d in enumerate(degrees):
        # (1+t)^d P(t/(1+t)), via reversing coefficients and shifting by 1.
        weights = [comb(d, i) for i in range(d+1)]
        factor = lcm(*weights)
        scale = [factor//w for w in weights]
        rows = np.moveaxis(data, axis, -1)
        shift = fmpz_poly([1, 1])
        for ix in np.ndindex(rows.shape[:-1]):
            p = fmpz_poly(rows[ix].tolist()[::-1])(shift)
            rows[ix] = [int(p[d-i])*scale[i] for i in range(d+1)]
    return data


def halves(data, axis):
    """Split at 1/2 by de Casteljau. Each rounded control remains a lower bound."""
    row = np.moveaxis(data, axis, 0)
    a, b = np.empty_like(row), np.empty_like(row)
    for k in range(len(row)):
        a[k], b[-k-1] = row[0], row[-1]
        if len(row) > 1:
            row = (row[1:]+row[:-1]) >> 1
    return np.moveaxis(a, 0, axis), np.moveaxis(b, 0, axis)


def signs(poly, mode):
    raw = controls(poly)
    # First try 59-bit integer lower bounds. Addition and second differences
    # then fit signed 64-bit arithmetic. Retry at full precision if needed.
    drop = max(abs(raw.min()), abs(raw.max())).bit_length() - 59
    small = np.asarray(raw >> max(0, drop), dtype=np.int64)
    for data in (small, raw):
        stack = [(data, ())]
        count = 0
        while stack:
            b, path = stack.pop()
            count += 1
            if b.min() >= 0:
                continue
            vertex = min(product((0, -1), repeat=3), key=lambda v: b[v])
            if b[vertex] < 0 or len(path) >= 130 or count > 18000:
                if data is small:
                    break
                loc = [float(-i) for i in vertex]
                for i, side in reversed(path):
                    loc[i] = (loc[i]+side)/2
                raise ValueError(mode, loc, count)
            def score(i):
                d = b.shape[i]-1
                return int(np.abs(np.diff(b, n=2, axis=i)).max())*d*d if d >= 2 else 0
            axis = max(range(3), key=score)
            stack.extend((part, path+((axis, side),))
                         for side, part in enumerate(halves(b, axis)))
        else:
            return count
    raise AssertionError('incomplete subdivision')


def radial(n, data, R, powers, blocks, lattice):
    ctx.prec = 896
    m = len(powers)
    y = Matrix([[Q(x)] for x in data["y"]])
    mass, C, s = map(Q, (data["mass"], data["C"], data["s0"]))
    assert y.nrows() == m and min(mass, C, s) > 0
    assert (y.transpose() * blocks[0].inv() * y)[0, 0] == C*mass
    features = [Poly([R/(R-1), -1/(R-1)])**i for i in powers]
    even = sum(blocks if lattice else blocks[::2], Matrix(m, m))
    odd = Matrix(m, m) if lattice else sum(blocks[1::2], Matrix(m, m))
    v = Poly([0, 1])
    expr = sum(y[i, 0]*g for i, g in enumerate(features))
    expr += mass*sum((even[i, j]+v*odd[i, j])*g*h
                     for i, g in enumerate(features) for j, h in enumerate(features))
    allowance = arb_poly(expr*(-2 if lattice else -4))
    derivative = allowance.derivative()

    def cap(x):
        shift = arb_poly([x.mid(), 1])
        delta = x - x.mid()
        return allowance(shift)(delta), derivative(shift)(delta)

    P, H = compact.base.polynomials(n, list(map(Q, data['laguerre'])))
    assert P(0) > 0 and H(0) > 0
    rays = compact.ray(H, Q(0), n) + compact.ray(-P, s*R, n)
    pairs = compact.base.pair(P, s, Q(1), cap, Q(1), R)
    a = arb(n)/2
    density = arb((P(0)+C)/H(0))*(arb(s)/8)**a/(a+1).gamma()
    return density, (rays, pairs)


def check(n, data, lattice):
    assert __debug__ and data['dimension'] == n and n >= 3 and not data['prices']
    k = data['plane']
    R, powers = Q(k['radius']), k['powers']
    assert 1 < R < 2 and len(powers) >= 2 and powers == sorted(set(powers))
    assert all(type(p) is int and p > 0 for p in powers)
    blocks = [Matrix([list(map(Q, row)) for row in A]) for A in k['A']]
    assert len(blocks) >= 2
    for A in blocks:
        assert A.nrows() == A.ncols() == len(powers) and A == A.transpose()
        for j in range(1, len(powers)+1):
            assert Matrix([r[:j] for r in A.tolist()[:j]]).det() > 0
    value, counts = radial(n, data, R, powers, blocks, lattice)
    pol = angular(n, blocks, lattice)
    modes = ['positive', 'triangle'] if lattice else ['negative', 'positive', 'triangle']
    nodes = [signs(inequality(R, powers, pol, mode, lattice), mode) for mode in modes]
    return value, (*counts, *nodes)
