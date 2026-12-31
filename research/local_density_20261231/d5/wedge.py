"""Keep two-edge triples in the four-clique inequality."""

from ownang import *

coefficients = [8254697, 11686583, 0, 0, 0, 0, 0, 4202553]


def wedge(a):
    s0 = t(-60)
    poly = g.poly(3, coefficients)
    Y = poly(g.ideal[2])
    z = Q(coefficients[0], 10**7)
    loss = 84 * a * z
    delta = 6 * a * (13 * z - poly(1))
    w = 8 * a * (Y - Y(s0))
    return s0, poly, loss, delta, w


def qprime(loss):
    for l, h, q in priced.charges:
        if h <= g.s:
            yield l, h, q
        else:
            if l < g.edge:
                yield l, min(h, g.edge), q + g.W
            if h > g.edge:
                yield max(l, g.edge), h, q - loss
