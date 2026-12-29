"""Finite charge inequalities in a free column, for run lengths 1 through 7."""
from collections import Counter
from itertools import product

from frame import check


# Level j here is indexed from 0. A positive entry pays for a transfer
# sent horizontally through this level. At most one is sent per point.
PRICES = {
    1: (0, 0),
    2: (0, 0, 0),
    3: (0, 0, 0, 0),
    4: (0, 0, 2, 0, 0),
    5: (0, 0, 2, 2, 0, 0),
    6: (0, 0, 1, 2, 1, 0, 0),
    7: (0, 0, 1, 1, 1, 1, 0, 0),
}


def ends(w):
    """Lower charges and necessary states, read from one end of a run.

    w[j] is twice the assigned mass at ball j.
    +  inward displacement at least .325
    s  inward displacement at least .28
    !  a point necessarily close to a horizontal midpoint
    M  a full endpoint which cannot be such a point
    .  no constraint used
    """
    n = len(w)
    if w[0] == 0:
        yield 0, '.'*n
        return
    if w[0] == 1:
        yield 2, '.'*n
        return

    # No inward propagation needed if the neighboring slab pays four
    # units. A lateral escape at this endpoint requires a fifth.
    yield 4, 'M'+'.'*(n-1)
    yield 5, '.'*n

    for charge in range(3):
        prefix = 3 if charge == 0 else 2
        j = 0
        while j < min(n, prefix) and w[j] == 2:
            j += 1
        if j < min(n, prefix) and w[j] == 1:
            # At the second ball equality permits an isolated midpoint
            # only in the weakest case. The other forced steps are strict.
            if not (j == 1 and charge == 2):
                continue
        if charge < 2 and j == prefix and j < n and w[j] == 2:
            yield charge, '+'*j+'!'+'.'*(n-j-1)
            step = 's' if charge == 0 else '+'
            yield charge, '+'*j+step+'.'*(n-j-1)
        else:
            yield charge, '+'*j+'.'*(n-j)


def local_bound(w, left, right, prices):
    a, l = left
    b, reverse = right
    r = reverse[::-1]
    m = len(w)-1
    # Two positive steps cannot coincide or point inwards across one gap.
    if l[-1] in '+s' or r[0] in '+s':
        return None
    for x, y in zip(l, r):
        if (x in '+s' and y != '.') or (y in '+s' and x != '.'):
            return None
        if (x, y) in [('!', 'M'), ('M', '!')]:
            return None
    if any(l[i] in '+s' and r[i+1] in '+s' for i in range(m)):
        return None

    # m + a + b pays for eight times the excess over m.
    balance = m+a+b-8 + 4*sum(2-x for x in w)
    for i, price in enumerate(prices):
        if not price:
            continue
        check(0 < i < m)
        if '!' in (l[i], r[i]):
            balance += price
        elif w[i] == 0:
            balance -= 2*price
        elif (l[i] in '+s' or r[i] in '+s' or
              l[i-1] == '+' or r[i+1] == '+'):
            continue
        else:
            # Includes a lone midpoint of mass one half.
            balance -= price
    return balance


def check_run(m):
    prices = PRICES[m]
    check(len(prices) == m+1 and min(prices) >= 0)
    counts = Counter()
    for w in product(range(3), repeat=m+1):
        for left, right in product(ends(w), ends(w[::-1])):
            balance = local_bound(w, left, right, prices)
            if balance is not None:
                check(balance >= 0)
                counts[balance] += 1
    check(counts.total() > 0)
    print(m, counts.total(), counts[0], min(counts))


if __name__ == "__main__":
    print("Run length / admissible local cases / zero balance / minimum")
    for m in range(1, 8):
        check_run(m)
