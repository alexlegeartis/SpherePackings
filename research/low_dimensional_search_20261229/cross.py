"""Sharp covering bound for the differences of two optimal 10D layers."""
from functools import cache
from itertools import permutations, product, combinations
from pathlib import Path
import json


def check(ok):
    if not ok:
        raise ArithmeticError("cross-layer certificate failed")


WORDS = list(product(range(3), repeat=5))
INDEX = {x:i for i, x in enumerate(WORDS)}
PERMS = list(permutations(range(5)))
SIGNS = list(product((1, -1), repeat=5))


def translate(x, y):
    return INDEX[tuple((a-b) % 3 for a, b in zip(x,y))]


def actions():
    for perm in PERMS:
        for signs in SIGNS:
            yield bytes([INDEX[tuple(x[i]*s % 3 for i,s in zip(perm,signs))]
                         for x in WORDS] + list(range(243,256)))


def normalized():
    """Enumerate all 18-codes after normalizing a distinguished pair."""
    v = [i for i,x in enumerate(WORDS) if x.count(0) <= 2]
    adj = [sum(1 << j for j,b in enumerate(v)
               if sum(x != y for x,y in zip(WORDS[a],WORDS[b])) >= 3)
           for a in v]

    def walk(pool, need):
        if not need:
            yield ()
            return
        if pool.bit_count() < need:
            return
        branch = []
        left, color = pool, 0
        while left:
            color += 1
            q = left
            while q:
                bit = q & -q
                i = bit.bit_length()-1
                if color >= need:
                    branch.append(i)
                left ^= bit
                q = (q ^ bit) & ~adj[i]
        for i in reversed(branch):
            for tail in walk(pool & adj[i], need-1):
                yield (v[i],) + tail
            pool ^= 1 << i

    for d in (3,4,5):
        a = INDEX[(0,)*(5-d)+(1,)*d]
        for tail in walk(adj[v.index(a)], 16):
            yield bytes(sorted((0,a)+tail))


def differences():
    # A and B have been translated independently to contain the origin.
    # This loses no cases because all translations of the difference
    # alphabet will be included below.
    transformations = list(actions())
    seeds = set(normalized())
    a = min(seeds)
    codes = {bytes(sorted(a.translate(table))) for table in transformations}
    check(len(codes) == 192 and seeds <= codes)
    check(min(sum(x != y for x,y in zip(WORDS[i],WORDS[j]))
              for i,j in combinations(a,2)) == 3)
    check(all(any(sum(x != y for x,y in zip(word,WORDS[j])) < 3 for j in a)
              for word in WORDS))
    print("18-site witness", " ".join("".join(map(str,WORDS[i])) for i in a))
    # Every anchored code is equivalent to A. Normalize A only, keeping
    # all possibilities for B. Work up to a common signed permutation.
    diff = {bytes(sorted({translate(WORDS[i], WORDS[j]) for i in a for j in b}))
            for b in codes}
    check(len(diff) == 162)
    while diff:
        d = min(diff)
        yield d
        for table in transformations:
            diff.discard(bytes(sorted(d.translate(table))))


def nonredundant():
    # Dominance is coordinatewise after sorting the three distances.
    # Shifts followed by sign tables implement the 6^5 relabelings.
    dominated = [sum(1 << j for j,y in enumerate(WORDS)
                     if all(a <= b for a,b in zip(x,y))) for x in WORDS]
    # The base-3 order is a linear extension of the dominance order.
    result = set()
    for d in differences():
        for z in WORDS:
            if INDEX[z] in d:
                continue
            shifted = [translate(WORDS[j],z) for j in d]
            for table in sign_tables():
                mask = 0
                keep = []
                for i in sorted(table[x] for x in shifted):
                    if not (mask >> i) & 1:
                        mask |= dominated[i]
                        keep.append(i)
                result.add(tuple(keep))
    return result


@cache
def sign_tables():
    return [bytes(INDEX[tuple(a*s % 3 for a,s in zip(x,sgn))] for x in WORDS)
            for sgn in SIGNS]


def six(key):
    # Six words with repetitions. Each position may be nonzero at most
    # twice and equal to the most expensive symbol at most once.
    options = [(sum(1 << j for j,a in enumerate(WORDS[i]) if a),
                sum(1 << j for j,a in enumerate(WORDS[i]) if a == 2)) for i in key]

    def rec(first, count, once, twice, last):
        if count == 0:
            return True
        for j in range(first,len(options)):
            a,b = options[j]
            if not (a & twice or b & last):
                if rec(j,count-1,once | a,twice | (a & once),last | b):
                    return True
        return False

    return rec(0,6,0,0,0)


def special(key, tree):
    # A, B, C, midpoint AC and midpoint AB, in barycentric units 1/12.
    vertices = [(12,0,0), (6,6,0), (4,4,4), (8,2,2), (9,3,0)]
    # Twelve times the squared-distance costs in the manuscript.
    cost = [[144 + sum(a*a for a in p) - 24*p[i] for i in range(3)]
            for p in vertices]
    splits = {(0,1,2):((0,1,3),(1,2,3)), (0,1,3):((0,4,3),(1,4,3))}

    def verify(box, node):
        if isinstance(node, list):
            i, left, right = node
            a,b = splits[box[i]]
            verify(box[:i]+[a]+box[i+1:], left)
            verify(box[:i]+[b]+box[i+1:], right)
            return
        w = {int(i): v for i,v in node.items()}
        check(w and all(type(v) is int and v > 0 and 0 <= i < len(key)
                        for i,v in w.items()))
        upper = sum(max(sum(v * cost[t][WORDS[key[i]][j]] for i,v in w.items())
                        for t in tri) for j,tri in enumerate(box))
        check(upper <= 12*40*sum(w.values()))

    verify([(0,1,2)]*5,tree)


def canonical(key):
    return min(tuple(sorted(INDEX[tuple(WORDS[i][j] for j in p)] for i in key))
               for p in PERMS)


if __name__ == "__main__":
    cases = nonredundant()
    exceptional = {canonical(k) for k in cases if not six(k)}
    raw = json.loads(Path(__file__).with_name("chambers.json").read_text())
    certificates = {tuple(map(int,k.split(","))):v for k,v in raw.items()}
    check(exceptional == certificates.keys())
    for k in exceptional:
        special(k, certificates[k])
    print("PASS 11D.",len(cases),"nonempty reduced cases,", len(exceptional),
          "exceptional types. Exact worst cross cost 40.")
