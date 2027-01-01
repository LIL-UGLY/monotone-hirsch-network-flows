"""Test the fixed-star bound using exact row cuts, with no graph encoding."""
from random import Random
from bridge import path, tree


def reference(r, n):
    v = [0] * (r*n)
    for i in range(1, r):
        v[i-1] = 1
        v[i*n+i-1] = r-1
    for i in range(r):
        for j in range(3):
            v[i*n+r-1+3*i+j] = r
    return v


def start(r, n, rng):
    # Northwest corner with independent row and column permutations.
    rows, cols = list(range(r)), list(range(n))
    rng.shuffle(rows)
    rng.shuffle(cols)
    x = [0] * (r*n)
    a, b = n, r
    while rows and cols:
        t = min(a, b)
        x[rows[-1]*n+cols[-1]] = t
        a -= t
        b -= t
        if not a:
            rows.pop()
            a = n
        if not b:
            cols.pop()
            b = r
    assert not rows and not cols
    return x


def vanishing(r, n, support, target):
    # Deleting a cell is feasible iff each row subset can ship its
    # entire supply to its remaining column neighborhood.
    nbr = [0]*r
    for k in support:
        i, j = divmod(k, n)
        nbr[i] |= 1 << j
    leave = set()
    for k in target:
        i, j = divmod(k, n)
        nbr[i] ^= 1 << j
        union = [0]*(1 << r)
        for mask in range(1, 1 << r):
            bit = mask & -mask
            union[mask] = union[mask ^ bit] | nbr[bit.bit_length()-1]
            if n * mask.bit_count() > r * union[mask].bit_count():
                break
        else:
            leave.add(k)
        nbr[i] ^= 1 << j
    return leave


def verify(r, x, v):
    n = 4*r-1
    X, A = tree(r, n, x), tree(r, n, v)
    U = X-A
    D = len(U)
    L = path(r, n, x, v, [int(y > 0) for y in v]) if D else 0
    zeros = vanishing(r, n, A | X, A)
    assert A-X <= zeros
    sets = [set(), set(), set()]
    for k in sorted(zeros):
        i, j = divmod(k, n)
        if j >= r-1:
            c, witnesses = 0, {t for t in U if t % n == j}
        elif i:
            c, witnesses = 1, {t for t in U if t // n == i}
        else:
            first = r-1+3*(j+1)
            c, witnesses = 2, {t for t in U if t % n == j or first <= t % n < first+3}
        assert witnesses and not (sets[c] & witnesses)
        sets[c].update(witnesses)
    assert D <= L <= len(zeros) <= 3*D
    return L, len(zeros)


if __name__ == "__main__":
    rng = Random(12731)
    for r in range(3, 9):
        n = 4*r-1
        v = reference(r, n)
        assert verify(r, v, v) == (0, 0)
        starts = [start(r, n, rng) for _ in range(64)]
        # Include starts very close to the target.
        for j in range(1, r):
            x = v.copy()
            for i in range(r):
                a, b = i*n+r-1, i*n+r-1+3*j
                x[a], x[b] = x[b], x[a]
            starts.append(x)
        results = [verify(r, x, v) for x in starts]
        print(r, "starts",len(results)+1,"pivots",sum(t[0] for t in results),
              "vanishing",sum(t[1] for t in results))

