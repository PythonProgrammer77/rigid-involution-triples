"""Check the cyclic quadratic-form lemma on all admitted matrices through n=24."""

def q(x, rows):
    s = 0
    while x:
        bit = x & -x
        x ^= bit
        s ^= 1 ^ ((rows[bit.bit_length() - 1] & x).bit_count() & 1)
    return s

def verify(rows):
    pivots = {}
    for i, r in enumerate(rows):
        v = 1 << i
        while r:
            j = r.bit_length()
            if j not in pivots:
                pivots[j] = r, v
                break
            b, z = pivots[j]
            v ^= z
            r ^= b
        else:
            # A new dependency, independent of the previous ones.
            if q(v, rows):
                raise ValueError((rows, v))
    return len(pivots)

def matrices(n):
    # All symmetric zero-diagonal circulants, then all nonzero cross
    # circulants of period dividing two.
    for f in range(1 << (n // 2)):
        first = [0] + [(f >> (min(i, n - i) - 1)) & 1 for i in range(1, n)]
        diag = [sum(first[(j-i) % n] << j for j in range(n)) for i in range(n)]
        for mask in ([3] if n % 2 else [1, 2, 3]):
            cross = [sum(((mask >> ((i+j) % 2)) & 1) << j for j in range(n))
                     for i in range(n)]
            yield ([x + (y << n) for x, y in zip(diag, cross)] +
                   [y + (x << n) for x, y in zip(diag, cross)])

if __name__ == "__main__":
    total = 0
    for n in range(1, 25):
        ranks = [verify(rows) for rows in matrices(n)]
        total += len(ranks)
        print(n, len(ranks), "matrices, ranks", sorted(set(ranks)))
    print("PASS", total, "matrices")
