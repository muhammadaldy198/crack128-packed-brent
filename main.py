import os
from math import gcd, isqrt
from itertools import compress

def build_strip(B):
    sv = bytearray(b"\x01") * (B + 1)
    sv[0] = 0
    sv[1] = 0
    for i in range(2, isqrt(B) + 1):
        if sv[i]:
            sv[i * i :: i] = b"\x00" * (((B - i * i) // i) + 1)
    primes = list(compress(range(B + 1), sv))
    lvl = primes[:]
    while len(lvl) > 1:
        lvl = [
            lvl[i] * lvl[i + 1] if i + 1 < len(lvl) else lvl[i]
            for i in range(0, len(lvl), 2)
        ]
    return primes, lvl[0]


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 9375, 9780504, 325, 28178, 450775, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def solve(nums):
    uniq = list(dict.fromkeys(nums))
    B = 8000 if len(uniq) <= 20 else 20000 if len(uniq) <= 64 else 30000
    PRIMES, Q = build_strip(B)
    # Batch strip of prime factors <= B: remainder tree of primorial Q
    # over the product tree of the inputs, then one gcd per input.
    lvl = uniq[:]
    tree = [lvl]
    while len(lvl) > 1:
        lvl = [
            lvl[i] * lvl[i + 1] if i + 1 < len(lvl) else lvl[i]
            for i in range(0, len(lvl), 2)
        ]
        tree.append(lvl)
    rems = [Q % tree[-1][0]]
    for depth in range(len(tree) - 2, -1, -1):
        nodes = tree[depth]
        rems = [rems[i // 2] % node for i, node in enumerate(nodes)]
    owner_fac = []
    queue = []
    for i, n in enumerate(uniq):
        fac = []
        m = n
        g = gcd(n, rems[i])
        if g > 1:
            gg = g
            for p in PRIMES:
                if p * p > gg:
                    break
                if gg % p == 0:
                    while gg % p == 0:
                        gg //= p
                    while m % p == 0:
                        m //= p
                        fac.append(p)
                    if gg == 1:
                        break
            if gg > 1:
                while m % gg == 0:
                    m //= gg
                    fac.append(gg)
        owner_fac.append(fac)
        if m == 1:
            pass
        elif m < B * B:
            fac.append(m)
        else:
            queue.append([m, i])

    def classify(m, i):
        stack = [m]
        while stack:
            x = stack.pop()
            if x == 1:
                continue
            if x < B * B:
                if x < B or is_prime(x):
                    owner_fac[i].append(x)
                else:
                    for p in PRIMES:
                        if p * p > x:
                            break
                        while x % p == 0:
                            owner_fac[i].append(p)
                            x //= p
                    if x > 1:
                        owner_fac[i].append(x)
                continue
            r = isqrt(x)
            if r * r == x:
                stack.append(r)
                stack.append(r)
                continue
            c = round(x ** (1 / 3))
            done = False
            for cc in (c - 2, c - 1, c, c + 1, c + 2):
                if cc > 1 and cc * cc * cc == x:
                    stack.extend((cc, cc, cc))
                    done = True
                    break
            if done:
                continue
            if is_prime(x):
                owner_fac[i].append(x)
                continue
            a = r if r * r == x else r + 1
            split = False
            for _ in range(32):
                b2 = a * a - x
                b = isqrt(b2)
                if b * b == b2 and a - b > 1:
                    stack.append(a - b)
                    stack.append(a + b)
                    split = True
                    break
                a += 1
            if not split:
                queue.append([x, i])

    items = queue
    queue = []
    for m, i in items:
        classify(m, i)

    # Pollard p-1 stage, packed four moduli per pow call.
    E = 1
    for p in PRIMES:
        if p > 1500:
            break
        q = p
        while q * p <= 1500:
            q *= p
        E *= q
    E2 = 1
    for p in PRIMES:
        if p > 375:
            break
        q = p
        while q * p <= 375:
            q *= p
        E2 *= q
    eligible = [it for it in queue if it[0].bit_length() >= 44]
    rest = [it for it in queue if it[0].bit_length() < 44]
    queue = []
    for s in range(0, len(eligible), 4):
        grp = eligible[s : s + 4]
        M = 1
        for x, i in grp:
            M *= x
        a = pow(2, E, M)
        if gcd(a - 1, M) == 1:
            rest.extend(grp)
            continue
        for x, i in grp:
            d = gcd(a - 1, x)
            if d == x:
                d = gcd(pow(2, E2, x) - 1, x)
            if 1 < d < x:
                classify(d, i)
                classify(x // d, i)
            else:
                rest.append([x, i])
    queue = rest + queue
    queue.sort(key=lambda t: -t[0])

    def single_brent(n, i, c):
        while True:
            y = 2
            r = 1
            g = 1
            while g == 1 and r < 1 << 21:
                x = y
                q = 1
                adv = 0
                while adv < r:
                    batch = min(256, r - adv)
                    yb = y
                    for _ in range(batch):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                    adv += batch
                    g = gcd(q, n)
                    if g > 1:
                        break
                r = r * 3 + 1
            if g == n:
                yy = yb
                d = 1
                for _ in range(batch):
                    yy = (yy * yy + c) % n
                    d = gcd(x - yy, n)
                    if d > 1:
                        break
                g = d
            if 1 < g < n:
                classify(g, i)
                classify(n // g, i)
                return
            c += 1

    # CRT-packed Pollard-Brent: four coprime moduli share one walk,
    # each with its own teleport schedule; slots refill as they split.
    cyc = 1
    while queue:
        grp = []
        restq = []
        for it in queue:
            if len(grp) < 4 and all(gcd(it[0], g[0]) == 1 for g in grp):
                grp.append(it)
            else:
                restq.append(it)
        queue = restq
        mods = [x for x, i in grp]
        owners = [i for x, i in grp]
        rs = [1] * len(mods)
        cds = [1] * len(mods)
        ages = [0] * len(mods)
        M = 1
        for x in mods:
            M *= x
        y = 2 % M
        x0 = y

        def recompute_e():
            return [
                (M // n) * pow(M // n, -1, n) % M if M // n > 1 else 1
                for n in mods
            ]

        es = recompute_e()
        while mods:
            batch = min(256, min(cds))
            yb = y
            xb = x0
            q = 1
            for _ in range(batch // 2):
                y = (y * y + cyc) % M
                d = x0 - y
                y = (y * y + cyc) % M
                q = q * d * (x0 - y) % M
            if batch & 1:
                y = (y * y + cyc) % M
                q = q * (x0 - y) % M
            cds = [cd - batch for cd in cds]
            ages = [a + batch for a in ages]
            if gcd(q, M) > 1:
                split = []
                for j in range(len(mods)):
                    d = gcd(q, mods[j])
                    if d > 1:
                        split.append((j, d))
                for j, d in sorted(split, reverse=True):
                    n = mods[j]
                    oi = owners[j]
                    if d == n:
                        yy = yb % n
                        xx = xb % n
                        dd = 1
                        for _ in range(batch):
                            yy = (yy * yy + cyc) % n
                            dd = gcd(xx - yy, n)
                            if dd > 1:
                                break
                        d = dd
                    M //= n
                    del mods[j]
                    del owners[j]
                    del rs[j]
                    del cds[j]
                    del ages[j]
                    if M > 1:
                        y %= M
                        x0 %= M
                    if 1 < d < n:
                        classify(d, oi)
                        classify(n // d, oi)
                    else:
                        single_brent(n, oi, cyc + 1)
                while queue and len(mods) < 4:
                    n, oi = queue.pop(0)
                    if M > 1 and gcd(n, M) > 1:
                        d = gcd(n, M)
                        if d < n:
                            classify(d, oi)
                            classify(n // d, oi)
                        else:
                            single_brent(n, oi, cyc + 3)
                        continue
                    if M == 1:
                        M = n
                        y = 2 % n
                        x0 = y
                    else:
                        inv = pow(M, -1, n)
                        y = y + M * (((2 - y) * inv) % n)
                        x0 = x0 + M * (((2 - x0) * inv) % n)
                        M *= n
                    mods.append(n)
                    owners.append(oi)
                    rs.append(1)
                    cds.append(1)
                    ages.append(0)
                if not mods:
                    break
                es = recompute_e()
            for j in range(len(mods)):
                if cds[j] <= 0:
                    n = mods[j]
                    if M // n > 1:
                        x0 = (x0 + es[j] * ((y - x0) % n)) % M
                    else:
                        x0 = y
                    rs[j] = rs[j] * 3 + 1
                    cds[j] = rs[j]
            changed = False
            for j in range(len(mods) - 1, -1, -1):
                if ages[j] > 700000:
                    changed = True
                    n = mods[j]
                    oi = owners[j]
                    M //= n
                    del mods[j]
                    del owners[j]
                    del rs[j]
                    del cds[j]
                    del ages[j]
                    if M > 1:
                        y %= M
                        x0 %= M
                    single_brent(n, oi, cyc + 7)
            while queue and mods and len(mods) < 4:
                n, oi = queue.pop(0)
                if gcd(n, M) > 1:
                    d = gcd(n, M)
                    if d < n:
                        classify(d, oi)
                        classify(n // d, oi)
                    else:
                        single_brent(n, oi, cyc + 3)
                    continue
                inv = pow(M, -1, n)
                y = y + M * (((2 - y) * inv) % n)
                x0 = x0 + M * (((2 - x0) * inv) % n)
                M *= n
                mods.append(n)
                owners.append(oi)
                rs.append(1)
                cds.append(1)
                ages.append(0)
                changed = True
            if changed and mods:
                es = recompute_e()
        queue.sort(key=lambda t: -t[0])

    out = {}
    for i, n in enumerate(uniq):
        out[n] = sorted(owner_fac[i])
    return [out[n] for n in nums]


def main():
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read().split()
        nums = list(map(int, data[1:]))
        text = "\n".join(" ".join(map(str, f)) for f in solve(nums)) + "\n"
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(text)
    else:
        import sys

        data = sys.stdin.buffer.read().split()
        if not data:
            return
        nums = list(map(int, data[1:]))
        sys.stdout.write(
            "\n".join(" ".join(map(str, f)) for f in solve(nums)) + "\n"
        )


if __name__ == "__main__":
    main()
