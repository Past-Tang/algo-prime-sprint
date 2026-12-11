import os


def isqrt(x):
    r = int(x ** 0.5)
    return r - 1 if r * r > x else (r + 1 if (r + 1) * (r + 1) <= x else r)


def odd_sieve(limit):
    half = (limit + 1) >> 1
    s = bytearray(b"\x01") * half
    s[0] = 0
    zeros = memoryview(bytes(half // 3 + 2))
    for k in range(1, ((isqrt(limit) - 1) >> 1) + 1):
        if s[k]:
            p = (k << 1) + 1
            st = (p * p - 1) >> 1
            s[st::p] = zeros[: (half - st - 1) // p + 1]
    return s


def count_primes(n):
    """Compute pi(n) via hybrid LMO with MOD-6 2048-bit bitset S2 and w6-wheeled P2."""
    if n < 2:
        return 0
    if n < 3:
        return 1
    if n <= 100000:
        return 1 + odd_sieve(n).count(1)

    from itertools import accumulate, chain, compress, repeat

    sqrt_n = isqrt(n)
    q4 = isqrt(sqrt_n)
    c = int(n ** (1.0 / 3.0)) + 1
    while c * c * c > n:
        c -= 1

    odd_s = odd_sieve(sqrt_n)
    pi_odd = list(accumulate(odd_s))
    primes = [0, 2] + list(compress(range(1, sqrt_n + 1, 2), odd_s))
    b_max = len(primes) - 1
    q_pi = 1 + pi_odd[(q4 - 1) >> 1]
    c_pi = 1 + pi_odd[(c - 1) >> 1]

    y = min(max(int(c * 0.78), q4, 29), c, 1146)
    a = 1 + pi_odd[(y - 1) >> 1]

    pat = bytearray(b"\x01") * 1155
    for p in (3, 5, 7, 11):
        pat[p >> 1 :: p] = bytes(1155 // p)
    phi_w = [0] + list(accumulate(pat))

    def phi5(x):
        co = (x + 1) >> 1
        return (co // 1155) * 480 + phi_w[co % 1155]

    s0 = phi5(n) - sum(map(phi5, map(n.__floordiv__, primes[6 : a + 1])))
    pairs = []
    for i in range(6, a + 1):
        pv = primes[i]
        if pv * pv >= y:
            break
        lim_j = y // pv
        for j in range(i + 1, a + 1):
            pj = primes[j]
            if pj > lim_j:
                break
            m = pv * pj
            pairs.append((m, pv))
            s0 += phi5(n // m)

    s2 = 0
    divs = [(1, 1)]
    for b_idx, pb in ((6, 13), (7, 17), (8, 19), (9, 23)):
        lo_m = y // pb + 1
        j_lo = max(b_idx + 1, 2 + pi_odd[(lo_m - 2) >> 1] if lo_m > 2 else b_idx + 1)
        ni = n // pb
        pm = [m for m, lp in pairs if m >= lo_m and lp > pb]
        for d, sgn in divs:
            nid = ni // d
            acc = -sum(map(phi5, map(nid.__floordiv__, pm))) if pm else 0
            for x in map(nid.__floordiv__, primes[j_lo : a + 1]):
                co = (x + 1) >> 1
                acc += (co // 1155) * 480 + phi_w[co % 1155]
            s2 += sgn * acc
        divs += [(d * pb, -sgn) for d, sgn in divs]

    for b in range(max(q_pi + 1, 10), a + 1):
        pb = primes[b]
        ni = n // pb
        lim_q = ni // pb
        if lim_q < primes[a]:
            j_hi = max(b, 1 + pi_odd[(lim_q - 1) >> 1] if lim_q >= 3 else 0)
            s2 += a - j_hi
        else:
            j_hi = a
        if j_hi > b:
            sp = 0
            for x in map(ni.__floordiv__, primes[b + 1 : j_hi + 1]):
                sp += pi_odd[(x - 1) >> 1]
            s2 += sp + (j_hi - b) * (3 - b)

    if q_pi >= 10:
        rem_max = [0] * (q_pi + 2)
        js_arr = [0] * (q_pi + 1)
        for b in range(q_pi, 9, -1):
            pb = primes[b]
            lo_m = y // pb + 1
            js = max(b + 1, 2 + pi_odd[(lo_m - 2) >> 1] if lo_m > 2 else b + 1)
            js_arr[b] = js
            xm = n // (pb * primes[js]) if js <= a else 0
            mk = (xm + 1) // 6 + (xm + 5) // 6 if xm >= pb * pb else 0
            rem_max[b] = max(mk, rem_max[b + 1])

        has_hard = rem_max[10] > 0
        if has_hard:
            B = 2048
            all1 = (1 << B) - 1
            nch = (rem_max[10] + B) >> 11

            def inv_m6(ps, per):
                m = 0
                pm_ = (1 << per) - 1
                for p in ps:
                    mp = (1 << (p // 3)) | (1 << ((5 * p) // 3))
                    sw = p << 1
                    while sw < per:
                        mp |= mp << sw
                        sw <<= 1
                    m |= mp & pm_
                iv = pm_ ^ m
                sw = per
                while sw < B + per:
                    iv |= iv << sw
                    sw <<= 1
                return iv

            i1, i2, i3 = inv_m6((5, 7, 11), 770), inv_m6((13, 17), 442), inv_m6((19, 23), 874)
            chunks = [0] * nch
            blk = [0] * nch
            o1 = o2 = o3 = 0
            for ci in range(nch):
                ch = ((i1 >> o1) & all1) & (i2 >> o2) & (i3 >> o3)
                chunks[ci] = ch
                blk[ci] = ch.bit_count()
                o1 = o1 - 262 if o1 >= 262 else o1 + 508
                o2 = o2 - 162 if o2 >= 162 else o2 + 280
                o3 = o3 - 574 if o3 >= 574 else o3 + 300

        for b in range(10, q_pi + 1):
            pb = primes[b]
            js = js_arr[b]
            if js <= a:
                ni = n // pb
                lh = ni // (pb * pb)
                jh = js - 1 if lh < primes[js] else (a if lh >= primes[a] else 1 + pi_odd[(lh - 1) >> 1])
                if jh < a:
                    sp = 0
                    for x in map(ni.__floordiv__, primes[jh + 1 : a + 1]):
                        sp += pi_odd[(x - 1) >> 1]
                    s2 += sp + (a - jh) * (3 - b)
                if jh >= js:
                    xm = ni // primes[js]
                    psum = [0] + list(accumulate(blk[: (((xm + 1) // 6 + (xm + 5) // 6) >> 11) + 1]))
                    for x in map(ni.__floordiv__, primes[js : jh + 1]):
                        k = (x + 1) // 6 + (x + 5) // 6
                        ci = k >> 11
                        s2 += psum[ci + 1] - (chunks[ci] >> (k & 2047)).bit_count()
            if has_hard and b < q_pi and rem_max[b + 1] > 0:
                nu = min(nch, (rem_max[b + 1] + B) >> 11)
                per = pb << 1
                iv = inv_m6((pb,), per)
                off = 0
                step = B % per
                for ci in range(nu):
                    ch = chunks[ci] & (iv >> off)
                    chunks[ci] = ch
                    blk[ci] = ch.bit_count()
                    off += step
                    if off >= per:
                        off -= per

    p3 = 0
    for i in range(a + 1, c_pi + 1):
        ni = n // primes[i]
        bi = 1 + pi_odd[(isqrt(ni) - 1) >> 1]
        cj = bi - i + 1
        sp = 0
        for x in map(ni.__floordiv__, primes[i : bi + 1]):
            sp += pi_odd[(x - 1) >> 1]
        p3 += sp + cj * 2 - (cj * (i + bi)) // 2

    z_p2 = max(n // primes[a + 1] if a + 1 <= b_max else sqrt_n, sqrt_n)
    r_z = isqrt(z_p2)
    sz = (z_p2 + 1) // 6 + (z_p2 + 5) // 6
    w6 = bytearray(b"\x01") * 10010
    for p in (5, 7, 11, 13):
        zb = bytes(5005 // p)
        w6[p // 3 :: p << 1] = zb
        w6[(5 * p) // 3 :: p << 1] = zb
    arr = (w6 * (sz // 10010 + 1))[:sz]
    arr[0:5] = b"\x00\x01\x01\x01\x01"
    zl = memoryview(bytes(sz // 34 + 2))
    for i in range(7, len(primes)):
        p = primes[i]
        if p > r_z:
            break
        step = p << 1
        st1 = (p * p) // 3
        arr[st1::step] = zl[: (sz - st1 - 1) // step + 1]
        st2 = (p * (p + (4 if p % 6 == 1 else 2))) // 3
        if st2 < sz:
            arr[st2::step] = zl[: (sz - st2 - 1) // step + 1]
    sk = (sqrt_n + 1) // 6 + (sqrt_n + 5) // 6
    ys = [(yv + 1) // 6 + (yv + 5) // 6 for yv in map(n.__floordiv__, primes[b_max:a:-1])]
    mp = len(ys)
    p2 = (
        mp * (b_max - sk)
        + sum(ys)
        - sum(accumulate(map(arr.count, repeat(0), chain((sk,), ys), ys)))
        - (mp * (a + b_max - 1)) // 2
    )
    return s0 + s2 + a - 1 - p2 - p3


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    ob = getattr(os, "O_BINARY", 0)
    fd = os.open(in_dir + "/" + name, os.O_RDONLY | ob)
    n = int(os.read(fd, 64))
    os.close(fd)
    fd = os.open(out_dir + "/" + name[:-3] + ".out", os.O_WRONLY | os.O_CREAT | os.O_TRUNC | ob, 0o644)
    os.write(fd, b"%d\n" % count_primes(n))
    os.close(fd)
    os._exit(0)


if __name__ == "__main__":
    main()
