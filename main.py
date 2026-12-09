import itertools
import math
import os


_SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37,
    41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
)


def count_primes(n: int) -> int:
    """Return pi(n) using hybrid LMO + 2048-bit int-chunk bitset S2 and pre-wheeled bytearray P2."""
    if n < 2:
        return 0
    if n < 100:
        cnt = 0
        for p in _SMALL_PRIMES:
            if p <= n:
                cnt += 1
            else:
                break
        return cnt
    if n <= 120000:
        half = ((n - 1) >> 1) + 1
        s = bytearray(b"\x01") * half
        s[0] = 0
        for k in range(1, (math.isqrt(n) >> 1) + 1):
            if s[k]:
                p = (k << 1) + 1
                st = (p * p - 1) >> 1
                s[st::p] = bytes((half - st - 1) // p + 1)
        return 1 + s.count(1)

    isqrt = math.isqrt
    sqrt_n = isqrt(n)
    q4 = isqrt(sqrt_n)
    c = int(n ** (1.0 / 3.0))
    while (c + 1) ** 3 <= n:
        c += 1
    while c ** 3 > n:
        c -= 1

    accumulate = itertools.accumulate
    compress = itertools.compress

    # 1. Small odd sieve up to sqrt_n
    half_s = ((sqrt_n - 1) >> 1) + 1
    odd_s = bytearray(b"\x01") * half_s
    odd_s[0] = 0
    mvz_s = memoryview(bytes(half_s // 3 + 2))
    for k in range(1, (q4 >> 1) + 1):
        if odd_s[k]:
            p = (k << 1) + 1
            st = (p * p - 1) >> 1
            odd_s[st::p] = mvz_s[: (half_s - st - 1) // p + 1]

    pi_odd_s = list(accumulate(odd_s))
    primes = [0, 2] + list(compress(range(3, sqrt_n + 1, 2), odd_s[1:]))
    b_max = len(primes) - 1
    q_pi = 1 + pi_odd_s[(q4 - 1) >> 1]
    c_pi = 1 + pi_odd_s[(c - 1) >> 1]

    # 2. Fast compact Lehmer path for medium n (120,001 .. 10,000,000)
    if n <= 10000000:
        w4 = bytearray(b"\x01") * 105
        w4[1::3] = bytes(35)
        w4[2::5] = bytes(21)
        w4[3::7] = bytes(15)
        phi4 = [0] + list(accumulate(w4))
        a = q_pi
        p_sq = [p * p for p in primes[: a + 2]]

        def phi_sm(x: int, s: int) -> int:
            co = (x + 1) >> 1
            tot = (co // 105) * 48 + phi4[co % 105]
            for i in range(5, s + 1):
                p = primes[i]
                xp = x // p
                if xp < p:
                    tot -= s - i + 1
                    break
                if xp < p_sq[i]:
                    tot -= 3 + pi_odd_s[(xp - 1) >> 1] - i
                else:
                    tot -= phi_sm(xp, i - 1)
            return tot

        ans = phi_sm(n, a) + a - 1
        p3 = 0
        for i in range(a + 1, c_pi + 1):
            ni = n // primes[i]
            bi = 1 + pi_odd_s[(isqrt(ni) - 1) >> 1]
            cnt_j = bi - i + 1
            s_pi = 0
            for x in map(ni.__floordiv__, primes[i : bi + 1]):
                s_pi += pi_odd_s[(x - 1) >> 1]
            p3 += s_pi + cnt_j * 2 - (cnt_j * (i + bi)) // 2

        lim = n // primes[a + 1] if a + 1 <= b_max else sqrt_n
        if lim < sqrt_n:
            lim = sqrt_n
        half_l = ((lim - 1) >> 1) + 1
        odd_l = (w4 * (half_l // 105 + 1))[:half_l]
        odd_l[0] = 0
        odd_l[1] = 1
        odd_l[2] = 1
        odd_l[3] = 1
        mvz_l = memoryview(bytes(half_l // 11 + 2))
        r_l = isqrt(lim)
        for i in range(5, len(primes)):
            p = primes[i]
            if p > r_l:
                break
            st = (p * p - 1) >> 1
            odd_l[st::p] = mvz_l[: (half_l - st - 1) // p + 1]
        p2 = 0
        cur_k = half_s
        cur_pi = b_max
        cf = odd_l.count
        for yv in map(n.__floordiv__, primes[b_max:a:-1]):
            yk = (yv + 1) >> 1
            if yk > cur_k:
                cur_pi += cf(1, cur_k, yk)
                cur_k = yk
            p2 += cur_pi
        p2 -= ((b_max - a) * (a + b_max - 1)) // 2
        return ans - p3 - p2

    # 3. Large n (> 10,000,000, up to 10^9): LMO with w5 wheel + 2048-bit int-chunk S2 + w6 P2
    # Guarantee q4 <= y <= min(c, 898) so:
    #   (a) a >= q_pi (valid P3 bound, all P3 arguments <= sqrt_n)
    #   (b) y < 13*17*19 = 4199 (zero squarefree triples with lpf >= 13)
    #   (c) y < 29*31 = 899 (zero composite m with lpf >= 29 -> b >= 10 has prime-only leaves!)
    y = int(c * 0.78)
    if y < q4:
        y = q4
    if y < 29:
        y = 29
    if y > c:
        y = c
    if y > 898:
        y = 898
    a = 1 + pi_odd_s[(y - 1) >> 1]

    # Mod-2310 odd wheel (M5 = 1155, PHI5 = 480, primes 2,3,5,7,11)
    pat = bytearray(b"\x01") * 1155
    pat[1::3] = bytes(385)
    pat[2::5] = bytes(231)
    pat[3::7] = bytes(165)
    pat[5::11] = bytes(105)
    phi_w = [0] + list(accumulate(pat))
    MW = 1155
    PHIW = 480

    # Ordinary leaves S0: m = 1, primes[6..a], and pairs p_i*p_j <= y (lpf >= 13)
    co = (n + 1) >> 1
    s0 = (co // MW) * PHIW + phi_w[co % MW]
    for qv in map(n.__floordiv__, primes[6 : a + 1]):
        co = (qv + 1) >> 1
        s0 -= (co // MW) * PHIW + phi_w[co % MW]
    pairs: list[tuple[int, int]] = []
    for i in range(6, a + 1):
        pi_v = primes[i]
        if pi_v * pi_v >= y:
            break
        lim_j = y // pi_v
        for j in range(i + 1, a + 1):
            pj = primes[j]
            if pj > lim_j:
                break
            m = pi_v * pj
            pairs.append((m, pi_v))
            co = (n // m + 1) >> 1
            s0 += (co // MW) * PHIW + phi_w[co % MW]
    pairs.sort(reverse=True)

    # Special leaves S2 for b = 6, 7, 8, 9 (primes 13, 17, 19, 23) via exact phi_5 inclusion-exclusion
    s2 = 0

    # b = 6 (p = 13)
    lo_m = y // 13 + 1
    j_lo = max(7, (1 + pi_odd_s[(lo_m - 2) >> 1] + 1) if lo_m > 2 else 7)
    ni = n // 13
    for x in map(ni.__floordiv__, primes[j_lo : a + 1]):
        co = (x + 1) >> 1
        s2 += (co // MW) * PHIW + phi_w[co % MW]
    for m, lp in pairs:
        if m < lo_m:
            break
        if lp > 13:
            co = (ni // m + 1) >> 1
            s2 -= (co // MW) * PHIW + phi_w[co % MW]

    # b = 7 (p = 17)
    lo_m = y // 17 + 1
    j_lo = max(8, (1 + pi_odd_s[(lo_m - 2) >> 1] + 1) if lo_m > 2 else 8)
    ni = n // 17
    for x in map(ni.__floordiv__, primes[j_lo : a + 1]):
        c1 = (x + 1) >> 1
        c2 = (x // 13 + 1) >> 1
        s2 += ((c1 // MW) * PHIW + phi_w[c1 % MW]) - ((c2 // MW) * PHIW + phi_w[c2 % MW])
    for m, lp in pairs:
        if m < lo_m:
            break
        if lp > 17:
            x = ni // m
            c1 = (x + 1) >> 1
            c2 = (x // 13 + 1) >> 1
            s2 -= ((c1 // MW) * PHIW + phi_w[c1 % MW]) - ((c2 // MW) * PHIW + phi_w[c2 % MW])

    # b = 8 (p = 19)
    lo_m = y // 19 + 1
    j_lo = max(9, (1 + pi_odd_s[(lo_m - 2) >> 1] + 1) if lo_m > 2 else 9)
    ni = n // 19
    for x in map(ni.__floordiv__, primes[j_lo : a + 1]):
        c1 = (x + 1) >> 1
        c2 = (x // 13 + 1) >> 1
        c3 = (x // 17 + 1) >> 1
        c4 = (x // 221 + 1) >> 1
        s2 += (
            ((c1 // MW) * PHIW + phi_w[c1 % MW])
            - ((c2 // MW) * PHIW + phi_w[c2 % MW])
            - ((c3 // MW) * PHIW + phi_w[c3 % MW])
            + ((c4 // MW) * PHIW + phi_w[c4 % MW])
        )
    for m, lp in pairs:
        if m < lo_m:
            break
        if lp > 19:
            x = ni // m
            c1 = (x + 1) >> 1
            c2 = (x // 13 + 1) >> 1
            c3 = (x // 17 + 1) >> 1
            c4 = (x // 221 + 1) >> 1
            s2 -= (
                ((c1 // MW) * PHIW + phi_w[c1 % MW])
                - ((c2 // MW) * PHIW + phi_w[c2 % MW])
                - ((c3 // MW) * PHIW + phi_w[c3 % MW])
                + ((c4 // MW) * PHIW + phi_w[c4 % MW])
            )

    # b = 9 (p = 23)
    lo_m = y // 23 + 1
    j_lo = max(10, (1 + pi_odd_s[(lo_m - 2) >> 1] + 1) if lo_m > 2 else 10)
    ni = n // 23
    for x in map(ni.__floordiv__, primes[j_lo : a + 1]):
        c1 = (x + 1) >> 1
        c2 = (x // 13 + 1) >> 1
        c3 = (x // 17 + 1) >> 1
        c4 = (x // 19 + 1) >> 1
        c5 = (x // 221 + 1) >> 1
        c6 = (x // 247 + 1) >> 1
        c7 = (x // 323 + 1) >> 1
        c8 = (x // 4199 + 1) >> 1
        s2 += (
            ((c1 // MW) * PHIW + phi_w[c1 % MW])
            - ((c2 // MW) * PHIW + phi_w[c2 % MW])
            - ((c3 // MW) * PHIW + phi_w[c3 % MW])
            - ((c4 // MW) * PHIW + phi_w[c4 % MW])
            + ((c5 // MW) * PHIW + phi_w[c5 % MW])
            + ((c6 // MW) * PHIW + phi_w[c6 % MW])
            + ((c7 // MW) * PHIW + phi_w[c7 % MW])
            - ((c8 // MW) * PHIW + phi_w[c8 % MW])
        )
    for m, lp in pairs:
        if m < lo_m:
            break
        if lp > 23:
            x = ni // m
            c1 = (x + 1) >> 1
            c2 = (x // 13 + 1) >> 1
            c3 = (x // 17 + 1) >> 1
            c4 = (x // 19 + 1) >> 1
            c5 = (x // 221 + 1) >> 1
            c6 = (x // 247 + 1) >> 1
            c7 = (x // 323 + 1) >> 1
            c8 = (x // 4199 + 1) >> 1
            s2 -= (
                ((c1 // MW) * PHIW + phi_w[c1 % MW])
                - ((c2 // MW) * PHIW + phi_w[c2 % MW])
                - ((c3 // MW) * PHIW + phi_w[c3 % MW])
                - ((c4 // MW) * PHIW + phi_w[c4 % MW])
                + ((c5 // MW) * PHIW + phi_w[c5 % MW])
                + ((c6 // MW) * PHIW + phi_w[c6 % MW])
                + ((c7 // MW) * PHIW + phi_w[c7 % MW])
                - ((c8 // MW) * PHIW + phi_w[c8 % MW])
            )

    # Trivial S2 leaves for b = q_pi + 1 .. a (since p_b > n^{1/4}, all x < p_b^2 and x <= sqrt_n)
    for b in range(q_pi + 1, a + 1):
        pb = primes[b]
        ni = n // pb
        lim_q = ni // pb
        if lim_q < primes[a]:
            j_hi = (1 + pi_odd_s[(lim_q - 1) >> 1]) if lim_q >= 3 else 0
            if j_hi < b:
                j_hi = b
            s2 += a - j_hi
        else:
            j_hi = a
        if j_hi > b:
            s_pi = 0
            for x in map(ni.__floordiv__, primes[b + 1 : j_hi + 1]):
                s_pi += pi_odd_s[(x - 1) >> 1]
            s2 += s_pi + (j_hi - b) * (3 - b)

    # Hard S2 leaves for b = 10 .. q_pi (primes 29 .. <= q4) using fused 2048-bit int-chunk bitset
    b_start = 10
    if q_pi >= b_start:
        rem_max_k = [0] * (q_pi + 2)
        for b in range(q_pi, b_start - 1, -1):
            pb = primes[b]
            lo_m = y // pb + 1
            js = max(b + 1, (1 + pi_odd_s[(lo_m - 2) >> 1] + 1) if lo_m > 2 else b + 1)
            mk = ((n // (pb * primes[js]) + 1) >> 1) if js <= a and (n // (pb * primes[js]) >= pb * pb) else 0
            rem_max_k[b] = mk if mk > rem_max_k[b + 1] else rem_max_k[b + 1]

        if rem_max_k[b_start] > 0:
            sh = 11
            B = 2048
            BM = 2047
            ALL1 = (1 << B) - 1
            half_h = rem_max_k[b_start] + 1
            nh_ch = (half_h + B - 1) >> sh

            # Fused wheel bitmask initialization for primes 3, 5, 7, 11 (period 1155),
            # 13, 17 (period 221), and 19, 23 (period 437) in ONE pass!
            all1155 = (1 << 1155) - 1
            w1155 = all1155
            for p in (3, 5, 7, 11):
                w1155 &= ~((all1155 // ((1 << p) - 1)) << ((p - 1) >> 1))
            big1155 = w1155 * (((1 << (4 * 1155)) - 1) // all1155)

            all221 = (1 << 221) - 1
            m221 = ((all221 // ((1 << 13) - 1)) << 6) | ((all221 // ((1 << 17) - 1)) << 8)
            big221 = m221 * (((1 << (11 * 221)) - 1) // all221)

            all437 = (1 << 437) - 1
            m437 = ((all437 // ((1 << 19) - 1)) << 9) | ((all437 // ((1 << 23) - 1)) << 11)
            big437 = m437 * (((1 << (6 * 437)) - 1) // all437)

            chunks = [0] * nh_ch
            blk = [0] * nh_ch
            o1 = o2 = o3 = 0
            s1 = B % 1155
            s2_step = B % 221
            s3 = B % 437
            for ci in range(nh_ch):
                ch = ((big1155 >> o1) & ALL1) & ~(big221 >> o2) & ~(big437 >> o3)
                chunks[ci] = ch
                blk[ci] = ch.bit_count()
                o1 += s1
                if o1 >= 1155:
                    o1 -= 1155
                o2 += s2_step
                if o2 >= 221:
                    o2 -= 221
                o3 += s3
                if o3 >= 437:
                    o3 -= 437

            for b in range(b_start, q_pi + 1):
                pb = primes[b]
                pb2 = pb * pb
                lo_m = y // pb + 1
                j_start = max(b + 1, (1 + pi_odd_s[(lo_m - 2) >> 1] + 1) if lo_m > 2 else b + 1)
                if j_start <= a:
                    ni = n // pb
                    lim_hard = ni // pb2
                    if lim_hard < primes[j_start]:
                        j_hard_hi = j_start - 1
                    elif lim_hard >= primes[a]:
                        j_hard_hi = a
                    else:
                        j_hard_hi = 1 + pi_odd_s[(lim_hard - 1) >> 1]
                    if j_hard_hi < a:
                        s_pi = 0
                        for x in map(ni.__floordiv__, primes[j_hard_hi + 1 : a + 1]):
                            s_pi += pi_odd_s[(x - 1) >> 1]
                        s2 += s_pi + (a - j_hard_hi) * (3 - b)
                    if j_hard_hi >= j_start:
                        max_k_b = (ni // primes[j_start] + 1) >> 1
                        nb = (max_k_b >> sh) + 1
                        psum = [0] + list(accumulate(blk[:nb]))
                        for x in map(ni.__floordiv__, primes[j_start : j_hard_hi + 1]):
                            k = (x + 1) >> 1
                            ci = k >> sh
                            s2 += psum[ci + 1] - (chunks[ci] >> (k & BM)).bit_count()
                if b < q_pi and rem_max_k[b + 1] > 0:
                    nc_upd = min(nh_ch, (rem_max_k[b + 1] + B) >> sh)
                    m_bits = ((B + pb - 1) // pb) * pb
                    mp = ((1 << m_bits) - 1) // ((1 << pb) - 1)
                    off = (pb - 1) >> 1
                    step = B % pb
                    for ci in range(nc_upd):
                        ch = chunks[ci] & ~(mp << off)
                        chunks[ci] = ch
                        blk[ci] = ch.bit_count()
                        off -= step
                        if off < 0:
                            off += pb

    # P3 for a < i <= c_pi (all arguments <= sqrt_n)
    p3 = 0
    for i in range(a + 1, c_pi + 1):
        ni = n // primes[i]
        bi = 1 + pi_odd_s[(isqrt(ni) - 1) >> 1]
        cnt_j = bi - i + 1
        s_pi = 0
        for x in map(ni.__floordiv__, primes[i : bi + 1]):
            s_pi += pi_odd_s[(x - 1) >> 1]
        p3 += s_pi + cnt_j * 2 - (cnt_j * (i + bi)) // 2

    # P2 via w6-prewheeled bytearray sieve up to z_p2 = n // primes[a + 1]
    z_p2 = n // primes[a + 1] if a + 1 <= b_max else sqrt_n
    if z_p2 < sqrt_n:
        z_p2 = sqrt_n
    half_p2 = ((z_p2 - 1) >> 1) + 1
    w6 = pat * 13
    w6[6::13] = bytes(1155)
    odd_l = (w6 * (half_p2 // 15015 + 1))[:half_p2]
    odd_l[0] = 0
    for idx in (1, 2, 3, 5, 6):
        if idx < half_p2:
            odd_l[idx] = 1
    mvz_l = memoryview(bytes(half_p2 // 17 + 2))
    r_z = isqrt(z_p2)
    for i in range(7, len(primes)):
        p = primes[i]
        if p > r_z:
            break
        st = (p * p - 1) >> 1
        odd_l[st::p] = mvz_l[: (half_p2 - st - 1) // p + 1]
    p2 = 0
    cur_k = half_s
    cur_pi = b_max
    cnt_l = odd_l.count
    for yv in map(n.__floordiv__, primes[b_max:a:-1]):
        yk = (yv + 1) >> 1
        if yk > cur_k:
            cur_pi += cnt_l(1, cur_k, yk)
            cur_k = yk
        p2 += cur_pi
    p2 -= ((b_max - a) * (a + b_max - 1)) // 2
    return s0 + s2 + a - 1 - p2 - p3


def main() -> None:
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as f:
        n = int(f.read().strip())
    ans = count_primes(n)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "wb") as f:
        f.write(f"{ans}\n".encode("ascii"))


if __name__ == "__main__":
    main()
