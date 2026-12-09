import itertools
import math
import os


_SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37,
    41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
)


def count_primes(n: int) -> int:
    """Return pi(n) using Lehmer's phi(x, a) recurrence with mod-30030 wheel and P2 bytearray.count."""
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

    sqrt_n = math.isqrt(n)
    q = math.isqrt(sqrt_n)
    c = int(n ** (1.0 / 3.0))
    while (c + 1) ** 3 <= n:
        c += 1
    while c ** 3 > n:
        c -= 1

    half_s = ((sqrt_n - 1) >> 1) + 1
    odd_s = bytearray(b"\x01") * half_s
    odd_s[0] = 0
    for k in range(1, (math.isqrt(sqrt_n) >> 1) + 1):
        if odd_s[k]:
            p = (k << 1) + 1
            start = (p * p - 1) >> 1
            odd_s[start::p] = bytearray((half_s - start - 1) // p + 1)

    pi_odd_s = list(itertools.accumulate(odd_s))
    primes = [0, 2] + [(k << 1) + 1 for k in range(1, half_s) if odd_s[k]]
    p_sq = [p * p for p in primes]

    a = 1 + pi_odd_s[(q - 1) >> 1]
    b = 1 + pi_odd_s[(sqrt_n - 1) >> 1]
    c_pi = 1 + pi_odd_s[(c - 1) >> 1]

    lim = n // primes[a + 1] if a + 1 < len(primes) else sqrt_n
    if lim < sqrt_n:
        lim = sqrt_n
    half_l = ((lim - 1) >> 1) + 1
    odd_l = bytearray(b"\x01") * half_l
    odd_l[0] = 0
    r_lim = math.isqrt(lim)
    for i in range(2, len(primes)):
        p = primes[i]
        if p > r_lim:
            break
        start = (p * p - 1) >> 1
        odd_l[start::p] = bytearray((half_l - start - 1) // p + 1)

    base_a = 6 if a >= 6 else a
    m_wheel = 1
    phi_m = 1
    for i in range(1, base_a + 1):
        m_wheel *= primes[i]
        phi_m *= primes[i] - 1
    cop = bytearray(b"\x01") * m_wheel
    for i in range(1, base_a + 1):
        p = primes[i]
        cop[0::p] = bytearray((m_wheel - 1) // p + 1)
    phi_tbl = list(itertools.accumulate(cop)) + [phi_m]

    memo: dict[int, int] = {}
    memo_get = memo.get

    def phi(x: int, s: int) -> int:
        if s == base_a:
            return (x // m_wheel) * phi_m + phi_tbl[x % m_wheel]
        if x < primes[s]:
            return 1 if x >= 1 else 0
        if x <= sqrt_n and x < p_sq[s + 1]:
            return 2 + pi_odd_s[(x - 1) >> 1] - s
        key = (x << 6) | s
        res = memo_get(key)
        if res is not None:
            return res
        res = phi(x, s - 1) - phi(x // primes[s], s - 1)
        memo[key] = res
        return res

    ans = phi(n, a) + a - 1

    p3 = 0
    isqrt = math.isqrt
    for i in range(a + 1, c_pi + 1):
        ni = n // primes[i]
        bi = 1 + pi_odd_s[(isqrt(ni) - 1) >> 1]
        for j in range(i, bi + 1):
            y = ni // primes[j]
            p3 += (1 + pi_odd_s[(y - 1) >> 1]) - (j - 1)
    ans -= p3

    p2 = 0
    cur_k = 0
    cur_pi = 1
    count_fn = odd_l.count
    for i in range(b, a, -1):
        yk = ((n // primes[i] - 1) >> 1) + 1
        if yk > cur_k:
            cur_pi += count_fn(1, cur_k, yk)
            cur_k = yk
        p2 += cur_pi - (i - 1)
    ans -= p2
    return ans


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
