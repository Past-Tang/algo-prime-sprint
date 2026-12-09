# algo-prime

Pure Python 3.13 stdlib prime counter ($\pi(N)$ for $1 \le N \le 10^9$) using Lehmer's $\phi(x, a)$ recurrence with a mod-$30030$ wheel base, odd-only `bytearray` sieving, `itertools.accumulate` prefix counts, and C-accelerated `bytearray.count` for $P_2$.

## Run

Reads `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR/<id>.in`) and writes `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR/<id>.out`):

```sh
python3 main.py
```
