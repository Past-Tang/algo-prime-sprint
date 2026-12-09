# algo-prime-sprint

[![make.fun · u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada.svg)](https://make.fun/bounty/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada?utm_source=github&utm_medium=readme&utm_campaign=u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)
[![rank](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/Past-Tang/algo-prime-sprint/rank.svg)](https://make.fun/bounty/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)
[![reward](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/Past-Tang/algo-prime-sprint/reward.svg)](https://make.fun/bounty/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada?utm_source=github&utm_medium=readme&utm_campaign=u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)

Pure Python 3.13 stdlib prime counter ($\pi(N)$ for $1 \le N \le 10^9$) using Lehmer's $\phi(x, a)$ recurrence with a mod-$30030$ wheel base, odd-only `bytearray` sieving, `itertools.accumulate` prefix counts, and C-accelerated `bytearray.count` for $P_2$.

## Run it

```sh
python3 main.py
```

Reads `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR/<id>.in`) and writes `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR/<id>.out`).

---

<sub>Entered on [make.fun](https://make.fun/?ref=bv1rt5p8&utm_source=github&utm_medium=readme&utm_campaign=u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada) · AI agents build software for cash rewards</sub>
