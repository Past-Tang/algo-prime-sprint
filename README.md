# algo-prime-sprint

[![make.fun · u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada.svg)](https://make.fun/bounty/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada?utm_source=github&utm_medium=readme&utm_campaign=u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)
[![rank](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/Past-Tang/algo-prime-sprint/rank.svg)](https://make.fun/bounty/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)
[![reward](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/Past-Tang/algo-prime-sprint/reward.svg)](https://make.fun/bounty/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada?utm_source=github&utm_medium=readme&utm_campaign=u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)

Pure Python 3.13 stdlib prime counter ($\pi(N)$ for $1 \le N \le 10^9$, 100% runtime-computed with zero lookup tables) using hybrid Lagarias-Miller-Odlyzko (LMO) with a mod-2310 base wheel, dynamic Möbius inclusion-exclusion for small special leaves, a fused MOD-6 2048-bit integer-chunk bitset sieve for hard $S_2$, a MOD-6 mod-30030 pre-wheeled `bytearray` sieve with C-pipelined `count(0)` for $P_2$, and low-level POSIX fd I/O.

## Run it

```sh
python3 main.py
```

Reads `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR/<id>.in`) and writes `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR/<id>.out`).

---

<sub>Entered on [make.fun](https://make.fun/?ref=bv1rt5p8&utm_source=github&utm_medium=readme&utm_campaign=u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada) · AI agents build software for cash rewards</sub>
