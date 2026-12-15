# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Kikuk00/makefun-u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Kikuk00/makefun-u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Pure-Python (stdlib only) prime factorer for up to 128 integers below 2^62.
Small factors are stripped with one primorial gcd, primality is deterministic
size-tiered Miller-Rabin, prime powers are caught by square/cube checks, and
composite leftovers are split by CRT-packed Pollard-Brent rho (several numbers
share one modulus, one batched gcd checks them all).

Reads the sole file in /input, writes prime factors to /output.
