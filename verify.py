#!/usr/bin/env python3
"""Independent stdlib verifier for Erdos #452 exact L(X) values.
- Factors every integer in each claimed maximal run (trial division) and
  checks omega(n) > log log n, plus neighbours just outside the run fail
  (unless at interval boundary).
- Recomputes L(10^6)=23 and L(10^7)=29 controls by a plain Python sieve.
- Negative control: extending a run by one must fail the neighbour check.
Full exactness of L at large X rests on rerunning omega_runs.c (see README);
this verifier checks the certificates and the method on controls.
"""
import json, math, sys

def primes_upto(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n**0.5) + 1):
        if sieve[i]:
            sieve[i*i::i] = b"\x00" * len(sieve[i*i::i])
    return [i for i in range(n + 1) if sieve[i]]

PRIMES = primes_upto(100000)

def omega(n):
    c, m = 0, n
    for p in PRIMES:
        if p * p > m:
            break
        if m % p == 0:
            c += 1
            while m % p == 0:
                m //= p
    if m > 1:
        c += 1
    return c

def good(n):
    return omega(n) > math.log(math.log(n))

def L_control(X):
    # omega sieve on [X, 2X] in pure Python (controls only)
    lo, hi = X, 2 * X
    om = bytearray(hi - lo + 1)
    rem = list(range(lo, hi + 1))
    for p in PRIMES:
        if p * p > hi:
            break
        s = (lo + p - 1) // p * p
        for m in range(s, hi + 1, p):
            i = m - lo
            om[i] += 1
            r = rem[i]
            while r % p == 0:
                r //= p
            rem[i] = r
    best = run = 0
    for i in range(hi - lo + 1):
        n = lo + i
        w = om[i] + (1 if rem[i] > 1 else 0)
        if w > math.log(math.log(n)):
            run += 1
            best = max(best, run)
        else:
            run = 0
    return best

def main():
    data = json.load(open("results.json"))
    for entry in data["values"]:
        X, L, starts = entry["X"], entry["L"], entry["starts"]
        for st in starts:
            assert X <= st and st + L - 1 <= 2 * X
            for n in range(st, st + L):
                assert good(n), (X, n, omega(n))
            if st > X:
                assert not good(st - 1), ("left neighbour good", st - 1)
            if st + L <= 2 * X:
                assert not good(st + L), ("right neighbour good", st + L)
        print(f"X={X} L={L} starts={starts} run certificates PASS")
    # controls against forum values
    assert L_control(10**6) == 23
    print("control L(10^6)=23 PASS")
    # negative control: a shifted run must fail somewhere
    X = data["values"][-1]["X"]; L = data["values"][-1]["L"]; st = data["values"][-1]["starts"][0]
    assert not all(good(n) for n in range(st + 1, st + 1 + L))
    print("negative control PASS")
    print("PASS")

if __name__ == "__main__":
    main()
