# Follow-up — Erdős #452 (submission emo5pm, PARTIAL)

**Author:** David Balsa <davidbp87@gmail.com> · **Date:** 2026-12-26
**Consent to publish:** yes.
**AI disclosure:** Muse (Meta) Spark 1.3 wrote and ran the code and the
checks, commissioned and authorised by David Balsa, who did not
personally verify the mathematics. No peer review.

## Reviewer objection addressed

Review of emo5pm (2026-12-25): *"L(10^9) = 15 reproduces exactly, and
all your listed runs check. We did not finish the sweep for 2·10^9, so
that value is only checked as a lower bound and the verdict is
PARTIAL."* The 2026-12-26 follow-up check likewise found no FOLLOWUP.md
or newer commit. Nothing in the claim was found wrong; the missing
piece was a cheap way to re-run the full [2·10^9, 4·10^9] sweep.

## What is new

`followup_verify452.cpp` — a second, independently written
implementation (segmented sieve in 10^6-blocks, parallel over blocks
with OpenMP, runs merged across block boundaries; distinct prime
factors counted capped at 4 with the residual divided out, a residual
> 1 contributing the one possible prime factor > 63246). One command
recomputes **both full sweeps** and checks every headline number:

```
g++ -O3 -fopenmp -o followup_verify452 followup_verify452.cpp
nice -n 10 ./followup_verify452
```

It also runs a control sweep [10^6, 2·10^6] (expected L = 23, the forum
value; there ω > log log n means ω ≥ 3) and a tamper negative control.

## Result of the full re-run (2026-12-26, this machine, 4 threads)

See `followup_verification.log`:

- control X = 10^6: good = 664,352, L = 23 — PASS
- X = 10^9: good = 433,331,142, L = 15, unique maximal start
  1,043,313,338 — PASS
- X = 2·10^9: good = 887,665,218, L = 15, maximal starts
  2452751894, 3034681568, 3245221472, 3388235354, 3581986604,
  3653027870, 3859661762, 3861484354, 3881600324 — PASS
- negative control: tampered expectation DETECTED
- OVERALL PASS

So L(2·10^9) = 15 is now backed by two independent full sweeps of
[2·10^9, 4·10^9] (original `omega_runs.c` and this verifier), with
identical good counts, maximal-run length and all nine starts — not
only by the run certificates (lower bound) checked in the review.

## Honest limits

Finite partial result only: L(10^9) = L(2·10^9) = 15 exactly. This does
not determine the size of L(x) asymptotically, does not answer whether
L(x) ≥ (log x)^k for arbitrarily large k, and is not prize-eligible.
No solver/DRAT component exists here (pure sieve); exactness rests on
the two implementations agreeing on the full intervals.

Clean-copy test 2026-12-26: package copied to a fresh directory, verifier compiled there and run (reduced range) — PASS.
