# Erdős problem #452 — exact L(10^9) = 15 and L(2·10^9) = 15

David Balsa <davidbp87@gmail.com> · 24 December 2026

## Problem

Let ω(n) count distinct prime factors and L(x) be the length of the
longest interval I ⊆ [x, 2x] with ω(n) > log log n for all n ∈ I.
What is the size of L(x); can L(x) ≥ (log x)^k for arbitrarily large k?
(erdosproblems.com/452, open.) CRT gives L(x) ≥ (1+o(1)) log x/(log log x)^2;
December 2026 sieve work (Zenodo 24703514, 1 Dec 2026) bounds
L(x) ≤ x^{(1+o(1))/log log x}. The gap remains open.

## Prior numerics (checked 24 Dec 2026)

Forum thread (erdosproblems.com/forum/thread/452): L(10^6) = 23,
L(10^7) = 29, L(10^8) = 39 (record run from 118,049,630),
L(2.64·10^8) = 41, L(528,491,312) = 15 with run from 1,043,313,338
(just above e^{e^3}, where the threshold jumps from ω ≥ 3 to ω ≥ 4).
No L(10^9) value was found in dated searches of erdosproblems.com,
Zenodo/DataCite and OEIS on 24 Dec 2026.

## New finite results

Exact values by segmented ω-sieve over the full interval [x, 2x]:

| x | L(x) | maximal runs | first start | density of {ω > log log n} |
|---|------|--------------|-------------|------------------------------|
| 10^8 | 39 | 2 | 118,049,630 | 0.733104 (control) |
| **10^9** | **15** | **1 (unique)** | **1,043,313,338** | 0.433331 |
| **2·10^9** | **15** | **9** | **2,452,751,894** | 0.443833 |

All maximal-run starts for 2·10^9 are listed in results.json. Note the
unique maximal run at x = 10^9 is the same run reported in the forum
inside [528,491,312, 2·528,491,312]; the new content is the exact
maximality over [10^9, 2·10^9] (and over [2·10^9, 4·10^9], where all
nine maximal runs are new). L(x) collapses from 39–41 in the ω ≥ 3 band
to 15 in the ω ≥ 4 band, as the forum numerics suggested.

Method (omega_runs.c): segmented sieve in 5·10^6 blocks; divide out
primes ≤ √(2x), remainder > 1 contributes one more prime factor; ω is
capped at 5, which suffices since log log n < 3.1 in range and only the
comparison ω > log log n matters (borderline ω = 3, 4 compared directly
against log log n). Controls reproduce L(10^7) = 29 and L(10^8) = 39
with the forum density and record start.

## Files and reproduction

- omega_runs.c — `gcc -O3 -o omega omega_runs.c -lm && ./omega 1000000000 5000000`
- results.json, run_1e8_control.log, run_1e9.log, run_2e9.log
- verify.py — independent Python-stdlib verifier: factors every integer
  in each claimed maximal run, checks neighbours fail, recomputes
  L(10^6) = 23 control by a plain Python sieve, negative control.
  `python3 verify.py` → PASS (verify.log).

## Disclosure and consent

This work was produced with Muse (Meta) Spark 1.3, an AI system, with
adversarial subagent review/self-audit, authorised by David Balsa
<davidbp87@gmail.com>, who did not personally check the mathematics.
Publication consent: yes. It is not peer reviewed. Outcome: finite partial
result only — not a complete solution and not prize-eligible.

Signed: David Balsa

## Follow-up (2026-12-26)

See FOLLOWUP.md: an independently written parallel verifier
(`followup_verify452.cpp`) re-runs both full sweeps
[10^9, 2·10^9] and [2·10^9, 4·10^9] in one command and reproduces
good counts, L = 15 and all maximal-run starts (log:
`followup_verification.log`).
