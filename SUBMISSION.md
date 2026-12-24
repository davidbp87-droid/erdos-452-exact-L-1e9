# Submission: Erdős problem #452 — exact L(10^9) = 15 (unique run) and L(2·10^9) = 15

David Balsa <davidbp87@gmail.com>

Problem #452 asks the size of L(x), the longest interval in [x, 2x] on
which ω(n) > log log n throughout (open; CRT lower bound
(1+o(1)) log x/(log log x)^2, December 2026 sieve upper bound
x^{(1+o(1))/log log x}). Forum numerics gave L(10^8) = 39,
L(2.64·10^8) = 41 and L(528,491,312) = 15.

New finite results, by exact segmented ω-sieve over the full intervals:
**L(10^9) = 15**, attained by a unique maximal run starting at
1,043,313,338 (density of good n: 0.433331), and **L(2·10^9) = 15**,
attained by 9 maximal runs, first starting at 2,452,751,894 (density
0.443833; all starts in results.json). Controls reproduce
L(10^7) = 29 and L(10^8) = 39 with forum record start 118,049,630.
The asymptotic question remains open.

Intended repository: https://github.com/davidbp87-droid/erdos-452-exact-L-1e9 — creation was rate-limited by GitHub on 24 Dec 2026 ("created too many repositories, too quickly"), so at submission time this package is local (publish-452/) pending upload. Contains omega_runs.c, logs,
results.json and an independent Python-stdlib verifier (verify.py)
factoring every run member, with negative controls; clean-copy PASS.

Novelty: dated searches 24 Dec 2026 (erdosproblems.com incl. forum,
Zenodo/DataCite, OEIS) found no L(10^9) or L(2·10^9) values.

## Disclosure and consent

This work was produced with Muse (Meta) Spark 1.3, an AI system, with
adversarial subagent review/self-audit, authorised by David Balsa
<davidbp87@gmail.com>, who did not personally check the mathematics.
Publication consent: yes. It is not peer reviewed. Outcome: finite partial
result only — not a complete solution and not prize-eligible.

Signed: David Balsa
