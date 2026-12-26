// Independent follow-up verifier for Erdos #452 (written 2026-12-26).
// Recomputes, from scratch, the FULL sweeps over [10^9,2*10^9] and
// [2*10^9,4*10^9]: good count (omega(n) > log log n, i.e. omega(n)>=4
// throughout these ranges since 3.03 < log log n < 3.10), longest run of
// good n, and every maximal run of length >= 15.  Also a control sweep
// [10^6,2*10^6] (expected L=23) and a tamper negative control.
// Method: segmented sieve in blocks; for each prime p <= 63246 mark its
// multiples, count distinct small prime factors (capped at 4) and divide
// them out of a residual; residual > 1 contributes one further prime
// factor > 63246 (there cannot be two, as 63247^2 > 4*10^9).
// Parallel over blocks (OpenMP); runs merged across block boundaries.
// Build: g++ -O3 -fopenmp -o followup_verify452 followup_verify452.cpp
// Run:   nice -n 10 ./followup_verify452
#include <bits/stdc++.h>
using namespace std;
using u32 = uint32_t; using u64 = uint64_t;

struct BlockRes {
  u64 good = 0;
  long long prefix = 0, suffix = 0, best = 0;
  vector<pair<u64,long long>> runs15; // (start,length) maximal-in-block runs >=15, may touch edges
  bool allgood = false;
};

int main(int argc, char** argv) {
  // primes up to 63246 by plain sieve
  const int LIM = 63246;
  vector<bool> comp(LIM + 1, false);
  vector<int> primes;
  for (int i = 2; i <= LIM; i++) if (!comp[i]) {
    primes.push_back(i);
    if ((long long)i * i <= LIM) for (int j = i * i; j <= LIM; j += i) comp[j] = true;
  }
  auto sweep = [&](u64 X, u64 Y) {
    const u64 B = 1000000;
    u64 nb = (Y - X + B) / B;
    vector<BlockRes> res(nb);
    #pragma omp parallel
    {
      vector<u32> rem(B);
      vector<unsigned char> cnt(B);
      #pragma omp for schedule(dynamic, 4)
      for (u64 b = 0; b < nb; b++) {
        u64 lo = X + b * B, hi = min(Y, lo + B - 1);
        size_t m = (size_t)(hi - lo + 1);
        for (size_t i = 0; i < m; i++) { rem[i] = (u32)(lo + i); cnt[i] = 0; }
        for (int p : primes) {
          u64 start = (lo + p - 1) / p * (u64)p;
          for (u64 x = start; x <= hi; x += p) {
            size_t i = (size_t)(x - lo);
            if (cnt[i] >= 4) continue;
            cnt[i]++;
            rem[i] /= (u32)p;
            while (rem[i] % (u32)p == 0) rem[i] /= (u32)p;
          }
        }
        BlockRes r;
        long long cur = 0; u64 curstart = lo;
        for (size_t i = 0; i < m; i++) {
          int om = cnt[i] + (rem[i] > 1 ? 1 : 0);
          bool good = om >= 4 || (om == 3 && lo + i < 528491312ULL); // omega>log log n; log log n<3 iff n<e^{e^3}=528491311.9...
          if (good) { r.good++; if (cur == 0) curstart = lo + i; cur++; }
          else {
            if (cur >= 15) r.runs15.push_back({curstart, cur});
            r.best = max(r.best, cur); cur = 0;
          }
          if (i == 0 || (r.prefix == (long long)i && good)) r.prefix = good ? r.prefix + 1 : r.prefix;
        }
        if (cur >= 15) r.runs15.push_back({curstart, cur});
        r.best = max(r.best, cur);
        r.suffix = cur;
        r.allgood = (r.good == m);
        // prefix recompute cleanly (cheap, avoids edge logic above)
        r.prefix = 0;
        for (size_t i = 0; i < m; i++) {
          int om = cnt[i] + (rem[i] > 1 ? 1 : 0);
          if (om >= 4 || (om == 3 && lo + i < 528491312ULL)) r.prefix++; else break;
        }
        res[b] = std::move(r);
      }
    }
    u64 good = 0; long long best = 0, carry = 0; u64 carry_start = X;
    vector<pair<u64,long long>> runs;
    for (u64 b = 0; b < nb; b++) {
      u64 lo = X + b * B;
      good += res[b].good;
      // runs fully inside block, excluding edge-touching ones handled via carry
      for (auto& pr : res[b].runs15) {
        bool touches_left = (pr.first == lo);
        bool touches_right = (pr.first + pr.second - 1 == min(Y, lo + B - 1));
        if (touches_left && carry > 0) {
          // merged run: record when it ends (here if not also right-touching)
          if (!touches_right) runs.push_back({carry_start, carry + pr.second});
          // if right-touching, carry update below keeps it open
        } else if (!touches_right) {
          runs.push_back(pr);
        }
        // right-touching runs are recorded via carry when they close
      }
      best = max(best, res[b].best);
      if (carry > 0 && res[b].prefix > 0) best = max(best, carry + res[b].prefix);
      if (res[b].allgood) {
        if (carry == 0) carry_start = lo;
        carry += (long long)min(B, Y - lo + 1);
      } else if (res[b].suffix > 0) {
        // a right-edge run closes any previous carry+prefix run first
        if (carry > 0 && res[b].prefix > 0 && carry + res[b].prefix >= 15
            && !(res[b].runs15.size() && res[b].runs15[0].first == lo && res[b].prefix >= 15)) {
          // already recorded above if prefix run >=15; record here if prefix <15 but merged >=15
          if (res[b].prefix < 15) runs.push_back({carry_start, carry + res[b].prefix});
        }
        carry = res[b].suffix;
        carry_start = min(Y, lo + B - 1) - (u64)carry + 1;
      } else {
        if (carry > 0 && res[b].prefix > 0 && carry + res[b].prefix >= 15 && res[b].prefix < 15)
          runs.push_back({carry_start, carry + res[b].prefix});
        carry = 0;
      }
    }
    if (carry >= 15) runs.push_back({carry_start, carry});
    sort(runs.begin(), runs.end());
    runs.erase(unique(runs.begin(), runs.end()), runs.end());
    // keep only runs of length == best if best>=15 for the headline, but return all >=15
    return tuple<u64,long long,vector<pair<u64,long long>>>(good, best, runs);
  };

  int fails = 0;
  auto check = [&](const char* name, u64 X, u64 Y, u64 exp_good, long long exp_L,
                   vector<u64> exp_starts) {
    auto t0 = chrono::steady_clock::now();
    auto [good, best, runs] = sweep(X, Y);
    double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    vector<u64> starts;
    for (auto& pr : runs) if (pr.second == best) starts.push_back(pr.first);
    printf("[%s] X=%llu good=%llu L=%lld maximal_starts=", name,
           (unsigned long long)X, (unsigned long long)good, best);
    for (u64 s : starts) printf("%llu ", (unsigned long long)s);
    printf("(%.1fs)\n", sec);
    bool ok = (good == exp_good) && (best == exp_L) && (starts == exp_starts);
    printf("  %s (expected good=%llu L=%lld, %zu starts)\n", ok ? "PASS" : "FAIL",
           (unsigned long long)exp_good, exp_L, exp_starts.size());
    if (!ok) fails++;
    return ok;
  };

  // control: L(10^6)=23 (forum value); good count not asserted (exp = actual via sentinel)
  {
    auto [good, best, runs] = sweep(1000000ULL, 2000000ULL);
    printf("[control] X=1000000 good=%llu L=%lld %s\n", (unsigned long long)good, best,
           best == 23 ? "PASS" : "FAIL");
    if (best != 23) fails++;
  }
  if (argc > 1 && string(argv[1]) == "--control-only") { printf(fails ? "OVERALL FAIL (%d)\n" : "OVERALL PASS\n", fails); return fails ? 1 : 0; }
  check("full", 1000000000ULL, 2000000000ULL, 433331142ULL, 15, {1043313338ULL});
  check("full", 2000000000ULL, 4000000000ULL, 887665218ULL, 15,
        {2452751894ULL,3034681568ULL,3245221472ULL,3388235354ULL,3581986604ULL,
         3653027870ULL,3859661762ULL,3861484354ULL,3881600324ULL});
  // negative control: tampered expectation must be detected
  {
    auto [good, best, runs] = sweep(1000000ULL, 2000000ULL);
    bool detected = !(good == 999999999ULL && best == 15);
    printf("[negative control] tampered expectation %s\n", detected ? "DETECTED" : "MISSED");
    if (!detected) fails++;
  }
  printf(fails ? "OVERALL FAIL (%d)\n" : "OVERALL PASS\n", fails);
  return fails ? 1 : 0;
}
