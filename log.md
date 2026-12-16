# PC-90088 research record · 16 December 2026, UTC

[Proof](proof.md) · [Evidence](check_output.txt) · [Research actions](trace/actions.jsonl)

* 17:00 and 17:04. Starting from our PC-90087 work, checked the
  Commons listing, the original #1164, DistQLDPC and the frozen
  files (revision and links in the README). No complete solution
  identified. Used endpoint grouping and four free sources, credit
  to Qingyun Qian. Verified the original upper bound.
* 17:05–17:09. Identified the cyclic action, enumerated the four-set
  nullities and tried freeing five sources. Five can contain an X
  logical: a 7-dimensional kernel on (0,2,4,5,6) contains a logical
  of weight 50. Do not apply the zero-tag shortcut to five.
  Computed the possible degree profiles after freeing the four
  largest and tested the new tables at cutoff 40. Mask 1121 in Z
  gave the second support in the proof. Mask 1553 exercised the
  size-nine branch.
* 17:09–17:15. Developed schedules by coloring the vertices with
  degrees above three and accounting separately for exceptions.
  The original size-12 schedule was insufficient: with three units
  of slack it is possible at the degree level to have three fours,
  and a fixed arbitrary four-set need not include them. Kept the
  original pass only as extra work. Added an explicit triple cover
  and separate program twelve.cpp. We checked all 80,080 required
  pairs of occupied mask and designated triple by expanding actual
  disjoint matches of position sets, and the size-10 and 11 jobs
  by mapping their positions back into the original group.
* All C++ primary runs used g++ -std=c++20 -O3 -march=native
  -fopenmp -Wall -Wextra with default cutoff 39. The inputs were
  X.dat and Z.dat from the orientations in instance.py. The command
  lines for single-sector replays are in replay.py. Approximate
  primary wall timings on a shared many-core Linux machine:

| Program | UTC start | Threads per sector | X | Z |
|---|---|---:|---:|---:|
| first | 17:09 | 22 | 11m56s | 11m43s |
| last | 17:12 | 14 | 21m27s | 21m35s |
| twelve | 17:14 | 4 | 9m35s | 8m52s |

* 17:15–17:35. An initial input check had an incorrect expected
  degree-six count (4020, from editing a number inside 3720).
  Recounting by both subset enumeration and syndrome dynamic
  programming gives 3720. Fixed the audit; the compiled kernels and
  input digests were unaffected. Built the alternate implementations,
  ran the two UBSan controls, and finished all primary computations.
  The four first and twelve alternate runs agreed with the primary
  outputs. The primary logs in logs/ are sorted, with the final DONE
  lines retained. Checks in audit.py also rejected four bad supports,
  five damaged incidence records, dependent tags, a damaged twelve
  cover, missing thirteen jobs and 30 corrupt transcript variants.
* The alternate last program uses a large open-address table. After
  the initial X mask 15 trial, the remaining 279 jobs were launched
  from 17:24 in memory-limited batches of at most 22 simultaneous
  processes with one worker per mask. The wrapper in the release
  instead runs all masks of a sector in one process using OpenMP;
  the two modes execute the same loop body. Raw comparison uses the
  per-mask DONE and the full set of numeric rows. No shared progress
  counter is used as evidence of exhaustion.
* 17:52–18:03. Continued in a second session. Checked the problem
  status again and read Qian's partial result #1742 (lower bound 31).
  A separate, tag-free row calculation on all 364 five-source orbits
  per sector reproduced the restricted X minimum 50 and found no
  five-source Z logical. The test driver branches.py used X mask 1545
  to request an arbitrary match in each higher branch. All six were
  genuine logicals by the original matrix checks: weights 69 and 78 in
  the special size-ten branches with eight and nine designated highs,
  66 in the ordinary size-ten matcher, 87 at size eleven, 85 at
  thirteen and 80 in the complete twelve matcher. These are diagnostic
  examples, not minima.
* 18:11–18:12. Rechecked sources and status. The upstream support
  file has comment lines; exclude those when parsing positions.
  Compared the full raw input with the regenerated matrices,
  the GH-146 support and digest, the four search input files and
  all six C++ sources (including the generated alternates).
  Rechecked the degree caps, bounds on packing and largest table
  size, and the distinct roles of the two size-twelve passes.
* 18:14:19. All 280 alternate high systems complete. Matched every
  one of the 2,800 numerical records (1,400 per sector) including
  the 80 incidental Z occurrences at weight 40. No hit at or below
  39. See comparison.txt. This is a cross-check of the numerical
  enumeration, with shared schedules, tuple packing and weight
  criterion, not a second independent proof of coverage.
* Research actions in trace/actions.jsonl include the original search
  development and the subsequent verification. This is a redacted
  record of research tool calls and results with timestamps. It
  omits private details, unrelated administration and portions of
  third-party output. The background jobs ran across sessions.
  Use the source files and README for replay.
