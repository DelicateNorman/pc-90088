# PC-90088 · TN_612_2_26to40

**The minimum distance is 40.** A Z logical attains 40; a finite
search excludes weights through 39 in X and Z. We do not determine
the exact X distance. No previous lower bound enters the calculation.
[Proof (PDF)](proof.pdf) · [Markdown](proof.md) ·
[Work log](log.md) · [Research actions](trace/actions.jsonl) ·
[Audit](check_output.txt) ·
[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90088)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers;
equal contributions, 50% each (supervision and computational resources).
AI assistance: OpenAI Codex (gpt-6.3-astra xhigh) for research, proof,
implementation, calculations and writing.

## Replay

Work in a writable checkout on Linux x86-64. Python 3.10+ with assertions
enabled, standard library only. GNU C++20 with OpenMP; tested on Python
3.12.3, g++ 13.3.0. Run commands sequentially in this directory. No
external download or machine-specific input paths are required.

```sh
python3 -B audit.py
python3 -B shorten.py
python3 -B branches.py
python3 -B replay.py --control
OMP_NUM_THREADS=1 python3 -B replay.py
OMP_NUM_THREADS=1 python3 -B replay.py --alternate
```

* [instance.py](instance.py) reconstructs both matrices to the frozen
  digests. The audit also generates the schedules, checks their hashes
  and actual coverage, and verifies the structure and dimensions of
  the six reference logs. It does not certify exclusion on its own.
* The two optional checks after the audit are independent five-source
  shortening without tags and an instrumented positive test of the
  higher stages. For the latter, [branches.py](branches.py) asks
  six branches to print a first match at any weight and checks each
  one against the matrices ([output](branches.txt)). Those heavier
  logicals are controls, not lower bounds.
* The replay control uses UBSan and the relaxed cutoff 40 in two selected
  systems. Each inner program must exit 2 with an actual Z logical,
  verified on the matrices. See [control.txt](control.txt).
* The fifth command is the full computation. The sixth checks it with
  different local subset generation, elimination, matching and kernel
  traversal. Common parts include coverage, tuple coding, weight
  comparison and reporting. The wrapper rejects incomplete jobs, errors
  and counter mismatches. A timeout gives no exclusion.
* Allow 12 GiB per worker for the main program and 18 GiB per worker
  for the alternate. Increase OMP_NUM_THREADS only if resources allow.
  This is a substantial calculation; budget many hours on a single core.
  The sector/program options permit splitting work. For example:

```sh
OMP_NUM_THREADS=2 python3 -B replay.py --program first --sector Z
```

All six combinations of program and sector are needed. The two programs
with size 12 have different roles:

| Program | Schedule sizes | Reference rows per sector |
|---|---|---:|
| [first](first.cpp) | 5–9 | 700 |
| [last](last.cpp) | 10, 11, 13 and a redundant subset of 12 | 560 |
| [twelve](twelve.cpp) | Complete size 12 | 140 |

Free sets with at most four occupied sources are covered by the kernel
test. The full size-12 triple cover is required even if the redundant
check in last has no hits. [coverage.py](coverage.py) verifies
the generated schedules without relying on the generator's greedy choices.

Each numerical row in logs/ lists the decimal free mask, kernel dimension,
schedule size, table insertions, probes, compatible disjoint tuples with
nonzero corrected tag, affine completions tested and incidental occurrences
at 40. The size is the schedule label; some free sources can finish empty.
Sizes 7 and 9 also reuse entries constructed at 6 and 8. Rows may be
reordered by the runtime. The final DONE line must be present. A logical
at or below the cutoff instead prints HIT and the zero-based support,
then terminates with nonzero status. The logs count occurrences, not
distinct words. The wrapper binds the input matrices and generated
schedules; a bare C++ executable expects prevalidated data.

## Sources and scope

* [Qingyun Qian's problem #1164](https://github.com/OpenRSI-Foundation/physics-commons/issues/1164).
  Frozen DistQLDPC [Hx](https://raw.githubusercontent.com/guluchen/DistQLDPC/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_612_2_26to40_Hx.txt),
  [Hz](https://raw.githubusercontent.com/guluchen/DistQLDPC/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_612_2_26to40_Hz.txt),
  [GH-146 logical](https://raw.githubusercontent.com/guluchen/DistQLDPC/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_612_2_26to40.Z.w40.txt),
  [verification list](https://raw.githubusercontent.com/guluchen/DistQLDPC/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/VERIFY.txt),
  [records](https://raw.githubusercontent.com/guluchen/DistQLDPC/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/README.md),
  [GH-225 notes](https://raw.githubusercontent.com/guluchen/DistQLDPC/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-225/lb-push/REPRODUCTION.md).
  The original interval is 26 to 40. During our cross-check, Qian
  [reported 31 to 40 in #1742](https://github.com/OpenRSI-Foundation/physics-commons/issues/1742).
  We rely on neither reported exclusion.
* Method credit: Qingyun Qian on related instances
  [#1538](https://github.com/OpenRSI-Foundation/physics-commons/issues/1538)
  ([proof](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/1cfb4b28aa6a5ca2334f9576a3ef24c00585c013/problems/PC-090086-tanner-distance/proof.md), [graph script](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/1cfb4b28aa6a5ca2334f9576a3ef24c00585c013/problems/PC-090086-tanner-distance/graph.py),
  [log](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/1cfb4b28aa6a5ca2334f9576a3ef24c00585c013/problems/PC-090086-tanner-distance/log.md)) and
  [#1622](https://github.com/OpenRSI-Foundation/physics-commons/issues/1622)
  ([proof](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/f22de2a1d5ac08306583568233ebddb60edf2a3a/problems/PC-090082-tanner-distance/proof.md)).
  We adapt our [PC-90087 code](https://github.com/DelicateNorman/pc-90087/tree/1112a6058508e814615e40fb8bd0681736f1e612) ([#1717](https://github.com/OpenRSI-Foundation/physics-commons/issues/1717)) to the higher cutoff. We use the idea of
  grouping columns by endpoint, freeing four sources, carrying logical
  information through elimination and matching the remaining local words.
* Context and status searches (not proof inputs):
  [Webster, Jacob and Higgott §5.4.2](https://arxiv.org/pdf/2603.22532v2),
  [2512.20532](https://arxiv.org/pdf/2512.20532),
  [2606.12445](https://arxiv.org/pdf/2606.12445),
  [2611.08247](https://arxiv.org/pdf/2611.08247),
  [qtanner-search index](https://raw.githubusercontent.com/aleverrier/qtanner-search/main/best_codes/index.tsv),
  [Qubitserf README](https://raw.githubusercontent.com/Quantinuum/Qubitserf/main/README.md).
  These were screened for related results; no equivalence to another
  instance is needed or inferred.
* Original text and data CC BY 4.0, original code Apache-2.0.
  Upstream data and quoted excerpts retain their own terms
  ([DistQLDPC notice](https://raw.githubusercontent.com/guluchen/DistQLDPC/fae495bce77d6fff2cbb308aaca0676b45c8e98e/NOTICE), [Qian license](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/1cfb4b28aa6a5ca2334f9576a3ef24c00585c013/problems/PC-090086-tanner-distance/LICENSE)).
  The two full matrix files and upstream software are not required in the checkout.
