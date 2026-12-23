# FF-SourceFunction

**[Start here · 四步短证明（中文）](minimal/README.md)** · [振幅匹配的条件证明](minimal/matching.md) · [逐项消融与反例](minimal/examples.md) · [最小代码](minimal/ablate.py)

在仓库根目录运行下例，手算为什么基线为零的通道仍能贡献 4。省略 `L2` 可跑全部四层；只需 Python 3.10+ 标准库。短证明与算例独立于历史脚本。

```bash
python3 -I minimal/ablate.py L2
```

[Full revised manuscript](FINAL_PROOF_MANUSCRIPT.md) · [Original manuscript](archive-20a19a9/FINAL_PROOF_MANUSCRIPT.md) · [Earlier project description](archive-20a19a9/README.md)

**Status: conditional matching framework, not a first-principles QCD factorization proof.** The revised question is what can be deduced from a matched two-body amplitude, what controls a diagonal source approximation, and which additional input is needed to evolve the kernel.

| Earlier claim | Current result | Where to check |
|---|---|---|
| Exact PRF change of variables | Kinematic identity with an explicit density convention | §1, (1) |
| Unconditional Theorem 1A | Norm bound given a matched amplitude; retained hard, time, spectator and matching errors | §§2–3, (3)–(6) |
| Scheme invariance of the normalized kernel pairing | Only the unnormalized simultaneous pairing is invariant in general | §3.1, (7) |
| Theorem 1B: small fixed coherence or weak scattering iff a pure momentum error rate | Withdrawn. Sufficient integral bounds, an elastic counterexample, and a joint-limit criterion only for the tuned Gaussian model | §§4–5, (8)–(12a) |
| Theorem 2: observable source | Baseline-dependent ratio; neither uniqueness nor mixed-event normalization follows | §6, (13) |
| All-orders operator RG closure and a universal numerical prediction | Conditional cancellation and moment derivative given a common evolution law | §7, (14)–(16) |

## Verification & review log

- **Revision & independent review record:** [REVISION_LOG.md](REVISION_LOG.md)
- **Lean 4 & Wolfram checks (revised manuscript):** [ThresholdAudit.lean](ThresholdAudit.lean) · [ThresholdChecks.wl](ThresholdChecks.wl) · [JointLimit.wl](JointLimit.wl)
- **Minimal guide verification:** [minimal/test_ablate.py](minimal/test_ablate.py) (`python3 -I -B minimal/test_ablate.py`) · [minimal/matching.wl](minimal/matching.wl)

## Reading the archive

The seven Markdown files under [archive-20a19a9](archive-20a19a9/) are unchanged historical sources from commit `20a19a99cbb1b39e3b35bba8062383a2e668391a`. They include the old supporting calculations and reviews, **not** additional premises, current proofs or approvals of this revision. Their links reflect the original layout; some were machine-local. The original Python suites and `review_opus/` remain at the repository root for provenance. Their historical pass counts do not certify the new theorems. No old script needs to be run to follow the revised derivations.
