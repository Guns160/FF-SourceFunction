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
| Exact PRF change of variables | Kinematic identity with an explicit number-density convention | §1, (1) |
| Leading-twist collinear factorization | Explicit hard input H with retained remainder $e_H$ (not deduced from small $k$); $z$ away from endpoints | §1, (2) |
| Unconditional Theorem 1A | Absolute norm bound given matched amplitude (3) ($\sigma$-finite measure, integrability in M) and baseline $B>0$; §2.1 (4) gives a sufficient budget for $d(k)$, and §2.2 separates real-time, spectator, gauge-link, and Dirac-positivity caveats | §§2–3, (3)–(6) |
| Scheme invariance of the normalized kernel pairing | Only the unnormalized simultaneous pairing is invariant (for admissible unitary $U$); fixed-probe renormalization requires $B,B'>0$ | §3.1, (7) |
| Theorem 1B: small coherence ($\eta_{\rm eff}$) or weak scattering iff pure momentum error rate | Withdrawn. Sufficient integral bounds (9)–(10); elastic zero-range Gaussian counterexample at fixed $a_0$ (11) and $ka_0=c\ne0$ (12); diagonal-only joint-limit criterion for $\eta=\eta(u)\downarrow0$ ($u=kR_s$) in that tuned model (12a) | §§4–5, (8)–(12a) |
| Theorem 2: observable source | Baseline-dependent ratio conditional on (2), a common wave, absolute integrability/interchanges, and $D\ne0$ (individual $B_i$ may vanish); $e_H$ enters here, and a uniform error bound also needs control of $1/D$; neither uniqueness nor mixed-event normalization follows | §6, (13) |
| All-orders operator RG closure and a universal numerical prediction | Conditional scale cancellation and moment derivative given common evolution (14), a scale-independent wave, projection-derivative/convolution interchanges, and nonzero baselines ($D\ne0$; $B_i(z),B_j(u)\ne0$ for (15); absolute second moments, $D_w\ne0$, constant Born weights, and $Q$-dependence only via evolution at $\mu=Q$ for (16)) | §7, (14)–(16) |
| Spin, identical-particle, coupled-channel, QED, bound-state, chiral-odd, and energy-correlation extensions | Not consequences of these theorems; require separate analyses alongside the missing QCD inputs | §8 |

## Verification & review log

- **Revision & independent review record:** [REVISION_LOG.md](REVISION_LOG.md)
- **Lean 4 & Wolfram checks (revised manuscript):** [ThresholdAudit.lean](ThresholdAudit.lean) (`lean +leanprover/lean4:v4.36.0 ThresholdAudit.lean`; 8 discrete/integer lemmas without `sorryAx`, not Hilbert-space integrals or QCD) · [ThresholdChecks.wl](ThresholdChecks.wl) (11 symbolic/numerical checks) · [JointLimit.wl](JointLimit.wl) (numerical cross-check of (12a) at $R_s=c=1$, not a proof)
- **Minimal guide verification:** [minimal/ablate.py](minimal/ablate.py) (`python3 -I minimal/ablate.py`) · [minimal/test_ablate.py](minimal/test_ablate.py) (`python3 -I -B minimal/test_ablate.py`; 11 unit tests) · [minimal/matching.wl](minimal/matching.wl) (20 algebraic/model checks)

## Reading the archive

The seven Markdown files under [archive-20a19a9](archive-20a19a9/) are unchanged historical sources from commit `20a19a99cbb1b39e3b35bba8062383a2e668391a`. They include the old supporting calculations and reviews, **not** additional premises, current proofs or approvals of this revision. Their links reflect the original layout; some were machine-local. The original Python suites and `review_opus/` remain at the repository root for provenance. Their historical pass counts do not certify the new theorems. No old script needs to be run to follow the revised derivations.
