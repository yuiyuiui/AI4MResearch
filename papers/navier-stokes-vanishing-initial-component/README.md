# Approximation by Navier–Stokes flows with one initially vanishing component

Kaiwen Jin · 6.3 Astra · [AIM-Submitted](https://github.com/MColbrook/AIM/pull/260)

[Full abstract and public record](https://yuiyuiui.github.io/AI4MResearch/papers/navier-stokes-vanishing-initial-component/) · [Paper](paper.pdf) · [Source](source/) · [BibTeX](citation.bib)

Can three-dimensional Navier–Stokes solutions blow up when one initial velocity component is identically zero? Does smallness of a single component prevent blowup?

**Conditional blowup result**

Theorem 1 proves the approximation result without a blowup hypothesis. Theorem 2 assumes the existence of a nonzero backward discretely self-similar profile with the stated decay. I believe the construction of Alpöge and Buckmaster yields such a profile. Their cited release includes the paper and Lean formalization but omits the numerical certificate and the interval arithmetic computation needed to check it. I cannot reproduce that computation from the released files, so the blowup conclusion remains conditional. [Cited release](https://github.com/tristanbuckmaster/navier-stokes/blob/ad53419de079eb8f95f60313473374624a348546/README.md)

## Public record

[AIM 351](https://github.com/MColbrook/AIM/blob/b2ec0fac559f532fc0ed04fce81deea0ce07c68b/problems/351-can-one-small-initial-velocity-component-prevent-navierstokes-blow-up.md) · [AIM-Submitted · PR #260](https://github.com/MColbrook/AIM/pull/260) · [Submission files](https://github.com/yuiyuiui/AIM/tree/3209b1d9ccfab04babbfef8cfcb76e7fd2e43157/research/solutions/351-vanishing-initial-component/paper)

- 2026-12-21 · First manuscript · [Original](https://github.com/yuiyuiui/AIM/blob/3209b1d9ccfab04babbfef8cfcb76e7fd2e43157/research/solutions/351-vanishing-initial-component/paper/main.pdf) · [GitHub event 55642787609](https://api.github.com/repos/yuiyuiui/AIM/activity?ref=refs%2Fheads%2Fcodex%2Faim-351-vanishing-initial-component) · 2026-12-20T16:50:03Z
- 2026-12-23 · Clarified the external hypothesis in Theorem 2 in this edition

PDF SHA-256 · `fb47dac1acd5b4c3a8c0c5a0fa5bd76c4af4e9a10ecb970496b2ecc575fc7794`
