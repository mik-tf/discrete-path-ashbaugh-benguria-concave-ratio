# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Grok (xAI)
Priority auditor model family: ChatGPT (OpenAI)

## Commit log

| Date (UTC) | Commit | Milestone |
|---|---|---|
| 2026-12-30 | `48739d43f3ba` | Initial formulation, 3-step global proof, Lean 4 Core + Challenge.lean, Python verifier, zero-libm C99 interval certifier, figures, paper and intro |
| 2026-12-30 | `0d21caa52cfe` | Applied Round 1 cross-family referee revisions: sufficiency vs non-necessity, boundary scan fix, C99 domain and %a enclosures, Python runtime checks, spring-chain intro, and Wronskian/affine credits |
| 2026-12-30 | `f2e8297ba08f` | Applied Round 2 referee precision edits: C99 straddling/reversed selftests, separated rational/45-digit/binary64 descriptions, updated [GKS26] issue metadata, and aligned PROVENANCE/news-check audit scope |

## Authorship

- Idea and mathematical direction: Michaël Perreault (with consent of all named authors).
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, `Qwen (Alibaba)`), checked by an independent cross-family referee.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Remark 2 (Continuum limit and N = 2 quadratic bound) | new | Direct algebraic trace-determinant check for N = 2 proved here in prose and tested in binary64 Python | ChatGPT (OpenAI), Grok (xAI) |
| Proposition 3 (Counterexamples off C_N) | new | Cauchy interlacing and basis Rayleigh quotients outside Mathlib matrix scope | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 1 (Free spectrum and Green inverse G = L^{-1}) | new | Standard sine diagonalization proved here in prose; explicit Green cone identity L*G = I checked in exact rational Python | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 2 (Simplicity and positivity of ground state) | cited | Standard Jacobi recurrence and Perron-Frobenius sign argument derived here in prose | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 3 & Proposition 4 (Endpoint bound and cone maximizer existence) | new | Piecewise-linear concavity bound, two-site Courant-Fischer min-max, and compactness on C_N proved here in prose | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 4 (Sturm sign structure and discrete Wronskian W_i < 0) | new | Principal-minor Sturm chain interlacing (including zero nodes) proved here in prose; Wronskian identity checked at 45-digit precision (1e-38 tolerance) plus N=3 free zero-node test | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 5 Hellmann-Feynman derivative and Proposition 5 affine parametrization | new | Simple-eigenvalue perturbation differentiation and path reversal proved here in prose (Lean proves noInteriorContact and shiftRatioDrop) | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 6 Cauchy-Schwarz bound u_i^2 <= i K and discrete moment sum | new | Summation by parts and Cauchy-Schwarz setup proved here in prose (Lean proves momentEnvelope) | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 7 subpath Courant-Fischer bound, l = N strictness, and Theorem 1 assembly | new | Truncated path min-max, free sine uniqueness at l = N, standard pi < 22/7 bound invoked, and Theorem 1 uniqueness assembly proved here in prose (Lean proves shortPathStrict) | ChatGPT (OpenAI), Grok (xAI) |
| Ashbaugh-Benguria (1987, 1992) continuum bound lambda_2/lambda_1 <= 4 | cited | Classical continuum baseline motivating the discrete question | ChatGPT (OpenAI), Grok (xAI) |
| Huang (1999) and Jarret-Jordan (2014) Wronskian/linear-tilt precedents | cited | Continuum string Wronskian and convex additive path-gap linear-reduction precedents | ChatGPT (OpenAI), Grok (xAI) |

## Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI)
- Adjacent works audited: [AB87] (doi:10.1090/s0002-9939-1987-0875408-4, proof checked), [Hua99] (doi:10.1090/S0002-9939-99-05015-7, proof body checked), [HK06] (doi:10.1090/S0002-9939-05-08100-1, proof body checked), [JJ14] (doi:10.1063/1.4878120, Lemmas 1-2 checked), [JLS01] (doi:10.1137/S0895479800371530, proof body checked), [HLS23] (doi:10.1007/s12220-023-01284-z, Theorems 1.1 and 1.3-1.5 checked), [AB92] (doi:10.2307/2946578, journal record/abstract checked), [CLLW13] (doi:10.1090/S0002-9939-2012-11365-6, abstract/record checked), [GKS26] Taiwanese J. Math. 30 (2026), no. 6, 1325-1342 (doi:10.11650/tjm/250908, abstract/record checked), plus arXiv:2603.26172 and arXiv:2610.31223 (abstracts checked).
- Scope note: Inspected proof bodies and intermediate estimates of the closest discrete and Sturm-Liouville precedents ([AB87], [Hua99], [HK06], [JJ14] Lemmas 1-2, [JLS01], [HLS23] Theorems 1.1 and 1.3-1.5) and journal records/abstracts of [AB92], [CLLW13], [GKS26], arXiv:2603.26172, and arXiv:2610.31223; MathSciNet and zbMATH were not searched.
- Verdict: CLEAR
