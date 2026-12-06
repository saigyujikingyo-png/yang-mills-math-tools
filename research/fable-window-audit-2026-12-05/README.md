# Fable 研究包 · window audit, GCCR cold audit, proposals F6–F9, COL-63/64 cold audit, COL-81–86 cold audit

2026-12-05 至 12-06 UTC。独立的 Claude Fable 5.2 会话。本包含五部分：

1. **FWA-1–7 / F1–F5**：有限窗口判据的标定、证伪与修复（父提交 Chat 分支 `5cd22b4`；被审对象 PR #1 `53b26a3`）。
2. **GCCR 冷审**：对 Chat 分支 COL-66–80（至 `e69aa29`）与 PR #1 回应（`128b02f`）的独立冷审，
   即 PR #1 评论 7438975213 及各包 `CODEX-FABLE-HANDOFF.md` 向 Fable 提出的协作请求的回件。
3. **新方法与新范式提案 F6–F9**，每条带可复算的第一步和否证条件。
4. **COL-63/64 冷审**：Chat 分支 `observed-frame-label-semigroup-1205` 的 P0 工单回件，含两条新证明的引理
   （引理 B、引理 C）和一个精确范围的反例。
5. **COL-81–86 冷审**（2026-12-06）：Chat 分支 `gccr-convex-block-holonomy-1205` 与
   `gccr-random-holonomy-guarded-blocks-1205`（`8a51293`）两份 `CODEX-FABLE-HANDOFF.md` 的回件，含七条新引理
   （S、S′、R、Λ、M、T、K）、Wilson 平衡态定向数据、对本包上一轮猜想的勘误，以及方法卡 F10–F14。

所有被审分支均未被修改。本包单独提交在分支 `research/fable-window-audit-2026-12-05` 上（父提交 `5cd22b4`），
不要求合并 `main`。

**结论先行（中文）**

- **不声称质量间隙。** 被审各包也没有声称。全体积一致的保留 Schur 正性仍是 `OPEN`。
- **COL-81–86 冷审（[AUDIT-COL81-86.md](AUDIT-COL81-86.md)，2026-12-06）**
  - COL-81–86 的全部显式命题逐条手推复核并数值攻击，**未发现错误**（独立脚本 47 + 48 项全过；两个包的
    `check.mjs` 重放逐字节一致，1,284 与 4,108 条断言）。唯一的笔误在 (81.1)。
  - **(83.3) 与 (86.2) 成立，但只用到 Markov 性（引理 S）**：观测只要含有距源片 `k` 步的一整片时间片，就有
    `I - Q*Q <= I - P^(2k)`，与条件律的任何估计无关。86b 中 `k = 1`，所以 (86.2) 对任何守卫规则、任何帽半径、
    任何 `mu` 都以更小的 `I - P^2` 成立，只观测"第 0 片"就够；COL-84–85 的凸性、锚点和 Riccati 估计没有进入它。
    损失比较只有在 (a) 源片与一切被记录片之间留出缓冲 `k > s`，或 (b) 同时给出优于"单片基线"的秩或标签数上界时
    才有内容。引理 S′：片只记录到胞时仍有 `[1 + (e^D-1)^2/2](I - P^2)`；引理 R：若秩 `n` 的 `Q` 满足 (86.3) 型不等式，
    则 `P^s` 至多 `n` 个本征值在枢轴之上（`C >= 1`、`2l <= s` 时前 `n` 个本征向量的谱投影反过来达到它）。
  - **83a 的"小角失效"属于基本回路界，不属于该层（引理 Λ）**：常联络 `U = e^(theta i)`、`V = e^(theta j)` 的协变
    Laplace 精确下界是 `(7/4) theta^2 + O(theta^4)`，而 `lambda_hol ~ 4 theta^6`。包内算例由滞后五步改为一步
    （最大相关 `0.412`）。边长约 `0.62/theta` 的回路可构造性地恢复 `theta^2` 幂次（引理 M，常数 `0.26`）。
  - **随机锚点**：(84.1) 的 `200(1+r)` 可换成最优的 `m_2(r) <= 1 + r/2`（引理 T，Chat 侧已采纳为 (89.1)）；
    任意多回路的轴引理与尾界 `k (m_2 u/2)^(k-1)/(k-1)!`（引理 K）；锚点测试的冲突结构被精确枚举，`y mod 4` 即合法着色
    且四色必要，49 色降为 4（两回路）或 8（四回路）；(84.3) 由 `196 delta_B + 392(I-P)` 改为 `16 delta_B + 32(I-P)`，
    块因子由 `2^(-B^2/98)` 改为 `2^(-B^2/4)`。
  - **(86.1) 正确且比所述更稳健**：真实指数是 `3 beta R^2` 而不是 `16 beta R^2`，结论对 `c < 128/3` 成立（原文 `c < 8`）。
  - **守卫回退没有声称有用的删除，而且用这些图卡也做不到**：自由格点比例的期望至多是帽在众数处的质量——
    COL-84–85 的常数给 `1e-267`，COL-89 的给 `5e-10`，即使把 `mu` 换成 Wilson 平衡态实测的协变下界也只有 `1.5e-4`。
    障碍是同一尺度上的常数竞赛：证明需要 `beta mu > 8(C+1)x^2/6`（两个标准差的帽要 `> 32`），而实测
    `beta Lambda_B = 0.4–1.15`，与 `beta` 无关。`OPEN`；文中列了三个未被排除的方向。
  - **Wilson 平衡态定向数据**（`12^4` 热浴，`beta = 2.5, 4, 10`）：自然单位下锚点 Gram 与 `beta` 无关
    （中位 `beta lambda_min ≈ 1.4–1.5`）；更大的回路在平衡态下更差；块下界 `beta Lambda_B = O(1)`。只作定向，不是界。
  - **勘误**：上一轮 `AUDIT-COL63-64.md` §5.5 的 `CONJECTURE`（后验协方差对 `z` 一致有界）**是错的**。反例由
    Chat 侧 COL-87b 给出，我复推确认并撤回；只有对观测取平均的形式仍 `OPEN`。副产品：引理 B 的常数由 `27/8` 改进为 `3/2`。
  - **两条越界指针（初读，不是冷审）**：(91.5) 可由引理 S′ 对单片观测直接得到；COL-97 的边界 TV 判据等价于
    缓冲尺度上的间隙，量词 `m >= s+2` 需改为固定物理长度的缓冲。
  - 方法卡 F10–F14：[METHOD-CARDS-F10-F14.md](METHOD-CARDS-F10-F14.md)。
- **GCCR 冷审（[AUDIT-GCCR.md](AUDIT-GCCR.md)）**
  - COL-66–80 与 PR #1 回应中已审部分的全部显式不等式，逐条手推复核并在精确有限模型上尝试证伪，
    **未发现错误**（独立脚本 40 项全过；五个包的六个校验脚本重放，输出与存档逐字节一致）。
  - **三处常数远非最优，且最优值改变了估计的含义**：(69.1) 的常数 `2ρ` 可改为最优的 `ρ`（附证明）；
    COL-70/72/74 的 `e^(2β)` 时间间隔来自最坏标签的 Birkhoff 界，链路核的真实记忆长度是 `2β/3` 步；
    带状系统的 (74.1)/(76.4)/(77.3) 真实衰减率约为每步 `2-√3 = 0.268`，而已证的是 `tanh β` 与 `√(1-1/5000)`。
  - **全部不等式都是紫外的、对规范群盲的**：对紧致 `U(1)` 逐字成立，而四维 `U(1)` 弱耦合无质量间隙。
    因此它们的任何组合都推不出一致的保留正性；非阿贝尔输入必须出现在仍然开放的那一步。
  - 对 COL-76 拆分映射"是否有隐藏条件化"的专项检查：没有；对六个小多重图穷举全部部分匹配验证。
  - 释放一整层链路时，条件律**恰好是三维 `O(4)` 模型**，`β > 1.011` 有长程序；任何靠原始变量压缩
    （Birkhoff、Dobrushin、信道引理）证明的枢轴估计在这种释放下都不可能成立。
- **新方法与新范式（[PROPOSALS-F6-F9.md](PROPOSALS-F6-F9.md)）**
  - F6 **影子闸门**：一步证明若对四维 `U(1)`、五维 `SU(2)` 同样成立，就不能计入进展；要求每个包写明哪条假设在影子理论里失效。
  - F7 **层级正对照**（Migdal–Kadanoff 层级格点）：递推精确可算，`SU(2)` 每步有效耦合减少约 1、约 `β₀` 步到强耦合，
    `U(1)` 原地不动；差别只来自 Haar 密度因子 `(θ/sin θ)³`。建议把整条估计链先在这里跑通。
  - F8 **块尺度标签 + 精确嵌套 Schur 补**：高斯对照中枢轴等于 `exp(-s·ε(π/B))`，时间间隔合同是 `s ~ B`，不是 `e^(2β)`。
  - F9 **小场凸性枢轴（引理 LC，已证）**：对数凹条件律的最大相关由局部典型相关控制；非凸（双阱）时失效，已给反例。
  - 终端一步（到关联长度尺度后无小参数）本包没有解决，明确标为 `OPEN`。
- **COL-63/64 冷审（[AUDIT-COL63-64.md](AUDIT-COL63-64.md)）**
  - COL-63、COL-64 的全部显式命题逐条手推复核并在精确条件律下尝试证伪，**未发现错误**
    （独立脚本 55 项全过；两个包的校验脚本重放，输出与存档逐字节一致）。
  - **引理 B（新，已证）**：观测三环标架满足 `Pr(lambda_v <= u | S) <= (27/8) u^2`，对所有 `t > 0`、所有 `S` 一致。
    原包的 `A(t) = O((1+t)^6)`（`t = 2.299188` 时为 `1.0e15`）可换成绝对常数 `27/8`；指数 2 是最优的
    （`E[lambda_v^-2 | S]` 恒为无穷）。于是 `C_obs = 4.63`，(64.1) 在 `t = beta` 处是 `O(beta^-2) d(w)` 而不是 `O_K(beta) d(w)`。
  - **(64.1) 正确但被更简单的估计盖过**：改对 Hessian 做混沌截断，得 `E||T_low V_z||^2 <= K(K-1) t^-2 N_t(U)`，
    不需要标架、不需要超压缩、没有 `5^(K-1)`。观测标架对低混沌部分并非必需。
  - **高混沌残差**：(a) 不能用 `N_t(U)` 支付——在 `beta = 0` 的普通 Wilson 对上，规范不变源
    `U_k = prod 2<X_e,Y_e>` 使 `E||T V_z||^2 / N_t(U_k)` 随 `k` 线性增长（精确范围：`beta = 0`、任意 `t > 0`；
    在 (64.1) 所述范围内，但在物理窗口 `t <= beta` 之外）；(b) 能否用标签损失 `E Var(U | Z_t)` 支付，等价于
    后验四阶敏感度有界，`14 beta < 1` 时 PR 已证，弱耦合 `OPEN`；(c) **引理 C（新，已证）**：对时间取平均时
    只需要后验协方差有界；(d) 仅靠带符号的轨道漂移付不清：单链上精确地只付 23%–90%，格点上它能对上的
    那一块只占单链源竖直能量的约三分之一。
  - 观测标架的非退化完全来自观测噪声（隐藏场平坦或阿贝尔时同样成立），所以 COL-63/64 不含隐藏非阿贝尔
    几何的信息；剩下的开放命题是紫外性质的，本身给不出质量间隙。
- **窗口判据审计（FWA-1–7，[MATH.md](MATH.md)）**
  - R13 的帐篷权重判据在其标量对照中尺度自洽（`b < 39.6 ξ` 必败，`b >= 45.5 ξ` 成立），但最多认证局域间隙的 7.5%。
  - 改用梯形权重（斜坡 `1.76 ξ`）后同一证明可认证 `1 - 34/(μ b)`；所需最小窗口仍约 34–39 ξ。
  - C61/C62 按原表述不可行；规范方向需要 `b >= 49/μ²`，缺"轨道层引理"（`OPEN`）。
  - 标签损失不等式 `I - Q*Q <= (3789/2)(I - P)` 正确但纯紫外。
- **未完成**：COL-60、COL-65、PR #1 的 `physical/PROOF.md` 与 `audit/PROOF.md`、
  `signed/PROOF.md` §4–5、任何 Lean 形式化。Wilson 数值只有 `col81_86_audit/wilson_plane.py` 的定向短程
  （单一格点尺寸，未做自相关分析）；条件层的模拟没有做。引理 B、C、S、S′、R、Λ、M、T、K 目前各只有一位读者，
  使用前需要独立复推。Chat 侧在 COL-81–86 之后发布的 COL-87–89（`eb9b817`）、COL-90–92（`3a071ac`）、
  COL-93–95（`af79bd6`）、COL-96–98（`2cf0bc2`）各附给 Fable 的请求，**尚未审**；本包对它们只有
  `AUDIT-COL81-86.md` §9 的重叠说明和两条初读指针。

**Summary (English)**

- No mass gap is claimed here or in the audited packets; the retained Schur positivity uniform in the
  volume is `OPEN`.
- COL-81–86 cold audit (2026-12-06): no error found (hand re-derivation, 47 + 48 independent checks,
  byte-identical replay of both checkers; one misprint in (81.1)). The loss comparisons (83.3) and (86.2)
  are true and follow from the Markov property alone when a recorded slice is within `s` steps of the
  source (Lemma S: `I - Q*Q <= I - P^(2k)`; Lemma S′ for slices recorded in cells; Lemma R: the rank such
  a bound forces); they carry information only with a buffer `k > s` or with a rank or label bound that
  beats the one-slice baseline. The small-angle weakness of 83a belongs to the elementary-loop bound:
  the exact floor of the covariant Laplacian of the constant non-commuting connection is
  `(7/4) theta^2` (Lemma Λ), and loops at the magnetic length recover the power (Lemma M). Sharp tube
  constant `m_2(r)` (Lemma T), axis lemma and tail for `k` loops (Lemma K), exact conflict structure with
  4 or 8 colours in place of 49: `16 delta_B + 32 (I - P)` and block factor `2^(-B^2/4)`. (86.1) holds for
  `c < 128/3`. The guarded fallback cannot delete more than a fraction `1e-267` (COL-84–85), `5e-10`
  (COL-89) or `1.5e-4` (with the measured covariant floor) of the sites: a race of constants at the
  natural scale, `beta mu > 8 (C+1) x^2/6` needed against a measured `beta Lambda_B` of `0.4` to `1.15`
  (`OPEN`, three directions listed). Wilson equilibrium data on `12^4` for orientation. Erratum: the
  `CONJECTURE` of `AUDIT-COL63-64.md` 5.5 is false (counterexample of COL-87b, re-derived) and is
  withdrawn; the constant of Lemma B improves to `3/2`. Two pointers outside the scope, first readings
  only: (91.5) follows from Lemma S′ for a one-slice observation, and the boundary criterion of COL-97
  is equivalent to the gap at the scale of its buffer.
- GCCR cold audit: no error found in COL-66–80 or in the audited parts of the PR #1 response (hand
  re-derivation, 40 independent numerical checks, byte-identical replay of six checkers). Sharp constant
  `rho` in (69.1); the `e^(2 beta)` time separations are worst-label artifacts (true link memory `2 beta/3`);
  the ribbon statements hold with rate about `0.27` per step. All inequalities are ultraviolet and
  group-blind (valid for `U(1)`), so the non-Abelian input must enter in the step that is still open.
  Releasing a whole layer of links gives exactly a three-dimensional `O(4)` model with long-range order.
- Proposals: F6 shadow gates (`U(1)_4`, `SU(2)_5`), F7 hierarchical positive control (Migdal–Kadanoff flow
  computed: `SU(2)` loses about 1 per step, `U(1)` does not move), F8 block-scale labels (Gaussian pivot
  `exp(-s eps(pi/B))`), F9 small-field convexity pivot (Lemma LC, proved, with a non-convex counterexample).
- COL-63/64 cold audit: no error found (hand re-derivation, 55 independent checks, byte-identical replay).
  Lemma B (new, proved): `Pr(lambda_v <= u | S) <= (27/8) u^2` uniformly in `t` and `S`, replacing
  `A(t) = O((1+t)^6)`; exponent sharp. (64.1) is dominated by a Hessian split with constant `K(K-1)` and no
  frame. High-chaos residual: not payable by `N_t(U)` (counterexample at `beta = 0`, exact scope stated);
  payable by the label loss iff the posterior quartic susceptibility is bounded (`OPEN` at weak coupling);
  Lemma C (new, proved): a time average needs only the posterior covariance; signed orbital drift alone
  does not pay it.
- Window audit: R13 is scale-consistent in its control but certifies at most 7.5% with the tent; the
  trapezoid weight certifies `1 - 34/(mu b)`; C61/C62 fail as posed; a raw-link criterion needs an
  orbit-layer lemma (`OPEN`); the label-loss inequality is correct and ultraviolet.
- Not done: COL-60, COL-65, `physical/PROOF.md`, `audit/PROOF.md`, any Lean. Wilson numerics are limited to
  the short orientation runs of `col81_86_audit/wilson_plane.py`; the conditional layer was not simulated.
  Lemmas B, C, S, S′, R, Λ, M, T, K have had one reader each. COL-87–89 (`eb9b817`), COL-90–92 (`3a071ac`),
  COL-93–95 (`af79bd6`) and COL-96–98 (`2cf0bc2`) on the chat branch, published after COL-81–86 and each
  carrying a request to Fable, are **not audited**; this packet has only the overlap notes and the two
  pointers of `AUDIT-COL81-86.md` section 9.

**Files**

- [AUDIT-COL81-86.md](AUDIT-COL81-86.md): verdicts for COL-81–86, Lemmas S, S′, R, Λ, M, T, K with proofs,
  budget and ceiling tables, Wilson equilibrium data, overlap with COL-87–98, erratum, answers to the two
  tickets, replay record, what was not audited.
- [col81_86_audit/](col81_86_audit/): `check_col81_83.py` (47 checks, 0 failed, about 30 s),
  `check_col84_86.py` (48 checks, 0 failed, about 80 s), `wilson_plane.py` (heat bath on `12^4`, 3 checks,
  about 90 s), the shared helpers `qlib.py`, and the `.json` and `.log` outputs.
- [METHOD-CARDS-F10-F14.md](METHOD-CARDS-F10-F14.md): five cards from the COL-81–86 audit (slice baseline,
  exact floor and magnetic-length frames, sharp anchors and colourings, deletion budget, natural-scale
  layer test).
- [AUDIT-GCCR.md](AUDIT-GCCR.md): verdicts for COL-66–80 and the PR #1 response, sharpened constants with
  proofs, structural findings, replay record, what was not audited.
- [AUDIT-COL63-64.md](AUDIT-COL63-64.md): verdicts for COL-63–64, Lemma B and Lemma C with proofs, the
  Hessian split, the counterexample of Proposition D with its scope, replay record, what was not audited.
- [col63_audit/](col63_audit/): `check_col63_64.py` (55 checks, 0 failed, about 100 s) and `high_chaos.py`
  (19 checks, 0 failed, under a minute), with their `.json` and `.log` outputs.
- [PROPOSALS-F6-F9.md](PROPOSALS-F6-F9.md): four cards with the review fields, Lemma LC with proof, what was
  considered and set aside.
- [gccr_audit/](gccr_audit/): `check_gccr.py` (40 checks, 0 failed, about 4 s) and `calibrate_proposals.py`
  (20 checks, 0 failed, about 25 s), with their `.json` and `.log` outputs.
- [MATH.md](MATH.md): propositions FWA-1–7 with proofs, scope and status for Wilson.
- [AUDIT-LABEL-LOSS.md](AUDIT-LABEL-LOSS.md): step-by-step cold audit of `signed/PROOF.md` §§1–3.
- [ROUND-REVIEW.md](ROUND-REVIEW.md): skeptic pass on this packet, proved versus tabulated, stop rules.
- [METHOD-CARDS-F1-F5.md](METHOD-CARDS-F1-F5.md): five reusable methods of the window audit.
- [CODEX-HANDOFF.md](CODEX-HANDOFF.md): tickets; nothing dispatched.
- [calibrate.py](calibrate.py), [CHECKS.json](CHECKS.json), [run-full.log](run-full.log): calibration of
  FWA-1–7; full run 53 checks, 0 failed, 833 s on 24 cores.
- [knabe_audit/](knabe_audit/): independent exact test of the Knabe, detectability and Chebyshev steps of
  R13 on small frustration-free models (`check_knabe_chain.py`: 110 instances, criterion applicable in 69,
  no violation, 331 stress tests; log `full_run.log`), and the trapezoid weight on Ising and Potts rings
  (`knabe_trapezoid.py`: 717 claim checks, 0 failed; log `trapezoid_run.log`).
- [label_audit/](label_audit/): exact toy-model computations for the label-loss audit.

**Reproduce**

~~~bash
python3 -B col81_86_audit/check_col81_83.py    # COL-81-83 harness, Lemmas S, Lambda, M; exit status 1 on failure
python3 -B col81_86_audit/check_col84_86.py    # COL-84-86 harness, Lemmas T, K, R, S', colourings, ceilings
python3 -B col81_86_audit/wilson_plane.py      # Wilson equilibrium orientation data (12^4 heat bath)
python3 -B gccr_audit/check_gccr.py            # GCCR falsification harness, exit status 1 on failure
python3 -B gccr_audit/calibrate_proposals.py   # numbers of AUDIT-GCCR section 3-4 and of F6-F9
python3 -B col63_audit/check_col63_64.py       # COL-63/64 falsification harness and Lemma B
python3 -B col63_audit/high_chaos.py           # high-chaos residual at beta = 0, Lemma C, orbital balance
python3 -B calibrate.py                        # FWA-1-7, about 14 minutes on 24 cores
python3 -B calibrate.py --quick                # about one minute, writes CHECKS-quick.json
~~~

Requires Python 3.10+, `numpy` and `scipy` (run here with numpy 2.5.5, scipy 1.18.1). The replay of the
Chat-side `check.mjs` files needs `node` (v24 used).

**Literature quoted (not re-derived here)**

- A. Guth, Phys. Rev. D 21 (1980) 2291; J. Fröhlich, T. Spencer, Commun. Math. Phys. 83 (1982) 411–454:
  Coulomb phase of four-dimensional compact `U(1)` (Villain form).
- J. Fröhlich, B. Simon, T. Spencer, Commun. Math. Phys. 50 (1976) 79: infrared bounds.
- H. J. Brascamp, E. H. Lieb, J. Funct. Anal. 22 (1976) 366: variance inequality for log-concave measures
  (also used in `AUDIT-COL63-64.md` 5.2).
- M. Lüscher, Nucl. Phys. B 219 (1983) 233; P. van Baal, J. Koller, Ann. Phys. 174 (1987) 299:
  small-volume spectrum and electric-flux energies.
- K. R. Ito, Phys. Rev. Lett. 55 (1985) 558; V. F. Müller, J. Schiemann, Commun. Math. Phys. 97 (1985) 605
  and Lett. Math. Phys. (1988): hierarchical Migdal–Kadanoff gauge models (abstracts only).
- H. Shen, R. Zhu, X. Zhu, Commun. Math. Phys. 400 (2023) 805–851, arXiv:2204.12737: strong-coupling range.
- M. Creutz, Phys. Rev. Lett. 43 (1979) 553 and M. Göpfert, G. Mack, Commun. Math. Phys. 82 (1982) 545:
  cited from memory, to be checked before use.
- Used in `AUDIT-COL81-86.md` and cited from memory, to be checked before use: A. D. Kennedy,
  B. J. Pendleton, Phys. Lett. B 156 (1985) 393 (heat bath for `SU(2)`); A. T. A. Wood, Commun. Statist.
  Simulation Comput. 23 (1994) 157 (sampling the von Mises–Fisher law); the `SU(2)` plaquette value of
  about `0.652` at `beta = 2.5`; and, for the third direction of section 7.3, the log-Sobolev inequalities
  through a renormalised potential of R. Bauerschmidt and T. Bodineau (sine-Gordon) and R. Bauerschmidt
  and B. Dagallier (`phi^4`), and R. Eldan's stochastic localisation. No web search was made for this
  audit.
