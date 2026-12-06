# Fable 研究包 · window audit, GCCR cold audit, proposals F6–F9, COL-63/64, COL-81–86 and COL-87–98 cold audits

2026-12-05 至 12-06 UTC。独立的 Claude Fable 5.2 会话。本包含六部分：

1. **FWA-1–7 / F1–F5**：有限窗口判据的标定、证伪与修复（父提交 Chat 分支 `5cd22b4`；被审对象 PR #1 `53b26a3`）。
2. **GCCR 冷审**：对 Chat 分支 COL-66–80（至 `e69aa29`）与 PR #1 回应（`128b02f`）的独立冷审，
   即 PR #1 评论 7438975213 及各包 `CODEX-FABLE-HANDOFF.md` 向 Fable 提出的协作请求的回件。
3. **新方法与新范式提案 F6–F9**，每条带可复算的第一步和否证条件。
4. **COL-63/64 冷审**：Chat 分支 `observed-frame-label-semigroup-1205` 的 P0 工单回件，含两条新证明的引理
   （引理 B、引理 C）和一个精确范围的反例。
5. **COL-81–86 冷审**（2026-12-06）：Chat 分支 `gccr-convex-block-holonomy-1205` 与
   `gccr-random-holonomy-guarded-blocks-1205`（`8a51293`）两份 `CODEX-FABLE-HANDOFF.md` 的回件，含七条新引理
   （S、S′、R、Λ、M、T、K）、Wilson 平衡态定向数据、对本包上一轮猜想的勘误，以及方法卡 F10–F14。
6. **COL-87–98 冷审**（2026-12-06）：Chat 分支四个包 `gccr-async-ward-clock-1205`（`eb9b817`）、
   `gccr-transported-anchor-compression-1206`（`3a071ac`）、`gccr-mesoscopic-clock-locality-1206`（`af79bd6`）、
   `nonperturbative-stability-distillation-1206`（`2cf0bc2`）各自 `CODEX-FABLE-HANDOFF.md` 的回件，含新证明的
   引理 W、定理 W、引理 J1–J3、命题 J4、引理 G、S′_k、推论 S′、引理 K′、HM、命题 V、引理 E，二维 Wilson 圆环上的
   精确对照，四维盒子的中心扇区定向数据，对本包上一轮三个数字的更正，以及方法卡 F15–F20。

所有被审分支均未被修改。本包单独提交在分支 `research/fable-window-audit-2026-12-05` 上（父提交 `5cd22b4`），
不要求合并 `main`。

**结论先行（中文）**

- **不声称质量间隙。** 被审各包也没有声称。全体积一致的保留 Schur 正性仍是 `OPEN`。
- **COL-87–98 冷审（[AUDIT-COL87-98.md](AUDIT-COL87-98.md)，2026-12-06）**
  - 四个包的全部显式命题逐条手推复核并数值攻击，**未发现错误**（六个独立脚本共 193 项全过；四个包的六个
    校验脚本重放逐字节一致）。有一句文字说明是错的（(91.4) 之后，见下）。COL-93–95 与 COL-96–98 由主会话审；
    COL-87–89 与 COL-90–92 由两个分叉子会话并行审，其新引理和结论再由主会话手推并用另写的代码复测。
  - **COL-97：边界 TV 判据就是缓冲尺度上的间隙（引理 W、定理 W）。** 只要观测记录了时间窗两端片的胞，
    边界倾斜律与平稳律的全变差就等于一个只依赖 `P`、`f` 和两个缓冲的窗口量 `TV^W`（相差至多 `(e^(2D)-1)/2`），
    COL-91 的标签结构不进入。`gamma min(bL,bR) >= 2.268` 时判据成立；判据成立则 `gamma m >= 0.0953`，且
    `d_1(w) >= 17/(196 m)`（包内常数是 `1/(1024 m)`）。所以交接 P1 要证的是全变差形式的质量间隙，不是更弱的
    边界混合性质。可测形式：任何平衡的规范不变事件，都不能凭它在板两端同时发生而以高于 `5/8` 的概率被预测。
  - **COL-97 缺两个量词。** (i) 原文允许 `m >= s+2`，即缓冲只有一步；在精确可解的二维 Wilson 模型（`N` 条链路的
    圆环）里，弱耦合时判据因此失效，尽管该模型有间隙：`N = 4`、`beta = 40, 160` 时 `TV = 0.38, 0.49`，需要
    1.2–1.7 个关联时间的缓冲。(ii) "所有体积"必须排除物理上过小的盒子：`4^3`、`6^3`、`beta = 2.5–2.8` 的四维盒子里，
    中心奇的见证（空间 Polyakov 圈的符号）在八步缓冲处仍给出 `TV >= 0.25–0.33`，而 `8^3`、`beta = 2.3` 没有信号。
    因此体积一致的证明必须用到禁闭尺度。
  - **COL-93–95：恒等式都对；(94.7)–(94.9) 的常数势垒形状不对。** 同步时钟的速率就是源相对的后验协方差
    `G(t) = E|Cov(U,S|Z_t)|^2 / E Var(U|Z_t)`（引理 J1），这正是 COL-87–89 交接要求的"平均/源相对"表述。
    任何时钟的积分都是同一个数 `log((2-d)/d)`，时钟只能重新分配速率。二维 Wilson 圆环上整条时钟可精确算出
    （命题 J4）：处处 `t G(t) < 1`，即 `V_s(t) <= (beta/t) d_s/2`。证书 (94.7) 可行当且仅当 `A` 压过
    `sup_u lambda_max(R(u), b(u)V(u))`，即它与自己的结论等价，远场矩阵 `F` 只决定乘子大小、不决定是否可行；
    常数势垒在可解模型里要付出真值 `J_s` 的 1.9–17 倍，且按 `(beta/N)/log(beta/N)` 增长。跳跃型接缝正相反
    （单条 Ising 链路：`G ≈ 2`，`beta = 5` 时 `V(beta/2)/V(beta) = 54`）。`CONJECTURE`（四维 `OPEN`）：弱耦合下
    `t >= theta_0 = O(1)` 时 `G(t) <= C/t`。两个可测的数决定是哪一种：跳跃指数 `T_w = 2 beta R(beta)/d(w)` 与
    `V(beta/2)/V(beta)`。建议改用依赖 `u` 的势垒 `A(u)`（3.7 节给出证书，预算是 `int b A du`）。
  - **COL-93**：(93.5) 对任何标签部分都成立（包括 `U_L = 0`）；(93.6) 的内容只有一行 `d_s >= V_L(beta)/(1 + 2 C_beta)`；
    标签部分可以取为"源在端片胞上的取整"，所以 `J_L` 是同一个问题放在 `eta` 网上。
  - **COL-95**：反模型与 (95.2) 都对；但 (95.2) 对任何局域作用量都成立——临界温度以下的 Ising 行精确满足它，
    间隙却指数小——所以它能排除 95a 的混合，排除不了更软的模式。
  - **COL-90–92：正确；但 (91.5) 及其上的一切都可由单片的胞得到（推论 S′）。** COL-91 的观测记录了与源相邻的
    端片的胞，于是 `I - Q*Q <= C'(I - P^2)`，`C' - 1 = (e^D-1)^2/2`：`beta = 2` 时是 `1.8e-6`，而包内 `C_beta - 1 >= 1`，
    并且滞后是 2 而不是 `s`。输运标架、行 Dirichlet 估计与 LC 都没有进入 (91.5)、(92.1)–(92.6)；(92.4) 的计数
    相对这一基线（`M^N` 个标签）不是压缩。**(91.4) 之后那句话是错的**："条件帽概率论证不能用于依赖实际锚点
    标签的中心"——它对每个非锚点位置都适用（引理 G），给出 `E[1 - f_keep] <= (1 - a_B) cap(6 beta, 1/(32B))^3`，
    `beta <= 10` 时不超过 `5.3e-11`：在可达耦合下新观测同样读出每一个胞。(91.3)–(91.4) 本身正确，但要到
    `beta > 2.3e9`、`beta > 5.9e11` 才有内容。
  - **COL-87–89：正确。** 两条新引理（轴引理的迹形式 K′、回路的精确调和恒等式 HM）去掉了轴与边的选择，
    (88.10) 的 `69120 C_*` 改进为 `1568 C_*`，结论不变。被撤回的全 `z` 协方差界，其不加权的平均形式是定理
    （引理 E：`E tr Cov(S_e|Z) <= 4/tau_e`）；时钟真正需要的源加权形式仍 `OPEN`（5.6 节的三层比较与猜想 AD）。
    如包内所说，(88.9)–(88.10) 支付的是局域标签误差的积分项，不是 `J_rand` 的界。
  - **怀疑派小结**：四个包之后关键路径不变，缺的仍是物理尺度上保留集体能量的下界。COL-93 以 `O(1)` 的代价把
    未知量从 `J_s` 换成 `J_L`；COL-94 把局域产生精确化为 `O(D0/beta)`，困难全在远场得分 `F`；COL-97 是间隙的改写。
  - **对本包上一轮数字的更正**：`2.6` 个关联时间（成立，同一论证的最优值是 `2.268`）；`0.69`（只是失效的粗充分
    条件，对称双阱链的精确值是 `log 4 = 1.386`）；`0.47`（当时注明未检验的估计，错了一倍，算得 `0.9605`）。
  - 方法卡 F15–F20：[METHOD-CARDS-F15-F20.md](METHOD-CARDS-F15-F20.md)。其中 F17 是新的评审闸门"正对照"：
    凡是"因为模型有间隙所以应当成立"的假设或证书，先要在有间隙且可精确求解的二维 Wilson 圆环上以同样的量词
    成立，且预算与真值同量级；它与 F6 的影子闸门互补。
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
    缓冲尺度上的间隙，量词 `m >= s+2` 需改为固定物理长度的缓冲。（两条现已由 COL-87–98 冷审确认并取代，见上。）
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
  `signed/PROOF.md` §4–5、任何 Lean 形式化。Wilson 数值只有定向短程（`col81_86_audit/wilson_plane.py`、
  `col87_98_audit/wilson_box.py`，未做自相关分析）；条件层的模拟和四维后验时钟的测量都没有做。
  引理 B、C、S、S′、R、Λ、M、T、K 以及本轮的引理 W、定理 W、引理 J1–J3、命题 J4 目前各只有一位读者
  （本轮引理 G、S′_k、K′、HM、E 有子会话与主会话两遍阅读），使用前需要独立复推。COL-98 引用的
  arXiv:2612.00849 未读。单链路不等式 `t mu' + mu <= (1+k)/2` 只有数值验证；3.7 节的 `CONJECTURE` 与猜想 AD
  是 `OPEN`。截至 2026-12-06 取回时，Chat 分支在 `2cf0bc2` 之后没有新包。

**Summary (English)**

- No mass gap is claimed here or in the audited packets; the retained Schur positivity uniform in the
  volume is `OPEN`.
- COL-87–98 cold audit (2026-12-06): no error found in any displayed statement of the four packets
  (hand re-derivation, 193 independent checks in six scripts, byte-identical replay of the six packet
  checkers); one prose remark is false. COL-97: for every observation that records the cells of the two
  end slices of a time window, the total variation between the boundary-tilted law and the stationary
  law is a window quantity `TV^W` of `P`, `f` and the two buffers (Lemma W); the criterion holds if
  `gamma min(bL, bR) >= 2.268` and implies `gamma m >= 0.0953` and `d_1(w) >= 17/(196 m)` (Theorem W), so
  it is the mass gap in total-variation form. Two quantifiers are missing: a buffer of fixed physical
  length (with buffer one the criterion fails in the solvable two-dimensional Wilson model at weak
  coupling, `TV = 0.38`, `0.49`) and volumes above the confinement length (centre-odd witness on `4^3`
  and `6^3` boxes: `TV >= 0.25` to `0.33` at a buffer of eight steps). COL-93–95: identities correct;
  the rate of the clock is the source-relative posterior covariance (Lemma J1), every clock has the
  same integral, and in the Wilson circle the whole clock is computed (`t G(t) < 1`, Proposition J4).
  The certificate (94.7) is feasible exactly when `A` dominates `sup_u lambda_max(R(u), b(u) V(u))`, so
  it restates its conclusion, and a constant barrier costs `1.9` to `17` times the true `J_s` in the
  solvable model; a barrier profile `A(u)` is proposed, with the `CONJECTURE` `t G(t) <= C` (`OPEN` in
  four dimensions) and two measurable numbers that decide between a diffusive and a jump-like seam.
  (95.2) holds for every local action, Ising rows included. COL-90–92: correct, and (91.5) with
  everything built on it follows from the cells of one slice (Corollary S′: `C' - 1 = (e^D - 1)^2/2`,
  lag 2), so (92.4) is not a reduction against that baseline; the remark after (91.4) is false (the cap
  argument applies to every non-anchor slot, Lemma G: expected deleted fraction at most `5.3e-11` for
  `beta <= 10`); (91.3)–(91.4) bind only for `beta > 2.3e9` and `5.9e11`. COL-87–89: correct; a trace
  form of the axis lemma (Lemma K′) and a harmonic identity for loops (Lemma HM) improve `69120 C_*` to
  `1568 C_*` in (88.10); the averaged covariance bound is a theorem in its unweighted form (Lemma E)
  and `OPEN` in the source-weighted form that the clock needs. Corrections to the previous round:
  `2.6` becomes `2.268`, `0.69` becomes `log 4 = 1.386`, and the untested estimate `0.47` was wrong
  (`0.9605`). Cards F15–F20, among them a new review gate, the positive control (F17).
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
  the short orientation runs of `col81_86_audit/wilson_plane.py` and `col87_98_audit/wilson_box.py`; neither
  the conditional layer nor a four-dimensional posterior clock was simulated. Lemmas B, C, S, S′, R, Λ, M,
  T, K, and Lemma W, Theorem W, Lemmas J1–J3 and Proposition J4 of this round, have had one reader each
  (Lemmas G, S′_k, K′, HM and E have had two readings, a forked sub-session and the main session).
  arXiv:2612.00849, cited by COL-98, was not read. The one-link inequality of Proposition J4(iv) is
  verified numerically only; the `CONJECTURE` of section 3.7 and Conjecture AD are `OPEN`. The chat branch
  had no packet later than `2cf0bc2` when it was fetched on 2026-12-06.

**Files**

- [AUDIT-COL87-98.md](AUDIT-COL87-98.md): verdicts for COL-87–98, item tables, Lemma W and Theorem W,
  Lemmas J1–J3 and Proposition J4, Lemma G, Lemma S′_k and Corollary S′, Lemmas K′, HM, E and
  Proposition V with proofs, exact tables for the Wilson circle, four-dimensional orientation data,
  answers to the four tickets, corrections to earlier statements, replay record, what was not audited.
- [col87_98_audit/](col87_98_audit/): `check_col87_89.py` (69 checks, about 30 s), `check_col90_92.py` (32,
  about 30 s), `check_col93_95.py` (42, about 5 minutes), `check_col96_98.py` (39, about 30 s),
  `wilson_box.py` (heat bath on `L^3 x 40`, 4 checks, about 5 minutes), `recheck_forks.py` (7 checks, 5 s;
  the main session's second reading of the sub-sessions' lemmas), the shared helpers `qlib.py`, and the
  `.json` and `.log` outputs. 193 checks, 0 failed.
- [METHOD-CARDS-F15-F20.md](METHOD-CARDS-F15-F20.md): six cards from the COL-87–98 audit (window form of
  boundary criteria and the balanced-event witness, rate profile and jump index, positive-control gate,
  trace and harmonic identities for loop frames, cap ceiling with sampled anchors, averaged covariance
  by estimator comparison).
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
python3 -B col87_98_audit/check_col96_98.py    # COL-96-98, Lemma W, Theorem W, Wilson circle; exit status 1 on failure
python3 -B col87_98_audit/check_col93_95.py    # COL-93-95, Lemmas J1-J3, Proposition J4, barrier profile (5 minutes)
python3 -B col87_98_audit/check_col90_92.py    # COL-90-92, Lemma G, Lemma S'_k, Corollary S'
python3 -B col87_98_audit/check_col87_89.py    # COL-87-89, Lemmas K', HM, E
python3 -B col87_98_audit/recheck_forks.py     # second reading of the lemmas of the two harnesses above
python3 -B col87_98_audit/wilson_box.py        # centre-sector orientation data on L^3 x 40 boxes (5 minutes)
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
- Used in `AUDIT-COL87-98.md`: the heat bath of Kennedy and Pendleton again (`wilson_box.py`). Quoted from
  memory for orientation in its section 2.5, to be checked before use: the string tension of `SU(2)` at
  `beta = 2.5` (lattice spacing about `0.19/sqrt(sigma)`), the critical extent `L sqrt(sigma)` of about
  `1.4`, and a glueball correlation length under two lattice steps at `beta = 2.5`. arXiv:2612.00849,
  cited by COL-98, was not read. No web search was made for that audit either.
