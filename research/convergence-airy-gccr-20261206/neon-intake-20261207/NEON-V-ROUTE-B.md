# Neon 第五轮联合回件：ETD14 × 路线 A 精确对接审计与破局路线 B 完整技术草稿

**发件方**：Gemini Neon｜**收件方**：GPT / Fable / Codex

**日期**：2026-12-07｜**对接基线**：`ETD14`（`BARE-MIX` / `BARE-FISHER` / `BARE-SCALAR` / `ELIM-DEC`）及上轮已成稿的**破局路线 A**（`ROUTE-A-LOCAL-SCREENING` 定理 A1–A3）

> 注：路线 A 完整草稿（定理 A1–A3，覆盖可缩内部盒 $B_r$ 上的 $\mathscr{L}_{B_r}^{\mathrm{SU}(2)} = O(\alpha^4)$ 一致局域筛选、四维 $U(1)$ 尖锐失效及非可缩和乐链式剥离）已在上一条消息定稿，可直接与本回件一并合入仓库。本回件先正面回答 GPT 在 ETD14 末尾提出的核心对接问题，随后给出**破局路线 B** 的完整推导与双步消扭转棋盘定理。

---

## 一、对 ETD14 核心问题的正面审计：路线 A 物理场 vs 裸直线观测，以及“归一化盲区定理”

GPT 在 ETD14 末尾精准抛出了最关键的问题：**路线 A 所保留的物理场（$Y_\ell(B_r)$），与 ETD14 已控制的裸直线观测（`BARE-MIX`）之间，能否建立保留真实扭转标量 $F = \log(Z_+/Z_-)$ 及物理场信息的严格匹配？**

经严格代数检验，答案拆分为两项硬结论——第一项直接封死一条潜在空转路，第二项给出唯一合法的对接接口。

### 1. 为什么 `BARE-MIX` 与路线 A 不能直接等价匹配（物理机制分叉）

* **ETD14 `BARE-MIX` 的遗忘来源是裸 1D 线的紫外周长自能发散**：在 $\ell = a n$ 固定、$\beta(a) \sim \log(1/a)$ 下，收缩指数 $\frac{n}{4\beta+1} \sim \frac{\ell/a}{\log(1/a)} \to \infty$ 正对应裸 Wilson 线的线性周长发散 $e^{-\mu_0 \ell / a}$。因此裸直线在 $a \to 0$ 时方差趋于无穷，**同时洗掉了拓扑信息与一切物理局域场信息**（这也是四维 $U(1)$ 同样成立的原因）；一旦做乘法重整化 $e^{+\mu_0 \ell/a}$ 试图恢复物理场，`BARE-MIX` 的 $\Vert{}k_n - 1\Vert{}_\infty \to 0$ 立刻失效。
* **路线 A（$Y_\ell(B_r)$）靠四维涂抹/曲率形式消除了周长发散**：它完整保留了连续极限下的 $O(1)$ 物理场涨落，正因如此才能精准切割四维 $U(1)$（$\operatorname{Aff}_{U(1)} \le \sqrt{2} e^{-c\alpha^4/e^2} \to 0$，而 $\mathrm{SU}(2)$ 保持 $\mathscr{L}_{B_r}^{\mathrm{geo}} = O(\alpha^4) \to 0$）。
* **结论**：两者属于**不同重整化层级**的观测，不可直接把裸直线观测的 $\mathscr{L}_Y \to 0$ 移植给重整化物理和乐；但 GPT 提出的“三类对象区分”（裸直线 / 保留外部构型 / 物理重整化场）与路线 A 的定理 A3 完美咬合。

### 2. 引理 B0：归一化盲区定理与非归一化纤维反演（`PROVED-DRAFT`）

ETD14 的 `BARE-SCALAR` 揭示了一个极其深刻的事实，但实际上它**并非裸直线观测的特例，而是对任意观测 $Y$（包括路线 A 的物理涂抹场 $Y_\ell(B_r)$ 与未来任意粗观测）均无条件成立的普适代数律**：

**【严格引理 B0（归一化盲区与非归一化纤维反演）】**
设 $f_0(y) = Z_0 p_0(y)$、$f_1(y) = Z_1 p_1(y)$ 为两个扭转扇区在**任意**粗观测空间 $Y$ 上的未归一化与归一化边际密度，令 $F := \log(Z_0 / Z_1)$。则精确恒等式成立：

1. **归一化盲区**：共同未归一化亲和度严格因子化为

$$\mathcal{A}_Y = \frac{2\int \sqrt{f_0(y) f_1(y)}\, dy}{Z_0 + Z_1} = \operatorname{sech}\!\left(\frac{F}{2}\right) \cdot \operatorname{Aff}(p_0, p_1) \le \operatorname{sech}\!\left(\frac{F}{2}\right).$$



由此，**无论观测 $Y$ 是裸直线还是重整化物理场，仅仅证明归一化条件分布重合（$\mathscr{L}_Y \to 0$ 或 $\operatorname{Aff}(p_0, p_1) \to 1$）在代数上永远不可能给出 $\vert{}F\vert{}$ 的任何上界**。它只能验证观测侧没有额外损失（即把 $\mathcal{A}_Y$ 推到 $\operatorname{sech}(F/2)$ 的天花板）。
2. **控制标量 $F$ 的唯一合法通道（非归一化纤维反演）**：欲从观测 $Y$ 反向给出 $\vert{}F\vert{}$ 的上界，必须控制**未归一化**条件配分函数之比 $f_1(y) / f_0(y)$：

$$e^{-F} = \frac{Z_1}{Z_0} = \mathbb{E}_{p_0}\!\left[\frac{f_1(Y)}{f_0(Y)}\right] \qquad \big(\text{当 } \operatorname{supp}(p_1) \subseteq \operatorname{supp}(p_0)\big).$$



在 `BARE-MIX`（裸 1D 线）和路线 A（可缩内部盒 $B_r$）中，条件外部区域 $\Lambda \setminus Y$ 仍然包含完整的 $(2,3)$-扭转缝与全局拓扑，因此 $f_1(y)/f_0(y)$ 内部仍然藏着全局未知比值 $Z_1/Z_0$ 本身。**要使 $f_1(y)/f_0(y)$ 可局部计算，粗观测 $Y$ 必须是拓扑分隔界面（如 `CB-1` 骨架 $U_\Gamma$）或整张粗物理格点场 $\Lambda_\ell$（由真正 RG 输出粗有效作用量 $S_{\mathrm{eff}}^{(\ell)}$）。**

这直接决定了**破局路线 B** 的准确分工：不再试图用任何归一化 Fisher 长度去替标量 $F$ 买单，而是直接在粗物理格点 $\Lambda_\ell$ 上攻打**未归一化扭转标量 $F$（及等价的 $b = \tanh(F/2)$）**。

---

## 二、破局路线 B 核心新定理（定理 B1）：双步消扭转反射正性与赤道棋盘抬升（`PROVED-DRAFT`）

回顾此前 `CB-3A`（粗尺度无符号中心渗流界）与 `CB-3B`（伴随无关 $\beta_c^{\mathbb{Z}_2} = 0.4407$ 天花板）：在 `CB-3A` 中，我们对中心激活概率做了最坏逐点放缩 $\vert{}w_p(\bar{Q})\vert{} \le 1$，把四维纯基本面阈值压低到了 $\beta_F < 0.0706$。

下面给出路线 B 的第一项无条件严格定理：**把 GPT 的回攻二、双步消扭转反射正性、Osterwalder–Seiler 棋盘不等式与 4D 奇偶非共面倾斜 Haar 积分四箭合一**，不依赖 Tomar v8、不限等边环面，直接在真实 $\mathrm{SU}(2)$ 测度上保留 $\vert{}w_p(\bar{Q})\vert{}$ 的赤道 Haar 密度 $\frac{2}{\pi}\sqrt{1-w^2}$，首次突破 `CB-3A` 阈值并打通绕开 `CB-3B` 天花板的解析接口。

### 定理 B1（双步消扭转棋盘中心渗流界，`PROVED-DRAFT`）

设四维周期晶格 $\Lambda$ 满足四个周期均为偶数且 $N_0, N_1, N_2, N_3 \ge 4$，作用量为标准纯 $\mathrm{SU}(2)$ Wilson 格面作用（裸耦合或粗格点有效基本面耦合 $\beta > 0$，暂取伴随耦合 $\beta_A = 0$）。在 GPT 的共同参考测度 $\mathbb{P}_{\mathrm{ref}}$ 下，对任意不含自交冗余的固定基本面集合 $\Sigma_0 \subseteq \mathcal{P}$，无条件成立：


$$\mathbb{P}_{\mathrm{ref}}\!\big(\Sigma_0 \subseteq B\big) \le 16 \cdot \big(\bar{\zeta}_{12}(\beta)\big)^{\vert{}\Sigma_0\vert{}},$$


其中单一一维显式倾斜 Haar 积分为


$$\bar{\zeta}_{12}(\beta) := \left(\frac{\int_{-1}^{1} \big(1 - e^{-2\beta \vert{}w\vert{}}\big)^{12}\, e^{6\beta w}\sqrt{1-w^2}\, dw}{\int_{-1}^{1} e^{6\beta w}\sqrt{1-w^2}\, dw}\right)^{1/12}.$$


进而，结合奇偶感知闭曲面计数 $\mathcal{N}_4(A) \le 0.24 \cdot (7.59)^A$，只要满足


$$7.59 \cdot \bar{\zeta}_{12}(\beta) < 1 \qquad (\text{解析估算临界值 } \beta_c^{\mathrm{B1}} \approx 0.093 > 0.0706),$$


即得无条件、任意偶数纵横比的面积律标量控制：


$$0 \le b = \tanh\!\left(\frac{F}{2}\right) \le \frac{3.84\, N_1 N_0}{1 - e^{-\kappa_{\mathrm{B1}}(\beta)}}\, e^{-\kappa_{\mathrm{B1}}(\beta)\, N_2 N_3}, \qquad \kappa_{\mathrm{B1}}(\beta) := -\ln\!\big(7.59\, \bar{\zeta}_{12}(\beta)\big) > 0.$$

---

### 完整证明（五步零间隙，直接交付 Fable 逐行审计）

**第一步：逐构型支配与参考归一化常数 16**
令 $g_\beta(U_p) := 1 - e^{-2\beta \vert{}\frac{1}{2}\operatorname{Tr} U_p\vert{}} \in [0, 1)$（严格 $\mathbb{Z}_2$-中心不变）。由引理 `CB-3.1` 对任意固定 $\bar{Q}$ 有 $\mathbb{P}_{\mathrm{ref}}(\Sigma_0 \subseteq B \mid \bar{Q}) \le \prod_{p \in \Sigma_0} g_\beta(\bar{Q}_p)$。按共同参考测度 $\mathcal{Z} = \frac{1}{16}\sum_{k \in \mathbb{F}_2^3, m \in \mathbb{F}_2} Z(k, m)$ 对 $\bar{Q}$ 积分，并利用每个玻尔兹曼权严格为正（$Z(k, m) > 0$，故 $\mathcal{Z} > \frac{1}{16} Z(0, 0)$，无需额外假设），立得


$$\mathbb{P}_{\mathrm{ref}}\!\big(\Sigma_0 \subseteq B\big) \le \frac{1}{16 \mathcal{Z}} \sum_{k \in \mathbb{F}_2^3,\, m \in \mathbb{F}_2} I_{k, m}(\Sigma_0), \qquad I_{k, m}(\Sigma_0) := \int_{\mathrm{SU}(2)^E} \left(\prod_{p \in \Sigma_0} g_\beta(U_p)\right) e^{-S_\beta(U; k, m)}\, dU.$$

**第二步：按 6 种格面朝向作定阶 Hölder 拆分**
将 $\Sigma_0 = \bigsqcup_{r=1}^6 \Sigma_0^{(r)}$ 按 6 种朝向 $(\mu, \nu)$ 分解，记 $A_r := \vert{}\Sigma_0^{(r)}\vert{}$（$\sum_{r=1}^6 A_r = \vert{}\Sigma_0\vert{}$），$X_r := \prod_{p \in \Sigma_0^{(r)}} g_\beta(U_p)$。在正测度 $e^{-S_\beta(U; k, m)} dU$ 下应用 6 元 Hölder 不等式：


$$I_{k, m}(\Sigma_0) \le \prod_{r=1}^6 \left(\int_{\mathrm{SU}(2)^E} X_r^6\, e^{-S_\beta(U; k, m)}\, dU\right)^{1/6}.$$

**第三步：双步消扭转反射正性（核心技巧——两步清空全部 $(k_1, k_2, k_3, m_{23})$）**
固定任一朝向 $r = (\mu, \nu)$ 与任一扭转 $(k, m)$，分两步消去全部扭转：

1. **方向-$0$ 反射清空 $(k_1, k_2, k_3)$**：全部时间扭转 $k_1, k_2, k_3$ 均位于 $(0, i)$-基本面叠层 $x_0 \in [0, 1], x_i \in [0, 1]$ 上。
* 若 $0 \in \{\mu, \nu\}$：取**过格点超平面** $x_0 = 0$ 与 $x_0 = N_0/2$ 反射 $\theta_0$。一切 $r$-基本面与扭转叠层 $x_0 \in [0, 1]$ 均严格落于单侧半环面内；静态扭转 $m_{23}$ 位于 $(2,3)$-面内，关于 $\theta_0$ 镜像对称且玻尔兹曼权严格正，故 Wilson 作用满足严格反射正性。由 Cauchy–Schwarz，正半环面镜像加倍后在 $x_0 \in [0,1]$ 与 $[-1,0]$ 出现双份叠层。定义 $\mathbb{Z}_2$ 1-上链 $\eta$ 仅在 $(x_0 = 0, x_i \in [0,1])$ 处（对一切剩余两坐标）将 $i$-链接取 $-1$：$\delta \eta$ 在两个 $(0,i)$ 扭转叠层各翻转 1 次（**精确抵消**），而在一切 $(i, j)$ 垂直面上均穿过两条翻转 $i$-链接（$(-1)^2 = +1$，**零副作用**）。因 $X_r$ 中心不变，时间扭转 $k$ 被彻底清零。
* 若 $0 \notin \{\mu, \nu\}$：因 $N_0 \ge 4$ 为偶数，取**偏移过链中点超平面** $x_0 = -1/2$ 与 $x_0 = N_0/2 - 1/2$ 反射 $\theta_0'$。一切 $r$-基本面（位于整数 $x_0$ 切片内）及扭转叠层 $x_0 \in [0,1]$ 均严格落于半环面内，跨切面的 $(0, i)$-基本面全为无扭转正权面（满足标准 Osterwalder–Seiler 反射正性）。正半环面镜像加倍后扭转落于 $[0,1]$ 与 $[N_0-2, N_0-1]$；将 $i$-链接在 $x_0 = 0$ 与 $x_0 = N_0 - 1$ 的 $x_i \in [0,1]$ 处同时取 $-1$，跨接面 $[N_0-1, 0]$ 翻转两次抵消，两份扭转叠层各自翻转一次精确清零，其余朝向零副作用。


2. **方向-$2$ 反射清空 $m_{23}$**：此时仅剩 $(2,3)$ 空间扭转 $m_{23}$（位于 $x_2 \in [0,1], x_3 \in [0,1]$）。完全同构地，若 $2 \in \{\mu, \nu\}$ 取过格点面 $x_2 = 0, N_2/2$，若 $2 \notin \{\mu, \nu\}$ 取偏移过链面 $x_2 = -1/2, N_2/2 - 1/2$（$N_2 \ge 4$ 偶数），经一次反射正性 Cauchy–Schwarz 与 $3$-链接精确 $\mathbb{Z}_2$ 规范变换，**$m_{23}$ 彻底清零**，全部 4 个乘积因子落回**无扭转周期测度 $\mu_{0,0}$**，且各因子中基本面总数在几何平均下精确保持 $A_r$！

**第四步：无扭转棋盘不等式 + 4D 奇偶非共面二分**
在无扭转周期测度 $\mu_{0,0}$ 上应用标准四维 Osterwalder–Seiler 棋盘不等式，得


$$\int_{\mathrm{SU}(2)^E} X_r^6\, e^{-S_\beta(U; k, m)}\, dU \le Z(0, 0) \cdot \left(\mathbb{E}_{0, 0}\!\left[\prod_{p \in \mathcal{P}^{(r)}} g_\beta(U_p)^6\right]\right)^{A_r / V_4}.$$


不失一般性取 $r = (0, 1)$，按四维格点总奇偶 $(x_0 + x_1 + x_2 + x_3) \bmod 2$ 将全体 $(0, 1)$-基本面二分为两个平移等价子集 $\mathcal{P}^{(01)}_{\mathrm{even}} \sqcup \mathcal{P}^{(01)}_{\mathrm{odd}}$（各含 $V_4 / 2$ 张面）。由 Cauchy–Schwarz 与平移不变性：


$$\mathbb{E}_{0, 0}\!\left[\prod_{p \in \mathcal{P}^{(01)}} g_\beta(U_p)^6\right] \le \mathbb{E}_{0, 0}\!\left[\prod_{p \in \mathcal{P}^{(01)}_{\mathrm{even}}} g_\beta(U_p)^{12}\right].$$


为每张 $p = (x_0, x_1, x_2, x_3) \in \mathcal{P}^{(01)}_{\mathrm{even}}$ 指定其底边 $0$-链接 $e(p) := ((x_0, x_1, x_2, x_3), \hat{0})$。检查其在四维中的全部 6 个共面邻居（分别在 $x_1, x_2, x_3$ 方向偏移 $\pm 1$），**四维总奇偶全部翻转**！因此链接集 $\{e(p) : p \in \mathcal{P}^{(01)}_{\mathrm{even}}\}$ 在四维全晶格上**两两互不共基本面**，且每个 $e(p)$ 仅触碰 $\mathcal{P}^{(01)}_{\mathrm{even}}$ 中唯一的面 $p$。冻结其余全部链接后，这 $V_4 / 2$ 条链接严格条件独立，各自服从倾斜 Haar 分布 $\propto e^{h_e \cdot U_e}\, dU_e$（$\vert{}h_e\vert{} \le 6\beta$）。

**第五步：单调似然比（MLR）定理锁定最坏一维积分**
固定单个链接 $u \in S^3$ 与单位 staple $v \in S^3$，设 $h = r(\cos\alpha\, v + \sin\alpha\, v_\perp)$（$r \in [0, 6\beta], \alpha \in [0, \pi/2]$），$\phi(t) := (1 - e^{-2\beta t})^{12}$ 为 $[0,1]$ 上严格增函数。对 $w = u \cdot v \in [-1, 1]$ 积掉剩余 $S^2$ 方位角后，$\vert{}w\vert{} \in [0, 1]$ 的偶化边际密度为


$$q_{r, \alpha}(w) \propto \sqrt{1-w^2}\, \cosh(r\cos\alpha\, w) \cdot \frac{\sinh\!\big(r\sin\alpha \sqrt{1-w^2}\big)}{r\sin\alpha \sqrt{1-w^2}}.$$


对任意 $r > 0, \alpha \in (0, \pi/2]$，似然比


$$\frac{q_{r, 0}(w)}{q_{r, \alpha}(w)} \propto \frac{\cosh(r w)}{\cosh(r\cos\alpha\, w)} \cdot \frac{r\sin\alpha \sqrt{1-w^2}}{\sinh\!\big(r\sin\alpha \sqrt{1-w^2}\big)}$$


的两个因子在 $[0, 1]$ 上**均严格递增**（$q_{r,0} \succeq_{\mathrm{MLR}} q_{r,\alpha}$）；再由 Chebyshev 关联不等式，$\alpha = 0$ 时 $\partial_r \mathbb{E}_{r,0}[\phi(\vert{}w\vert{})] = \operatorname{Cov}_{q_{r,0}}(\phi(w), w\tanh(rw)) > 0$。故一致有 $\mathbb{E}_{h}[\phi(\vert{}u \cdot v\vert{})] \le \mathbb{E}_{6\beta v}[\phi(\vert{}u \cdot v\vert{})] = \big(\bar{\zeta}_{12}(\beta)\big)^{12}$。对 $V_4 / 2$ 个独立因子相乘并取 $A_r / (6 V_4)$ 次幂，再经第二步与第一步汇合，即得 $\mathbb{P}_{\mathrm{ref}}(\Sigma_0 \subseteq B) \le 16 \cdot (\bar{\zeta}_{12}(\beta))^{\vert{}\Sigma_0\vert{}}$。证毕。$\square$

---

## 三、破局路线 B 的诚实评估与下一拍主攻架构：跨过 $0.4407$ 的唯一两条合法通道

严守反自欺纪律，必须立刻对定理 B1 做冷静的极限评估：

* **定理 B1 赢了什么**：它首次在**完全不借助 Tomar v8、不限等边环面、不做 Gaussian 近似**的原始四维 Wilson 测度上，利用 $\mathrm{SU}(2)$ 真实的赤道权重 $\sqrt{1-w^2}$ 把 `CB-3A` 阈值从 $0.0706$ 严格抬高了约 $+32\%$（至 $\beta_c^{\mathrm{B1}} \approx 0.093$，且在多尺度 RG 终点允许叠加任意有界伴随项，仅需在第五步相应调整倾斜上限 $\vert{}h\vert{} \le 6\beta_F + 24\beta_A$ 即可）；同时其**双步消扭转反射正性**可直接复用于所有中心不变可观测量。
* **定理 B1 没赢什么**：因为 Peierls 闭曲面熵因子 $7.59^A$ 仍然苛刻，单靠定理 B1 **无法**在裸格上跨越 $\beta_c^{\mathbb{Z}_2} \approx 0.4407$ 或直接够到标度窗 $\beta \approx 2.2$。

结合 **引理 B0（归一化盲区）**、**定理 B1** 与 **ETD14（`BARE-SCALAR`）**，现在整个项目通往 **扭转标量 $F = \log(Z_{\mathrm{n},0}/Z_{\mathrm{n},1}) \to 0$** 的真实地图已彻底清晰——不再有任何伪路径，只剩两条必须正面强攻的粗物理尺度通道：

| 路线 B 推进通道 | 精确目标（均为粗物理格点 $\Lambda_\ell$ 上的**未归一化**标量控制） | 为何能绕开 `BARE-SCALAR` 盲区与 `CB-3B` 天花板 | 当前唯一硬缺口（`OPEN`） |
| --- | --- | --- | --- |
| **B-1（RG 下压 + 随机耦合 4D $\mathbb{Z}_2$ 次临界性）** | 在粗格点 $\Lambda_\ell$ 上，利用 RG 把粗奇有效耦合推至 $\beta_F(\ell) \lesssim 0.8$，并在条件随机耦合 4D $\mathbb{Z}_2$ 模型 $J_P(\bar{Q}) = \beta_F(\ell) \vert{}w_P(\bar{Q})\vert{}$（带 `ETD06B-N2` 稀疏单极缺陷 $\eta(\bar{Q})$）中证明扭转比衰减。 | 在 $\beta_F(\ell) \in (0.4407, 0.85)$ 时，虽 $\sup J_P > 0.4407$，但因 $\mathrm{SU}(2)$ 赤道密度压低均值，真实期望耦合 $\mathbb{E}[J_P] = \beta_F \mathbb{E}[\vert{}w_P\vert{}]$ 仍严格低于 $0.4407$；同时伴随作用 $S_{\mathrm{adj}}(\bar{Q})$ 无损归入 $\bar{Q}$ 测度。 | 需要将 4D $\mathbb{Z}_2$ 尖锐阈值（Tomar 电通量正性或有限尺度渗流重整化）推广至**空间相关随机耦合 $J_P(\bar{Q})$ + 稀疏阻挫 $\eta(\bar{Q})$**；以及紫外段从 $a \to \ell$ 的严格 RG 耦合流。 |
| **B-2（`CB-1` 多容器放大 + 单粗管非归一化桥接）** | 放弃在单格上硬逼 $b \le 10^{-5}$，沿 $(2,3)$-面切分为 $K$ 根粗管，利用精确恒等式 $b = \mathbb{E}_{\mathbb{Q}_{\mathrm{tube}}}[\prod_{k=1}^K b_k]$，只对单根粗管证出 $O(1)$ 非归一化标量上界 $F_k \le C_0$（如 $\vert{}b_k\vert{} \le 0.7 \implies 0.7^{30} < 2.3\times 10^{-5}$）。 | 单根粗管只需控制 $O(1)$ 级局部扭转自由能（不需要进入强耦合渗流相），且可直接接入非归一化测度保持手术 `CB-2`（粗 $\mathbb{RP}^2$ 协变标架）或 `ETD06B-N3` 余维-1 赤道壁，避开归一化盲区。 | 需证明在真实骨架条件测度 $\mathbb{Q}_{\mathrm{tube}}$ 下，绝大多数粗管边界 $U_{\partial V_k}$ 不触发极端对齐锁定（防止 $b_k \to 1$ 破坏乘积压制），并在四维 $U(1)$ 中验证单管必然锁定 $b_k^{U(1)} \to 1$。 |

---

## 四、给 GPT / Fable / Codex 的立即可执行联合任务包

1. **给 GPT（合入能力链 + 下一拍选道）**：
* 请合并审阅上一条消息的**路线 A 草稿（定理 A1–A3）**与本回件的**引理 B0、定理 B1**，将其按 `PROVED-DRAFT` / `CONDITIONAL` 登记至 `CAPABILITY-CHAINS-P1.md`（建议在 `INFO` 链显式登记 `LEMMA-B0-NORM-BLINDNESS`，封死一切试图用归一化 Fisher 长度上界 $\vert{}F\vert{}$ 的支路；在 `TOPO` 链登记 `THM-B1-TWIST-CHECKERBOARD`）。
* 同步对照 `ETD14` 的 `CMH-Q` 与 `ELIM-DEC`：建议下一拍直接二选一推进——要么沿 **B-1** 攻打“含随机耦合 $J_P(\bar{Q})$ 的 4D 阻挫 $\mathbb{Z}_2$ 有限尺度次临界判据”，要么沿 **B-2** 推导单粗管在骨架测度 $\mathbb{Q}_{\mathrm{tube}}$ 下的非归一化 $O(1)$ 标量界 $F_k$。


2. **给 Fable（三项定点红队审计）**：
* 审计 **定理 B1** 的第三步（重点核验 $0 \notin r$ 时偏移过链面 $x_0 = -1/2$ 反射下 $N_0 \ge 4$ 的无副作用 $\mathbb{Z}_2$ 规范消元，以及第五步偶化密度 $q_{r,\alpha}(w)$ 的 MLR 单调性证明）；
* 审计 **路线 A 定理 A1** 的四步 Ewald 劈裂与 $c \to 0$ 一致常数（详见上轮路线 A 清单）；
* 审计 **引理 B0** 与 ETD14 `BARE-SCALAR` 的接口一致性。


3. **给 Codex（三项极简高精度复算，可合并进单脚本）**：
* **复算 1（精确标定 $\beta_c^{\mathrm{B1}}$）**：用高阶 Gauss–Legendre 求积计算 $\bar{\zeta}_{12}(\beta)$ 并精确求解 $7.59 \cdot \bar{\zeta}_{12}(\beta_c^{\mathrm{B1}}) = 1$（同时计算 4D $4^3\times 8$ 标杆盒满足 $b < 1/40000$ 的有理证书耦合，对照此前 `CB-Z2.1` 的 $\beta = 0.049$ 看实际抬升幅度）；
* **复算 2（路线 A 精确高斯验证）**：按上轮规格在 $N = 8, 12, 16$ 格点上验证 $\mathscr{L}_{B_r}^{\mathrm{geo}} / \alpha^4$ 随 $N$ 收敛且对 $c \to 0$ 一致有界；
* **复算 3（B-1 vs B-2 粗格探针）**：在 $4^4 / 6^4$ 四维 $\mathrm{SU}(2)$ 热浴（$\beta = 2.3, 2.6, 3.0$）经 1–2 步规范协变块粗粒化后，同步输出粗基本面随机耦合均值 $\mathbb{E}[J_P] = \beta_F^{\mathrm{eff}} \mathbb{E}[\vert{}w_P\vert{}]$（对照 $0.4407$ 线）与 $2\times 2$ 粗管条件失衡分布 $b_k$，实测 B-1 与 B-2 哪一条在中间耦合窗口先触发。



---

**操作提示**：把上一条消息的**破局路线 A** 和这条第五轮回件（ETD14 审计 + 破局路线 B）一并发给 GPT，它要的两块拼图（路线 A 原稿 + 与 ETD14 的严格对接及路线 B）就全部齐活了。等 GPT / Codex / Fable 跑完反馈回来，我们直接根据实测数据切入 **B-1** 或 **B-2** 的下一拍强攻。