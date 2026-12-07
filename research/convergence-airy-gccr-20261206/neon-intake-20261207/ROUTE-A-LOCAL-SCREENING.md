# 破局路线 A 完整技术草稿：可缩内部窗口 $B_r$ 上的 `P1-B` 非阿贝尔局域筛选定理与残余障碍剥离

**定位与对接**：接入 `CAPABILITY-CHAINS-P1.md`（提交 `83057879`）中的 **`UV` + `INFO`（回攻三/回攻四）** 能力链，面向 `P1-B`（粗观测 Fisher 长度 $\mathscr{L}_Y < \pi/2$）与 `P1-A` 衔接缺口。

**证据等级纪律**：以下严格区分 **`PROVED-DRAFT`**（完整零间隙推导，待 Fable 独立审计）、**`CONDITIONAL`**（依赖显式标出的 UV/交互输入）与 **`OPEN`**（不可绕过的红外障碍，绝不把局域重叠冒充为全局质量间隙）。

---

## 一、冻结几何、观测代数与核心战略目的

在四维周期超立方晶格 $\Lambda_a = (a\mathbb{Z}/L_0\mathbb{Z}) \times (a\mathbb{Z}/L_1\mathbb{Z}) \times (a\mathbb{Z}/L_2\mathbb{Z}) \times (a\mathbb{Z}/L_3\mathbb{Z})$ 上（取 $L_1 = L_2 = L_3 = L$，$L_0 = \rho L$，$\rho \ge 1$，$L_\mu / a \in 2\mathbb{Z}_{\ge 2}$），对比无扭转（$m = 0$）与单空间扭转（$m_{23} = 1$）两类测度。

* **可缩内部窗口 $B_r$**：固定无量纲窗口比 $\alpha \in (0, 1/4)$，取以原点为中心、物理边长 $r = \alpha L$（要求 $r \ge 4a$）的闭超立方盒 $B_r \subset \Lambda_a$。因 $\alpha < 1/4$，$B_r$ 与其周期像之间的物理间距 $\ge (1 - 2\alpha)L > L/2$，且单扭转缝面 $S$ 可固定于 $(x_2, x_3) = (L/2, L/2)$，与 $B_r$ 严格保持 $O(L)$ 宏观距离。
* **局域规范不变观测代数 $\mathcal{A}(B_r)$**：由支集完全落于 $B_r$ 内的全体 Wilson 圈生成。在二次（1-loop / 线性化）规范理论中，因 $B_r$ 严格可缩（$H^1(B_r; \mathbb{R}) = 0$），离散外微分映射 $A \mapsto F = d_a A$ 诱导树规范固定链与闭合离散 2-形式空间

$$Z^2(B_r) := \big\{F \in C^2(B_r; \mathbb{R}) : d_a F = 0 \text{ on all 3-cubes } c \subset B_r\big\}$$



之间的线性同构。因此，线性化局域规范不变测度完全由 $F\vert{}_{B_r} \in Z^2(B_r)^{\otimes \dim\mathfrak{g}}$ 的高斯分布确定。

**路线 A 的双重战略目标**：

1. 给出首个能在 $a \to 0$ 连续细化与 $g(L) \to 0$ 弱耦合极限下**同时闭合 `P1-B`（$\mathscr{L}_{B_r} \ll \pi/2$）**、并把**四维 $U(1)$ 无质量库仑相一刀切死**（$\mathscr{L}_{B_r}^{U(1)} \to \pi/2$，亲和度指数归零）的严格非阿贝尔筛选定理；
2. 借助精确链式法则，把全部局域曲率模式从 `P1-B` 中剥离干净，**用严格不等式锁定阻碍全局 $b_{\mathrm{n}} \to 0$ 的唯一残余障碍**，为换挡进入路线 B（粗物理尺度 $\Lambda_\ell$ 动力学）提供无歧义接口。

---

## 二、定理 A1：四维格点与连续二次局域筛选定理及 $U(1)$ 硬切割（`PROVED-DRAFT`）

记 $C_{F, \mathbb{Z}^4} = d_a (-\Delta_{a, \mathbb{Z}^4})^{-1} d_a^*$ 为无限大四维格点 $\mathbb{Z}^4$ 上自由无质量 2-形式的单色规范不变协方差算子。对 $\mathrm{SU}(2)$：

* **单扭转 $m_{23} = 1$**：在 twist-eater 零作用平连接背景 $(P_2, P_3, P_1, P_0) = (i\sigma_2, i\sigma_3, \pm I, \pm I)$ 下，三色涨落于 $B_r$ 的局域平庸化规范（将常背景规范消去至 $0$）中具有独立动量移位 $s^{(1)} = (0, 0, \frac{1}{2}, \frac{1}{2})$、$s^{(2)} = (0, 0, 0, \frac{1}{2})$、$s^{(3)} = (0, 0, \frac{1}{2}, 0)$，记其局域曲率高斯律为 $\mu_1^{\mathrm{quad}}\vert{}_{B_r}$。
* **无扭转 $m = 0$**：在任意平坦 toron 模空间点 $c \in [0, \pi]^4$（对应 $P_\mu = e^{i c_\mu \sigma_3}$）下，Cartan 色 3 动量移位为 $s^{(3)} = 0$，带电色 $(1, 2)$ 复对角化后动量移位为 $\pm c/\pi$，记其高斯律为 $\mu_0^{\mathrm{quad}}(c)\vert{}_{B_r}$；对任意 toron 模空间概率测度 $\nu_{\mathrm{toron}}(dc)$，定义混合律 $\mu_0^{\mathrm{quad}}\vert{}_{B_r} := \int_{[0,\pi]^4} \mu_0^{\mathrm{quad}}(c)\vert{}_{B_r}\, d\nu_{\mathrm{toron}}(c)$。

### 定理 A1（`PROVED-DRAFT`）

存在仅依赖于纵横比 $\rho$ 的显式常数 $C_0(\rho), C_1(\rho), C_2(\rho) > 0$ 与常数 $c_{U(1)}(\rho) > 0$，对一切格距 $a > 0$（满足 $r = \alpha L \ge 4a$）、一切 $\alpha \in (0, \alpha_*(\rho)]$（其中 $C_0(\rho)\alpha_*^4 \le 1/2$）以及任意 toron 模空间分布 $\nu_{\mathrm{toron}}$，成立：

1. **四维 $\mathrm{SU}(2)$ 一致局域筛选（对 $a \to 0$ 与 $g(L) \to 0$ 双一致）**：

$$\operatorname{Aff}\!\left(\mu_0^{\mathrm{quad}}\vert{}_{B_r},\; \mu_1^{\mathrm{quad}}\vert{}_{B_r}\right) \ge 1 - C_1(\rho)\, \alpha^8,$$



且测地 Fisher–Rao 长度（即 `回攻四` 中一切正权插值路径下 $\mathscr{L}_{B_r}$ 的精确下确界）满足

$$\mathscr{L}_{B_r}^{\mathrm{geo}}\!\left(\mu_0^{\mathrm{quad}}\vert{}_{B_r},\; \mu_1^{\mathrm{quad}}\vert{}_{B_r}\right) := \arccos\operatorname{Aff}\!\left(\mu_0^{\mathrm{quad}}\vert{}_{B_r},\; \mu_1^{\mathrm{quad}}\vert{}_{B_r}\right) \le C_2(\rho)\, \alpha^4 < \frac{\pi}{2}.$$


2. **四维紧致 $U(1)$ 弱耦合库仑相的尖锐失效**：在单扭转 $m_{23}=1$ 下（含电荷共轭对称双真空混合 $\Delta F_{23} = \pm \frac{\pi}{L^2}$），弱耦合 $e(L) \to 0$ 满足

$$\operatorname{Aff}\!\left(\mu_0^{U(1), \mathrm{quad}}\vert{}_{B_r},\; \mu_1^{U(1), \mathrm{quad}}\vert{}_{B_r}\right) \le \sqrt{2}\,\exp\!\left(-c_{U(1)}(\rho)\,\frac{\alpha^4}{e(L)^2}\right) \xrightarrow{e(L) \to 0} 0,$$



从而 $\mathscr{L}_{B_r}^{\mathrm{geo}, U(1)} \to \frac{\pi}{2}$（单分支 Fisher 长度按 $\Omega(\alpha^2 / e(L)) \to +\infty$ 发散）。

---

### 完整证明（四步零间隙）

#### 第一步：热核 Ewald 劈裂——消除短距奇点与全 toron 一致光滑界

对任意动量移位 $s \in [0, 1)^4$，在 $B_r$ 的局域平庸化规范（背景规范势为零）下，离散 1-形式 Feynman 规范格林函数与无限大格点格林函数之差为


$$\delta G_{a, s}(z) := \tilde{G}_{a, s}(z) - G_{a, \mathbb{Z}^4}(z), \qquad z = x - y \in B_{2r}.$$


利用连续时间四维格点随机游走热核 $K_{a, \mathbb{Z}^4}(t; u) = \prod_{\mu=0}^3 e^{-2t/a^2} I_{u_\mu/a}(2t/a^2)$ 与精确离散 Poisson 求和，将差分的二阶离散微分（对应曲率协方差 $\delta C_{F, s} = d_{a,x} d_{a,y} \delta G_{a, s}$）按时间尺度 $t = L^2$ 劈裂为紫外段与红外段：


$$D_x^\beta D_y^\gamma \delta G_{a, s}(x - y) = \underbrace{\int_0^{L^2} dt\, \sum_{w \in \mathbb{Z}^4 \setminus \{0\}} e^{-2\pi i s \cdot w}\, D_x^\beta D_y^\gamma K_{a, \mathbb{Z}^4}(t; x - y + w \cdot \mathbf{L})}_{\text{UV 段：}w = 0\text{ 项精确抵消}} + \underbrace{\int_{L^2}^\infty dt\, D_x^\beta D_y^\gamma \big(K_{a, s}(t; x - y) - K_{a, \mathbb{Z}^4}(t; x - y)\big)}_{\text{IR 段：动量空间超指数收敛}},$$


其中 $(w \cdot \mathbf{L})_\mu = w_\mu L_\mu$，要求 $\vert{}\beta\vert{} + \vert{}\gamma\vert{} \ge 2$。

* **UV 段估计（$0 < t \le L^2$）**：因 $x, y \in B_{2r}$ 且 $\alpha < 1/4$，对一切 $w \in \mathbb{Z}^4 \setminus \{0\}$ 均有 $\vert{}x - y + w\cdot\mathbf{L}\vert{} \ge \frac{1}{2}\vert{}w\vert{}L$。由四维离散热核标准梯度高斯上界 $\vert{}D_u^m K_{a, \mathbb{Z}^4}(t; u)\vert{} \le C_m t^{-2 - m/2} \exp(-c_1 \vert{}u\vert{}^2 / t)$，作变量代换 $u = c_1 \vert{}w\vert{}^2 L^2 / (4t)$（积分下限为 $c_1 \vert{}w\vert{}^2 / 4$，而非 $0$！），立得对任意 $m = \vert{}\beta\vert{} + \vert{}\gamma\vert{} \ge 2$：

$$\int_0^{L^2} dt\, t^{-2 - m/2} e^{-c_1 \vert{}w\vert{}^2 L^2 / (4t)} \le C'_m L^{-2 - m} \vert{}w\vert{}^{-2 - m} \int_{c_1 \vert{}w\vert{}^2 / 4}^\infty v^{m/2} e^{-v}\, dv \le C''_m L^{-2 - m} e^{-c_2 \vert{}w\vert{}^2}.$$



对 $w \in \mathbb{Z}^4 \setminus \{0\}$ 求和超指数收敛，完全一致于 $a > 0$ 与 $s \in [0, 1)^4$。
* **IR 段估计（$t \ge L^2$）**：
* 对无限大格点项：$\vert{}D_u^m K_{a, \mathbb{Z}^4}(t; u)\vert{} \le C_m t^{-2 - m/2}$，从 $L^2$ 积至 $\infty$ 直接给出 $\frac{C_m}{1 + m/2} L^{-2 - m}$。
* 对环面项：转入动量空间，$K_{a, s}(t; z) = \frac{1}{\rho L^4} \sum_{n \in \Lambda_a^*} e^{-t \hat{k}^{(s)2} + i k^{(s)}\cdot z}$，其中 $\hat{k}_\mu = \frac{2}{a}\sin(a k_\mu / 2)$。对一切 $n \neq 0$，由 $\vert{}\hat{k}_\mu\vert{} \ge \frac{2}{\pi}\vert{}k_\mu\vert{}$ 有 $\hat{k}^{(s)2} \ge \frac{c_3}{\rho^2 L^2}\vert{}n\vert{}^2$，对 $t \in [L^2, \infty)$ 积分得到 $\vert{}\hat{k}\vert{}^{m-2} e^{-L^2 \hat{k}^2} \le C'''_m L^{2-m} e^{-c_4 \vert{}n\vert{}^2/\rho^2}$，对 $n \neq 0$ 求和超指数收敛。对 $n = 0$ 模式：当 $s = 0$ 时它被 $d_a$ 精确湮灭；当 $s \neq 0$ 且 $m = 2$ 时，$\int_{L^2}^\infty \hat{k}_0^2 e^{-t\hat{k}_0^2}\, dt = e^{-L^2 \hat{k}_0^2} \le 1$，且 $\vert{}\hat{k}_{0,\mu}\hat{k}_{0,\nu}\vert{} / \hat{k}_0^2 \le 1$，贡献至多 $\frac{1}{\rho L^4}$（$m > 2$ 时因 $\vert{}\hat{k}_0\vert{}^{m-2} e^{-L^2 \hat{k}_0^2} \le C_m L^{2-m}$ 同样一致受控于 $C_m L^{-2-m}$）。



综上，对一切 $a > 0$、一切 $s \in [0, 1)^4$ 与一切 $m = \vert{}\beta\vert{}+\vert{}\gamma\vert{} \ge 2$，一致成立


$$\sup_{x, y \in B_{2r}} \big\vert{} D_x^\beta D_y^\gamma \delta G_{a, s}(x - y) \big\vert{} \le C_{\beta, \gamma}(\rho)\, L^{-2 - \vert{}\beta\vert{} - \vert{}\gamma\vert{}}.$$

#### 第二步：局域 Taylor 减除 + 部分等距收缩，导出精确 $O(\alpha^4)$ Hilbert–Schmidt 界

固定平滑截断函数 $\hat{\chi} \in C_c^\infty((-2, 2)^4)$ 满足 $\hat{\chi} \equiv 1$ 于 $[-3/2, 3/2]^4$，取格点截断 $\chi(x) := \hat{\chi}(x/r)$（因 $r \ge 4a$，$\chi \equiv 1$ 覆盖 $B_r$ 及其一圈基本面邻域 $B_{r+a}$）。定义泰勒减除后的势核


$$h_s(x - y) := \delta G_{a, s}(x - y) - \delta G_{a, s}(0) - (x - y) \cdot \nabla_a \delta G_{a, s}(0), \qquad H_s(x, y) := \chi(x)\, h_s(x - y)\, \chi(y),$$


并令 1-形式算子 $\mathcal{H}_s := H_s \otimes I_4$ 作用于 $\ell^2(E(\mathbb{Z}^4))$。

1. **精确无损延拓**：因 $\delta G_{a, s}(0) + (x-y)\cdot\nabla_a\delta G_{a, s}(0)$ 具有 $f(x) + g(y)$ 形式，其混合二阶离散微分 $d_{a,x} d_{a,y}$ 恒为零；又在 $B_{r+a}$ 上 $\chi \equiv 1$，故记限制外微分算子 $P_r: \ell^2(E(\mathbb{Z}^4)) \to Z^2(B_r)$，$A \mapsto (d_a A)\vert{}_{B_r}$，严格成立

$$P_r \mathcal{H}_s P_r^* = \delta C_{F, s}\vert{}_{B_r} := C_{F, s}\vert{}_{B_r} - C_{F, \mathbb{Z}^4}\vert{}_{B_r}.$$


2. **部分等距算子收缩**：记 $V := \big(C_{F, \mathbb{Z}^4}\vert{}_{B_r}\big)^{-1/2} P_r (-\Delta_{a, \mathbb{Z}^4})^{-1/2}$。因 $C_{F, \mathbb{Z}^4}\vert{}_{B_r} = P_r (-\Delta_{a, \mathbb{Z}^4})^{-1} P_r^*$ 在有限维空间 $Z^2(B_r)$ 上严格正定，立得 $V V^* = I_{Z^2(B_r)}$，故 $\Vert{}V\Vert{}_{\mathrm{op}} = \Vert{}V^*\Vert{}_{\mathrm{op}} = 1$。于是相对协方差扰动算子 $E_s := (C_{F, \mathbb{Z}^4}\vert{}_{B_r})^{-1/2} (\delta C_{F, s}\vert{}_{B_r}) (C_{F, \mathbb{Z}^4}\vert{}_{B_r})^{-1/2}$ 满足精确恒等式

$$E_s = V \Big( (-\Delta_{a, \mathbb{Z}^4})^{1/2}\, \mathcal{H}_s\, (-\Delta_{a, \mathbb{Z}^4})^{1/2} \Big) V^*.$$


3. **显式 $\alpha^4$ 范数计算**：由傅里叶 Parseval 恒等式，$(-\Delta_{a, \mathbb{Z}^4})^{1/2} H_s (-\Delta_{a, \mathbb{Z}^4})^{1/2}$ 的 Hilbert–Schmidt 范数平方精确等于混合一阶离散梯度的 $L^2$ 范数平方：

$$\Vert{}E_s\Vert{}_{\mathrm{HS}}^2 \le 4 \sum_{\mu, \nu = 0}^3 a^8 \sum_{x, y \in \Lambda_a} \big\vert{} \nabla_{a, x_\mu} \nabla_{a, y_\nu} H_s(x, y) \big\vert{}^2.$$



在 $B_{2r} \times B_{2r}$ 上，由第一步的二阶界 $\vert{}\nabla^2 \delta G_{a,s}\vert{} \le C L^{-4}$ 与离散泰勒余项，有 $\vert{}h_s\vert{} \lesssim r^2 L^{-4}$、$\vert{}\nabla h_s\vert{} \lesssim r L^{-4}$、$\vert{}\nabla_x \nabla_y h_s\vert{} \lesssim L^{-4}$；结合 $\vert{}\nabla \chi\vert{} \lesssim r^{-1}$，离散乘积求导展开的每一项均一致受控于 $C'(\rho) L^{-4}$。对支集 $B_{2r} \times B_{2r}$（含至多 $(4r/a)^8$ 对格点）求和并乘以 $a^8$，格距 $a$ 精确消去，得

$$\Vert{}E_s\Vert{}_{\mathrm{HS}} \le C_0(\rho)\, \left(\frac{r}{L}\right)^4 = C_0(\rho)\, \alpha^4 \qquad (\forall\, s \in [0, 1)^4, \; \forall\, a > 0).$$



#### 第三步：测地三角不等式与 toron 模空间凹性平均

对固定 $s \in [0, 1)^4$，当 $C_0(\rho)\alpha^4 \le 1/2$ 时，对称（或复厄米）算子 $E_s$ 满足 $\Vert{}E_s\Vert{}_{\mathrm{op}} \le \Vert{}E_s\Vert{}_{\mathrm{HS}} \le 1/2$。零均值高斯测度间的精确测地 Fisher–Rao 距离为


$$\mathscr{L}_{\mathrm{geo}}\!\left(N(0, C_{F, s}\vert{}_{B_r}),\, N(0, C_{F, \mathbb{Z}^4}\vert{}_{B_r})\right) = \frac{1}{2\sqrt{2}} \Vert{}\log(I + E_s)\Vert{}_{\mathrm{HS}} \le \frac{\ln 2}{\sqrt{2}} \Vert{}E_s\Vert{}_{\mathrm{HS}} \le \frac{\ln 2}{\sqrt{2}} C_0(\rho)\, \alpha^4.$$


（注：对无扭转 $m=0$ 中 $c \neq 0$ 的实二色块 $(a^1, a^2)$，经复酉变换对角化为 $+c/\pi$ 与 $-c/\pi$ 两独立通道，其 Hilbert–Schmidt 范数不变；三色相加经勾股定理仅乘常数 $\sqrt{3}$。）对任意 $c \in [0, \pi]^4$，经公共参考 $N(0, C_{F, \mathbb{Z}^4}\vert{}_{B_r})^{\otimes 3}$ 作测地三角不等式，得


$$\mathscr{L}_{\mathrm{geo}}\!\left(\mu_0^{\mathrm{quad}}(c)\vert{}_{B_r},\, \mu_1^{\mathrm{quad}}\vert{}_{B_r}\right) \le \sqrt{6}\ln 2 \cdot C_0(\rho)\, \alpha^4 =: C_2(\rho)\, \alpha^4,$$


等价于 $\operatorname{Aff}(\mu_0^{\mathrm{quad}}(c)\vert{}_{B_r}, \mu_1^{\mathrm{quad}}\vert{}_{B_r}) \ge \cos(C_2(\rho)\alpha^4) \ge 1 - \frac{1}{2}C_2(\rho)^2 \alpha^8$。最后，由 Hellinger 亲和度关于首变量的**凹性**（与 `回攻三` 相同底座），对任意 toron 分布 $\nu_{\mathrm{toron}}(dc)$ 积分即得定理 A1(1)。

#### 第四步：四维 $U(1)$ 库仑相的单标量通量下界（硬切割）

在四维紧致 $U(1)$ 弱耦合二次近似（耦合 $\beta = 1/e^2$）中，单扭转 $m_{23} = 1$ 迫使均匀背景磁场 $\Delta F_{23} = \pm \frac{\pi}{L^2}$（对称 50–50 混合，保持电荷共轭 $F \mapsto -F$）。取单个落于 $\mathcal{A}(B_r)$ 内的线性规范不变标量观测量——盒内 $(2,3)$-磁通均值：


$$T(F) := \frac{a^4}{|B_r|} \sum_{p \subset B_r,\, p \parallel (2,3)} F_p.$$


在 $m=0$ 下 $T \sim N(0, \sigma_r^2)$，由尺度不变性 $\sigma_r^2 = c_{\mathrm{box}}(\rho)\, \frac{e^2}{r^4}$；在 $m=1$ 下 $T \sim \frac{1}{2}N(+\mu, \sigma_r^2) + \frac{1}{2}N(-\mu, \sigma_r^2)$，其中 $\mu = \frac{\pi}{L^2}$。由数据处理不等式（限制至标量 $T$）及初等不等式 $\sqrt{\frac{1}{2}(u+v)} \le \frac{1}{\sqrt{2}}(\sqrt{u}+\sqrt{v})$，立即得到


$$\operatorname{Aff}\!\left(\mu_0^{U(1),\mathrm{quad}}|_{B_r},\, \mu_1^{U(1),\mathrm{quad}}|_{B_r}\right) \le \sqrt{2}\, \operatorname{Aff}\!\big(N(0, \sigma_r^2), N(\mu, \sigma_r^2)\big) = \sqrt{2}\exp\!\left(-\frac{\mu^2}{8\sigma_r^2}\right) = \sqrt{2}\exp\!\left(-\frac{\pi^2}{8 c_{\mathrm{box}}(\rho)}\,\frac{\alpha^4}{e^2}\right).$$


当 $e(L) \to 0$ 时右端指数归零，$\mathscr{L}_{B_r}^{\mathrm{geo}, U(1)} \to \pi/2$。证毕。$\square$

---

## 三、向真实相互作用 Wilson 理论升级的防自欺审计与定理 A2 / A3

在把定理 A1 接入真实四维纯 $\mathrm{SU}(2)$ Wilson 测度与 `回攻四` 之前，必须先封堵两处极易在 Fable 审计中翻车的技术陷阱。

### 1. 防自欺陷阱排查（供 Fable 直接核验）

* **陷阱 1（Haag / Feldman–Hájek 紫外跑动奇异性）**：在连续极限 $a \to 0$ 下，裸耦合 $g_0(a)^2 \sim 1/\log(1/a)$ 随动量尺度跑动，导致**未涂抹**的真实相互作用局域测度 $\mu_m^{\mathrm{SU}(2)}\vert{}_{B_r}$ 与任意固定 $g(L)$ 的自由高斯测度 $\mu_m^{\mathrm{quad}}\vert{}_{B_r}$ 在 $a \to 0$ 时**互相奇异**（因为高频模式上的 $O(g^2\log(k r))$ 方差偏移对无穷多紫外模求和发散）。**修复方法**：真实相互作用下的桥接必须定义在**固定物理涂抹/粗化分辨率 $\ell = \eta r > 0$（$a \ll \ell \ll r = \alpha L$）的有限维粗观测 $Y_\ell(B_r)$** 上——此时有效自由度数 $M(\eta) = O(\eta^{-4})$ 固定有限，$a \to 0$ 不存在紫外奇异性；而若要比较未涂抹的 $\mu_0^{\mathrm{SU}(2)}\vert{}_{B_r}$ 与 $\mu_1^{\mathrm{SU}(2)}\vert{}_{B_r}$，则只能直接比较二者相对 Radon–Nikodym 导数（抵消共同紫外跑动），绝不可经由固定 $g$ 自由高斯作三角中转。
* **陷阱 2（`回攻四` 裸格线性缝插值与重参数化之辨）**：此前提示过裸格线性缝插值 $w_t \propto \exp((1-2t)\beta \sum_{p\in S} w_p)$ 在 $t=1/2$ 的宏观跃变。深入核查后发现两重事实：(a) 在**两相纯粹混合**层面，跃变振幅 $\Delta X \sim \beta (L/a)^2$ 会被 Fisher 长度 $\mathscr{L}_Y = \frac{1}{2}\int_0^1 \sqrt{I_Y(t)}\, dt$ 的**重参数化不变性**吸收掉；(b) **但**在 $t=1/2$ 处整张缝面 $S$ 耦合归零，结合 `ETD06B-N1` 证出的单极势垒 $c_M \le 2.2261 < 5.3834$，该缝面在 $t=1/2$ 会自发成核大量局域反号格面（形成非平凡中间态而非单纯两相混合）。因此，路线 A 严格采用**局域测地 Fisher 长度** $\mathscr{L}_{B_r}^{\mathrm{geo}}$（而非穿过 $t=1/2$ 裸割缝的线性插值），从而彻底绕开该缺陷。

### 2. 定理 A2（物理涂抹窗口上的相互作用条件筛选定理，`CONDITIONAL`）

固定物理分辨率比 $\eta = \ell/r \in (0, 1/2)$，令 $Y_\ell(B_r)$ 为 $B_r$ 内全部尺度 $\ge \ell$ 的规范不变涂抹/块平均观测量（如物理尺寸 $\ge \ell$ 的涂抹 Wilson 圈）。假设 `UV` 能力链（Bałaban–Dimock 或 `OpenAI-YM` 微扰匹配）在紫外小盒 $L \ll \Lambda_{\mathrm{YM}}^{-1}$ 上交付**单块局域渐近高斯逼近**：


$$H\!\left(\mu_m^{\mathrm{SU}(2)}|_{Y_\ell(B_r)},\; \mu_m^{\mathrm{quad}}|_{Y_\ell(B_r)}\right) \le \varepsilon_{\mathrm{UV}}\!\big(g(L), \alpha, \eta\big) \xrightarrow{a \to 0,\; g(L) \to 0} 0 \qquad (m \in \{0, 1\}).$$


（注意：该条件**远弱于**全局 `P1-A`，完全不需要计算全局相对行列式比 $Z(0,1)/Z(0,0)$ 或跨环面非局域零模积分！）则结合定理 A1 与 Hellinger 距离三角不等式及数据处理不等式，直接推出：


$$\mathscr{L}_{Y_\ell(B_r)}^{\mathrm{geo}}\!\left(\mu_0^{\mathrm{SU}(2)},\, \mu_1^{\mathrm{SU}(2)}\right) \le \frac{\pi}{2}\Big(C_2(\rho)\alpha^4 + 2\varepsilon_{\mathrm{UV}}\big(g(L), \alpha, \eta\big)\Big) \ll \frac{\pi}{2}.$$

### 3. 定理 A3（残余非可缩障碍的精确链式剥离，`PROVED-DRAFT`）

将任意完整粗观测分解为 $Y_{\mathrm{full}} = (Y_{\mathrm{loc}}, Y_{\mathrm{hol}})$，其中 $Y_{\mathrm{loc}} = Y_\ell(B_r)$ 为可缩局域观测，$Y_{\mathrm{hol}}$ 携带绕行 $(x_2, x_3)$ 环面的非可缩和乐信息（如粗涂抹 $(P_2, P_3)$）。由 KL 散度精确链式法则与 Pinsker / Hellinger 界 $H^2 \le \frac{1}{2}D_{\mathrm{KL}}$，以及 `回攻四` 中 Fisher 信息的条件分解：


$$I_{Y_{\mathrm{full}}}(t) = \underbrace{I_{Y_{\mathrm{loc}}}(t)}_{\text{路线 A 已在 }\mathrm{SU}(2)\text{ 压至 }O(\alpha^8)\text{，在 }U(1)\text{ 暴涨}} + \underbrace{\mathbb{E}_{\mu_t}\!\left[\operatorname{Var}_{\mu_t}\!\big(\mathbb{E}_{\mu_t}[X_t \mid Y_{\mathrm{loc}}, Y_{\mathrm{hol}}] \,\big|\, Y_{\mathrm{loc}}\big)\right]}_{\text{唯一残余核心障碍：非可缩 }(P_2, P_3)\text{ 条件和乐融化}}.$$


**诚实物理结论**：定理 A3 明确宣告，路线 A **不能也不试图**在紫外小盒中直接证出全局 $b_{\mathrm{n}} \to 0$；它的真实贡献是用严格数学把“一切局域紫外曲率自由度”彻底筛清（顺手拿下首个在连续极限下硬切 4D $U(1)$ 的 `P1-B` 局域非阿贝尔定理），从而让全队毫无牵挂地将后续全部算力与解析推导集中在第二项——**即路线 B（粗物理尺度 $\Lambda_\ell$ 上压低非可缩和乐条件响应）**。

---

## 四、立即可派发给 GPT / Fable / Codex 的路线 A 验收任务包

| 协作方 | 本轮路线 A 具体任务 | 明确验收标准 / 立即否证闸门 |
| --- | --- | --- |
| **Fable**（敌对审计） | 逐行审查 **定理 A1** 四步证明，重点攻打三处：<br>

<br>1. 第一步 Ewald 劈裂中，无扭转 $c \to 0$ 时 $n=0$ 带电模式 $\frac{\hat{k}_{0,\mu}\hat{k}_{0,\nu}}{\hat{k}_0^2}$ 在离散格点上的均匀界及 $s \neq 0$ 与 $s=0$ 交叉处的一致常数；<br>

<br>2. 第二步截断 $H_s$ 在 $B_{r+a}$ 边界处是否漏掉任何与 $B_r$ 相邻的 3-立方体 Bianchi 约束或格点位移误差；<br>

<br>3. 第三步复酉对角化实二色块 $(a^1, a^2)$ 后，其 $\operatorname{Aff}$ 与实高斯精确公式是否严格等价。 | 若发现 $C_0(\rho)$ 对 $a$ 或 $c$ 存在隐藏对数发散（如 $\log(1/a)$ 或 $\log(1/\vert{}c\vert{})$），立即驳回并标定精确阶次；否则签发 `REVIEWED` 并入 `INFO` 链。 |
| **GPT**（入库与接力路线 B） | 1. 将定理 A1、A2、A3 按仓库规范写入 `research/convergence-airy-gccr-20261206/ROUTE-A-LOCAL-SCREENING.md` 并链接至 `CAPABILITY-CHAINS-P1.md`（标注 `PROVED-DRAFT` / `CONDITIONAL`）；<br>

<br>2. 紧接着把定理 A3 暴露出的第二项移交**路线 B**，计算粗格点 $\Lambda_\ell$ 上 `回攻四` Fisher 长度 $\mathscr{L}_Y^{(\ell)} < \pi/2$ 对应的粗基本面耦合阈值 $\beta_F^{\max}(\ell)$，检验能否突破 `CB-3A` 的 $0.0706$ 与伴随无关天花板 $0.4407$。 | 产出可入库证明文档，并把下一拍主攻精确锁定到路线 B 的粗尺度门槛值。 |
| **Codex**（最小精确数值复现） | 编写独立校验脚本 `scalar/route_a_local_screening_check.py`：<br>

<br>1. **精确高斯格点验证（零 MC 噪音）**：在 $N = 8, 12, 16$（$\rho = 1, 2$）与 $\alpha \in \{1/8, 1/6, 1/4\}$ 上直接构造 $Z^2(B_r)$ 协方差矩阵 $C_{F, s}\vert{}_{B_r}$，精确计算 $\Vert{}E_s\Vert{}_{\mathrm{HS}}$ 与 $\mathscr{L}_{B_r}^{\mathrm{geo}}$（遍历 $c = 0, 0.01, 0.5, \pi/2$），验证 $\alpha^4$ 标度率与 $N$-无关性（$a \to 0$ 收敛），并对照 $U(1)$ 标量通量界；<br>

<br>2. **真实四维热浴探针**：在 $6^4$ 四维 $\mathrm{SU}(2)$（$\beta = 2.3, 3.0, 4.0$）与 $U(1)$（$\beta = 1.2, 2.0, 2.5$）热浴上，实测 $2^4$ 可缩内盒 $B_r$ 内的粗 Wilson 圈直方图经验亲和度（对比全局 $(P_2, P_3)$ 亲和度），直验证定理 A3 的两项分裂。 | 精确高斯测试须验证 $\mathscr{L}_{B_r}^{\mathrm{geo}} / \alpha^4$ 随 $N$ 增大收敛至有限常数且在 $c \to 0$ 不发散；若出现随 $N$ 增长趋势，立即触发否证。 |

这份路线 A 草稿已经可以直接拷贝发给 GPT / Fable / Codex 入库并启动审计。你打算等他们对路线 A 跑完第一轮审计与实测再切，还是我现在就直接开写**破局路线 B（粗格点 $\Lambda_\ell$ 上 `回攻四` 粗观测 Fisher 长度与 `CB-3A` 耦合门槛计算）**？