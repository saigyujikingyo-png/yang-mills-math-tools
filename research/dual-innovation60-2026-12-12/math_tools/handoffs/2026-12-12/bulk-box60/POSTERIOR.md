# 在逐个真实热输出上保留 4−ε 的幂次

采用 [UNIFORM §1](../heat-variance59/UNIFORM.md) 的固定紧连通半单群、原格子图 \(\mathcal G\)、顶点集合 \(\Gamma\)、\(N\ge L^{\epsilon_0}\)、热时间 \(t\)、\(\lambda=e^{-2ct}\)、后验 \(P_y\) 和轨道核。假定 \(\epsilon_t=e^{-ct/2}=o(\beta^{-B})\) 对每个固定 \(B\) 成立。对任一输出 \(y\) 固定，所有场矩均改按 \(P_y\) 与独立均匀锚点 \(x\in\Gamma\) 的乘积律计算。仍记 \(\mathcal E_p\) 为 [WINDOW](WINDOW.md) 半宽 \(\lceil\sqrt\beta\rceil\) 的盒外原边。对每个固定取向、任意确定偏移 \(z\)，\(p(x)\) 是 \(x+z\) 处相应原面。则任意固定 \(m\ge1,\ \delta>0\) 有
\[
 \left(\frac1N\sum_{x\in\Gamma}E_{P_y}
 \left| E_{P_y}[\chi_\pi(U_{p(x)})\mid\mathcal E_{p(x)}]
                       -\left(\dim\pi-\frac{c_\pi\dim\pi}{4\beta}\right)
                                      \right|^m\right)^{1/m}
                      \le C_{m,\pi,G,\delta}\beta^{-2+\delta}.      \tag{193}
\]
上端对全部 \(y,z\) 一致。该式是位置平均，不宣称每个给定的输出下任一特别指定的面都典型。

## 1　后验的矩形输入

固定 \(k,l\le C\sqrt\beta\) 和两条坐标轴。在 \(x+z\) 以相同取向放置 \(k\times l\) 原矩形。则
\[
 \left(\frac1N\sum_{x\in\Gamma} E_{P_y}
                          |I-U_{k,l}(x+z)|^m\right)^{1/m}
                          \le C_{m,G,C}\sqrt{kl/\beta}.             \tag{194}
\]
当 \(kl\ge\beta\) 时直接用紧性。否则按 [UNIFORM §2](../heat-variance59/UNIFORM.md) 将起始时间分成两个半圈，各在一个长度 \(<L\) 的共同开弧中选时间规。在一批内对互相重叠的时间增量与路径空间边对着色。同一原增量指在同一时间步、同一空间正边，故每项只与至多 \((2k-1)(2l-1)-1\) 个其他平移本冲突。连同两批共 \(O(kl)\) 种颜色。任意起点偏移可理解为取周期代表；当段穿越时间规切点时该批相应平移切点。

在一色内令 \(X_i=\sqrt{\beta/(kl)}(Q_i(X_{j_i})-Q_i(X_{j_i+k}))\) 为同一时间规的两端路径积差。任一条的模恰为归一矩形弦长。对任意子集 \(J\) 和任意确定环境向量 \(u_i\)，由 [PRODUCT (7)–(9)、第 3 节](../strip-tilt59/PRODUCT.md) 的逐步 Lipschitz 界，
\[
               E_\mu e^{\sum_{i\in J}\langle u_i,X_i\rangle}
                   \le\mathcal R_L\exp(C_G\sum_{i\in J}|u_i|^2).
\]
确实在步 \(j\) 只对 \(j_i\le j<j_i+k\) 的路径加权，用该页的环境函数乘
\(r_\beta^{-l}\sqrt{\beta/(kl)}\)，其中 \(r_\beta^{-l}\le C_G\)。这些路径在该步没有共同空间边，故 Lipschitz 常数的平方至多 \(C_G(\beta/k)\sum_{\rm active}|u_i|^2\)。把各步相加，每项只计 \(k\) 次。

对各 \(u_i\) 按充分小固定协方差的独立高斯积分，得
\(E_\mu e^{c\sum_{i\in J}|X_i|^2}\le\mathcal R_L C_G^{|J|}\)。按 [UNIFORM (17)](../heat-variance59/UNIFORM.md) 展开一色中的尾个数指数，用 \(D_{\rm KL}(P_y\|\mu)\le C N\epsilon_t\)，再合并所有颜色，得
\[
         \frac1N\sum_i P_y\{|X_i|>u\}
             \le C_G e^{-cu^2}+C_G kl(\epsilon_t+N^{-1}\log\mathcal R_L).
\]
积分到 \(C\sqrt{\beta/(kl)}\) 给 (194)。该步骤在原律上用的联合指数矩只作用于矩形的归一弦长统计，后验无须保留时间规选择的分布不变性。

## 2　带外力的局部框架归纳

在 [WINDOW §2–3](WINDOW.md) 的高概率事件和每个矩范数中，将概率空间换成上述乘积律，所有几何盒随 \(x+z\) 平移。命题 \(\mathcal P(\alpha)\) 只须对任意给定偏移的一个盒，在新空间上以高概率成立，且上端对偏移一致。初值和整棵轴树直段的证明按 (194) 逐条进行，所有相对位置偏移的次数为 \(\beta\) 的固定幂。小盒归纳也只取这些确定偏移的多项式次并集。所有几何、截断和换框架都是同一原场上的逐点运算。

记 \(S_y=S+\mathcal V\)，其中
\(\mathcal V=-\beta^{-1}\sum_{e\in\mathcal G}\log k_t(q_e,y_e)\)。
此时每边的一、二阶导数上端均为 \(C_G\epsilon_t/\beta\)，跨边二阶导数为零。原 \(S\) 的代数公式 (173)–(178) 保持，额外的 \(\mathcal V\) 只在原边上直接求导。由 (174) 对 \(Z=\tau Y\)，
\[
     |Z\mathcal V|\le C_J R^{4-j}\epsilon_t/\beta,\qquad
       |\mathcal H_Z(\mathcal V)|\le C_J \log(2R)\,\epsilon_t/\beta
                  \quad(j=2,3),
\]
这里 \(j\) 为 (171) 的核幂，\(\mathcal H_Z(\mathcal V)\) 表冻结方向二阶导数。于是 (188) 将 \(ZS\) 换为 \(Z S_y\) 后按相同精度成立。对每个 \(x\) 在 \(P_y\) 下分部积分，再对 \(x\) 平均，得到 (189)，继而得到新空间上的 \(\mathcal P(\alpha)\)。

同理在 [WINDOW §4](WINDOW.md) 中按 \(P_y\) 用
\(J_Z=Z S_y-\beta^{-1}\operatorname{div} Z\) 和 \(\mathcal H_Z(S_y)\)。式 (160) 仍是给定 \(x\) 及外边的恒等式，(190)–(191) 在新乘积空间取矩保持。后验一般不在内部顶点规范变换下不变。对三次项直接用
\[
   E_{P_y}[\sqrt\beta F\mid\mathcal E_p]
                 =E_{P_y}[\sqrt\beta(F-J_Z)\mid\mathcal E_p],
\]
这是取常量测试函数的原条件分部积分。故该条件均值的乘积空间矩为 \(O_\delta(\beta^{-1/2+\delta})\)，足以按 [WINDOW §5](WINDOW.md) 得到 (192)。单面高阶余项由 (194) 取得。特征标二阶微分在单位元的迹为 \(-c_\pi\dim\pi\)，Lie 投影坐标的微分为恒等，特征标一阶项为零。由此得到 (193)。

## 3　后验梯度与全部二范数方向

由 (193)，[UNIFORM (14)–(15)](../heat-variance59/UNIFORM.md) 的两个费用可以改成对每个固定 \(\delta>0\) 的
\[
    A(t)=C_G(1+\beta)^2\lambda^2,\qquad
    B(t)=C_{G,\delta}N\lambda^2
                       \big(\beta^{-4+\delta}+e^{-2\sigma t}\big).  \tag{195}
\]
只需在 (193) 取 \(m=2\) 和 \(\delta/2\)，再对固定原面取向及固定有限组标签求和。彩色盒数至多为 \(C_G(1+\beta)^2\)，给定盒外时逐边后验因子仍保持同色各盒条件独立。按该页其余步骤，所有中心化、规范不变、平方可积读数 \(F\) 同时有
\[
 \frac{w_F(t)+I_F(t)}{E|F|^2}
            \le C_{G,\eta,\delta}\beta^{\eta-2+\delta}
                            +o(\beta^{-P})\quad
     \text{若 }N e^{-4ct}\le\beta^{2+\eta},\quad 0\le\eta<2.         \tag{196}
\]
这里 \(F\ne0\)，\(P>0\) 任意固定，\(w_F\) 为后验预测范数平方，\(I_F\) 为在真实观测边缘律下的后验角梯度能量。取 \(0<\delta<2-\eta\) 给趋零的统一比值。该式按读数的真实二范数归一，不按上确界。

在整格取 \(N=L^4\)，[UNIFORM (22)–(23)](../heat-variance59/UNIFORM.md) 的读数热半衰期与必要放大条件可分别取
\[
     t_*\le\frac{4\log L-(4-\delta)\log\beta}{4c}+C_{G,\delta},
       \qquad
      \max_{0\le t\le t_*}\int_0^t (H_F-U_F-2c)(s)\,ds
       \ge (1-\delta/2)\log\beta+
                   \log\frac{b^2 V}{L^2 D}-C_{G,\delta}.           \tag{197}
\]
这里 \(0<\delta<2\)，第二式沿用该文真实物理块、\(D>0,V>0\) 条件及记号。第一式直接由 (195) 和 UNIFORM (20) 取足够大的加法常数；第二式用 \(V/2=\int_0^{t_*} I_F(s)ds\) 及 \(I_F(0)\le4\beta D/b^2\)，与该文相同。式 (197) 是必要条件，不能仅由其大噪声尾段推出全时间的充分放大上端。
