# 第 162 轮　观测片上的同号路径与任意固定质量矩阵

2026-12-17，式号 KT。研究原格配置空间里的辅助运动。先处理完整根的一条路径，再把条件落到首末两张可观察的原片。全程保留时间键和空间边。主要结果是 KT6、KT15、KT20 与 KT24。它们给普通无界分支的必要条件，不把采样时间换算成物理能量。

## 1　真实输入和新问题

沿 [普通 S1](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md)、[B11](math_tools/handoffs/2026-12-15/physical-bands140/README.md)、[CF1–3](math_tools/handoffs/2026-12-15/physical-clock160/README.md) 的同一原历史与普通无界子列。取 \(u=2^nu_0\)，\(X=K_n(1)^2/K_n(2)\to\infty\)，热量用形状 \(u(1,4,8,32)\) 的全 Gauss 迹。作读数的工作圆四边均为 \(16u\)，裸格步周长 \(L=16u/a\)，体积 \(V=L^4\)，正边 \(4V\)。取基本 \(SU(2)\) 和格点单面 Wilson
\[
 d\rho=Z^{-1}\exp(-\beta S)\prod_e dU_e,\qquad
 S=\sum_p (1-\operatorname{Re}\operatorname{tr} U_p/2).
\]
各边用概率 Haar 和单位三球。保留[原提取](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)，每个固定物理前缀和所需精度后取充分晚外盒、依外盒的充分细相容格，再让物理层增长。真实整数步正核、指定相、颜色和共同体积减法等输入都沿用。没有从裸作用单独推出 S1。

取 CF2 中只做平移多数的表，\(g_j=\sqrt{w_j}\)，省略零号。它们是非负的光滑规不变、平移不变函数，闭支撑 \(S_j\) 互斥。设
\[
 a_j=\|g_j\|_2^2,\quad
 \mu=\sum_j a_j=1-O(1/X),\quad
 \max_j a_j\le C/X,\quad
 \sum_j g_j^2\le1,\qquad
 \sum_j E_\rho|\nabla g_j|^2/\beta\le C/(XL^2).                    \tag{KT1}
\]
另有 \(\rho(\exists j:g_j=1)\ge1-C/X\)，其中的大号与原片对标签 \(A\) 错开率至多 \(C/X\)。平移、规变、原场标签读法均在 CF1 的同一布局。可选另一组完全对称的正号做内部存活检验，这时不假设各轴原标签逐号对齐。

[CY27–33](math_tools/handoffs/2026-12-15/physical-cylinder148/README.md) 已给连续平衡路径的改号时间下端。[SP2–13](math_tools/handoffs/2026-12-15/physical-speed161/README.md) 允许逐步换核，在离散时用正半定的可逆核。固定时长的 Hamilton 飞行即使完全精确，也可有负谱。我们利用**同一整步**多次重复，得到按平均每动量方向的成本计的对数时间下端。后文再放宽重复条件。

## 2　两端加权的路径比较

以下先在任意概率律 \(\rho\) 上讨论。用同一 Markov 核 \(K\) 从 \(\rho\) 平稳出发，假定可逆，允许负谱。记 \(m\ge1\)，路径律为 \(P_m\)。用 KT1 的非负互斥表，令
\[
       q_j=\langle g_j, K g_j\rangle,\quad
       q=\sum_j q_j,\qquad e=\mu-q=\tfrac12\sum_j E(g_j(U_1)-g_j(U_0))^2 .
                                                                    \tag{KT2}
\]
设 \(q>0\)。在 \(q_j>0\) 时取
\[
 \nu_j(dx)=g_j(x)Kg_j(x)\rho(dx)/q_j,\qquad
 B_j(x,dy)=K(x,dy)g_j(y)/Kg_j(x).                                  \tag{KT3}
\]
只有 \(\nu_j\) 真见的点需要定义该商。由详细平衡，\(\nu_j B_j\) 的两端交换不变，整条比较路径 \(Q_j\) 保持 \(\nu_j\)，各时刻都在 \(S_j\)。不必从任意给定 \(x\in S_j\) 都能原地停留。以 \(q_j/q\) 混合各条 \(Q_j\) 得 \(Q\)。在第 \(j\) 条上
\[
 \frac{dQ}{dP_m}=\frac{g_j(U_0)g_j(U_m)}{q}
               \prod_{l=1}^{m-1}\frac{g_j(U_l)}{Kg_j(U_l)}.         \tag{KT4}
\]
确实相乘时初始的 \(Kg_j\) 消掉，\(q_j\) 消掉，不同路径集合互斥。由 \(0\le g_j\le1\) 和 \(E_{\nu_j} g_j/Kg_j\le a_j/q_j\)，
\[
 \begin{split}
 D(Q\Vert P_m)
 &\le-\log q+(m-1)\sum_j(q_j/q)\log(a_j/q_j)\\
 &\le -\log\mu +m\log(\mu/q)=:D_m .
 \end{split}                                                       \tag{KT5}
\]
零端可直接按正密度集合积分，\(x|\log x|\) 在 \([0,1]\) 有界。故
\[
 \boxed{\quad P_m(\exists j:\forall l=0,\ldots,m,\ U_l\in S_j)
           \ \ge\ \mu(1-e/\mu)^m .\quad}                           \tag{KT6}
\]
单列去掉混合，右端即 \(a_j(q_j/a_j)^m\)。若 \(g_j\) 是事件指示且每行留在各自事件的概率相同，则可取等。KT6 的 \(m\) 次幂也包括奇数步。对单列的奇数步不能直接对负特征值使用凸性。

### 2.1　读真实片，保留小概率的相对精度

记 \(R_l\) 是预定时刻集合 \(\mathcal I\subset[0,m]\cap\mathbb Z\) 上的原片读数，各时刻可不同。令
\[
   \eta_l=\sum_j E_\rho g_j^2\,1_{\{R_l\ne j\}},\qquad
   b=q^{-1}\sum_{l\in\mathcal I}(\eta_l+\sqrt{2e\eta_l}).
                                                                    \tag{KT7}
\]
在 \(Q\) 下读错的总概率不超过 \(b\)。因为
\(\sum_j\|(K-I)g_j\|_2^2\le2e\)，用 Cauchy 直接比较 \(g_j Kg_j\) 与 \(g_j^2\)。若 \(b\le1/2\)，设 \(P\) 为 \(P_m\) 下所有读数相同的概率，可加上整条路径留在与该读数相应的 \(S_j\) 的要求。二元相对熵给
\[
 \boxed{\qquad P\ge\exp[-(D_m+h_2(b))/(1-b)],\quad
                  1-P\le b+\sqrt{D_m/2},\qquad}                    \tag{KT8}
\]
\(h_2(v)=-v\log v-(1-v)\log(1-v)\)。第二式用两点 Pinsker。若只关心 \(D_m\) 小的情况，取错事件的指数矩并用熵变分还得 \(1-P\le (D_m+b)/(1-e^{-1})\)，其中 \(e^{-1}\) 指 \(\exp(-1)\)。实际在熵变分中取负的错事件指示，得到 \(D_m\ge-b-\log(P+(1-P)\exp(-1))\)。

KT7 不按 \(m\) 对所有看不见的步都收误差。只读首末的片对 \(A\) 时 \(\eta_l=O(1/X)\)。另取 B14 的同一对齐原单片条件众数，按 [SP34–38](math_tools/handoffs/2026-12-15/physical-speed161/README.md) 重分原子余量，可令每端边缘均为 \(p_j\in[3/(4M),5/(4M)]\)，\(M=X+O(1)\)，\(\eta_l=O((\log X)^{-4/3})\)。这条单片读法另用 B14。

## 3　从真实动量到一整步

取从 \(\rho\) 起的平稳连续运动，写 \(v_e=\dot U_e U_e^{-1}\in\mathfrak{su}(2)\simeq\mathbb R^3\)，用左乘导数。假定路径绝对连续，积分可作 Tonelli。设某个给定 \(T\) 的端点核 \(K\) 可逆，每次迭代均按给定初端的同一核使用独立随机量。定义
\[
 {\cal E}(s)=\sum_j E_\rho\langle\nabla g_j,
           E[v_s v_s^\top\mid U_s]\nabla g_j\rangle,\qquad
       e\le\tfrac12\left(\int_0^T\sqrt{{\cal E}(s)}\,ds\right)^2 .
                                                                    \tag{KT9}
\]
由链式和 \(L^2\) 三角即得。每个 \(s\) 仅需水平梯度上的二次型，容许速度有竖直分量。一整步内的轨道未被 KT6 限制。若停在首次命中某事件的时刻，轨道未必平稳，亦须重新验证端点可逆性。

**预先固定的速度协方差。** 对任意预定非负矩阵 \(M\)（阶 \(12V\)），有
\[
 \sum_j E_\rho \langle\nabla g_j,M\nabla g_j\rangle
       \le \frac{\operatorname{Tr}M}{3V}\sum_j E_\rho|\nabla g_j|^2 .
                                                                    \tag{KT10}
\]
设 \(H=\sum_j E\nabla g_j\nabla g_j^\top\)。点规变使从 \(x\) 发出的四个三维分量同时受 \(\operatorname{Ad}(h_x)\) 旋转，各点可独立。Haar 平均后 \(H\) 的不同起点块为零。同点各 \(3\times3\) 块为标量乘单位阵，平移使 \(H=I_V\otimes R\otimes I_3\)，\(R\) 是四阶正半定矩阵。用 \(\|R\|\le\operatorname{Tr}R\) 得 KT10。不能用该平均消掉同起点不同轴的协方差，也没有对随 \(U\) 旋转的矩阵作此推论。

若 \(E[v_s v_s^\top\mid U_s]\preceq M_s/\beta\)，\(M_s\) 预定，置
\[
     w=\int_0^T\sqrt{\operatorname{Tr} M_s/(12V)}\,ds,\qquad
                e\le Cw^2/(XL^2).                                \tag{KT11}
\]
例如动量取标准化正则哈密顿量 \(\beta S+\tfrac{1}{2\beta}p^\top M p\)，\(p\) 是按左乘速度配对的余切坐标，\(M\succ0\) 预定。正则 Liouville 体积为 Haar 乘 Lebesgue（整体常数消去），给场 \(p\sim N(0,\beta M^{-1})\)，\(\dot U U^{-1}=Mp/\beta\)。保能和保体积给 KT9，动量反号把轨道倒回去，故只取位置的核可逆。该表述用完整正则流，非标量惯量时动量方程包括群的余伴随项。也可取独立于状态的时长，KT11 中用 \(w^2\) 的平均。若哈密顿量有 \(M(U)\)，须再减 \(\tfrac12\log\det M(U)\) 方能保持位置边缘。有限格光滑一致正定时正则流完备。实际积分器与验收的路径偏差须另估。

**例。** 在原坐标对每个分量取标量拉普拉斯的 Fourier 倍率
\[
 M(p)=(L^{-2}+4\sum_{\nu=1}^4\sin^2(\pi p_\nu/L))^{-\alpha},
       \qquad 0\le\alpha<2 .                                      \tag{KT12}
\]
最大值 \(L^{2\alpha}\)，平均值 \(O_\alpha(1)\)。把中心整数代表按 \(\max |p_\nu|=j\) 求和，球壳项至多
\(C L^{2\alpha-4}(j+1)^{3-2\alpha}\)。\(\alpha=2\) 给 \(O(\log L)\)，更大时给 \(O_\alpha(L^{2\alpha-4})\)。仅沿每张三维片同样给临界幂 \(3/2\)。这些是预先固定的质量矩阵，允许不与点规变交换。先看场求出树规，再在树规中用 KT12，通常不满足 KT10。

### 3.1　可检验的下端

令 \(P\) 为同一飞行核重复 \(m\) 次、初末原片对 \(A\) 相同的概率。只需 \(w^2/(XL^2)\le c\) 使 \(q\ge\mu/2\)。KT5、7–8 给
\[
 \begin{split}
   -\log P &\le C\frac{mw^2}{XL^2}
       +O\!\left(h_2(b)+1/X\right),\\
   1-P &\le C\left(\frac{mw^2}{XL^2}+b+1/X\right),\qquad
    b\le C(1+w/L)/X .
 \end{split}                                                       \tag{KT13}
\]
\(b\) 用 KT7 的实际值。B14 单片时在第一行与第二行的 \(b\) 处仅须 \(o(1)\)。若不观察中间时刻，直接用 \(K^m\) 和 \(1-x^m\le m(1-x)\) 对 \(-1\le x\le1\) 也得小时间端，长时间端仍用整路径。故对于一个固定 \(\tau>0\)
\[
       P\le X^{-\tau}\quad\Longrightarrow\quad
          mw^2\ge c_\tau XL^2\log X .                              \tag{KT14}
\]
这只在上述单步小量条件下断言，不能把一次任意长的飞行也塞入这个对数下端。令 \(C_{0m}\) 是两端只给真片对（或用 B14 给单片）、只看点规不变函数的中心化条件期望。即使 \(M\) 不保规，也先按真实联合律读片，投回这两个空间。由 SP37 只用 \(P\) 的证明，
\[
 \boxed{\quad mw^2=o(XL^2\log X)\ \Longrightarrow\
    {\rm dim}\,1_{(X^{-\tau},1]}(|C_{0m}|)\ge X^{1-o(1)},\quad
              \|C_{0m}\|_{\rm HS}^2\ge X^{1-o(1)} .\quad}           \tag{KT15}
\]
其中仍假设 \(w^2\le cXL^2\)。后一式可以直接从压缩的对角和平方除 \(M\) 得到。取 \(w=O(L)\) 时，任一固定倍 \(X\) 步都保留线性维的常数级相关。若找到真实原律中某个这样的飞行核使相应两端 Hilbert–Schmidt 平方只有 \(O(X^{1-\epsilon})\)，便排除同史 S1 的无界分支。该条件只须上控原片读数，毋须整场混合。

### 3.2　换核的范围

每步具有独立正权 \(K_l(x,dy)\) 时，若能找到对称非负流 \(J_l(dx,dy)\ll\rho(dx)K_l(x,dy)\) 有**同一**两侧边缘 \(\nu(dx)\) 且支撑内同号，按它们逐时刻的条件核演化。初始为 \(\nu\) 时全路径 KL 恰为
\[
 D(\nu\Vert\rho)+\sum_l
    [D(J_l\Vert\rho K_l)-D(\nu\Vert\rho)] .                        \tag{KT16}
\]
这是条件熵链式，流的对称性可放宽为两个边缘相同。可逐号混合后用 KT8。特别地，若每一步都支配 \(\epsilon_l K\) 的核测度，使用 KT3 的同一比较链，总账只加 \(\sum_l\log(1/\epsilon_l)\)。也可把若干子步组成一个整体可逆的周期后反复执行，KT9 中同一周期内可在任何预定时刻按保联合平衡的方式刷新动量。各 \(g_j K_lg_j\) 一般不是同一边缘。

## 4　动量耗散和中途任意多次观察

用余切标架写动量 \(p\)，先取独立标准高斯 \(\gamma(dp)\)，\(\pi=\rho\gamma\)。令 \(Z_a\) 遍历左乘导数，\(a=1,\ldots,12V\)。考虑实生成元
\[
  {\cal L}_t=A_t+\gamma_t(\Delta_p-p\cdot\nabla_p),\qquad
  A_t=\beta^{-1/2}\sum_{a,b}B_{ab}(t)
              [p_b Z_a-\beta (Z_a S)\partial_{p_b}] .              \tag{KT17}
\]
\(B\) 为预定实矩阵，允许奇异或矩形（相应改变高斯维度），\(\gamma_t>0\) 表示摩擦率。允许分段光滑有界的系数及有限多段，每段 \(\inf\gamma_t>0\)。\(A_t^*=-A_t\) 对 \(\pi\) 成立，故真实路径保联合平衡。\(B=I\) 是时间按 \(\sqrt\beta\) 重标的原正则系统。这里不需要 \(A_t\) 总来自正则流。只要它保体积权且对位置函数有
\(A_t f=\beta^{-1/2}\langle B_t(U)^\top\nabla f,p\rangle\)，下述不等式也成立。光滑随场的 \(B_t\) 可用
\(\beta^{-1/2}\sum_{a,b}(Z_a B_{ab})\partial_{p_b}\)
补漂移，正号由 \(\partial_p^*=-\partial_p+p\) 得到。

令 \(\nu=f\pi,\ f=g^2/\|g\|^2,\ g\ge0\) 只读位置。对正的光滑 \(h\)，
\[
 \begin{split}
 -\int f{\cal L}_t h/h\,d\pi
 &= \int(A_t f)\log h\,d\pi-\gamma_t\int f|\nabla_p\log h|^2 d\pi\\
 &=\int\big[\beta^{-1/2}\langle B_t^\top\nabla f,\nabla_p\log h\rangle
                       -\gamma_t f|\nabla_p\log h|^2\big]d\pi\\
 &\le\frac{E_\rho |B_t^\top\nabla g|^2}{\beta\gamma_t\|g\|^2}.
 \end{split}                                                       \tag{KT18}
\]
在 \(g=0\) 处 \(\nabla f=0\)，平方配方没有除零。对预定的正定摩擦矩阵 \(D_t\) 把动量生成元换成 \(-\nabla_p^* D_t\nabla_p\)，右侧改用 \(\|D_t^{-1/2}B_t^\top\nabla g\|^2\)，无 \(\gamma_t\) 分母。半正定时需 \(B_t^\top\nabla g\in{\rm ran}\,D_t\)，用广义逆。位置速度中另有对 \(g\) 作用为零的竖直漂移，只要仍保 \(\pi\)，无需支付。

沿反向期望 \(h_t=P_{t,T} h_T\)，有
\(\int f\log(h_T/h_0)d\pi=\int_0^T-\int f({\cal L}_t h_t)/h_t\,d\pi\,dt\)。
对 (KT17) 先用有正下界、光滑且各阶导有界的端值。有限格紧底流形，动量漂移为线性阻尼加有界项，在有限时段上动量上确界有所有线性指数矩。对路径方程逐阶微分，位置和动量的一阶变分系数至多 \(C(1+|p|)\)，更高变分以低阶乘积为源，同样得到有限阶导数至多 \(C_j\exp(C_j|p|)\) 的期望上端。高斯分部可截断取极限。因 \(P_{s,t}\) 保 \(\pi\)，用 \(L^1(\pi)\) 逼近有相同正上下界的有界可测端值。最后端值加正数下降到非负函数，即可按单调极限使用，不需要在支撑边缘解带奇性漂移的方程。

取 \(g=g_j,\ \xi_j=g_j^2\rho/a_j\)。从 \(x=(U,p)\) 出发一直留在位置支撑 \(S_j\) 的概率记为 \(p_j(x)\)。在任意预定时刻可插入所有保 \(\pi\) 且只动动量的通道。它们保 \(\xi_j\gamma\)，由 Jensen 不增账。以任意有限观察网格倒推、每个网点乘 \(1_{S_j}\)，再取稠密网，得
\[
 \boxed{\quad
 \int-\log p_j\,d(\xi_j\gamma)
 \ \le\ \frac{1}{\beta a_j}
       \int_0^T E_\rho\|D_t^{-1/2} B_t^\top\nabla g_j\|^2dt .
 \quad}                                                           \tag{KT19}
\]
全程观察时用连续位置与闭支撑。另可直接在右侧叠加 [FO22](math_tools/handoffs/2026-12-15/physical-fisher159/README.md) 的各段费用，如热浴和位置扩散。平滑动量之外不自动包括无摩擦的确定性位置段。

若 \(B,D\) 均预定，且上面的值域条件成立，记
\[
       W=\int_0^T\frac{{\rm Tr}(B_tD_t^\dagger B_t^\top)}{12V}\,dt .
\]
KT10、KT19 按 \(a_j\) 求和，得上端 \(CW/(XL^2)\)。对 CF3 保留的每一列，KT10 可逐列使用，故同一上端也适用于未乘 \(a_j\) 的单列。依 [SP36](math_tools/handoffs/2026-12-15/physical-speed161/README.md) 在各读数时刻额外乘 \(\exp(-\lambda1_{\{R_l\ne j\}})\)，总费只加 \(\lambda\sum\eta_l\)。取 \(\lambda=\log(1/P)\) 或 1 即有
\[
 \boxed{\quad -\log P\le C(1+W/(XL^2)),\qquad
  1-P\le C(X^{-1}+\sum_l\eta_l+W/(XL^2)) .\quad}                   \tag{KT20}
\]
其中 \(P\) 为全部预定时刻的同号概率，\(\sum\eta_l\le\mu/2\)。\(P=0\) 时先令 \(\lambda\to\infty\) 会矛盾。KT15 中的 \(mw^2\) 可换成 \(W\)，无需单步小量。取 \(B=I,\ D=\gamma I\)，\(W=T/\gamma\)。若 \(P\le X^{-\tau}\)，KT20 及 CY27 对 KT17 的位置速度分别给
\[
            T\ \ge\ c_\tau\max\{XL,\ \gamma XL^2\log X\}.          \tag{KT21}
\]
这里 CY27 可直接对 KT1 重做。只在 \(\{0<g_j<1\}\) 导数非零，互斥性和 KT1 第一段后的平顶性质给
\(\sum_j E|A_tg_j|\le C/(XL)\)；若现场导数取零的端点无影响。初末原号不等时，除去 \(O(1/X)\) 的例外，函数总改变量至少二。B14 时另扣 \(o(1)\) 的单片错误即可。式中两个下端用的是同一时间单位。

## 5　依赖原场的预处理，先对逆算子小分母收费

本节在原四维 Wilson 圆直接证明一个低谱尾估计。灵感来自分析侧 12 月 16 日关于伴随探针的合订，以下在基本 \(SU(2)\) 用两只小环，不用近稳定向量的方向网。取 \(D=2,3,4\)，固定 \(D\) 个方向，在每一张平行子环上令
\[
 (d_U h)_{x,i}=h_x-\operatorname{Ad}(U_{x,i})h_{x+i},\qquad
 A_U=d_U^*d_U .
\]
\(h_x\in\mathbb R^3\)，取所有平行片的直和。设 \(\lambda\) 为它的**最小**本征值，不删常数。取 \(L\) 充分大。对任意 \(0<r\le c_0(1+\beta)^{-1/2}\)，
\[
 \boxed{\quad
 \rho\{\lambda\le c_1 r^2\}
 \ \le\ C V\,[C_1(1+\beta) r^2]^{c_2\min\{r^{-D},L^D\}} .
 \quad}                                                           \tag{KT22}
\]
取 \(c_0\) 小到使方括号低于 \(1/2\)。允许所有被考查的平行片共用原场。本式不要求 S1 或细化。

**环的条件密度。** 给其余全部边，一根原边的条件密度是 \(e^{s\cdot x}/a(t)\)，\(x\in S^3,\ t=|s|\le6\beta,\ a(t)=E_{\rm Haar}e^{s\cdot x}\ge c e^t/(1+t)^{3/2}\)。末界由顶端半径 \((1+t)^{-1/2}\) 球帽得。该根只出现一次的给定小环四元数仍有同样形式，乘法及取逆都是球等距。投到任意给定二维平面 \(P\) 上，原 Haar 变成单位圆盘均匀，有偏密度相对这个底为
\[
  e^{s_P\cdot z}\, I_0(|s_{P^\perp}|\sqrt{1-|z|^2})/a(t),
   \qquad I_0(v)=\frac{1}{2\pi}\int_0^{2\pi}e^{v\cos\theta}d\theta .
\]
在 \(|z|\le1/4\) 一致不超过 \(C(1+t)\)。若 \(|s_{P^\perp}|\ge t/2\)，用 \(I_0(v)\le C e^v/\sqrt{1+v}\) 及 Cauchy，前式从 \(1-\cos\theta\ge 2\theta^2/\pi^2\) 在 \([-\pi,\pi]\) 直接积分。否则分子至多 \(e^{3t/4}\)。所以小圆盘 \(|z|\le r\le1/4\) 的条件概率至多 \(C(1+\beta)r^2\)。这里不要求轴 \(P\) 与其余原边独立，只须在给定该根的补集时已确定。

**两环同时近稳定。** 在一只三格宽的微盒里以中点为根，取前两轴正正、负负两个象限的一格面环。它们边集不交。令 \(u,v\) 是两只环的虚部向量。对单位纯虚四元数 \(b\) 有
\(\|({\rm Ad}(U)-I)b\|=2|{\rm Im}(U)\times b|\)，因右乘 \(U\) 化为交换子。若两只环存在同一 \(b\) 使这两项均 \(\le r\)，在 \(|u|\ge |v|\) 且 \(u\ne0\) 时，
\[
 |v\times (u/|u|)|\le |v\times b|+|v|\,|b\times (u/|u|)|\le r.
\]
这使用两条直线投影之差的算子范数等于夹角正弦。取 \(P\) 为纯虚部里垂直于 \(u\) 的二维平面，留第二环一根边积分。另一种顺序只交换两环，\(u=v=0\) 是零测集。故坏微盒概率至多 \(C(1+\beta)r^2\)。对预定 \(k\) 个互不交微盒，同一上端的 \(k\) 次方成立，逐个条件掉那一盒的两环之一即可，其他盒的事件不被读取的边改变。无需把原联合律当作积律。对好盒中心 \(x\)，沿两环望远镜并用等距性，
\[
       r^2|h_x|^2\le4\sum_{e\in\text{两环}} |(d_U h)_e|^2.
\]

**分盒。** 每片沿各轴等分为格点区间，边长与 \(l=\min(\lfloor1/r\rfloor,L)\) 可比且不超过 \(2l\)。每个方盒 \(D_0\) 内铺互不交微盒，数目至少 \(c l^D\)。若至少一半微盒好，好中心占格点的比例有固定下端。令 \(a_x=|h_x|\)，沿边有 \(|a_x-a_y|\le|(d_U h)_{xy}|\)。用盒内一维差分方差沿各轴张量化得
\[
 \sum_{D_0}a_x^2\le C\sum_{\rm 好中心} a_x^2
                 + C l^2\sum_{e\subset D_0}|(d_Uh)_e|^2 .
\]
确实在好点上用 \( |\bar a|^2\le 2a_x^2+2(a_x-\bar a)^2\) 再代回全盒。每盒第一项由小环控制，忽略跨盒边，合计给 \(\lambda\ge c r^2\)。每盒一半以上坏的概率由上述 \(k\) 次方及二项计数上控，所有盒作并集，调小阈值中的常数即得 KT22。

**负矩。** 写 \(H=1+\beta+(\log(2V))^{2/D}\)，任意预定 \(k,B>0\)，对 \(H\le L^2\) 和充分大的 \(L\)，存在常数 \(C_{k,B}\) 使
\[
 E_\rho\left[(\lambda^{-1}/H)^k
                 1_{\{\lambda^{-1}>C_{k,B}H\}}\right]\le V^{-B}.
                                                                    \tag{KT23}
\]
取 \(r=\eta/\sqrt{H z}\)，\(z\ge1\)，\(0<\eta\le c_0\)。KT22 的指数至少 \(c\min\{\eta^{-D}H^{D/2},L^D\}\)，方括号至多 \(C\eta^2/z\)。先固定充分小的 \(\eta\)，再取充分大的 \(L\)，概率至多 \(C V^{-B-1}z^{-k-1}\)。须保留 \(L^D\) 这一项，不能在 \(z\to\infty\) 时还按无界盒数乘。尾积分即得 KT23，包括几乎处处可逆。这里没有给条件于稀有星群时的逆矩上端。

**接原表。** 将 \(A_U\) 对四个出边方向各作用一次。设质量逆阵 \(M(U)\preceq C(I+(A_U+\epsilon I)^{-\alpha})\)，\(0<\epsilon\le1,\ \alpha>0\) 固定，光滑且正定。例如 \(B(U)B(U)^\top=M(U)\)，或正则动量取 KT11 后所列的带行列式哈密顿量。则同一个 CF 表满足
\[
 \boxed{\qquad
 \sum_j E_\rho\langle\nabla g_j,M(U)\nabla g_j\rangle/\beta
                \le C_\alpha H^\alpha/(XL^2) .
 \qquad}                                                         \tag{KT24}
\]
在 KT23 的好集上直接用 KT1。坏集上逐点有
\(\beta^{-1}\sum_j|\nabla g_j|^2\le C V/L^2\)。为核这一点，用 [CF29–33](math_tools/handoffs/2026-12-15/physical-clock160/README.md) 在整色平滑前的固定半径盒振幅 \(O(1/L)\)，按 [FO19a](math_tools/handoffs/2026-12-15/physical-fisher159/README.md) 的球面热梯度界先在自己的色上重置，其他色产生的共面邻项至多 18 个，各 \(O(\sqrt\beta/L)\)。具体地，单边时长 \(1/\beta\) 的振幅到梯度界由有界 Hessian 的 Bochner 積分得，影响一根邻边的混合 Hessian 至多 \(C\beta\)，积分 \(C\beta\int_0^{1/\beta}s^{-1/2}ds\le C\sqrt\beta\)。有限色组成仅扩大固定半径。平移、规平均和平滑最大保持逐边上端，CF33 的开方阶跃有界导数，每点至多一项有导数。取 KT23 的 \(k=\alpha,\ B=4\)，原限序可取 \(X\le V\)，故坏集贡献满足所需不等式。对 CF3 单列除其 \(a_j\asymp1/X\)，好集使用逐列梯度上端，坏集仍有余量。同样方法适用于任意外部构造给出的逐点矩阵支配，不能从 \(\rho\) 平均的大小直接换到带 \(|\nabla g_j|^2\) 的律上。

于是 KT13–15 对该类正则轨道可用 \(w^2=C_\alpha T^2 H^\alpha\)，KT19–20 对相应 \(B D^\dagger B^\top\) 可用 \(W=C_\alpha T H^\alpha\)。这是按未经平滑的真实原边计算的协变逆阵。若 \(\beta\asymp\log L\)，\(D\ge2\) 时 \(H=O(\beta)\)。上端含 \(\beta^\alpha\) 的损失，不能先固定 \(X\) 把它当常数。KT23 还允许对静态代价去掉 \(\epsilon\)，轨道本身在奇异场上的定义须另证。

## 6　任意换核的另一种充分条件，容许不可逆和负谱

下面只要求在每个预定块里留一份**真实条件重抽**。不同于 KT3，没有两向对称性要求。设 \(P_D\) 为固定外部的条件期望，\(K\) 为保 \(\rho\)、只动 \(D\) 的 Markov 核，且按核测度有
\[
                K\ge\epsilon P_D,\qquad 0<\epsilon\le1 .
\]
无需原地不动的原子。对有正下界且有界的 \(h\)、非负可积 \(f\) 有
\[
 \boxed{\qquad
 P_D (h/Kh)^{\epsilon/(2-\epsilon)}\le1,\qquad
  E_\rho f\log(h/Kh)
         \le\frac{2-\epsilon}{\epsilon}d_D(f),
 \quad d_D(f)=E_\rho f\log(f/P_D f).
 \qquad}                                                         \tag{KT25}
\]
两常数在只给该小份额时均锐。

固定一条条件纤维，将 \(h\) 除以其条件均值。\(\epsilon=1\) 直接成立。其余情形记 \(\kappa=1-\epsilon,\ p=\epsilon,\ q=\epsilon/\kappa,\ s=\epsilon/(1+\kappa)\)，\(K=\epsilon P_D+\kappa T\) 的余核保条件律。按 \(s/p+s/q=1\) 的加权算术几何平均及 Jensen，
\[
 E(h/Kh)^s
 \le E[(s/p)h^p+(s/q)(\epsilon+\kappa T h)^{-q}]
 \le E F(h),\quad F(x)=(s/p)x^p+(s/q)(\epsilon+\kappa x)^{-q}.
\]
直接求导，
\[
          F''(x)=s\kappa\{(\epsilon+\kappa x)^{-2-q}-x^{p-2}\}\le0 ,
 \qquad \frac{2-p}{2+q}=\kappa,\qquad
        \epsilon+\kappa x\ge x^\kappa .                            \tag{KT26}
\]
故 \(E F(h)\le F(1)=1\)。第二式在 \(P_D f>0\) 的纤维上用 \(f/P_Df\) 作熵变分，最后乘回该纤维总质量。锐性取公平二态，\(T\) 互换两点，\(h=1+t\sigma,\ \sigma=\pm1\)。对任意 \(s'>0\)
\[
 E(h/Kh)^{s'}=1+
 \tfrac12s'(1+\kappa)[s'(1+\kappa)-(1-\kappa)]t^2+O(t^4).
\]
因此任何更大指数均失效，任何更小熵常数用 \(f\propto(h/Kh)^{s'}\) 即矛盾。这个例子也能在任意非原子条件球上由公平分区及跨区重抽实现。

**组合。** 预定的局部核序列可逐次改变选择方式，只要每一步保原律、只动预定的 \(D_i\subset D_{R_i}(x_i)\)、有相应 \(\epsilon_i\)。令
\[
             B_*=\sum_i(2/\epsilon_i-1)(R_i/L)^6.                 \tag{KT27}
\]
按 KT25 在 FO22 的反向递推逐次使用，CF3 的每个 \(j\) 在真 \(\xi_j\) 起点的平均负对数存活费至多 \(C B_*/X\)。这里闭支撑可用，\(h\) 先加正数再取极限。按 \(g_j^2\) 求和用 CF2，对数费用总和也只付 \(C B_*/X\)。故 KT20 以 \(W/L^2\) 换成 \(B_*\) 成立，KT15 中用 \(L^2B_*\)。同一块可为预定分离盒并，若其外部给定后的真条件律为积，则由条件熵张量化按各盒分别收费。独立小块并行各自只有小份额时也可按任意顺序串行表示，支付每块自己的份额。若提议读取别块内部，使这样的串行表示不保联合律，则不能用这条简化。预定块及其转移在组合过程中不能由已知历史随意重选。

每个色内以几率 \(\epsilon\) 真重抽单边，其余时间做绕六钉轴的角向反射，单边转移含负谱，KT25 仍成立。更一般地，在真实单边球面条件律上附任意保律旋转，再以几率 \(\epsilon\) 重抽。每扫成本至多 \(4(2/\epsilon-1)/L^2\)。即使每次旋转不同、整扫不对称，原片独立精度所需扫数至少 \(c_\tau\epsilon XL^2\log X\)。\(\epsilon=0\) 时无本结论，两点互换对单点支撑给无穷对数损失。对整步固定并具可逆性的情形 KT6 有另外的适用域。

### 6.1　只留一点原地概率，改按真实边流的平方收费

还有一条与 KT25 互补的事实。设可逆核 \(K\ge\epsilon I,\ 0<\epsilon<1\)，这次要求的是原地质量，并不需要任何条件热浴。对 \(f\ge0,\ h\) 同 KT25，
\[
 \boxed{\qquad E_\rho f\log(h/Kh)
          \ \le\ \epsilon^{-1}\langle\sqrt f,(I-K)\sqrt f\rangle_\rho .
 \qquad}                                                         \tag{KT28}
\]
无需 \(K\) 正半定。不要求它改动的区域很小。常数对每个 \(\epsilon\) 都不能改进。

令 \(a=\epsilon,\ b=1-\epsilon\)。对 \(u>0\) 写
\[
 A=-\log(a+b e^{-u}),\qquad B=\log(a+b e^u) .
\]
有 \(0<A<B\)，因为两对数真数的乘积是 \(1+2ab(\cosh u-1)\)。又
\[
 \frac{B}{A}=\sqrt{\frac{B'}{A'}}
       \frac{B/\sinh(B/2)}{A/\sinh(A/2)}\le\sqrt{\frac{B'}{A'}} .
\]
等式用 \((e^B-1)/(1-e^{-A})=e^u\)，不等式用 \(x/\sinh(x/2)\) 单调下降。故 \(1/A-1/B\) 非降，零端极限为 \(a/b\)。对任意 \(s,t\ge0\) 配平方便有
\[
             As^2-Bt^2\le\frac{AB}{B-A}(s-t)^2
                               \le (b/a)(s-t)^2 .                 \tag{KT29}
\]
第一次之差恰为 \((As-Bt)^2/(B-A)\)。现在对 \(K=aI+bT\) 在一行内用 \(-\log\) 凸性，把 \(T\) 换成每一对 \(x,y\) 后再平均，交换两端并把 \(h\) 较大者记为 \(x\)，取 \(u=\log(h(x)/h(y)),s=\sqrt{f(x)},t=\sqrt{f(y)}\)。KT29 乘 \(\rho(dx)T(x,dy)/2\) 积分得 KT28。取公平两点的 \(T\) 恰为互换，\(t/s=A/B\)，再令 \(u\downarrow0\) 给锐性。该读法与 KT25 的二态测试不同，原地与重抽是不同的基准。

**只在危险的移动上付账。** 对称地给每个非对角对分配 \(c(x,y)>0\)，满足
\[
       \int_{y\ne x}c(x,y)K(x,dy)\le K(x,\{x\}) .
\]
令 \(a_{xy}=c/(1+c)\)。每个 \(K(x,dy)\) 配 \(c(x,y)\) 倍的本点，剩余本点不动。KT28 的右端可精确换成上端
\[
          \tfrac12 E_{\rho K}\!
          \left[1_{\{x\ne y\}}(1+1/c(x,y))
                     (\sqrt f(x)-\sqrt f(y))^2\right].             \tag{KT30}
\]
例如 \(c(x,y)\) 可取两端的原地概率与离开概率之比的较小者。这个形式允许原地概率的下确界为零。它需要在正边流上有足够的原地质量，不能用整场平均接受率替代。任意一次更新若只对 \(f\) 不变的边流缺少原地质量，可把这些成对的项按 \(a=0,s=t\) 直接积分，贡献为零。

### 6.2　翻动量、动量部分刷新和拒绝

在 \(\pi=\rho\gamma\) 或场依赖的正规动量条件律上，设 \(R(U,p)=(U,-p)\)。对 \(\pi\) 不变、满足 \(K^*=RKR\) 的运动，\(KR\) 可逆；若 \(K\ge\epsilon R\)，则 KT28 对 \(KR\) 成立。\(R\) 不改变 \(g_j(U)\)，故给 \(KR\) 的后一个检验函数先施 \(R\)，KT28 得
\[
     \int g_j^2\log(h/Kh)d\pi
         \le(2\epsilon)^{-1}E_{\pi K}(g_j(U')-g_j(U))^2.           \tag{KT31}
\]
每次可换不同的核，首末换号的概率仍按 KT19–20 的倒推，只在各次运动端点观察。换符号和任意保 \(\pi\) 且只动动量的通道都免费，更新无需独立重置动量。动量的条件律应在同一个状态空间上保持一致，改变预定质量时可用白化动量在两种参数间等距换元。

具体地，取任意使 \(R\Phi R=\Phi^{-1}\) 的可逆体积流或带精确 Jacobian 的近似。以 \(z\mapsto R\Phi z\) 的对合作 MH，接受则到 \(R\Phi z\)，拒绝则停。其后统一翻号，得接受时到 \(\Phi z\)、拒绝时到 \(Rz\) 的 \(K\)。若另以 \(\epsilon\) 的独立概率直接翻号，KT31 可用 \(\epsilon\)；也可在对合上用 KT30 的两端实际停留比例。仅靠 Metropolis 验收，某些端点会有零停留比例。若按两票权 \(a,b>0\) 以 \(b/(a+b)\) 接受从第一点到第二点，则对合内的核是条件期望，其两点对的最佳共用上端还可由 KT25 对真重抽直接给出。后一种更新中保留同一条件二点的 \(f\) 质量，不等于对这两个点预设公平先验。

令 \(m\) 次运动的独立翻号份额为 \(\epsilon_l\in(0,1)\)，提议轨迹 \(z_l(s)\) 从 \(\pi\) 出发，验收概率 \(A_l(z)\) 含 Jacobian。若
\[
 \int \sqrt{\sum_j E_\pi A_l(z)
       \left|\frac d{ds}g_j(U_l(s))\right|^2}\,ds
                    \le C w_l/(\sqrt X L),
\]
则有
\[
        -\log P\le C\left(1+
           \frac1{XL^2}\sum_l\frac{1-\epsilon_l}{\epsilon_l}w_l^2\right).
                                                                    \tag{KT32}
\]
观察先验同 KT20。对精确飞行直接用 KT9–11、24。对近似流，用每个中间时刻接受子律的位置密度相对 \(\rho\) 乘条件速度二阶矩的上端代入 KT9；无需给拒绝轨迹同样的速度上端。如果整个近似运动不保正确端点边缘，KT31 的前提必须另外建立。可逆核反复以相同位置读数、完整重置动量时 KT6 省掉全部 \(\epsilon_l\) 代价。相应概率界都保留到 \(P\) 为负幂的小量，有限步接受概率不等同于这样的改号概率。

## 7　物理适用域与可否证的下一步

* KT6 只用真实整步和两端，KT25 需要一小份热浴，KT28 需要原地质量。三者不能自动互换。固定的一次确定交换可使该点起始的存活概率为零，KT6 则用整份原律。若每步用不同的确定交换，可在 \(n\) 步内轮流把一只含 \(n\) 个点的事件中的每个点送到同一外点一次。各步核均在均匀律下可逆，事件单步相对流失 \(1/n\)，全程存活却为零。另取很多相同的不交副本也可保留这个反例。
* KT21、24 的机械速度单位不等于物理时间。同史 P1 的一个反向试验是，在 \(T\asymp L\)、\(M\) 为 KT12 且 \(\alpha=1\)、迭代 \(m=\lceil X\rceil\) 的精确核上，证明首末原片对的中心化条件预测平方迹为 \(o(X)\)。KT8、13 给相合率的固定正下端，故这种上端将直接矛盾。也可在别的满足相同费用的核上证明。对未经平滑的协变拉普拉斯可改成 \(T\asymp L/\sqrt H\)，仍需真实上端。四维方向的原协变最低根已有更精确的常数，见 [第 100 轮 E1、E4](math_tools/handoffs/2026-12-14/physical-limitaudit100/EDGE.md) 及 [第 99 轮 (20)](math_tools/handoffs/2026-12-14/physical-holonomy99/LIMIT.md)。KT22–24 只需两环，允许二维、三维片直和及负矩与梯度同场积分。
* 紧致 \(U(1)\) 或三色 Maxwell 的真实伴随作用为恒等，KT10 的三维不可约平均与 KT22 的双环均失效。自由横向高斯模在标准化时间、逆质量倍率 \(\omega^{-2}\) 下运动频率均为一，\(\pi/2\) 时位置完全更新。该例限定于去掉零模的非紧致高斯律，不能给紧致通量或 Wilson 框架同一更新。物理纵模 \(aE=2\operatorname{arsinh}(\sin(\pi a/x))\)，在 \(x=Y\) 的连续极限 \(YE\to2\pi\)，固定 \(Y\) 后拉长 \(x\) 则 \(YE\to0\)。KT22 排除真实平凡伴随的解释，不能据此推出正隙。对固定形状四维非平凡共形窗口，包括 Banks–Zaks 或热边界 \(\mathcal N=4\)，无界 \(X\) 的假设未给出，含物质时六钉条件也不能直接使用。固定短边 \(Z=Z_c=1/T_c\) 的三维 Ising 解禁闭临界和 KT1 的四向同比增长限序不同，临界慢化不由辅助更新排除。
* 同轮 [WF9、11、19、35h](math_tools/handoffs/2026-12-15/physical-forms162/README.md) 用精确一形式和 Gauss 消去单边下端中的裸耦合损失。[CE1–2、38、49](math_tools/handoffs/2026-12-15/physical-cascade162/README.md) 在小首根列逐个密度、局部律分离中心电磁重数，仍容许中性单份。[TD40–49b、67–89](math_tools/handoffs/2026-12-15/physical-thread162/README.md) 给原单圆的带符号投影读数和近切口磁信号障碍。物理上尚缺真实上端、全尾冷斜率和指定相单尺度输入。上述结论没有闭合质量间隙。

## 8　复算

从项目根运行

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-15/physical-kinetic162/check.py

程序用标准库和 NumPy，包含小型负谱链的逐路求和、四面体伴随平均、动量条件分部、双环角度及三球投影矩、热浴及原地小份额的不同锐性、两端可变份额和翻动量。确定性种子只生成代数对照，不生成生产场。未由有限比较代替无限历史或解析证明。本轮来源表重查只更新时间戳，输出 SHA256 为 b6177468969cd6c157be7de767b796303e5ab00a94542f9b6704477549d65538。保留三座 Lean 冻结库和原七件指纹。
