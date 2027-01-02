# LT · 用局部噪声的二阶响应或高端短时传播检验近邻

**PROVED-DRAFT。** [FL3](FLOW.md) 的累计选键熵是充分输入。下面说明可只付一个带符号的二阶响应，且高端固定比例小区间甚至不需要这项输入。两条路线对远块仍各有要求。

## LT1 · 不付选键熵，直接测真实的局部噪声偏差

用 [FR6](FAR.md) 的近对和远对，Q 的上界为 $Q_*<1$，D 是近邻数上界。$A_e(t,z)$ 为 [FL2](FLOW.md) 在两时间边界 V 上的条件增益。给定 z 时 $R_{ee}$ 的迹至多 $tA_e$。记 $a_j=\operatorname{tr}S_{jj}\le E[|G_j|^2|z]$。正块的 Cauchy 给
$$
 b_e\le \tfrac12\sum_{j\sim e}(a_e+a_j)=\sum_j w_{ej}a_j,
 \quad w_{ej}=\tfrac12(\mathbf1_{j\sim e}+\#N_e\,\mathbf1_{j=e}),\quad
 \sum_j w_{ej}\le D.
$$
$N_e$ 含 e 自身。单时刻使用 $z=tY+\sqrt tG$ 即可。设 $T=(1+1/h)\beta$，
$$
 \mathscr K=\sum_{e,j} w_{ej}\int_{c\beta}^{T}
  t E[\Delta_{z_j} A_e(t,z)]\,dt .
$$
此处 $\Delta_{z_j}$ 是读数四个实分量的欧氏 Laplacian。按[二阶 Gaussian Stein 恒等式](https://web.math.princeton.edu/~rvan/APC550.pdf#page=303) 对给定 Y 的同一通道分部积分两次，
$$
 t E[\Delta_{z_j} A_e(t,z)]
 =E[(|G_j|^2-4)A_e(t,z)].
$$
导数只对观测实参求，概率律与预测强度均固定。有限格的后验是紧支撑线性指数族，给定 V 及不条件 V 的均值各阶导数由有界信号矩控制，塔式积分也成立。利用 $b_e A_e$ 非负，在换变量时先把 $\beta/t$ 放大到 $1/c$，之后才使用带符号式。于是
$$
 \boxed{\int_c^{1+1/h}E\sum_e b_e\operatorname{tr}R_{ee}\,\frac{dv}{v^2}
 \le (4D E L+\mathscr K)/c\le(16DH+\mathscr K)/c.} \tag{LT1}
$$
第一项已经在 FL1 中支付。第二项只需**总和的上界**，可跨时间和键相消。它只探测单键局部噪声能量的二阶分量。即使某种选键分配的熵很大，若仅由独立于局部噪声的场位置决定，这个偏差仍为零。不能把 $\mathscr K$ 直接设成零，因为 $A_e$ 也读取那根键的噪声。

可在计算中完全不用 Hessian。另定义 $J_{ej}(r)$ 为在 j 的四个噪声分量上乘 $\sqrt r$ 后，**仍用原估计器**算出的 $E A_e$。则 $2J'_{ej}(1)=E[(|G_j|^2-4)A_e]$。可直接记录右边，也可对称微扰复核。不要同时按新方差重新训练预测器。固定 t 时两份给定 z 的独立 V 副本之预测均值差平方的一半给 $A_e$ 的无偏表达式。若只抽两个 Y 代替两个条件均值，将额外计入内部波动。如此估计时 V 副本须在给定 z 后重新生成，与生成原始 z 的隐场、噪声条件独立。

## LT2 · 高端固定比例可利用热迹留出的小量

[EX2](../etd61-wilson-response-20270102/EXTEND.md) 对每个归一强度都用 $K/t$ 作系数。要在一个固定的高端子区间内得到目标，可改用**不缩放**的有限常数。只需从 $\beta$ 到 $\beta+1$ 的观测延伸。对 $\beta\ge1$，FR 的标架和薄壳在此区间仍成立，因 $|\beta-t|\le\beta$。由 $|Y_e|\le2$，$\|S_{ej}\|_{\rm op}\le4t$。设
$$
 \Lambda=4D/(1-Q_*),\qquad
 B_F(t)=2E W_F(z,t)/[(1-Q_*)t^2].
$$
对所有 $t\in[c\beta,\beta+1]$，FR6 给
$M'(t)\ge-2\Lambda M(t)-B_F(t)$。
若直接知道原始 C 在该区间满足 $C\preceq\Lambda I+E_z$，$E_z\succeq0$，也可取 $B_F=E\operatorname{Tr}(E_z^2)$，由 EX1 配方。这允许用实际有符号近块的常数替代粗的邻居数，并把远场的正超限单独列出。后一版本不要求任何壳比例输入。

用[积分形式 Grönwall](https://people.math.sc.edu/howard/Notes/gronwall.pdf#page=1) 向左传播并在 $[\beta,\beta+1]$ 均匀平均。由 [NS1](../etd60-wilson-cubes-20270102/NOISE.md) 和剩余信息非负，$\int_\beta^{\beta+1}M\le4\Delta$，故
$$
 \boxed{\sup_{[c\beta,\beta]}\beta M(t)
 \le \beta e^{2\Lambda((1-c)\beta+1)}
 \left[4\Delta+\int_{c\beta}^{\beta+1} B_F(t)\,dt\right].} \tag{LT2}
$$
若 $\Delta=O(1/h),\ \limsup\beta/\log h\le B$ 且余量积分为 $O(h^{-p})$，$p>0$，则只要 $2\Lambda B(1-c)<\min(1,p)$，整个区间 $\beta m g=o(1)$。特别在 FR 的逐层相对壳条件、无超限时，第一种版本有 $B_F=0$。结论是固定比例带，宽度可很小。**本段没有用原始 C 的 $K/t$ 谱尾有界**，没有断言任一固定 $\Lambda$ 的远场条件已经成立。

[localtest.py](localtest.py) 检查三种二阶响应、真实边界及微分传播。
