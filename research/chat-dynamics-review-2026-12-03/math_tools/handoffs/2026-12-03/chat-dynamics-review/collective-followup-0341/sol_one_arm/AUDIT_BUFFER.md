# 独立冷审。普通真空同源母 Gram 的有限表示尾

复核 `sol_uv_buffer/REVIEW.md` 的“真空同源母 Gram 给原读边域的表示尾”一节。式 (1)–(6) 的解析推导、常数 45 与 100、晚移变体以及完整母 Gram 的比较均成立。在普通有限空间 Wilson 真空中，它给出原域创新投影的相对误差上界。实际读域、原观察字和选择相的同一性仍是各应用的前提。[受审稿](../sol_uv_buffer/REVIEW.md)

## 逐边分数与条件微分

取单位圆球四元数度量。在普通三维空间基本面计数下，每条正向边有四次纯空间面出现。单位切向变分经过四元数左右单位乘或逆元微分仍为单位速度，每次出现的半迹导数绝对值至多一。半空间磁权 \(M_{\rm mag}=e^{\beta S_{\rm sp}/2}\) 因而至多贡献 \(2\beta\)。设 \(Z(x)=\int K(x,y)M_{\rm mag}(y)\psi(y)dy\)。同一 Perron 核给

\[
\psi(x)=M_{\rm mag}(x)Z(x)/\lambda_0,\qquad
\nabla_e\log Z=\beta E_{P_x}[\operatorname{proj}_{T_{x_e}S^3}Y_e].
\]

所以 \(\|\nabla_e\log\pi\|_\infty\le 2(2\beta+\beta)=6\beta\)。有限紧空间和正光滑核保证微分。几何若改变每条边的空间面计数，应该按实际出现重数重算磁项。物理态在未投影 Perron 核上的计算使用普通时间真空，规范不变函数上与物理限制相同。由共同 Haar 参考密度直接微分得 \(\nabla_e\log p_J=E[\nabla_e\log\pi\mid X_J]\)（\(e\in J\)）。这里的 \(p_J\) 是同一普通真空的原链路边际。

在全片 \(w=Pf\) 的光滑代表上，设 \(g(x_J)=\int w(x)p(x)dx_{J^c}/p_J(x_J)\)。微分商式得

\[
\nabla_e g=E[\nabla_e w\mid X_J]+E[(w-g)\nabla_e\log\pi\mid X_J].
\]

每个给定 \(X_J\) 的条件积分在同一个 \(T_{x_e}S^3\) 内。条件 Jensen、绝对分数界及投影收缩给受审稿 (4)。\(P\) 将有限盒的 \(L^2(\pi)\) 函数平滑化，正 Perron 密度使其可直接用 Haar 可积性和有界导数核核验。复源可在复化切空间用向量 Cauchy–Schwarz。此处不能把任意粗标签的条件函数直接当作该原坐标微分公式。[DYN-03，原电核协方差式](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c85acf919d9da3eb99f232b8b5387fcf49ab72c/research/frontier-method-distillation-2026-12-03/dynamics-perimeter-bernstein-1204/COMMON-TRUNK.md#3-physical-low-band-functions-are-linkwise-smooth-no-polynomial-assumption)

一个可选的收紧来自 DYN-03 更完整的 \(\|\nabla_e Pf\|_2^2\le\beta^2(\|f\|_2^2-\|Pf\|_2^2)\)。令 \(v=P^{\delta/a-1}M_-c\) 及 \(f=Sv\)。由于有界 \(S,S^*\) 与自伴 \(P\) 交换，

\[
\|Sv\|_2^2-\|PSv\|_2^2
\le s_0^2(\|v\|_2^2-\|Pv\|_2^2)
\le s_0^2(B-1)c^*Dc.
\]

非零母表有 \(B\ge1\)。式 (4) 和 (6) 的 \(\sqrt B\) 因而可收紧为 \(\sqrt{B-1}\)。原稿所用的较松常数成立。

## 加权卷积与两个数值常数

沿 \(x_e u_e^t\) 的最短球面路径，令 \(r_e=\operatorname{dist}(1,u_e)\)，在 \(-1\) 的零测集可任意选等长路径。右平移保 Haar，逐边分数界给

\[
\frac{p_J(xu^{-t})}{p_J(x)}\le e^{Lt\sum_e r_e},\qquad
\|g(\cdot u^t)\|_{L^2(p_J)}\le e^{(Lt/2)\sum_e r_e}\|g\|_{L^2(p_J)}.
\]

把此界用于路径导数的模并依次作 Minkowski，得到 (5)。相同论证给 \(\|K_m\|_{L^2(p_J)\to L^2(p_J)}\le E e^{\tau\sum_e r_e}\)，\(\tau=L/2\)。卷积是 Haar 上的 Markov 核，它的加权范数无需假设为一。其核在 \(y=xu\) 变量下是逐边 \((1+x_e\cdot y_e)^m\) 乘统一正常数，所以对整数 \(m\ge0\)，射程逐边多项式次数至多 \(m\)，表示支撑自旋 \(\le m/2\)。共轭不变的 \(\nu_m\) 使右卷积也与每条边的右平移交换，故与各顶点同时造成的链路左右变换交换。添加规范平均不扩张实际边集或每边次数。

\(z=\sin^2(r/2)\) 的密度正比 \(z^{1/2}(1-z)^{m+1/2}\)，\(r\le\pi\sqrt z\)。对 \(u=1/(2k)\) 的两个正级数主项分别是 \((1-u)^{-3/2}\) 和 \([3/(2(m+3))](1-u)^{-5/2}\)。将 Cauchy–Schwarz 用在 \(\sqrt{z}e^{\alpha z}\) 的两半权上，得到单个插入边的 \((1-u)^{-2}\)，另 \(k-1\) 边给 \((1-u)^{-3(k-1)/2}\)。因此合计幂 \((3k+1)/2\) 正确。

代 \(\tau=3\beta\)、\(\alpha=(m+3)/(2k)\)，指数成本恰为 \(9\beta^2\pi^2k^2/[2(m+3)]\)。若 \(m+3\ge45\beta^2k^2\)，它至多 \(\pi^2/10<1\)。\(-\log(1-1/(2k))\le1/k\) 使幂因子的对数不超过 2。于是插入边总误差系数不超过 \(\pi\sqrt{3/2}e^3<100\)，而无插入时的卷积算子范数至多 \(e^{5/2}\)。这些界的参数是实际 \(k=|J|\)、裸 \(\beta\) 与 \(m\)，全空间体积不另外入常数。词数上端 \([\sum_{l=0}^m(l+1)^2]^k\) 仍随边数急剧增长。

## 实际观察域与母分母

记 \(\mathcal J_{\rm raw}=\sigma(X_e:e\in J)\)。\(Q_J\) 取该原边域，作用在物理源上时，其输出因 \(\mathcal J_{\rm raw}\) 规范稳定而仍规范不变。若使用规范不变字作为等价读法，则这些字必须生成实际受限规范轨道的可测商，使两个条件投影在物理源上相等。原链路坐标 σ 域和轨道商 σ 域在全辅助空间不相同。只读固定有限词表或较小旧前缀时，需验该实际 σ 域的包含和其输出合同。

旧域可以是 \(\mathcal J_{\rm raw}\) 内任何规范稳定的子 σ 域 \(\mathcal A\)，不要求字面是原边子集，因为 (6) 只使用 \(Q_AQ_J=Q_A\) 和正交投影收缩。若用空间反射说明奇源的 \(Q_A N=0\)，则反射需逐点固定该旧域中的测试。只将旧域集合映回自身不足。

令 \(\Pi_m\) 投到 \(\mathcal S_m=(I-Q_A)\mathcal V_m(J)\)。此空间包含于 \(\operatorname{ran}(Q_J-Q_A)\)，其候选 \((I-Q_A)K_mQ_JNc\) 与 \((Q_J-Q_A)Nc\) 的误差至多 \(\|K_mg-g\|_2\)。因为 \(\mathcal R-\Pi_m\) 本身为正交投影，\(c^*N^*(\mathcal R-\Pi_m)Nc\) 正是这个最优逼近误差的平方。逐任意 \(c\) 套用 (4)–(5) 就给 (6)，也保留完整病态 Gram 的弱方向。\(Q_A\) 扣除后得到有限空间，扣除后的单个函数不保证仍是低自旋多项式。

对只读较小实际域 \(\mathcal A\subseteq\mathcal J_{\rm obs}\subseteq\mathcal J_{\rm raw}\) 的协议，有一个条件延拓。定义 \(\mathcal R_{\rm obs}=Q_{\rm obs}-Q_A\)，把有限空间换成 \(\mathcal R_{\rm obs}\mathcal V_m(J)\)，候选改为 \(\mathcal R_{\rm obs} K_m Q_J Nc\)。由 \(\mathcal R_{\rm obs}Q_J=\mathcal R_{\rm obs}\) 和收缩性，(6) 的同一误差仍成立。这个空间由对真实协议变量的条件均值构成，计算这些条件均值仍须真实协议的抽样或上证书。这个延拓不授予读取 \(\mathcal J_{\rm raw}\) 的权限，也不提供较小域所列原词的低度近似率。

早表 \(D_-\preceq BD\) 与核验表 \(B\underline D-\overline{D_-}\succeq0\) 在共同系数空间上均正确。\(S\) 应明确为物理 Hilbert 空间上的有界对易算子。旧预测的交积需要在同一个真实旧标签下分别重新条件取样。当前 \(D\) 与早表 \(D_-\) 的两反射臂必须保留同一冻结源、每列实际时间高度和全交叉条目。第三剪切现有热圆数据是给定两墙的有限热圈 Gram，(D) 与 (D_-) 中每个不同时间位移都须先识别为这里的普通真空配对。odd-physical 的自由半空间结果使用其等时场 σ 域和逐点固定的旧域，也无从自动移作这个箱中原边读域。式 (6) 始终只比较该输入域的最佳创新与有限近似，实际下端仍由原观察响应承担。[第三剪切的原温圈 Gram](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ff9443786f0309aa00754264dd4137344aff6eeb/research/third-shear-gate-2026-12-04/math_tools/handoffs/2026-12-04/third-shear-gate/MATH.md) [odd-physical 半空间条件域](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ee65e86232d8e5a03a5726591d99e18437626d87/research/odd-physical-2026-12-04/math_tools/handoffs/2026-12-04/odd-physical/HALFSPACE.md)

晚移变体也通过。用 \(e^{-hH}N\) 得更早表直接取 \(M\)，缓冲至少一格。由 \((I-e^{-hH})S=S(I-e^{-hH})\) 得原母归一的误差矩阵 \(s_0^2[D(0)-2D(h)+D(2h)]\)。三角不等式在目标空间与候选空间之距离上使用，而后取平方。解析函数演算允许实数 \(h\ge a\)，从格点读数直接支付 \(D(h),D(2h)\) 则需 \(h/a\) 为整数，或另给可信的插值合同。

`python3 -B review9/sol_uv_buffer/check.py` 的输出与原 `results.json` 逐字节相同。它验证有限 Gram、非均匀边际例和常数组件。此次没有运行 Wilson 生产或新采样。[原检查脚本](../sol_uv_buffer/check.py) · [原结果](../sol_uv_buffer/results.json)
