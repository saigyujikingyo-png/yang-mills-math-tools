# 原四维转移的电表示截止和物理能谱误差

在基本表示 \(SU(2)\) 的各向同性四维 Wilson 格上，令 \(T\) 是原始的对称正转移，包括全部空间磁面和时间链接的 Gauss 平均，空间有 \(V_s\) 个格点。单边 \(L^2(SU(2))\) 的最高权为 \(j=0,1,\ldots\)，自旋为 \(j/2\)。令 \(P_J\) 把每条空间边限制到 \(j<J\)，取 \(T_J=P_J T P_J\)。这个有限秩正算子保留全部顶点 Gauss 约束及中心电通量扇区。以下估计同时比较真空谱和热迹，均与未知的绝对真空本征值无关。[原构造中的 Wilson 测度](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L74) · [Lüscher 的正转移](https://doi.org/10.1007/BF01614090)

设 \(\beta>0\)，各空间周期至少为三，\(J\ge1\)。记
\[
 I(z)=z\,\operatorname{arsinh}z-\sqrt{1+z^2}+1,\quad
 D_\beta(J)=6\beta I(J/(6\beta)).
\]
则有
\[
 \begin{split}
 \frac{\|T-T_J\|}{\|T\|}&\le 4\sqrt{3V_s}\,e^{-D_\beta(J)/2},\\
 0\le1-\frac{\operatorname{Tr}T_J^n}{\operatorname{Tr}T^n}
 &\le 12n V_s\,e^{-D_\beta(J)}\qquad(n\ge2\text{ 偶}).              \tag{1}
 \end{split}
\]
这比只控制有限几个试探态多出一个量词。第一行是整个物理 Hilbert 空间上的算子范数，第二行控制所有热态的总重数。在 \(6^3\times8,\ \beta=2.299188\) 取 \(j<40\)，第一行小于 \(4.85\times10^{-8}\)，第二行小于 \(4.70\times10^{-15}\)。数值是解析上界的代入值。[复算程序](physical_spin_cutoff.py)

## 端面群变量的复平移

将 \(SU(2)\) 写为单位四元数。对一条初端空间边 \(g\)，钉定其余链接后，\(T^h(X,Y)\) 的正积分中与 \(g\) 有关的权正比于 \(\exp(\beta b\cdot g)\)，其中 \(b\in\mathbb R^4,\ |b|\le3\)。一张时间面贡献一个单位四元数，初片四张空间面各有半权。时间链接保持 Haar 积分，故已积分核是这类正函数的混合。对任一单位纯虚四元数 \(u\)，在实轨道 \(g\mapsto e^{tu}g\) 上作虚平移 \(t=iy\)，有
\[
 e^{iyu}g=\cosh y\,g+i\sinh y\,ug,\qquad
 |T^h(e^{iyu}X_e,\ldots;Y)|
 \le e^{3\beta(\cosh y-1)}T^h(X,Y).
\]
含逆链接的项沿实群先写成线性四元数坐标，再作解析延拓。固定有限格和有限 \(h\) 时正积分在各有界复条带上一致受界，可逐 Fourier 模式移线。令 \(L_e\) 为上述单参数左旋转的自伴生成元，取与指数符号相合的方向。对物理空间中任意复向量 \(f\)，取 \(h=1\)，逐点上界给
\[
 \|e^{yL_e}Tf\|_2\le e^{3\beta(\cosh y-1)}\|T|f|\|_2
                  \le e^{3\beta(\cosh y-1)}\|T\|\|f\|_2.            \tag{2}
\]
此外当 \(n=2h\) 时，对端面核本身积分得到
\[
 \operatorname{Tr}(\rho_n e^{2yL_e})
   =\|e^{yL_e}T^h\|_{\rm HS}^2/Z_n\le e^{6\beta(\cosh y-1)},
 \qquad \rho_n=T^n/Z_n.
\]
这里 \(L_e\) 和单边投影可作用在完整积 Haar 空间上，\(T\) 在非物理子空间按零延拓。对 (2) 的输出 \(Tf\) 以及 \(\rho_n\)，完整规范不变性使单边约化态在该边两端的左右群下不变。在表示 \(j\) 的左磁量子数 \(-j,-j+2,\ldots,j\) 中，每个权相同，至少四分之一满足 \(m\ge j/2\)。这对所有 \(j\) 成立。因此
\[
 \begin{split}
 \Pr_{\rho_n}(j_e\ge J)&\le4 e^{-D_\beta(J)},\\
 \|\mathbf1_{j_e\ge J}T\|^2/\|T\|^2&\le4 e^{-D_\beta(J)} .
 \end{split}                                                        \tag{3}
\]
优化的是 \(6\beta(\cosh y-1)-yJ\)，最优 \(y=\operatorname{arsinh}(J/(6\beta))\)。在 \(J\ll\beta\) 时，\(D_\beta(J)=J^2/(12\beta)+O(J^4/\beta^3)\)。反方向，[切口估计 (2)](gauge_swap_boundary.md) 取 \(D=\{e\}\) 给 \(\Pr_{\rho_n}(j_e+1\le B)\le C B^3\beta^{-3/2}\)（各周期至少为 \(\beta^{1/20}\)）。因此真实单边的表示分布集中在 \(\sqrt\beta\) 量级。对任意给定误差，存在与体积、格距无关的充分小正下系数和充分大的上系数，使这一带以外的总概率低于给定值。固定空间先令 \(n\to\infty\)，同样结论适用于相应弱耦合盒的真空。

单边还可给出直接的熵标尺。左右 Gauss 不变使 \(\rho_e\) 在每个表示内的本征值都等于 \(p_j/(j+1)^2\)，重数为 \((j+1)^2\)。切口的单角上界给 \(\|\rho_e\|\le C\beta^{-3/2}\)。反过来，(3) 使某个 \(J=C'\sqrt\beta\) 以下的总权在足够大的 \(\beta\) 至少为一半，而对应维数至多 \(C''\beta^{3/2}\)。对这些本征值作 Cauchy–Schwarz 得
\[
       -\log\operatorname{Tr}\rho_e^2=\tfrac32\log\beta+O(1).
\]
此式适用于上述真正的热态及有限空间真空。由单边磁权的二阶矩 \(j(j+2)/3\)，在 (3) 之前的矩母函数界处取零点的二阶导数，还得 \(\mathbb E_\rho[j_e(j_e+2)]\le9\beta/2\)。于是 \(\mathbb E(j+1)=O(\sqrt\beta)\)。固定均值的正整数分布以几何律的 Shannon 熵为上界，从而 \(S(\rho_e)=H(p)+2\mathbb E\log(j+1)\le(3/2)\log\beta+O(1)\)。结合最大本征值界，同一首项适用于全部 Rényi 阶次 \(1\le q\le\infty\)。对互离的 \(k\) 条边，若端点互异、每边能各选一个满足距离条件的切口角，其联合约化态在各表示及磁权空间上按 \(\prod_i(j_i+1)^2\) 平坦。多点式 (2) 限制其最大本征值，冯诺伊曼熵次可加给上界，遂得 \((3k/2)\log\beta+O(k)\)，常数与体积和 \(k\) 无关。

## 截断可在每个时间步重复

令 \(Q=I-P_J\)。不同边的电表示投影可交换，故 \(Q\le\sum_e\mathbf1_{j_e\ge J}\)。对 \(T f\) 应用 (3)，再用 \(\|T-P_JTP_J\|\le2\|QT\|\) 得 (1) 第一行。比较热迹时置 \(B=T^{1/2}P_JT^{1/2}\)，其非零谱与 \(T_J\) 相同。\(B\le T\) 及极小极大原理给迹上界。另一方面 \(A\mapsto\operatorname{Tr}A^n\) 在正的 Schatten 类上为凸函数，可由 Schatten 范数的三角不等式得到。沿 \(T\) 到 \(B\) 的线段在 \(T\) 处取切线给
\[
 \operatorname{Tr}B^n\ge Z_n-n\operatorname{Tr}(T^{n-1}(T-B))
               =Z_n[1-n\operatorname{Tr}(\rho_n Q)].
\]
这证明 (1) 第二行。它没有把不同时间步的量子投影当作独立随机事件。若 \(\varepsilon_n=12nV_s e^{-D_\beta(J)}<1\)，直接给
\[
 (1-\varepsilon_{2n})u_n\ \le\ u_n^{(J)}
    =\operatorname{Tr}T_J^{2n}/(\operatorname{Tr}T_J^n)^2
 \le u_n/(1-\varepsilon_n)^2 .                                      \tag{4}
\]

## 固定物理盒和真正的剩余估计

也能在单个盒上给出可直接验算的物理能量区间。令 \(\epsilon\) 为 (1) 第一行的右端，\(\epsilon<1\)，用 \(r_k=\lambda_k(T)/\lambda_0(T)\)、\(r_k^{(J)}=\lambda_k(T_J)/\lambda_0(T_J)\) 记从大到小的本征值比。压缩的极小极大原理给 \(\lambda_k(T_J)\le\lambda_k(T)\)，自伴扰动界给反方向的加法误差 \(\epsilon\lambda_0(T)\)。在中性限制上也有
\[
 (1-\epsilon)r_k^{(J)}\le r_k\le\min\{1,r_k^{(J)}+\epsilon\}.
\]
若计算得到压缩中性纯度的下界 \(w\)，令 \(v=(1-\varepsilon_n)^2w\)，其中 \(\varepsilon_n<1\) 为 (4) 的迹误差。只要 \(v>1/2\)，同一未截断有限盒的中性第一激发满足
\[
 E_1\ \ge\ \frac{1}{an}\log\frac{1+\sqrt{2v-1}}{1-\sqrt{2v-1}} .
\]
确实，设归一中性热态的最大权为 \(p_0\)。其纯度在 \(p_0^2+(1-p_0)^2\) 以下，且 \(p_0\) 至少等于纯度。由 (4) 知纯度至少为 \(v\)，取二次式在 \(p_0>1/2\) 的根，最后用 \(e^{-anE_1}=p_1/p_0\le(1-p_0)/p_0\)。两式都允许保留激发的重数。中性限制使用的热核比较见[中性半圆推导](neutral_wall_transfer.md#中性正测度上的半圆比较)。

按原家族 \(V_s=(P/a)^3,\ \beta/\log(1/a)\to b>0\)，先固定空间物理边长 \(P\) 和时间长度 \(t>0\)，取偶数 \(n\) 使 \(an\to t\)。令 \(J=\lceil C\beta\rceil\)，\(d=6bI(C/6)\)。式 (1) 的两个误差依次为 \(O_P(a^{(d-3)/2+o(1)})\) 和 \(O_{P,t}(a^{d-4+o(1)})\)。若 \(d>5\)，则算子相对误差为 \(o(a)\)。极小极大原理把所有本征值的绝对误差同时界在该范数内，归一化 \(\lambda_k/\lambda_0\) 只再付一个有界因子。在任何固定物理能量上限内，比值大于 \(e^{-a\Lambda}\) 的能量取 \(-a^{-1}\log(\lambda_k/\lambda_0)\)，故各自的截断误差一致为 \(o(1)\)，允许重数和能窗端点的相应漂移。同一个 \(J\) 也使 (4) 的热纯度误差趋零。若需任意预先给定的格距幂次，可增大 \(C\)。例如取 \(b=11/(3\pi^2)\)，\(C=16\) 已给 \(d>6.02\)。[该表示与裸耦合斜率的换算](column_elimination.md)

在每个固定 \(P\) 上令 \(t=C_t\ell\log(1+P/\ell)\)，(4) 就把原相的热纯度判据转到**同一个有限表示转移**。改变时间周期时不用重新选场词、磁作用或真空归一。取 \(P\to\infty\) 之前仍须证明这个压缩转移的低正能谱有一致下界或相应的热纯度衰减。每条边上保留 \(\sum_{j<J}(j+1)^2\) 个基函数，而且每个固定物理块仍有 \(O(a^{-3})\) 条边。这里解决的是每条边的无限电表示尾。相关的 Hamiltonian 截断文献处理连续时间的实时间演化和本征态逼近，这里的估计直接针对各向同性 Wilson 的一步欧氏转移和完整热迹。[原相的时间迭代](opposite_slice_purity.md#用对数长度的时间圆启动迭代) · [Tong 等的局域量子数截断](https://arxiv.org/abs/2110.06942)
