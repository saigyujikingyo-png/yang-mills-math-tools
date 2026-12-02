# 真实四维弱耦合格中一个介观能窗至少装有多少状态

取基本表示 \(SU(2)\) 各向同性 Wilson 格，空间三个周期皆至少 \(\beta^{1/20}\)，\(\beta\to\infty\)。能量 \(E=-\log(\lambda/\lambda_0)\) 用逆细格步计。对每个 \(0<\alpha<1/20\)，置 \(n=\lfloor\beta^\alpha\rfloor\)。给定
\[
 0<d<\frac{3}{26}(1-20\alpha),
\]
对任意固定 \(0<A<B<\infty\)，存在 \(c=c_{\alpha,d,A,B}>0\) 使所有上述空间盒、充分大的 \(\beta\) 均满足
\[
 \operatorname{rank}{\bf1}_{[A/n,B/n]}(H_{\rm lat})\ge c\,\beta^d .    \tag{1}
\]
这里数规范不变物理态，允许能级具有重数。特别地，对任意固定 \(C>0\)，在同一三维空间、同一 \(\beta\) 上取任意整数时间长度 \(1\le h\le Cn\)，均有
\[
 u_h=Z_{2h}/Z_h^2\le p_0(h)\le C'\beta^{-d},\qquad
 S_2(h)=-\log u_h\ge d\log\beta-O(1).                              \tag{2}
\]
因此在这些格步长度上，即使容许任意固定个近简并能级，热迹检验也不能启动。沿既有裸轨迹 \(a n\to0\)，(1) 对应的物理能窗为 \([A/(an),B/(an)]\)，它的下端也趋于无穷。[原有介观探针与整盒概率误差](replica_block_transfer.md) · [热迹与指定纯相](opposite_slice_purity.md) · [公开 Wilson 律](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean)

## 在同一个比较盒内平移探针

取 \(\gamma=(1/2+3\alpha)/13\)，故 \(\alpha<\gamma<1/20\)，
\[
 3(\gamma-\alpha)=1/2-10\gamma=\frac{3}{26}(1-20\alpha)>d .
\]
令 \(R=\lfloor\beta^\gamma\rfloor\)，\(L_\beta=\log(2+\beta)\)。沿用平行输运的面曲率涂抹 \(F_n(x)\in[0,1]\)，其 \(j\) 阶空间消矩可任取固定 \(j\)。取 \(j(\gamma-\alpha)>2\alpha+d\)。对中心与全部路径均在 \(B_{R/4}\) 的任意**两处**平移，共同整盒比较对这两个有界测量的一点、乘积及连通期望都成立。一点、二点与无限格离散 Maxwell 高斯值的绝对误差可同取常数乘
\[
 \varepsilon_\beta=
 R^{10}L_\beta^{5/2}/\sqrt\beta+
 R^{16}L_\beta^4/\beta+
 n^3R^6 L_\beta^2/\sqrt\beta+
 n^2(n/R)^j\sqrt{L_\beta}+(n/R)^4+O_M(\beta^{-M}).               \tag{3}
\]
前两项是共同区域上概率密度的误差，第三项来自平行输运和面乘积的线性化，第四项是消除调和外源后留下的均值，末个幂次来自全格与盒内曲率协方差之差。对成对高斯的有界指数，零均值的矩是 \(\det(I+C)^{-3/2}\)，在这里的有界半正定协方差集合上为 Lipschitz 函数。均值的误差可直接用探针的全局 Lipschitz 常数。比较只取两个给定位置，不要求全部平移之间的联合高斯近似。所列幂次满足 \(\beta^d\varepsilon_\beta\to0\)。先在任意足够长的时间圆比较，再送时间周期到无穷，得到固定空间的真空，估计与这一辅助时间长度无关。[真正概率比较、条件源与谱向量](replica_block_transfer.md)

在空间 \(B_{R/8}\) 内选取 \(M_\beta=\lfloor\beta^d\rfloor\) 个点，位置在间隔 \(D_jn\) 的方格上，\(D_j\) 取足以分离探针空间支撑的固定常数。能容纳这些点，因为 \(M_\beta^{1/3}n=o(R)\)。记 \(g_x\) 为中心化 \(F_n(x)\) 对其末片的真空条件均值。时间反射给
\[
 \langle g_x,g_y\rangle
 =\operatorname{Cov}(F_n(x,0),F_n(y,2n)),\qquad
 \langle g_x,e^{-nH_{\rm lat}}g_x\rangle
 =\operatorname{Cov}(F_n(x,0),F_n(x,3n))\ge\kappa/2
\]
于充分大的 \(\beta\)，其中 \(\kappa>0\) 为同一固定模板的连续 Maxwell 极限常数，\(\|g_x\|^2\le1\)。

对无限格离散 Maxwell 探针，异地的线性涂抹协方差满足
\[
 |v_{xy}|\le C_j(1+|x-y|/n)^{-4}.
\]
两张充分分离的面之间的旋度投影为格点拉普拉斯 Green 核的二阶差，绝对值至多 \(C(1+\mathrm{dist})^{-4}\)。两端涂抹的 \(\ell^1\) 范数各至多 \(C_jn^2\)。近处则由涂抹的一致 \(\ell^2\) 范数和投影范数 1 控制。零均值三色高斯指数的协方差为 \([(1+v)^2-v_{xy}^2]^{-3/2}-(1+v)^{-3}\)，故绝对值至多 \(C_j|v_{xy}|^2\)。在三维中心网格上，\((1+|x-y|/n)^{-8}\) 的行和由固定常数界住。[格点 Green 估计与旋度投影](shell_differences.md) · [真实曲率局部极限](equilibrium_curvature.md)

令 \(G_{xy}=\langle g_x,g_y\rangle\)。由 (3)，Schur 行和界给
\[
 \|G\|\le C_j(1+ M_\beta\varepsilon_\beta)\le C'_j .
\]
先取 \(B>\log(4/\kappa)\)。每个 \(g_x\) 正交真空，故它在 \((0,B/n]\) 内的权至少为 \(\kappa/2-e^{-B}\ge\kappa/4\)。要将能窗两端都固定，取任意 \(0<A<B\)，令 \(P_{A,B}={\bf1}_{[A/n,B/n]}(H_{\rm lat})\)。单探针的缩放谱测度弱收敛到无原子的显式测度 \(\sigma\)，且 \(\sigma([A,B])>0\)。充分大的 \(\beta\) 下，每个 \(g_x\) 满足 \(\|P_{A,B}g_x\|^2\ge\sigma([A,B])/2\)。有限周期空间的平移对称性使这个量在所有中心相同。上式的全盒估计对所有允许的空间周期一致，单探针的弱收敛也可在任意这样的空间序列上使用。算子 \(\sum_x|g_x\rangle\langle g_x|\) 的范数等于 \(G\) 的范数。所以
\[
 C'_j\,\operatorname{rank}P_{A,B}
 \ge\sum_x\|P_{A,B}g_x\|^2\ge M_\beta\,\sigma([A,B])/2.
\]
这证明 (1)。每个计数到的态对 \(Z_h/\lambda_0^h\) 贡献至少 \(e^{-CB}\)，便得 (2)。即使 \(h<\beta^{1/20}\)，(2) 也成立。任意长的辅助圆确定同一有限空间转移算子的谱，一经确定，就能按任意 \(h\) 给各态赋予热权。[单探针的缩放谱测度与正能窗](replica_block_transfer.md#对真实时间转移和局部热浴速度的限制)

最后，对任一固定 \(r\)，从 \(p_i(h)=\lambda_i^h/Z_h\) 独立抽 \(r\) 次。任一对重合的概率为 \(u_h\)，故
\[
    1-\tbinom r2 u_h\le r! E_r(\rho_h)\le1,\qquad
    E_{r+1}(\rho_h)/E_r(\rho_h)\longrightarrow1/(r+1).
\]
热熵的困难在这些介观步数已来自随 \(\beta\) 增长的物理态数目。下一段需要控制的是空间不变、物理时间延长后这些态的热权衰减，以及在远低于 \(1/(an)\) 的能量里还有多少态。[多个低能级的正行列式检验](thermal_phase_multiplicity.md)

程序在离散 Maxwell 的有限空间 Fourier 格上核对平移 Gram 的行和、正性及用于 (1) 的迹估计，并用两时刻相关矩阵的正特征值计数检验变分下界。\(64^3\) 空间上将探针从 1 个增到 64 个，Gram 算子范数从 \(0.000204400\) 升至 \(0.000204416\)。此项有限网格复算与正文中真实 Wilson 律的渐近误差估计各有其适用范围。[复算程序](mesoscopic_thermal_count.py) · [Blossier 等用两时刻格点关联矩阵提取能谱](https://arxiv.org/abs/0902.1265)
