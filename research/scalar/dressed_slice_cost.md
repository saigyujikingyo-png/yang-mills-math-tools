# 一张热切片上的开放弧背景、边界误差与随机端面

在四维各向同性 Wilson 作用下，空间环面有 \(V_s\) 个格点，时间周期为 \(N\)，格距为 \(a\)，\(P=Na\)。令 \(T\) 是 Gauss 空间上的正自伴转移，\(K_n(x,y)\) 是其对归一切片 Haar 测度的非负对称核，\(Z_N=\operatorname{Tr}T^N\)。在开放的 \(n\) 步弧中，两端的空间磁面各有一半作用，所有时间面有完整作用。对两端整个切片作 Haar 积分就得到 \(A_n=\langle1,T^n1\rangle\)。本笔记比较两种用于回路试验向量的正背景，给出一个在完整四维强耦合区可证的厚度与体积门槛，再用离散 Wilson 的横向二次模型计算物理厚度的代价。[十月固定提交的 Haar 积分与原四维作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87) · [Lüscher 的正转移构造](https://doi.org/10.1007/BF01614090) · [Lüscher、Schaefer 的开放端面权与传递公式 (2.6)–(2.13)](https://arxiv.org/pdf/1105.4749#page=5)

## 有限格上的碰撞恒等式与捕获上界

令 \(u_b=T^b1,\ \widehat u_b=u_b/\sqrt{A_{2b}}\)。自由两端的 \(2b\) 步弧在中点给出概率 \(\nu_b(dx)=\widehat u_b(x)^2dx\)。原周期 \(N\) 的单片边缘为 \(\pi_N(dx)=K_N(x,x)dx/Z_N\)；\(\sqrt{\pi_N}\) 表示相对于 \(dx\) 的密度平方根。对 \(2b\le N\)，取 \(q_b(y\mid x)=K_b(x,y)/u_b(x)\)，则有
\[
 \frac{d\pi_N}{d\nu_b}(x)=\frac{c_{b,N}(x)}{\mathbb E_{\nu_b}c_{b,N}},
 \qquad
 c_{b,N}(x)=\iint q_b(y\mid x)K_{N-2b}(y,z)q_b(z\mid x)\,dy\,dz.       \tag{1}
\]
卷积及 \(\mathbb E_{\nu_b}c_{b,N}=Z_N/A_{2b}\) 即为证明。特别地，\(N=2b\) 时中核是恒等算子，\(c_{b,2b}=\int q_b(y\mid x)^2dy\)，是自由半弧远端的两份条件密度的重叠。连续群上这是对 Haar 测度的积分。亲和度 \({\cal A}_b(N)=\langle\widehat u_b,\sqrt{\pi_N}\rangle\) 满足
\[
 {\cal A}_b(N)=\frac{\mathbb E_\nu\sqrt{c_{b,N}}}
                        {\sqrt{\mathbb E_\nu c_{b,N}}},\qquad
 1-{\cal A}_b(N)^2=\frac{\operatorname{Var}_\nu\sqrt{c_{b,N}}}
                          {\mathbb E_\nu c_{b,N}},\quad \nu=\nu_b.       \tag{2}
\]
归一后的碰撞在所有切片上相同，就精确得到真实热背景。独立因子的 \(c\) 相乘，故全片亲和也相乘；只读该因子以外的边缘时，积分会消去它。

对任何切片回路组合 \(f\)，正定核满足 \(K_N(x,y)\le\sqrt{K_N(x,x)K_N(y,y)}\)，从而
\[
 \frac{\langle f\widehat u_b,(T^N/Z_N)f\widehat u_b\rangle}
      {\|f\widehat u_b\|^2}
 \le \frac{\|f\|_\infty^2}{\nu_b(|f|^2)}\,{\cal A}_b(N)^2.            \tag{3}
\]
对有限族的归一正交基求和，可界整族的热占据以及压缩 Gram 给出的捕获量。因而即使开放切片上每个局域均值只偏移很小，整片分布的偏移仍可使所有有界低阶试验向量的捕获消失。对于全部 \(M=3V_s\) 个不同的空间基本面字符，若空间周期至少为 5，一个充分的统一因子为 \(4M^2e^{48\beta}\)。实为 \(f=\sum_p z_p\chi_p\)，\(\chi_p=\operatorname{Tr}U_p\)，\(\|f\|_\infty^2\le4M\sum|z_p|^2\)。固定 \(|z_p|\) 最大的一面和其四边以外的所有细链接，四边条件密度相对积 Haar 至少为 \(e^{-48\beta}\)，因为至多 24 张接触面的半迹各在 \([-1,1]\)。四边 Haar 平方积分至少为 \(|z_p|^2\)：\(\chi_p\) 的范数为一，另一基本面总漏读其中一边，故与它正交。[带背景的回路 Gram 及其真实热占据界](shift_block_transfer.md)

## 完整四维小正裸耦合里出现的第一项偏移

以下 \(G=SU(2)\)，空间各周期至少为 5，\(b\ge2,\ N\ge2b\)。写 \(r_\beta=I_2(\beta)/I_1(\beta)\)，\(\Omega>0\) 为有限空间归一真空。对任一固定 \(b\)，在 \(\beta\downarrow0\) 有
\[
 \pi_N(\chi_p)-\nu_b(\chi_p)
   =2(\beta/4)^{4b+1}+O_b(\beta^{4b+2}),                              \tag{4}
\]
对全部空间和 \(N\ge2b\) 一致。把 \(\pi_N\) 换为 \(\Omega^2dx\) 也成立。在固定空间，进一步有
\[
 2(1-{\cal A}_b(N))=3V_s\,(\beta/4)^2 r_\beta^{8b}
                         [1+O_{b,V_s,N}(\beta)].                       \tag{5}
\]
这给出了对于真实非阿贝尔转移，(1) 中远端碰撞首次依赖所给切片的效应。

先固定图证明系数，取电核归一至 \(D1=1\)，磁半权为 \(M_\beta=\exp[(\beta/4)\sum_p\chi_p]\)。在 Gauss 空间中，\(T=M_\beta D M_\beta\)。电角动量总阶最低的非常数网络是单一基本方环，在 \(D\) 中有本征值 \(r_\beta^4\)，其 Haar 正交投影记为 \(F\)。角色展开给 \(D=|1\rangle\langle1|+r_\beta^4F+O(\beta^5)\)，固定图上余项亦可用一致核范数界。记 \(\lambda_0\) 为 Perron 值，\(\Pi_0=|\Omega\rangle\langle\Omega|\)。在 \(\beta=0\) 顶谱简单，且 \(FM_\beta=O(\beta)\) 这里指 \(F(M_\beta1)\)。对秩一部分的简单谱作扰动，得到
\[
 \Omega=1+(\beta/4)\sum_p\chi_p+O(\beta^2),\qquad
 T/\lambda_0-\Pi_0=r_\beta^4F+O(\beta^5).
\]
因此 \(\widehat u_b-\Omega=-(\beta/4) r_\beta^{4b}\sum_p\chi_p+O_{b,V_s}(\beta^{4b+2})\)。而 \((T/\lambda_0)^N=\Pi_0+(T/\lambda_0-\Pi_0)^N\) 给 \(\sqrt{\pi_N}=\Omega+O_{V_s,N}(\beta^{4N})\)，这里在固定图的连续核空间展开，\(\Omega\) 在 \(\beta=0\) 附近统一正。逐面用 Haar 正交即得 (4) 的系数及 (5)。[真实单步电谱、四维首个基本面带](shift_block_transfer.md#完整四维非阿贝尔格上的逐块首项)

为使 (4) 的误差对体积和圆长一致，在被测中央片给每个面加同一个源 \(z\chi_p\)。开放端面仍取半权。对两种几何，\((3V_s)^{-1}[\log Z(\beta,z)-\log Z(\beta,0)]\) 在固定小复双圆盘上一致有界。将每面常数单独提出，剩下的激活面沿共边作聚合物展开。共边次数至多 20，有限胶合或开放边界满足同一个小复耦合有根界。源差只含接触中央片的簇，按其接触的一个面求和至多 \(C\,3V_s\)。因此源的一、二阶导数有一致 Cauchy 界；若空间长方而非立方，(4) 也可只在一个面加源。每个固定图的零系数与首系数相同，故同一 \(\rho>0,C<\infty\) 给去掉 (4) 首项后的误差 \(C(\beta/\rho)^{4b+2}\)（可缩小 \(\rho\)）。二阶导数还给真正空间平均 \(\bar\chi=(3V_s)^{-1}\sum_p\chi_p\) 的双侧尾界 \(2e^{-c V_s d^2}\)，对足够小的 \(d>0\) 及全部 \(b,N,V_s\) 一致。[复源收敛半径、四面管与有根簇界](thermal_tube_cost.md) · [Kotecký、Preiss 原始收敛定理](https://doi.org/10.1007/BF01211762)

记 \(\delta=\pi_N(\bar\chi)-\nu_b(\bar\chi)\)。以两个均值的中点划分事件，在事件及其补集上分别对两分布用 Cauchy–Schwarz，即得 \({\cal A}_b(N)\le 2e^{-c V_s\delta^2}\)。对每个固定 \(b\)，取充分小的 \(\beta>0\)，便有 \(\delta\ge(\beta/4)^{4b+1}\)。因此即使在真实强耦合有隙区，任意这样的固定开放厚度也能与热切片在空间趋大时彼此分离。式 (3) 对多项式数量的基本面模式给出同一指数障碍。下列一致上界则给出厚度增长后的另一侧。

在 \(Q=128e(e^\beta-1)<1\) 时，
\[
 0\le -\log|\langle\Omega,\widehat u_b\rangle|^2
   \le C_Q V_s(2b+3)Q^{8b+2},\qquad
 0\le-\log(\lambda_0^N/Z_N)\le \tfrac12 NV_s Q^{4N}.                 \tag{6}
\]
其中 \(C_Q\) 在 \(Q\le1/2\) 有统一上界。第二个不等式来自两种圆长的热管界和 \(Z_{2N}/Z_N^2\le\lambda_0^N/Z_N\)。为证第一个，记 \(d_j=\log A_j+\log A_{j+2}-2\log A_{j+1}\ge0\)。把这四个开放积分嵌入 \([0,j+2]\)，其时间区间为 \([0,j+2],[1,j+1],[0,j+1],[1,j+2]\)，后两个带负号。每面的 Haar 常数之对数是 \(j\) 的仿射函数，故相消。凡未同时受到左右边界移动的簇，在两两相同的项中消失。剩余连通簇须经过从时间 1 到 \(j+1\) 的所有 \(j\) 个界面。每个界面传递至少四张不同的时间面，因为单聚合物在时间边有度一顶点会被 Haar 积分消去。一个有时间面的非零聚合物，其最早和最晚的时间面还须各接触一张空间面，否则外侧空间边仅被一面读取。因而总数至少 \(4j+2\)，包括两端的顶盖。四个小耦合绝对有根簇和按 \(Q^{-1}\) 的面数加权，总量至多 \(C(j+3)V_s\)。于是 \(d_j\le C(j+3)V_sQ^{4j+2}\)。有限空间 Perron 谱及 \(\langle1,\Omega\rangle>0\) 给
\[
 -\log|\langle\Omega,\widehat u_b\rangle|^2
       =\sum_{j\ge2b}(j-2b+1)d_j,
\]
求和即得 (6)。热片密度逐点满足 \(\pi_N\ge(\lambda_0^N/Z_N)\Omega^2\)，可在平方根 \(L^2\) 范数中把 (6) 两部分合用。[强耦合有限温空间管的原始计算](https://arxiv.org/abs/0805.1163)

例如让 \(\beta_b=e^{-\gamma b}\)，\(b\to\infty\)，\(V_s=\exp(vb^2+o(b^2))\)，\(N\ge2b\) 任取。取固定 \(\gamma>4\log(4/\rho)\) 并留正余量，(4) 的一致余项比其首项小，得
\[
 v<8\gamma\ \Longrightarrow\ {\cal A}_b(N)\to1,\qquad
 v>8\gamma\ \Longrightarrow\ {\cal A}_b(N)\to0.                       \tag{7}
\]
第一条由 (6)，因为 \(NV_s Q^{4N}\) 在 \(N\ge2b\) 的最大值最终取在 \(2b\)。第二条由均值及集中界。该联合极限给一个真实四维体积门槛；这里的裸耦合趋向强耦合原点，十月连续构造采用弱裸耦合。

## 按真实热端面随机选背景

在第一空间轴取半周期平移 \(U\)，令 \(K_{b,\pm}(x,y)=[K_b(x,y)\pm K_b(x,Uy)]/2\)，\(\Pi_\pm=(I\pm U)/2\)，\(Z_\pm=\operatorname{Tr}\Pi_\pm T^N\)。固定端面 \(y\) 的平移轨道，置
\[
 \phi_y(x)=K_{b,+}(x,y)>0,\quad s_y(x)=K_{b,-}(x,y)/\phi_y(x),\quad
 D(y)=K_{N,+}(y,y).
\]
取正测度 \(\Gamma(dy\,dx\,dz)=
 Z_+^{-1}\phi_y(x)K_{N-2b}(x,z)\phi_y(z)\,dy\,dx\,dz\)。其 \(y\) 边缘是 \(D(y)dy/Z_+\)；这是偶投影的热片，亦可由普通与空间平移接缝的两种正 Wilson 路径积分混合取得。两侧局域读数在给定 \(y\) 下的二次型是正的，因为 \(T^{N-2b}\) 算子正。精确地，
\[
 \frac{Z_-}{Z_+}=Q(s),\qquad Q(f)=\mathbb E_\Gamma[f_y(X)f_y(Z)],
 \qquad |\sqrt{Q(s)}-\sqrt{Q(f)}|
           \le \sqrt{\mathbb E_\Gamma |s_y(X)-f_y(X)|^2}.              \tag{8}
\]
卷积两个奇核给第一式。直接积分空间中的半范数三角不等式，以及交换 \(X,Z\) 后的 Cauchy–Schwarz 给最后一式，取实函数即可。\(s_y\) 的绝对值至多一并对 \(x\) 平移为奇。在保留 \(y\) 和某些物理回路的条件下，用其对 \(s_y(X)\) 的条件期望即得最小平方误差。若 \(U\) 在独立因子上恒等，该因子在逐 \(y\) 的奇偶比及 \(s_y\) 中都消失，允许它对两个时间切片有任意强的记忆。式 (8) 避开了把整片投到一个确定的 Haar 开放背景；要推出正质量下界，预测误差和 \(Q(f)\) 仍须在原物理长圆有足够的指数衰减。

反过来，如果原构造的某个相有正能谱底 \(\Delta_i<M\)，则在所有充分大的原提取周期 \(P\)、其充分细的格距上，已知半移亏量 \(v=1-(Z_s/Z)^2\ge e^{-MP}\)。因 \(v=4r/(1+r)^2,\ r=Z_-/Z_+\)，(8) 给出对每个 \(b\le N/2\) 的必要代价
\[
 \max\{Q(f),\ \mathbb E_\Gamma|s_y(X)-f_y(X)|^2\}\ge e^{-MP}/16 .
\]
于是若固定物理厚度 \(ab\to t>0\) 的回路预测给出非常小的传播读数，低质量相仍会迫使它遗漏相应规模的端面判别信息。只读原普通圆上的一个短弧也有 \(\mathbb E_{\rm 普通圆}|s_y(X)|^2\ge Z_-/Z\)：把半圆切成 \(b,N/2-b\) 两段再倒序，使用回文乘积界，另两段的分数至多一，并在首末两段用 Cauchy–Schwarz。对 \(b=N/2\) 直接使用两段。以上必要条件取决于所比相的实际谱底；充分的弱裸耦合衰减将传给全部重建纯相。[无源热动量判据及逐相量词](local_thermal_curvature.md) · [原普通圆的回文乘积界 (1)](shift_block_transfer.md#原普通圆上对时间段作乘法)

## 固定物理厚度的二次模型

对一个无零模的实谐振子，设能量间隔为 \(\omega\)，归一真空波函数的宽度系数为 \(\kappa\)。开端物理厚度 \(t\) 的 \(\widehat u_t\) 正比于 \(\exp[-\kappa\tanh(\omega t)x^2/2]\)，由高斯转移核积分即得。给定 \(x\) 的自由远端分布为均值依赖 \(x\)、方差恒定的高斯，所以式 (1) 在 \(P=2t\) 的 \(c\) 恰是常数，\(\sqrt{\pi_P}=\widehat u_{P/2}\)。对二次 Wilson 非零横向极化，每个离散步的频率为 \(a\omega=2\operatorname{arsinh}\sqrt{\sum_i\sin^2(k_i a/2)}\)。一步的两个空间端各取一半磁权，核的对角与非对角系数之比是 \(\cosh(a\omega)\)，同一公式精确成立。若讨论无质量场，先去掉平坦常数模；额外质量 \(m>0\) 属于自由标量对照。[二次 Wilson 横向极化的 Schur 补](wall_maxwell.md) · [原始格点自由气体截止计算](https://arxiv.org/abs/hep-lat/9510031)

对于 \(d\) 个实自由度、空间物理边长 \(P\)，记 \(F(t,t')=|\langle\widehat u_t,\widehat u_{t'}\rangle|^2\)。对每个实正规模各数一次，有
\[
 F(t,t')=\prod_k\!\left[
 \frac{\sqrt{(1-e^{-4\omega_k t})(1-e^{-4\omega_k t'})}}
                 {1-e^{-2\omega_k(t+t')}}\right]^d,\qquad
 -\log F(t,\infty)=-\tfrac d2\sum_k\log(1-e^{-4\omega_k t}).           \tag{9}
\]
一对相反非零复动量对应两个实正规模。若在某个模式上各乘坐标 \(x_k\) 并重归一，(9) 的该单模平方亲和因子从一次幂变成三次幂；两个互异模式的二次源各付一个这样的因子。这说明整片损失也出现在具体的非零动量试验态上。

在三维连续无质量标量，\(t/P\to0\)、\(d\) 固定时，Riemann 和给
\[
 -\log F(t,\infty)\sim \frac{d\pi^2}{180}\frac{P^3}{(4t)^3}.
\]
在 \(t'=P/2\) 同一主项成立，(9) 新增的两和为 \(O(1)\)。欲保留固定正比例的整片平方重叠需 \(t=\Omega(P)\)；若只要求 \(-\log F=o(P)\)，则需且只需 \(t\gg P^{2/3}\)（固定参考物理单位）。有质量时，\(\omega_k=\sqrt{m^2+|2\pi k/P|^2}\)，在 \(mt\to\infty,\ t=o(P)\) 有
\[
 -\log F(t,\infty)\sim\frac d2\,P^3
                   \left(\frac{m}{8\pi t}\right)^{3/2}e^{-4mt}.
\]
此时 \(t'=P/2\) 的新增项指数级小。以 \(mP\) 为无量纲盒长，固定比例捕获的转折厚度为 \([3\log(mP)-(3/2)\log\log(mP)+O(1)]/(4m)\)。若只要求次指数损失，对应条件为 \(2\log(mP)-(3/2)\log(mt)-4mt\to-\infty\)。这里的物理门槛属于 Gaussian 模型。另一份真实四维弱耦合估计已在 \(b^4\beta^{-1/26}\log^3(2+\beta)\to0\)、\(b\to\infty\) 的短弧内证明了两种开放厚度的正交代价；沿原轨迹其 \(ab\to0\)。在固定正物理厚度，非线性条件碰撞 (1) 或随机端面上 (8) 的预测误差是否满足同类界仍待证明。[真实短开放弧的行列式及误差](open_background_pressure.md)

在八态严格正传递中，\(Z_-/Z_+=0.291739576\)。用每个热端面各自拟合的一对 Fourier 特征，\(Q(f)=0.290029903\)，单端平方残差为 0.002772818。在单空间方格的精确 \(SU(2)\) 角色核中取 \(b=2,\ \beta=0.28,\ N=4\)，面均值偏移是 (4) 主项的 0.95005 倍，平方根密度距离是 (5) 对应的单面平方距离主项的 0.96020 倍。无质量自由标量在 \(P=128,t=3\) 的真实热片代价 \(-\log F(t,P/2)=65.6758\)，增加至 \(t=P^{2/3}\) 时为 0.0258690。复算命令为 \(\texttt{python3 -B -m scalar.dressed\_slice\_cost}\)。[确定性脚本](dressed_slice_cost.py)
