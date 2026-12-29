# 第 277 轮　热容峰上的公共标签与删片阈值

这是有条件的必要性结果。固定同一条四维基本表示 \(SU(2)\) Wilson 历史，包括普通 S1 全尾、完整 Gauss 迹、整数重数、真实换轴与平移、共同四体积减法和下列上游引理。未验证原作用满足 S1，未排除堆积，未证明单尺度 32 或指定相正隙。

**主要结论。** 若在某个固定正紧形状窗内，趋零的首能归零窗口中三维全零动量的计重数可无界，则每个充分大的整数 \(m\) 都有任意晚的普通立方空间，在一个预先给定的时间 \(T\sim m\log X\) 上满足以下四项。不同 \(m\) 可以选不同物理层和空间，\(X\) 是所选空间普通短圆的逆纯度。

1. 首指数 \(a=(1+o(1))/m\)，校准方程 \(F(t_*)=2X\) 的根满足 \(|T-t_*|=O(mT/X)\)。预定时间在每个二进区间只依赖该区间的一份参考短圆。每区间只用一张有限方盒网格。无需逐个盒子求根。
2. 在离首能 \(a+o(1/T)\) 的位置，至少有 \(X-O(T^2\sqrt{\log X})\) 份全零动量根集中于宽度 \(o(1/T)\) 的窗。峰头秩最多 \(O(m^2)\)，也只含全零动量。实际热容在 \(T\) 处为 \((1/4+o(1))\log^2 X\)。
3. 长圆上的 \(2k\) 张等距片取 \(k\asymp T\)。偶片、奇片分别只读本组的每一对相邻片，用同一个短圆两端函数。两组各自报告一个非空号的概率为 \(1/2+O(T^2/X)\)，两组**整号**分歧率为 \(O(T/X)\)。非空号有 \(X+O(T^2)\) 个，条件分布到均匀律的 \(\chi^2\) 至多 \(O(T^2/X)\)。仅更新一处预定开弧时，全片报告的错配为 \(O(1/X)\)。稍移预定时长可把两组的公平误差压至 \(O(1/X)\)，仍保留整号分歧界。
4. 在同一只实际有限格上可取一组正交归一的全零动量低窗向量。给定任一非空号后，一组中全部 \(k\) 张片的条件律可用相应向量模方的独立乘积近似。按号概率加权的平方 Hellinger 误差为 \(O(T^3\sqrt{\log X}/X)\)，先合并至多 \(O(T^2\sqrt{\log X})\) 个号到空号。向量一般是窗内线性组合。

[交错片的有限格证明](math_tools/handoffs/2026-12-15/physical-peakrelay277/BRIDGES.md)给出任意 \(k\) 及显式费用 \(D\) 的界。[反查及复算](math_tools/handoffs/2026-12-15/physical-peakrelay277/REDTEAM.md)包括对分歧次数的正半群下端、标称时间的偏移、极限边界和三类物理对照。运行 [relay_check.py](math_tools/handoffs/2026-12-15/physical-peakrelay277/relay_check.py) 只使用 Python 标准库，不写文件。

**新的恢复检验。** 以下用 \(L=\log X\)。每一结论都在同一只普通峰圆上。读数允许随精细格变化。

* [四张片](math_tools/handoffs/2026-12-15/physical-peakrelay277/Four.md)仅使用两对短弧，配对后相隔半圈时的整号误差 \(X^{-1/2+o(1)}\)。用[单片正性](math_tools/handoffs/2026-12-15/physical-peakrelay277/Two.md)后只要两张片。固定短距 \(a/m\to z\)，错误上极限至多 \(e^{-z}/2\)，[开弧的等谱对照](math_tools/handoffs/2026-12-15/physical-peakrelay277/OPEN.md)达到这个最坏值。两种方案的误差率不能混用。
* **[事后删片](math_tools/handoffs/2026-12-15/physical-peakrelay277/Threshold.md)** 用到全部原格时间片，记最终保留比例为 \(\zeta\)。只要 \(L\zeta-\log L\to+\infty\)，即使看过路径再挑保留位置，也能以 \(1-o(1)\) 概率同时恢复整号。对一般正半群，固定加数不够。若保留固定正比例且希望更快的误差，[两处强制的带权法](math_tools/handoffs/2026-12-15/physical-peakrelay277/ERASURE.md) 给出 \(X^{-c+o(1)}\) 级别，不要求单片配号。
* 对应的反证入口是同一批峰圆上的真实更新。若有一种保平衡更新每次保留上述比例的片，且可以给所有近半事件一个一致的正错配下端，就能排除 A277.4。整圈的非空位本身会违反该下端。上端来自同一历史的公共号，尚缺独立的 Wilson 动力学下端。
* [输入与核验](math_tools/handoffs/2026-12-15/physical-peakrelay277/INPUT.md)记录前提、复算和适用范围。#117 T5 只给热权，窄窗计重见 A277.14。B± 同谱反例的负半幂无法执行 P277.6 中原格短时正核那一步。

## 1　同一历史的输入与限序

设 \(u_j=2^ju_0\)，在原提取的同一张实表上，对 \(S=(x,y,z)>0\) 记
\[
 \begin{split}
 a_j(S)&=u_j^4\,\operatorname{vol}(S)\,P(\infty,u_j S),
 & w_{ji}(S)&=u_j E_i(u_j S)\ge0,\\
 Z_j(t;S)&=\sum_i e^{t(a_j(S)-w_{ji}(S))},
 &K_j(t;S)&=e^{-ta_j(S)}Z_j(t;S).
 \end{split}
\]
\(P\) 是共同减法后的压强，首根 \(w_{j1}=0\)。标准空间 \(S_*=(4,8,32)\) 上记 \(X_j=K_j(1)^2/K_j(2)\) 以及 \(J_j=\tfrac12\log[K_j(1)K_j(32)]-\log K_j(33/2)\)。假设
\[
 \sup_{j\gg1}X_j J_j<\infty .
 \tag{A277.1}
\]
等价的三次热矩见 [#116 S1 及 §2](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md)。

采用 [#107 (3)–(6)](math_tools/handoffs/2026-12-14/physical-mark107/README.md) 的相容实表及上游条件。在每个固定正紧时空盒上，有 \(h_j=X_j+O(1)\)，\(|h_{j+1}-h_j|\le C\)，并且 \(\lambda_{ji}=a_j(S)-w_{ji}(S)\) 满足
\[
 |Z_j(t;S)-h_j|+a_j(S)+\sum_i\lambda_{ji}^2 e^{t\lambda_{ji}}
          +\sum_{\mathbf k_i\ne0}e^{t\lambda_{ji}}\le C,
          \qquad a_j(S)\ge0 .
 \tag{A277.2}
\]
此处 \(\mathbf k_i\) 是三维平移动量整数。压强逐轴非增。还使用 [#116 S5 及其前两段](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md) 的固定窗上升引理及其所引的 [#116 R18–20](math_tools/handoffs/2026-12-15/physical-pos116/README.md)，包含后者所需的带标记聚点谱输入。具体所需的最小版本见 §2。若上游把“无严格初值”写为反设，可沿用该反设。按 [#116 W5–6 附近的说明](math_tools/handoffs/2026-12-15/physical-weak116/README.md)，严格有限初值已经给标准紧形状的热迹上端，与本文的发散计数不相容。

对一个实际立方边长 \(u=v u_j,\ 1\le v\le2\)，以后均以 \(u\) 计时和计能。局部量为
\[
 \begin{gathered}
 Z(t)=Z_j(vt;v,v,v),\quad
 a=v a_j(v,v,v)=u^4P(\infty,u,u,u),\quad
 w_i=u E_i(u,u,u),\quad K(t)=e^{-ta} Z(t),\\
 X=Z(1)^2/Z(2),\quad L=\log X,\quad
 b=\log[Z(1)/Z(2)],\quad c=\log[K(1)/K(2)]=a+b,\quad
 y_i=e^{c-w_i},\\
 F(t)=\sum_i y_i^t=e^{bt}Z(t),\quad F(1)=F(2)=X,\quad
 V=\sum_i y_i(y_i-1)^2 .
 \tag{A277.3}
 \end{gathered}
\]
这里 \(b\) 为短圆校准差，单位立方首压强另写 \(b_j=a_j(1,1,1)\)。由 A277.2 有 \(X=h_j+O(1)\)，\(b=O(h_j^{-1})\)，各固定正紧时长上 \(F(t)=h_j+O(1)\)。尤其 \(V=F(3)-X=O(1)\)。所有常数可对 \(1\le v\le2\) 一致。

**取限约定。** 先在有限物理前缀中列出所有形状、片位、缝及分母，依原历史在各原外盒加细，再沿同一提取扩外盒。其后才在相容表上取物理层列。实数形状可由 [#85 P1–2](math_tools/handoffs/2026-12-12/physical-thermal85/PRESSURE.md) 给出的同表连续延拓使用。下文实际取样的 \(v,T,s\) 可全取二进有理数。各前缀所需分母可任意大，始终先固定。若以极限表信息选网格，可先列出所有二进有理布局的共同表，再回到用到的任一有限前缀。也可用包含相邻候选值的有限外包。这里没有在线无误差判定热秩或低样本复杂度的结论。

每一只原格只取整步的逐点非负核，\(W_t=e^{ct}T_t\) 中的 \(T_t\) 为该格空间的首值归一转移。有限格先用自己的 \(K,X,c,F\)。在固定物理前缀取原极限后它们趋向相应实表量。即使实表上的 \(T\) 很大，它在当前前缀仍固定。对于依格而变的标签、子集和向量，所有上端读作原上极限，必要时可对该前缀取得相应精度。无需这些函数点态收敛。谱幂的实数或复数延拓只用于标量谱估计。

## 2　从小首压强回溯到一段高热秩区间

设有 \(n\to\infty,\ e_n\downarrow0\)，某些 \(S_n\) 在固定正紧空间窗内，且
\[
 N_n^0(e_n;S_n)=\#\{i:\mathbf k_i=0,\ 0\le w_{ni}(S_n)\le e_n\}\to\infty .
 \tag{A277.4}
\]
只知计数无界时先取发散子列。按 [#118 C24–25](math_tools/handoffs/2026-12-15/physical-cross118/README.md)，
\(N_n^0(e_n;S_n)(a_n(S_n)-e_n)_+^2\le C\)，
\(h_n\ge e^{-e_n}N_n^0(e_n;S_n)-C\)。逐轴压强单调给固定二进 \(\gamma=2^q\ge\max(1,\sup_{n,i} S_{n,i})\) 时
\[
 b_{n+q}\le \gamma^4 a_n(S_n)/\operatorname{vol}(S_n).
\]
因此从现在起用 \(n\) 表示平移后的选定层，有 \(b_n\to0,\ h_n\to\infty\)。

上升引理只需以下形式。存在整数计数 \(M_j=h_j+O(1)\)，以及固定 \(d_0\ge0\) 和 \(\eta>0\)，使得充分晚的高秩上升点满足
\[
       M_{r+1}>M_r\quad\Longrightarrow\quad b_{r-d_0}\ge\eta .
 \tag{A277.5}
\]
例如用 S5 的 \(j=r-k_0-5\)，其标准盒 \(d_j=X_j/K_j(1)-1\) 有正下端，故 \(a_j(S_*)=\log(1+d_j)+O(1/h_j)\gtrsim1\)，再用 \(a_j(S_*)\le1024 b_j\)。直接使用 S5 的两向无限压强下端也够。本稿没有把有限单谱方差当作 A277.5。

固定充分大整数 \(m\)。从上述列任取足够晚的 \(n\)，要求
\[
        b_n\le(4m)^{-1},\qquad M_n\ge8\exp(\exp(6m)).
 \tag{A277.6}
\]
令 \(r<n\) 为最后一个 \(M_r\le M_n/2\) 的层。因前缀初值固定，\(r\) 存在且可任意晚。于是 \(M_{r+1}>M_r\)，有界增量给 \(M_r\ge M_n/2-O(1)\)。从 \(j_0=r-d_0\) 到 \(n\) 每层都满足
\[
                 h_j\ge M_n/2-O(1),\qquad b_{j_0}\ge\eta .
 \tag{A277.7}
\]
没有要求从 \(j_0\) 到 \(n\) 的秩单调，也没有限制它的上冲幅度。双指数只是让下文 T9 的默认二分上限自动生效。更短的窗见 §6。

## 3　先定同一时长，再在有限网格上选盒

对每一层 \(j\) 只看该层标准参考 \(X_j\)，规定
\[
 D_j=2^{\lceil\log_2 X_j\rceil},\qquad
 T_j=\frac{\lfloor D_j m\log X_j\rfloor}{D_j},\quad
 \mathcal V_j=\{1+i/D_j:0\le i\le D_j\}.
 \tag{A277.8}
\]
任取可验证的 \(D_j\asymp X_j\) 二幂及同阶取整余量也够。以下 \(T=T_j\) 在该层网格内固定。

**不读任何谱也能先列出全部候选几何。** 设
\[
 D_j'=2^{\lceil\log_2(j+1)\rceil},\qquad B_j=\lceil\log^2(j+2)\rceil .
\]
预列 \(v=1+i/D_j',\ 0\le i\le D_j'\) 以及
\(T=l/D_j'\in[4,B_j]\) 的全部组合，每个候选固定 \(k=2^{\lfloor\log_2 T\rfloor}\)。数量为 \(O(j^2\log^2(j+2))\)。由有界增量 \(X_j=O(1+j)\)，所以 \(1/D_j'=O(1/X_j)\)。下文取整论证只需这个单侧不等式。用 \(D_j'\) 替换 A277.8 和 A277.18 中的 \(D_j\)，在合格层有 \(m\le \log L/5,\ L\le\log(j+1)+O(1)\)，故清单包含所需的两种时间。若改用 §6 的 \(L\ge m\) 版本，可把 \(B_j\) 加倍。整数时长版本再为相应整数增列 \(k=2T\)。在主版本 \(k=2^{\lfloor\log_2T\rfloor}\) 中，\(2k(D_j')^2\) 是 \(O(j^2\log^2(j+2))\) 的二幂，充分晚时它整除 \(2^j\)，全部片距 \(u_j vT/(2k)\) 和短圆四分之一间距均为 \(u_0\) 的整数倍。整数时长版本的分点直接取 \(u_jv/4\)。这只计不同几何与时刻，不给完整边缘表的大小或观测样本数上端。

**结论。** A277.7 这段中存在 \(j_0\le j<n,\ v\in\mathcal V_j\)，使
\[
 \boxed{\begin{gathered}
 L\ge e^{5m},\quad T=mL+O(m/X),\quad
 F(T)/X=2+O(T/X),\\
 cT=L+O(1+\log m),\quad
 c,a=\frac1m\left[1+O\left(\frac{1+\log m}{L}\right)\right].
 \end{gathered}}\tag{A277.9}
\]
以后取 \(m\to\infty\)，每个 \(m\) 允许任意晚的合格区段。只使用沿同一历史的**另一只**立方。原堆积层本身未必满足 \(cT\sim L\)。

**证明。** 暂时让 \(u\) 在整段连续变化，用本立方的 \(L\) 考察
\[
                   G(u)=\log\!\left(F(mL)/X\right).
\]
相邻二进层在端点给相同物理量。首端 \(c\ge\eta/2\)，故 \(G(u)\ge (mc-1)L>\log2\)。对 \(t\ge3\)，在 \(y=1\) 展开 \(y^{t-1}\)，使用 \(\sum_i y_i(y_i-1)=0\)，有
\[
 0\le F(t)-X
   \le V\,\min\left\{\tfrac12(t-1)(t-2)e^{ct},
                         \frac{e^{(t-1)c}}{(e^c-1)^2}\right\}.
 \tag{A277.10}
\]
当 \(c=0\) 不用第二项。事实上二阶积分余项除以 \((y-1)^2\) 后随 \(y\) 非减，在 \(e^c\) 的值至多为第二项系数。末端 \(c\le1/(2m)\)，第一项给 \(G(u)=o(1)\)。因而中间有 \(G(u)=\log 2\)。

为核对取整误差，令 \(a_j(S)\) 的空间在稍大固定紧盒。 \(a_j(S)=\lim_{\tau\to\infty}\tau^{-1}\log Z_j(\tau;S)\) 逐轴凸，由 A277.2 非负一致有界，故逐轴 Lipschitz。每个紧时空盒上 \(Z_j-h_j\) 也逐轴凸且有界，故 \(L(v),b(v)\) 的 Lipschitz 常数均为 \(O(h_j^{-1})\)。大时间另估。对 \(\tau\ge1\)，
\[
       0\le\log Z_j(\tau;S)\le \tau a_j(S)+\log K_j(1;S)
             \le C\tau+\log(h_j+C).
\]
真实换轴使 \(\log Z_j\) 逐轴凸。对 \(\tau\asymp m\log h_j\)，稍大盒上的割线给每个空间偏导上端 \(O(m\log h_j)\)，时间偏导绝对值由 \([\tau/2,2\tau]\) 上的割线控制为 \(O(1)\)。三个空间变量等于 \(v\)，时间变量为 \(vmL(v)\)。因此 \(G\) 在本层的 Lipschitz 常数为 \(O(m\log h_j)\)。先就近取 \(\mathcal V_j\) 中的位置，再把 \(mL(v)\) 换成 \(T_j\)，费用合计 \(O(T_j/X)\)。端点处可取任一相邻区间。得到 A277.9 第一行。

首根 \(e^{cT}\le F(T)\) 给 \(cT\le L+O(1)\)，A277.10 第一项给 \(cT\ge L-2\log T-C\)，故 \(c\ge1/(2m)\)。代回第二项得到 \(cT\ge L-2\log m-C\)。这证明第二行。若希望只筛谱而无需知道常数，可在每个网格上取使 \(|\log(F(T_j)/X)-\log2|\) 最小的一个点。合格层的极小值不会变大。

## 4　峰心和窄窗的定量控制

记 \(H=\{i:\log y_i\ge c/2\}\)，\(H(t)=\sum_{i\in H}y_i^t\)。由 \(V=O(1)\)，
\[
 1\le |H|\le4V/c^2=O(m^2).
\]
三动量非零的任一根在所用正紧空间窗上有 \(w_i\ge\delta_*>0\)。确实按 [#103 POWER (1)](math_tools/handoffs/2026-12-14/physical-rigid103/POWER.md)，非零 \(\mathbf k\) 会给每一正整数 \(l\) 一个标记 \(l\mathbf k\) 的根，能量至多 \(l^2 w_i\)。这些标记相异，若 \(w_i\to0\)，任取固定多份后就违反 A277.2 的非零热权上端。因 \(H\) 上 \(w_i\le c/2\)，充分大 \(m\) 时峰头全部是三维全零动量。

在任意复紧集 \(|z|\le R\) 上，令 \(t=T(1+z/L)\)。[第117轮 T5](math_tools/handoffs/2026-12-15/physical-heat117/TRANSITION.md) 的余项给
\[
 \left|\sum_{i\notin H}y_i^t-X\right|\le C_R T^2\sqrt X.
 \tag{A277.11}
\]
也可直接用 A277.10 的二阶积分形式，把模长放进积分。此时 \(\Re t\ge3\)，故在 \(y_i<e^{c/2}\) 上只付 \(C_R(1+T)^2 e^{cT/2}V\)。恢复被删的常数和一次项至多 \(C_Rm^2(1+cT)\)。由 A277.9，\(H(T)=X+O(T^2\sqrt X)\)。令 \(\pi_i=y_i^T/H(T)\) 于 \(H\)，\(Y_i=T\log y_i/L\)。有
\[
 Y_i\le 1+C/L,\qquad
 E_\pi Y_i=\frac{\log H(T)-\operatorname{Ent}(\pi)}L,\qquad
 0\le\operatorname{Ent}(\pi)\le\log |H|.
\]
于是 \(E_\pi|Y_i-1|\le C(1+\log m)/L\)，得到
\[
 \frac{F(T(1+z/L))}{X}=1+e^z+O_R(\epsilon),\qquad
 \frac{K(T(1+z/L))}{K(T)}=\frac{1+e^{-z}}2+O_R(\epsilon),\qquad
 \epsilon=\frac{1+\log m}{L}+\frac{T^2}{\sqrt X}.
 \tag{A277.12}
\]
柯西公式给任意固定阶导数同阶误差。因 \(F(T)=2X+O(T)\)，且在 \(|t-T|\le T/(2L)\) 有 \(F'(t)\asymp X L/T\)，严格凸性给 \(t_*>2\) 唯一且
\[
 \begin{gathered}
 |t_*-T|\le C m T/X,\qquad T^2(\log K)''(T)/L^2=1/4+O(\epsilon),\\
 \tfrac12\log[K(T(1-1/L))K(T(1+1/L))]-\log K(T)
       =\log\cosh(1/2)+O(\epsilon).
 \end{gathered}\tag{A277.13}
\]
同一剖面在 \(z=\pm i\pi+O(\epsilon)\) 各有零点，用围绕简单零点半径足够大常数乘 \(\epsilon\) 的圆即可。全域最近零点的渐近下界再用 #117 T6–7。这里 \(t_*<L\log(3+L)\)，T9 的默认括号最终能查到。T9 原有相对 \(L^{-2}\) 二分误差可使公平性损失 \(O(1/L)\)，不能把它算成 \(O(T^2/X)\)。

**体带与峰头的分离。** 取 \(d\in[(T L^{1/4})^{-1},\,2(T L^{1/4})^{-1}]\)，避开实表能窗端点。C24 在本立方上给
\[
 \#\{\mathbf k_i=0,\ |w_i-a|\le d\}=X+O(d^{-2}),\qquad
             d^{-2}=O(T^2\sqrt L).
 \tag{A277.14}
\]
窗口中心换成 \(c\) 也成立，因 \(a-c=O(1/X)=o(d)\)。这是额外计重估计。T5 只控制热权。可再由 [#118 P1–5](math_tools/handoffs/2026-12-15/physical-label118/PEAK.md) 在 T2 下得到固定 \(z\) 的对径片 TV 与截尾匹配极限，分别为 \(e^z/(1+e^z)\)、\(1/(1+e^z)\)。后一式须采用能在同一短圆上高概率匹配且去除少数号后仍弥散的读数。#118 P6–9 说明单有峰高不足以恢复等式。这里没有把 #140 的两端函数当作单片标签。P5 实际取 \(k_{\rm trim}=\lfloor\sqrt X\rfloor\gg |H|\)，由 #118 C6–7 的单片标签上端，去掉任意这么多号的短圆单侧质量是 \(o(1)\)。A277.13 使 \(L(T-t_*)/t_*=o(1)\)。

## 5　峰圆的同号、辅助维数和真实低窗

取 \(k=2^{\lfloor\log_2 T\rfloor}\)，\(s=T/(2k)\in[1/2,1)\)。应用 [B277.2–4](math_tools/handoffs/2026-12-15/physical-peakrelay277/BRIDGES.md) 的同一短圆函数，\(D=O(1)\)。代入 A277.9 得
\[
 \boxed{\begin{split}
 |I|&=X+O(T^2),\\
 \Pr(J_a\ne\bot)&=1/2+O(T^2/X),\qquad a\in\{E,O,F\},\\
 \Pr(J_E,J_O,J_F\text{ 未全相同})&\le C T/X .
 \end{split}}\tag{A277.15}
\]
相比 [#118 C12](math_tools/handoffs/2026-12-15/physical-coexist118/README.md)，这里用了 #140 的真实两端号，检查 \(O(T)\) 张片，并把 \(c\) 固定正下端的限制撤掉。由 B277.12–13，每次公平选一组保留的真条件重抽谱隙至多 \(CT/X\)，其 \(A T/X\) 窗内至少有 \(X-O(T^2)-CX/A\) 个辅助方向。一次仅更新一条开粗弧、位置预定或与场独立时，谱隙上端改成 \(C/X\)，计数窗改成 \(A/X\)。若能对所有候选时间和几何证明相反的不等式，即可反驳 A277.4。没有从真实能量与辅助更新率之间作谱隙换算。

### 5.1　把独立片模型放进真低窗

以下另加 [#87 ALIAS](math_tools/handoffs/2026-12-13/physical-shift87/ALIAS.md)、[READOUT §3](math_tools/handoffs/2026-12-13/physical-shift87/READOUT.md) 的消混叠及固定物理窗三向重数接续。用法同 [#118 §6.2](math_tools/handoffs/2026-12-15/physical-cross118/README.md)。在真实有限格上取 \(P_d\) 为 \(|w_i-a|\le d\) 且三轴各沿原格一步不变的投影。先固定层和 \(d\) 再取原限，A277.14 给 \(\operatorname{rank}P_d=X+O(d^{-2})\)。没有消混叠时只能先用已对齐的有限平移群，不能称格步全零。

令 \(U=W_{1/4}\)，按 #140 B3、B11 取 \(H_i=U\circ h_i\) 及好号 \(I_0\) 上的 \(P_i=f_i\otimes f_i\)。在其余号上补 \(P_i=0\)。定义 \(S_0=\sum_i P_i\)，则
\[
 \|S_0-U\|_2^2\le C,\quad
 \|S_0-P_d\|_2^2\le C d^{-2},\quad
 \sum_{i\in I_0}\|(1-P_d)f_i\|^2+
  \sum_{i\ne j\in I_0}|\langle f_i,f_j\rangle|^2\le C d^{-2}.
 \tag{A277.16}
\]
证明第一式，用 B277.4 及 \(\sum H_i^2\preceq C\mathbf1\)，后者由 \(H_i\) 逐点非负、\(\sum H_i=U\) 及 \(\sum_i\|H_i v\|^2\le\|U|v|\|^2\) 得到。于是 \(\sum P_i^2\preceq C\mathbf1\)。在
\(\sum (P_i^2-H_i^2)=\sum[P_i(P_i-H_i)+(P_i-H_i)H_i]\) 中用行列算子乘法，一边的算子范数和另一边的 Hilbert–Schmidt 范数均有界。再用 #140 B3 的 \(\|U-\sum H_i^2\|_2^2\le C\)。第二式由
\(\|U-P_d\|_2^2=F(1/2)-\operatorname{rank}P_d+2\sum_{P_d}(1-e^{(c-w_i)/4})\)
得到。窗内 \(\sum_{P_d}(c-w_i)=O(d^{-2})\)，平方和 \(O(1)\)。确实按 A277.2 和固定割线有 \(\sum (c-w_i)e^{c-w_i}=O(1)\)。窗外有 \(|c-w_i|\ge d/2\) 时用二阶和，非零标记的有界能量部分用其热权上端，窗内去掉指数只用平方和。传回原格只需固定的窗和 \(F(1/2)\)。最后
\[
 \|S_0-P_d\|_2^2
 =\operatorname{rank}P_d-|I_0|+
     2\sum_{I_0}\|(1-P_d)f_i\|^2+
         \sum_{i\ne j\in I_0}|\langle f_i,f_j\rangle|^2 .
\]
这给第三式。

从 \(I\) 删至多 \(C d^{-2}\) 个号到 \(\bot\)，得 \(|I'|\le\operatorname{rank}P_d\)。以 \(P_df_i,\ i\in I'\) 作列，Gram 矩阵 \(G\) 满足 \(\|G-\mathbf1\|_2^2\le C d^{-2}\)。这是 A277.16 与被扣的正矩阵 \((\langle (1-P_d)f_i,(1-P_d)f_j\rangle)\) 的迹和算子范数上端的结果。对这些列取极分解，零奇异值任意补齐为等距映射，得到正交归一真低窗向量 \(\psi_i\) 满足
\[
 \sum_{I'}\|\psi_i-f_i\|^2\le C d^{-2}.
\]
因为 \((\sqrt x-1)^2\le(x-1)^2\) 于 \(x\ge0\)。这些列不要求是单个本征态或非负函数。B277.11、单片平方 Hellinger 距离至多 \(\|\psi_i-f_i\|^2\)、乘积亲和度相乘和 B277.3 给
\[
 \sum_{i\in I'}\Pr(J_a=i)\,
 H^2\!\left({\cal L}(\mathbf x_a\mid J_a=i),
         (|\psi_i|^2dx)^{\otimes r}\right)
 \le C\,\frac{k(1+d^{-2})}{F(T)}
       \le C\,\frac{T^3\sqrt L}{X}.
 \tag{A277.17}
\]
其中 \(r=k\) 或 \(2k\)。删号后 A277.15 的公平误差要加 \(O(d^{-2}/X)\)，整号分歧不增。§5.2 可在删号后再作平衡。以上结论不比较不同方向各自选出的号。

### 5.2　公平误差降至 \(O(1/X)\) 的两种做法

在已选的同一空间另取时长
\[
 T^-=\left\lfloor D_j\big(T_j-T_j^3/X_j\big)\right\rfloor/D_j .
 \tag{A277.18}
\]
仍只依赖本层的参考短圆。由 A277.12–13，\(T^-<t_*\)，且在这两点间 \((\log F)'=(1/2+o(1))L/T\)，所以
\[
 X/F(T^-)=1/2+(1/4+o(1))LT^2/X .
\]
在 \(T^-\) 上重新按 B277.2 选好号，\(k\asymp T^-\)。可以先做 §5.1 的删号。因 \(T^2\sqrt L=o(LT^2)\)，两组非空概率仍大于 \(1/2\)。两组边缘相同，每个非空号概率在 \(c_1/X\) 与 \(C_1/X\) 之间。按相同次序每次合并一号到空号，首次不超过 \(1/2\) 即停。至多再删 \(O(LT^2)\) 个号，双方公平误差至多 \(C_1/X\)，整号分歧仍为 \(O(T/X)\)。排序和停点只用边缘律，可在原格上预选，不可根据当次样本选择。若要求全片报告同时接近公平，由整号分歧得 \(O(T/X)\)。

若希望时间为整数并让每条细弧都等于最初的四分之一短圆，取
\(T^{\rm int}=\lfloor m\log X_j\rfloor-1,\ k=2T^{\rm int},\ s=1/4\)。
此时 \(t_*-T^{\rm int}\) 在 \([1-o(1),2+o(1)]\)，所以 \(X/F(T^{\rm int})-1/2\asymp1/m\)。同法合并 \(O(X/m)\) 个号也能达到 \(O(1/X)\) 公平误差，仍有 \((1-o(1))X\) 个非空号，整号分歧为 \(O(T/X)\)。这两种校准分别付出了新的时间和删号费用。

## 6　定量适用域与反驳判据

* 单独的 B277.3 无需 S1、A277.5 或 \(c\) 的正下端。给定一组有限正核和指标即可按 \(D\) 复核。若 \(F(T)\asymp X\) 且 \(D k^2=o(X)\)，质量趋 \(X/F(T)\)，整号错配为 \(O(kD/X)\)。
* A277.6 的热秩条件可减为 \(M_n\ge8\exp(m)\)，把 A277.9 的 \(L\ge e^{5m}\) 同步改为 \(L\ge m\)。A277.7–17 的其余估计及 §5.2 仍成立。默认 T9 上括号可能没有读数，需要实际使用 A277.8 的时长。
* 若只要 \(F(T)/X=2+O(T/X)\) 和 A277.15，可将 A277.6 改为 \(m\le M_n^{1/2-\delta},\ b_n\le\delta/(4m)\)（固定 \(0<\delta<1/2\)）。此时对 \(X\ge M_n/2-O(1)\) 有 \(T^2/X=O_\delta(X^{-2\delta}L^2)\)。末端 \(c\le\delta/(2m)\)，故 A277.10 给 \((F(mL)-X)/X=O_\delta(X^{-3\delta/2}L^2)\to0\)。这个末端检验不能只沿用 A277.6 的 \(b_n\le1/(4m)\) 估计。到达选中点后，A277.10 先给 \(cT\ge L-2\log T-C\gtrsim_\delta L\)，再给 \(cT=L+O_\delta(1+\log m)\)，其误差可能和 \(L\) 同阶。此版用 A277.8 本身，未声称对数平方长度的预列清单够用、A277.12 的剖面收敛或 A277.17 的右端趋零。
* 因而在 A277.1 和所有所列上游输入下，若在 A277.8 的所有高秩近峰候选上，可使两组公平误差趋零时的**最小**二值分歧率乘 \(X/T\) 趋无穷，则排除 A277.4。也可取 A277.18 的 \(O(1/X)\) 公平误差版本，或证明 B277.13 要求的整批辅助慢方向不够。单个差的读数有正下端需要覆盖这里构造的报告，任意指定的低效分类器错配大并不够。即使排除 A277.4，首压强离开零的高秩分支仍要处理。
