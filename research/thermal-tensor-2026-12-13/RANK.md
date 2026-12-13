# 两片信息与正张量压缩，代价至多为两倍时距

本篇在主控[第 95 轮 TWOARMS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2ad0bdd9a4abf936573ecaf1963f2dbf2c29b631/research/physical-order95-2026-12-13/math_tools/handoffs/2026-12-13/physical-order95/TWOARMS.md)
及 [RANK](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2ad0bdd9a4abf936573ecaf1963f2dbf2c29b631/research/physical-order95-2026-12-13/math_tools/handoffs/2026-12-13/physical-order95/RANK.md)
上加一个反向定理和一个更直接的正向界。前三节都是有限格等式或不等式。
本篇单独用 \(U_t\) 归一到 \(\operatorname{Tr}U_R=1\)，并非把最大本征值归一到一。
全体真实扇区计重，所有实际出现的正长度为允许的格步，\(R\) 为偶数格。
核自伴、算子正、半群、逐点非负，底测度统一。下面给出同一普通原圆上的构造。

## 1　有符号表和带辅助指标的根

给任意两栏联合律 \(P\)，用边缘乘积 \(S=P_X\otimes P_Y\) 作底，\(p=dP/dS\)。
对两栏事件 \(E\) 设
\[
       d_E=\operatorname*{ess\,sup}_x P_Y\{y:(x,y)\in E\}.
\]
对换两栏也可作一次，取较小者。若 \(E=\{p>e^\tau\}\)，则 \(d_E\le e^{-\tau}\)。
对带符号或复值核 \(q\)，以及两侧各自允许局部辅助指标的 \(W\)，有
\[
 \begin{split}
 P(E)&\le \|p-q\|_{L^1(S)}+r d_E
               &&(\operatorname{rank} q\le r),\\
 \sqrt{P(E)}&\le\|\sqrt p-\|W\|_{\rm aux}\|_{L^2(S)}
                     +\sqrt{r d_E}
               &&(\operatorname{rank}_{X\alpha:Y\gamma} W\le r).
 \end{split}                                                       \tag{R1}
\]
这里的秩按两边分组。第二式只用振幅秩一次，不先平方。第一式的系数一
可由均匀对角表和只保留其中 \(r\) 个对角元取到。

**第一式。** 在 \(q(\cdot,y)\) 的列空间取 \(L^1\) 单位基及范数一的对偶基，
可通过最大化基行列式得到。\(H=\sum_j|\phi_j|\) 的积分至多 \(r\)。
写 \(D(y)=\int|q(x,y)|dP_X\)，则 \(|q|\le H D\)。
记 \(a_y=\min(1,\int {\bf1}_E H\,dP_X)\)，\(\epsilon_y=\int |p-q|dP_X\)。
当 \(D\le1\) 时 \(\int_E p\,dP_X\le a_y+\epsilon_y\)。
当 \(D>1\) 时，亏损的正部积分至多
\((\epsilon_y+1-D)/2\)，且 \(D-1\le\epsilon_y\)，故
\[
  \int_E p\,dP_X\le D a_y+(\epsilon_y+1-D)/2\le a_y+\epsilon_y .
\]
按 \(y\) 积分，\(\int a_y\,dP_Y\le r d_E\)。

**第二式。** 把 \(\sqrt p\) 在每个 \((x,y)\) 上沿 \(W\) 的单位辅助方向提升为
\(T\)，在零处补任意固定单位向量。令 \(\Pi\) 投到 \(W\) 的左支撑，
正交基为 \(u_i(x,\alpha)\)，\(H(x)=\sum_i\|u_i(x,\cdot)\|^2\)。
对几乎每个 \(y\)，\(T\) 的整列平方范数为一，故 \(\Pi T\) 的整列平方范数至多一。
点态 Cauchy 给 \(\|(\Pi T)(x,y)\|_{\rm aux}^2\le H(x)\)。
因而 \(\|{\bf1}_E\Pi T\|_2\le\sqrt{r d_E}\)，再加
\(\|(I-\Pi)T\|_2\le\|T-W\|_2\) 即证。选出的方向允许依赖两栏，
只用于证明，没有把这种选择作为局部生成器。

进一步，若使用左总支撑秩 \(r\) 的近似并实际知道 \(H\)，可以直接以
\(\int H(x)P_Y(E_x)dP_X(x)\) 代替 \(r d_E\)。这样的代价允许保留
某些高信息位置被试张量自动避开的事实。

## 2　从信息尾到同源非负混合

给 \(0<4b\le R\)，令
\[
 \rho(x)=U_R(x,x),\quad g=\sqrt\rho,\quad
 P_b(x,y)=U_b(x,y)U_{R-b}(x,y),\qquad
 D_b=\log\frac{P_b}{\rho\otimes\rho}.
\]
这里 \(P_b\) 表示对原底测度的密度。令
\(B=U_b\,{\bf1}\{U_b\le e^\tau g\otimes g\}\)，\(\tau\ge0\)，
\(\omega=P_b(B\ne U_b)\)。直接对原律积分，
\[
 \omega\le P_b(D_b>\tau/2)+e^{-\tau/2},\qquad
 \operatorname{Tr} B^2=\|B\|_{\rm HS}^2\le e^\tau.                 \tag{R2}
\]
前式将 \(U_b/(g\otimes g)>e^\tau\) 且 \(D_b\le\tau/2\)
的质量以 \(e^{-\tau/2}\langle g,U_b g\rangle\) 控制。
后式只替掉一个 \(B\)。\(B\) 对称，但不要求其正定或与转移对易。

**反向命题。** 存在至多 \(r\) 项的同分布乘积非负混合
\(Q_r=\sum_{i=1}^r w_i f_i\otimes f_i\)，\(f_i\) 为概率密度，\(w_i\ge0\)，
\[
        \boxed{\quad\|P_{2b}-Q_r\|_1
         \le4\omega+\frac{\exp[(1+4b/R)\tau]}{\sqrt r}.\quad}       \tag{R3}
\]
若要求权重和为一，可把右侧乘二，下一节另给天然归一版本。
这同时给出了带局部辅助指标的根秩上端。取
\(W(x,i;y,j)=\delta_{ij}\sqrt{w_i f_i(x)f_i(y)}\)，
则其两栏秩至多 \(r\)，且
\(\|\sqrt{P_{2b}}-\|W\|_{\rm aux}\|_2^2\le\|P_{2b}-Q_r\|_1\)。
没有断言逐元开根本身的普通矩阵秩至多 \(r\)。

**证明。** 在给定两端相隔 \(2b\) 的同一个圆中，两端分别向两侧各走 \(b\)，
四条臂都用同一规则截断。令
\[
  C=B^2,\qquad D=B U_{R-4b} B,\qquad Q=C\circ D ,
\]
\(\circ\) 表示核的逐点乘积。两臂相接处只付一次真实积分。
逐点 \(0\le Q\le P_{2b}\)，\(\int(P_{2b}-Q)\le4\omega\)，由并集界，
不需要把四次截断作独立事件。\(U_0\) 用恒等算子。
\(\operatorname{Tr} B^2 U_R\le1\) 由算子 \(B\) 为收缩，
而其收缩性来自 \(|Bf|\le U_b|f|\)。
对 \(v\mapsto\operatorname{Tr} B^2 U_v\) 用谱测度的对数凸性，得
\[
  \operatorname{Tr}D
   \le (\operatorname{Tr}B^2)^{4b/R}
              (\operatorname{Tr}B^2 U_R)^{1-4b/R}\le e^{4b\tau/R}.
\]
不对 \(U_{R-4b}\) 自身取热迹上端。这一步避免收取整盒高态费用。

把两条弧在中点拆开，定义
\[
  c_{uv}(x)=B(u,x)(U_{R/2-2b}B)(v,x)\ge0,\qquad
  Q(x,y)=\int c_{uv}(x)c_{uv}(y)\,du\,dv .
\]
取新底密度 \(\mu(x)\) 正比于 \(\sqrt{C(x,x)D(x,x)}\)，忽略零支撑。
对 \(l_{uv}=c_{uv}/\mu\)，
\[
 L=\int\|l_{uv}\|^2_{L^2(\mu)}\,du\,dv
    =\left(\int\sqrt{C(x,x)D(x,x)}dx\right)^2
    \le e^{(1+4b/R)\tau}.                                          \tag{R4}
\]
在 \((u,v)\) 上按 \(\|l\|^2/L\) 抽样，以 \(L\,l\otimes l/\|l\|^2\)
为单项。对 \(\mu\otimes\mu\) 的期望为 \(Q/(\mu\otimes\mu)\)，
每项 Hilbert–Schmidt 范数恰为 \(L\)。独立平均 \(r\) 项的均方误差
至多 \(L^2/r\)。在概率底上 \(L^1\) 不超过 \(L^2\)。
换回原底测度即 (R3)。若 \(L=0\)，直接取零近似。

**有理实现。** 也可取 \(\mu(x)=C(x,x)/\operatorname{Tr}C\)，
此时 \(L\le\operatorname{Tr}C\operatorname{Tr}D\)，同一 (R3) 仍成立。
在有限有理表上可确定性选取。设 \(E_i\) 是前 \(i\) 项减去
\(iQ/(\mu\otimes\mu)\) 的残差。逐项选使
\(\|E_i+S_{uv}-Q/(\mu\otimes\mu)\|^2\) 最小的原子 \(S_{uv}\)。
对可选项作上述概率平均，这个平方至多 \(\|E_i\|^2+L^2\)，
故取最小也可。平局按坐标序，重复选择可以合并权重。
[rank.py](rank.py) 用这种方法核非对易截断。

## 3　可以取真实的对径端点作字典

实际取 \(r\) 对同一 \(R\) 圆的对径端点，样本间独立，端点密度
\(\nu(u,v)=U_{R/2}(u,v)^2\)。给定这两片，定义真实一侧条件密度
\[
  h_{uv}(x)=\frac{U_b(u,x)U_{R/2-b}(x,v)}{U_{R/2}(u,v)}.
\]
这是两条半圆分别离 \(u\) 同样远的点。两次须用独立内臂。
原样取 \(\widehat P_r=r^{-1}\sum h_{uv}\otimes h_{uv}\)，每项已归一。
对任何 \(0<\delta\le1\)，
\[
 \boxed{\quad E\|\widehat P_r-P_{2b}\|_1
       \le 8\omega+2\delta+\frac{e^{(1+4b/R)\tau}}{\sqrt{r\delta}}.\quad}      \tag{R5}
\]
构造本身无须知道 \(B,\mu,\tau\)。末项的上端仍需真实信息或等价的矩输入。
这里估计的是精确条件律组成的混合，不是把每份条件律换成几个样本原子。

证明时把每个单项先换成 \(c_{uv}\otimes c_{uv}/\nu(u,v)\)，逐点只减，
平均质量损失至多 \(4\omega\)。在新底上它的 Hilbert–Schmidt
范数 \(J=\|l_{uv}\|^2/\nu(u,v)\) 均值为 \(L\)。在 \(J>L/\delta\)
处临时再删，概率至多 \(\delta\)，每个被删项的原积分至多一。
保留项的二阶矩至多 \(L^2/\delta\)。真实均值及样本各加一次删除误差，
便得 (R5)。\(L=0\) 时上端平凡。

## 4　与第 95 轮的关系

同一提取，若 \(b=C\log R+O(1)\) 且 \((D_b)_+/R^\alpha\)
沿原顺序的合格子列在概率下趋零，则可选 \(\tau\to\infty\)，
\(\tau=o(R^\alpha)\)，使 (R2) 右侧趋零。
令 \(\delta\) 缓慢趋零，选 \(r\) 使 (R5) 趋零且
\(\log r=o(R^\alpha)\)。反向由 (R1)，若同一时间的两栏有
\(L^1\) 误差趋零且 \(\log r=o(R^\alpha)\) 的有符号近似，
则同一时间的 \((D_b)_+/R^\alpha\) 在概率下趋零。
辅助根近似也一样。允许 \(\log r\le R^{\alpha+o(1)}\) 时改用任意
\(\alpha'>\alpha\) 再逼近。这是相隔至多两倍时距的两个方向。
若只在 \(2b\) 验到压缩而未在 \(b\) 验到信息尾，第 95 轮常数也须用 \(2C\)。

本篇不将粗报告当转移核。先在真正的两侧完整片上构造，再各自通过
局部随机报告，乘积混合和 \(L^1\) 误差上端保留。同一条件通道才能保留
同分布形式。反过来从粗报告重生全片必须另证。若低窗非空，
第 95 轮 (45) 和 (R1) 仍要求这些近似在相应秩以下留下固定误差。
尚无真实四维弱裸耦合族上满足前件的证书。
