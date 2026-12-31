# 普通首热权的单对报告

令 \(K=Z_s\) 为真空首根归一的普通全迹。目标是上控 \(K\)。不需要先走四次纯度。只用 [BRIDGE](BRIDGE.md) 的**前向**费用，且不把带内的配对当成原片的局部独立通道。下面是另一把有界读数，可与该页的四报告试验取优。代码 [overlap.py](overlap.py)。

## 1. 先按报告收费

沿用真实联合 \(H=P_{XC,YD}\)。记
\[
 P=P_{CD},\quad R=R_C R_D,\quad
 d(c,d)=D_{\rm KL}(P_{XY|cd}\Vert P_{X|c}P_{Y|d}),\quad
 \delta=\int P\,d .
\]
\(R_C,R_D\) 是任意两个概率律，默认分别取报告的单侧边缘。各式用共同支配测度。对 \(\lambda>0\) 有
\[
 \boxed{\ K^{-1/2}\ \ge\
       \int \frac{2\lambda P R}{R+\lambda^2 P}
                         -\frac{\lambda}{2}\delta .\ }            \tag{A1}
\]
取正部再平方给首热概率下端。该式在有限格无须热谱的可数化猜想。\(K^{-1/2}\) 是 \(\sqrt{P_{XY}}\) 的最大奇异值，即所有两侧乘积概率律与 \(P_{XY}\) 的最大亲和度，因根核非负。把两侧试律取成 \(R_C P_{X|C}\) 与 \(R_D P_{Y|D}\)，忘掉报告后仍为乘积律。忘掉报告只增亲和度。给报告后用 Jensen 得
\[
 K^{-1/2}\ge \int\sqrt{P R}\,e^{-d(c,d)/2}.                    \tag{A2}
\]
这里 \(P_{X|C},P_{Y|D}\) 都来自真实边缘。不能在 \(C,D\) 给定后未经比较就声称两侧独立。

写 \(w=\sqrt{R/P}\)，在 \(P\) 正集逐点对 \(z\ge0\) 求最小值，
\[
 \phi_\lambda(w)=\inf_z \{w e^{-z/2}+\lambda z/2\}
 =\begin{cases}w,&w\le\lambda,\\
       \lambda(1+\log(w/\lambda)),&w>\lambda .
   \end{cases}
\]
因此可用更强的 \(\int P\phi_\lambda(w)-\lambda\delta/2\)。如果只知道 \(E_P d\le\delta\)，则对数式对这种标量放宽已经最优。正 \(\delta\) 和 \(P(w>0)>0\) 时令 \(2E_P\log_+(w/\lambda)=\delta\)，有解，代 \(z=2\log_+(w/\lambda)\) 取等。零费用用极限。未要求此极端分配来自真实 Wilson 条件核。

对 \(v=w/\lambda\le1\) 用 \(v\ge2v^2/(1+v^2)\)。对 \(v\ge1\) 有
\[
 \frac{d}{dv}(1+\log v-2v^2/(1+v^2))
      =\frac{(v^2-1)^2}{v(1+v^2)^2}.
\]
故全域 \(\phi_\lambda(w)\ge2\lambda w^2/(\lambda^2+w^2)\)，得到 (A1)。\(\lambda=1\) 时首项恰为 \(1-\tfrac12\int(P-R)^2/(P+R)\)。相比先把 KL 开根作为绝对谱误差，(A1) 扣 **\(\lambda\delta/2\)**。

一条独立但常较粗的界是 \(\log K\le I(X:Y)\le I(C:D)+\delta\)。第一步用原片边缘乘积作试律，第二步用 (R1) 和数据处理。

## 2. 不展开联合表，不除以全场似然

设最后的两侧噪声有共同参考密度。给定一份原根数据 \(i\) 后，报告的密度为 \(g_i(c)h_i(d)\)。这些核各自归一，原根须按同一真实律独立取 \(n\ge2\) 份。设
\[
 P_n=\frac1n\sum_i g_i h_i,\qquad
 R_n=\frac1{n(n-1)}\sum_{i\ne j}g_i h_j .
\]
\(E P_n=P,\ E R_n=P_C P_D\)。给这批根后以一半概率同根、一半概率不同根，均匀选相应有序指标，生成**一次**报告对 \(c,d\)。在同一点读取
\[
 W_\lambda=\frac{4\lambda P_n R_n}
    {(P_n+R_n)(R_n+\lambda^2P_n)}\in[0,1].                       \tag{A3}
\]
零分母取零。因 \(2\lambda P_nR_n/(R_n+\lambda^2P_n)\le\sqrt{P_nR_n}\)，上界成立。条件期望为 (A1) 的首项泛函作用在经验表上。加权调和平均联合凹，故
\[
       K^{-1/2}\ \ge E W_\lambda-\lambda\delta/2.               \tag{A4}
\]
\(P_n,R_n\) 共用根且高度相关，**不**需要把两者的估计误差当作独立。对 \(n+1\) 批内指标删一根再平均，可同时还原两张表，故该期望非减。只要给定报告点的归一核可算，两个有序前缀和使计算时间线性于根数。对每个输出侧可消掉对所有根相同的常数。若用训练出的固定乘积试律，先冻结它，再用独立批次把 \(R_n\) 换为该试律。

这一侧的对数版也可直接读 \(2P_n\phi_\lambda(\sqrt{R_n/P_n})/(P_n+R_n)\)，仍在 \([0,1]\)。联合凹性来自 \(\phi\) 对平方根的单调凹复合及透视。完全有理实现只需 (A3)。

若有 \(B\) 个独立批次并预先固定 \(d_0\) 个尺度，逐尺度样本均值扣
\(\sqrt{\log(d_0/\alpha)/(2B)}\)
同时作下端，失败概率至多 \(\alpha\)。这个事件不含 \(\delta\) 的上端、原根平衡和实际密度求值误差。仅一条未证混合的链不享有此结论。每批只给一个有界随机数，即使内部用尽所有不同根的配对也不能按二次数量当独立批次。

## 3. 随长宽比选择尺度

若每张相容物理表上 \(m=T/s\)，取 \(\lambda=\ell/\sqrt m\)，并能在原提取次序证明
\[
         \sqrt m\, E W_{\ell/\sqrt m}-\ell\delta/2\ \ge c>0,    \tag{A5}
\]
则 \(K\le m/c^2\)，可接[第 89 轮 (62)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b28a1ef956a6e784145f0cd4689b4fbb8700b548/research/physical-elimination89-2026-12-13/math_tools/handoffs/2026-12-13/physical-seed89/UNBOUNDED.md)。在已有的一列 \(m\to\infty\) 上只需找到该定理要求的一个大而有限的表。这里允许 \(\delta\) 为小常数。真实 \(\delta\)、粗带的 \(W\) 下端和相匹配仍需独立证明。

尺度有必要。\(k\) 个等权完全复制标签，\(P(i,j)=\mathbf1_{i=j}/k\)，\(R=1/k^2\)，\(\delta=0\)。取 \(\lambda=k^{-1/2}\)，(A1) 取等。若只取 1 会给 \(4/(k+1)^2\) 而真实首权为 \(1/k\)。这只是极限正半定矩阵，可用严格正定的对角阵加小的全一矩阵逼近。错误地让同一个根冒充独立边缘，\(k=4\) 一根时会得到首权 1，真值 1/4。

[overlap.py](overlap.py) 逐项验证 1,215 个含噪报告和尺度组合。用 \(\chi^2\) 作条件 KL 上端，首根用整系数二次式核对。另枚举全部小批次，有理检查不同指标、单调性和错误重复。未从这些有限例得到原 Wilson 的 (A5)。
