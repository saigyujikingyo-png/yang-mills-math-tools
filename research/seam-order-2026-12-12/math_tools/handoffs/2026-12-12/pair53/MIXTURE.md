# 保留精确跨缝电核后，逐边一次也可能汇集很弱的共同信号

这是辅助模型的反例，**没有改动原四维 Wilson 定理的范围**。它检验从低占盒结论扩大到高阶测试时，仅靠电核、规范、单块好性与对称性还差什么。它保留两缝的精确电因子、SU(2) 顶点规范对称和每相内的真基本面磁权。在联合先验中引入了全局二元变量，且未保留其余空间面和真实时间弧。不能由此判断原 Wilson 轨迹的正负。

## 1　分布

取偶 \(L\)，两缝各自在每张空间 \(12\) 平面选黑白棋盘中的黑格，得 \(n=L^3/2\) 个互不共边的基本方环。其余边保留。设 \(\sigma=\pm1\) 等概率，\(\delta=e^{-\beta}\)，两缝编号 \(v=\pm1\)。给定 \(\sigma\)，每缝的 \(X\) 按
\[
    \prod_{i=1}^n\frac{\exp[(\beta+v\sigma\delta)P_i(X)]}
                                {\Phi(\beta+v\sigma\delta)}
                     \prod_e dx_e
\]
取值，其中 \(P_i\) 是方环半迹，\(\Phi(s)=\int_{S^3}e^{sx_0}dx\)。然后 \(Y_e\) 给定 \(X\) 独立按
\(e^{\beta X_e\cdot Y_e}dy_e/\Phi(\beta)\) 抽取。边缘律严格属于
\(\alpha(dX)\zeta(dY)e^{\beta X\cdot Y}\) 形式（差一个归一常数），\(\zeta\) 是积 Haar。两缝各有独立的顶点规范对称。交换两缝同时翻转 \(\sigma\) 保持联合律。取 \(U=1_{\{\sigma=1\}}\)，交换记 \(\tau\)，则 \(V=U-\tau U=\sigma\)。这是交换奇的模拟源，**不是**在完整 Wilson 时间圆作物理平移的源。

每相内对所有 \(C^1\) 的 \(p(w)\) 有 \(\operatorname{Var}_\sigma p\le C D_\sigma(p)\)，与 \(\beta,L\) 无关。每个方环按绕行方向同时调整 \(X,Y\)，用三个自由 Haar 边、方环乘积 \(u\) 和四个 \(g_e=X_e^{-1}Y_e\) 作坐标。最后一条 \(X\) 由前三条和 \(u\) 唯一确定。新坐标独立，\(u,g_e\) 皆是倾斜三球，按[单球隙](PAIR.md)和张量化即可。每个新坐标对至多四个和向量起作用，速度放大各至多 2，故平方费用是绝对常数。未选边的处理相同。

每个独立环块在两相的总变差质量差至多 \(e^{4\delta}-1\)。对[主定理](FULL.md)的占盒 \(d\) 函数，每项至多依赖 \(k=C d(h+1)^3\) 个环块或未选边。两相产品概率用共同参数 \(t\) 逐块作线性插值，测试期望是次数至多 \(k\) 的多项式。更明确地，以一相为基准，另一相每块的差可写为 \(O(\delta)\) 乘某两个概率之差。对所有块同时用同一缩放系数，按主稿第 3 节的二元概率插值，得到
\[
                   |E_+p-E_-p|\le e^{Ck}\delta M(p).
\]
这里 \(h=\lfloor\beta^{1/512}\rfloor\)，\(d=O(\log\beta)\) 时 \(k=o(\beta)\)。所以整个混合律在这些低占盒测试上有 \(C D+e^{-\beta}M^2\) 的弱方差界，与 \(V\) 的交叉也一致趋零。

## 2　逐边仅一次的反向读数

在每条选中方环上取
\[
 q_i(w)=\frac12+\frac14\operatorname{Re}
               \prod_{e\text{ 绕行 }i}(w_e/2)\ \in[1/4,3/4],
\]
反向边按四元数共轭。写 \(d(t)=\Phi'(t)/\Phi(t)\)，则该块参数 \(t=\beta\pm\delta\) 时
\[
   \mu_\pm=E q_i=\tfrac12+
           \tfrac14[(1+d(\beta))/2]^4 d(\beta\pm\delta).
\]
由 \(d'(t)=\operatorname{Var}_t(x_0)\ge c/t^2\) 得 \(\mu_+-\mu_-\ge c\delta/\beta^2\)。此下界可直接换元 \(s=t(1-x_0)\)，密度正比于
\(\sqrt{s}e^{-s}\sqrt{(1-s/(2t))_+}\)。当 \(t\ge3\) 时区间 \([1/4,1/2]\)、\([1,2]\) 的概率有共同正常数下端，故 \(s\) 的方差有共同正下端。

以 \(H(b)=1_{\{\sum b_i\ge n(\mu_++\mu_-)/2\}}\) 定义二元阈值函数。对给定 \(q\) 独立取 Bernoulli\((q_i)\) 后计算 \(H\) 的期望，所得多线性多项式记 \(F(q)\)。两缝取差
\[
                    p=F(q_1^+,\ldots,q_n^+)-F(q_1^-,\ldots,q_n^-).
\]
则 \(M(p)\le1\)，每条边次数至多 1，规范不变，交换奇。给定 \(\sigma\)，环块独立。每缝先对 \(q_i\) 积分后仍得到独立同参数 Bernoulli，参数为其均值。Hoeffding 界给出
\[
 \rho=\exp[-n(\mu_+-\mu_-)^2/2],\qquad
                   E[Vp]\ge1-2\rho,\quad
                   \operatorname{Var}p\ge(1-2\rho)^2
                    \quad(\rho\le1/2).                           \tag{1}
\]

## 3　全部混合导数的损失都小

用[原切口归一](../two-cut-gap/CUT.md)记
\[
     \mathcal D_\beta(p)=\sum_{A\ne\varnothing}\beta^{-|A|}
                               E\|\nabla_A p\|^2.
\]
每条边只出现一次。因 \(p\) 逐边仿射，允许同边重复的全多重指标版本也相同。对一条环上 \(q=q_i,\mu=E q\)，有
\[
 S=\operatorname{Var}q+\sum_{A\ne\varnothing}\beta^{-|A|}E\|\nabla_A q\|^2
       \le(1+1/\beta)^4/16\le3/16\le\mu(1-\mu)\qquad(\beta\ge4).
\]
确实方差至多 \(1/16\)，每组 \(A\) 的 \(4^{|A|}\) 个张量分量各不超过 \(2^{-|A|}/4\)。固定一缝和一相，按中心化多线性基展开
\(F(q)=\sum_{B\subset[n]} c_B\prod_{i\in B}(q_i-\mu)\)。
在 \(\|F\|^2+\mathcal D_\beta(F)\) 中不同 \(B\) 正交，因为某个只属于一边的块，要么没有被微分、均值为零，要么在另一边微分为零。逐块相乘，得到
\[
 \mathcal D_\beta(F)\le
 \sum_{B\ne\varnothing}|c_B|^2 S^{|B|}
 \le\sum_{B\ne\varnothing}|c_B|^2[\mu(1-\mu)]^{|B|}
 =\operatorname{Var}_{\mathrm{Ber}(\mu)^{\otimes n}} H\le\rho.
\]
两缝导数的非空支撑不交，所以
\[
                      \mathcal D_\beta(p)\le2\rho .                \tag{2}
\]
沿形式上相同的 \(\beta/\log(1/a)\to11/(3\pi^2),\ La=P\)，有
\(n\delta^2/\beta^4=a^{-3+22/(3\pi^2)+o(1)}\to\infty\)，故 (2) 除以 \(a\) 仍趋零，而 (1) 趋于 1。

这个反例同时保留低占盒弱方差、逐边一次、精确跨缝电核及交换奇读数。关键新增变量是混合两种磁先验的共同符号。对真 Wilson 高阶部分仍须查证真实时间弧如何限制这种汇集。[原热圆的必要占盒数](../seam-order/NECESSITY.md)提供了不同方向的检验。
