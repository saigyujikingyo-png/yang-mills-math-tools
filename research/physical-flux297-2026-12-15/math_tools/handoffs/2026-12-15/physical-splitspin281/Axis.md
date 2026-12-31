# 用共轭保留同一小角

[Shift M1–M6](Shift.md) 中改用
\[
 L_0=\lceil4\pi/r\rceil,\quad Q=[A,H],\qquad
 q_i=H^{m_i L_0}QH^{-m_i L_0}.
\]
各头端内整数 \(m_i\) 互异即可，**可以为零或负数**。所有槽 \(|1-q_i|=|1-Q|\)，全程只用两张原小面，展开成键字的长度依赖标签。M6 中 \(q_i^n=H^{m_iL_0}WH^{-m_iL_0}\)，\(W=Q^n\)，\(n=\lceil r^{-2}\rceil\)。以下只论被暴露头端的 U3 测试槽，令 \(T(a,u)=\bigotimes_i\pi_{l_i}(q_i^n)\)，\(A=\exp(ra)\)，\(H=\exp(ru)\)。

## 条件方差

写 \(u=\lambda b\)，\(|b|=1\)。在 \(b^\perp\) 取正交基 \(e_1,e_2\)，以 \(R_\theta\) 表示平面旋转，\(D_i(X)=d\pi_{l_i}^{(i)}(X)\)，\(p=rL_0\in[4\pi,4\pi+1]\)。由 M2，
\[
 D_0W|_{b^\perp}=nr(I-R_{2r\lambda})=\kappa O,\qquad
 \kappa=2nr|\sin(r\lambda)|,\quad O\in O(2).
\]
垂直输入用同一个 \(O\)。求和后变换基便得
\[
 \sum_{\alpha=1}^2\|\partial_{e_\alpha}T(0,u)v\|^2
 =\kappa^2\sum_{\alpha=1}^2
   \left\|\sum_iD_i(R_{2m_i p\lambda}e_\alpha)v\right\|^2. \tag{C1}
\]
取 \(\lambda\) 在 \([1/4,1/4+\pi/p]\subset [1/4,1/2]\) 均匀，区间长度有绝对下端，三维壳律支配固定正倍此律乘均匀方向。**先用一致下界去掉 \(\kappa^2\)**，再作均匀积分。交叉项的系数为 \(R_{2m_i p\lambda}R_{2m_j p\lambda}^t=R_{2(m_i-m_j)p\lambda}\) 的矩阵元，均值全零。故对每个固定方向 \(b\) 及单位向量 \(v\) 有
\[
 E_\lambda\sum_\alpha\|\partial_{e_\alpha}T(0,u)v\|^2
 \ge c\sum_i\sum_{\alpha=1}^2\|D_i(e_\alpha)v\|^2
 \ge4c\sum_i l_i.
\]
末式用纯虚单位四元数的 Casimir \(4l_i(l_i+1)\) 及法向平方上界 \(4l_i^2\)。这也排除了 \(m_i=-m_j\) 的疑虑。

在固定 \(a\) 球上二阶导数一致有界。因 \(Q=1+r^2C(r,a,u)\) 且 \(C\) 连同前两阶 \(a\) 导数在紧集有界，\(Q^n\) 二阶导数为 \(O(nr^2+n^2r^4)\)。外共轭不读 \(a\)，测试维数固定。令 \(a\) 均匀于半径 \(\epsilon\) 的小球，\(M(u)=E_aT(a,u)\)，则
\[
 \begin{split}
 \langle v,(I-M^*M)v\rangle
 &\ge\tfrac14 E_a\|(T(a,u)-T(-a,u))v\|^2\\
 &\ge \tfrac{\epsilon^2}{10}\sum_{\alpha=1}^2
        \|\partial_{e_\alpha}T(0,u)v\|^2-C\epsilon^4.
 \end{split}
\]
第一行是取奇部，第二行用球协方差 \(\epsilon^2I/5\)。取固定充分小的 \(\epsilon\) 得 \(E_u(I-M^*M)\succeq c'I\)。其余槽可读 \(u\)，因
\[
 E_a|I-T(a,u)\otimes G(u)|^2=|I-M(u)\otimes G(u)|^2+(I-M(u)^*M(u))\otimes I.
\]
双好点的两只私键联合密度提供所选乘积律的常数下界。按 M4 给定所有私键以外的场再逐对揭示，搬运共轭已固定，\(G\) 不读 \(a\)，异点条件独立。M5–M6 原封适用。每个低测试只用至多四个标签，若有 \(k^A\) 个可能标签则至多多付 \(k^{4A}\) 并界，盒常数可依赖 \(A\)。标签库可预定为任意大整数，限制的是供看场选择的库规模。

## 加强到每个正密度点集

这里可得 [Forest §2](Forest.md) 所需的一致小球上界，且无须对发散相位作多变量分解。

先证一个初等事实。固定 \(s,c>0\)，不同整数 \(m_i\) 及向量 \(c_i\) 满足 \(\max\|c_i\|\ge c\)，则在概率圆周上一致有
\[
 \left|\left\{\theta:\Big\|\sum_{i=1}^s c_i e^{im_i\theta}\Big\|\le\eta\right\}\right|=o_{\eta\to0}(1).
\]
对项数归纳，单项显然。若小值集 \(E\) 有测度至少 \(\delta\)，令第一项模至少 \(c\)。平移交集 \(|E\cap(E-h)|\) 对 \(h\) 的均值至少 \(\delta^2\)。坏平移 \(|e^{i(m_1-m_s)h}-1|<t\) 比例 \(O(t)\)。取 \(t\) 充分小，有好平移使交集至少 \(\delta^2/2\)。差 \(f(\theta+h)-e^{im_sh}f(\theta)\) 在交集上模至多 \(2\eta\)，只余 \(s-1\) 项，首系数模至少 \(ct\)，与归纳矛盾。

按 Forest §2 截在固定 \(|a|,|u|\le L_1\) 内，删去 \(\lambda<\delta\) 和 \(r(\lambda+\delta)>\pi\) 的薄层，余下 \(\kappa\) 有正下界。C1 中两个平面列取酉线性组合后，右侧除去 \(\kappa^2\) 为
\[
 \frac12\sum_{\pm}\left\|\sum_i e^{\mp 2i m_i p\lambda}
                D_i(e_1\pm i e_2)v\right\|^2 .
\]
按 Casimir 至少一组有一个系数模有绝对正下端。对每个固定 \(b\) 做 \(\theta=2p\lambda\) 换元，所经圆周次数有界，故 C1 左侧任意接近零的 \(\lambda\) 集测度一致趋零。这里 \(v\) 可以带其余槽重数，搬运共轭固定，\(G(u)\) 已移到等式另一侧。

在余下导数有固定正下端的参数上，\(a\mapsto (T(a,u)\otimes I)v-w\) 对任意单位 \(w\) 在固定球内有一致小球界。否则取 \(r,u,v,w\) 和各槽外共轭的收敛子列。\(r_*>0\) 时 \(n\) 可固定，\(r_*=0\) 时 \(Q^n\) 在紧集连同导数收敛至 \(\exp[a,u]\)。极限函数实解析且导数非零，零集测度为零，矛盾。取 \(w=(I\otimes G(u)^{-1})v\) 即可。用 Forest 的密度上界、固定网和可任意加强的下尾，得所有 \(|E|\ge\alpha|K|\) 的 M4。

因此各槽还可看场选固定 \(H_0\) 个候选标签再逐点任选，只须每点同头各槽互异。每个低测试按候选编号至多 \(H_0^4\) 个点集，最大者占比至少 \(H_0^{-4}\)。候选也可来自预定的多项式规模整盒整数函数库，逐点标签不必常值。若只要求每对同头槽有至少 \(\rho\) 比例的点相异，先按候选编号和同头相等关系分组，至多 \(15H_0^4\) 组。删去占比小于 \(\rho/(30H_0^4)\) 的组，保留组仍逐对分离。每组内合并同头同标签槽的自旋，在非平凡部分用点集界，再按 Forest §3 对等值类取交集与差集隔出每个测试槽。这里零标签照常参与分组，不是关闭。
