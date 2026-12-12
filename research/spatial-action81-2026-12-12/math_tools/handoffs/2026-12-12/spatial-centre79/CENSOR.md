# 扩井后的真实谱配对

本页先在固定**单连通**紧简单群 \(\widetilde G\) 上工作。全部式子在 \(4\le L_i\le L=h^{-o(1)}\) 下同时成立。\(\kappa=(h^2/V)^{1/3},\ V=\prod L_i,\ \beta=h^{-2}\)。\(O_*\) 允许乘 \(L,1+|\log h|\) 的固定多项式，\(P(L)\) 仅含尺寸，逐次可增大。站点 Gauss 投影和中心扇区均保留。

## 1　单核输入

取一份基准 Wilson 价，固定忠实酉表示可乘正常数。令 \(B\) 为全表一步，\(\lambda_0\) 为真空首值。把 [ROOTS (1019)](../small-flat71/ROOTS.md) 中的距离记为
\[
 d(X)=D_1(X)=\min(1,\min_\epsilon d_\epsilon(X)),\qquad
     \epsilon\in Z(\widetilde G)^3.
\]
设 \(a_0=h^{7/15}\)。每个非平凡中心步 \(z\) 及轴 \(i\) 都有一份规范不变的实权 \(\phi\)。记
\[
 A_i(z)=S_i(z)-\kappa(E_{\mathfrak g}-E_{\mathfrak k_z})T_i(z),
 \qquad A_\chi=\min_{i,z:\chi_i(z)\ne1} A_i(z).
\]
取最短中心对数，\(\mathfrak k_z\) 为中心化子导出代数。以下使用外域与内域证明的三个性质。

* \(\phi\) 全局 \(P(L)\)-Lipschitz。对每一中心平坦表 \(U^\epsilon\)，记 \(u_\epsilon=\phi(U^\epsilon)\)，则
\[
       |\phi(X)-u_\epsilon|
          \le P(L)d_\epsilon(X)^{3/2},
\quad u_{\xi_i(z)\epsilon'}-u_1=A_i(z)+O_*(h^{7/10})
\]
其中 \(\epsilon'_i=1\)。中心值及每口井附近无对数因子的第一式见 [RETURN (A29)](../small-coulomb79/RETURN.md)，第二式另用 [SLOPES (A9)](../small-coulomb79/SLOPES.md)。端点整体平移用平移后的同一权。
* 在 \(d\ge a_0\)（也可把 \(a_0\) 乘一份固定空间多项式）压缩后，令
\(B^\phi(X,Y)=e^{(\phi(X)-\phi(Y))/h}B(X,Y)\)。有
\[
 \operatorname{Re}\langle v,B^\phi v\rangle
       \le\lambda_0(1-c h^{7/10})\|v\|^2 .                          \tag{P1}
\]
这是 [OUTER (A16)–(A17)](../small-coulomb79/OUTER.md) 在单连通群上的推论。井半径可先取 \(a_0/2\) 避开开闭端，\(\log(\lambda_0/\Lambda)=-\kappa E_{\mathfrak g}+O_*(\kappa^2)\)，而 \(\kappa^2=o(h^{7/10})\)。这里只须对 Gauss 空间的支撑函数成立。
* 原核的同方向**无权**估计对所有 \(v\) 成立。由 [GAP (1032)](../small-flat71/GAP.md)，
\[
 \lambda_0^{-1}\langle v,Bv\rangle
        \le (1+P(L)h^{2/3})\|v\|^2-\frac{c}{L}\int d\,|v|^2.        \tag{P2}
\]
不把此式的 \(h^{2/3}\) 误差直接加在 (P1) 上。

给本页一个可换的核 \(\mathcal B\)。允许原价或任何同 Hessian 的价格。价格可在一个固定小球外停用，所谓停用是把遇到该面或电步分量的核设为零。也允许在覆盖上用下层拉回的价，逐面停在单位的局部提升支内。并可另乘 [TWIST (14)](../spatial-clock77/TWIST.md) 的大步标记，阈值可取 \(P(L)(1+|\log h|)\)。各变化保持全表核的对称、逐点非负及两个群作用。

用未标记的对应价格在保留域积分定义单边归一 \(z\)。设 \(\ell_0\) 为 \(\mathcal B\) 首值。上述 (P1)–(P2) 中可直接以 \((\mathcal B,\ell_0)\) 代入，常数略变。确实真磁总弦、近步测地距均小于 \(\delta=h^{99/100}\) 时，两份未标记核逐点对数差至多 \(O_*(h^{49/25})\)。真面价格单位处匹配到三阶，分母比每边 \(1+O(h^2)\)。其余步的对称倾斜行和在除首值后为 \(O(\exp[-c h^{-1/50}])\)，由电高斯吸收距离线性项及 \(\lambda_0\ge e^{-CV}\)。大步标记的数值域差另由 [TWIST (15)](../spatial-clock77/TWIST.md) 压至 \(O(h^{10})\)，在后文更小的斜率上同样成立。比较 (P1) 时先对测试取绝对值，在保留域整体用相对点态界。无权范数之差至多 \(O_*(h^{49/25})\lambda_0\)，故 \(\ell_0/\lambda_0=1+O_*(h^{49/25})\)，负谱归一后也不超过 \(O_*(h^{49/25})\) 的绝对值。首值由平凡扇区取到。其余每个扇区内第二条及以下正值均不超过 \(\ell_0(1-c'\kappa)\)，用 [SPECTRUM (19)](../spatial-well71/SPECTRUM.md) 及极小极大。

## 2　能量变化只花线性作用

令 \(w\ge0\)，要在真空下方的 \(t=e^{-w}\) 处压缩。另记
\[
   \mathcal U=\{u_\epsilon:\epsilon\in Z(\widetilde G)^3\},\quad
   \mu=C_1 L w,\qquad b=\max(a_0,4\mu),\qquad
   \mathcal O=\{d>b\}.
\]
\(C_1\) 是充分大的群常数。先限 \(w\le c_1/L\)，使各井 \(\mathcal A_\epsilon=\{d_\epsilon\le b\}\) 不相交且 \(b<1/4\)。\(a_0\) 可以按 (P1) 放大。\(w=0\) 时下述映射直接用恒等。否则定义单调的 1-Lipschitz 函数
\[
  G(s)=\int_0^s
   \left(1-\frac{\mu P_1(L)}
        {\operatorname{dist}(x,\mathcal U)^{2/3}}\right)_+\,dx,
              \qquad \varphi=G(\phi).                               \tag{P3}
\]
因为 \(\mathcal U\) 有固定有限个元素，且 \(\phi\) 值域长至多 \(P(L)\)，在值域的任意子区间上 \(G\) 损失的长度至多 \(P(L)\mu\)。这里用的是可积幂 \(2/3<1\)。在 \(\mathcal O\) 的每张表上令 \(\theta(X)=\mu/d(X)\in[0,1/4]\)。

现在 \(X,Y\in\mathcal O,\ \operatorname{dist}(X,Y)\le\delta\)。\(d\) 的 Lipschitz 常数至多 \(P(L)\)，所以 \(d(X),d(Y)\) 相差至多两倍。若 \(d(X)<1/2\)，对应最近中心给
\[
 \max\{|\phi(X)-u_\epsilon|,\ |\phi(Y)-u_\epsilon|\}
        \le P(L)d(X)^{3/2}.
\]
若 \(d(X)\ge1/2\) 用总振幅即可。沿两值连线选择固定充分大的 \(P_1(L)\)，得
\[
 \left|\varphi(X)-\varphi(Y)\right|
 \le (1-\bar\theta)\left|\phi(X)-\phi(Y)\right|,\qquad
               \bar\theta=\tfrac12(\theta(X)+\theta(Y)).
\]
于是对称倾斜中 \(\cosh\) 因子可按凸性压到
\((1-\bar\theta)\cosh((\phi(X)-\phi(Y))/h)+\bar\theta\)。
将这两个算术均值分别换成对应几何均值，单项误差至多
\[
    C P(L)\delta^2/b^2=O_*(h^{157/150}).
\]
这是两份平方根差的半平方。对 \(\sqrt\theta\) 可用
\(|\sqrt{\mu/d(X)}-\sqrt{\mu/d(Y)}|\le C |d(X)-d(Y)|/b\)。
于是对绝对值测试 \(v\) 整体用 (P1)，误差不付行和的指数常数。远步按第 1 节。分别以 \(\sqrt{1-\theta}\,v\) 与 \(\sqrt\theta\,v\) 应用 (P1)、(P2) 得
\[
 \begin{split}
   \ell_0^{-1}\operatorname{Re}\langle v,\mathcal B^\varphi v\rangle
  &\le \int\!\left(1-(1-\theta)c h^{7/10}
         +\theta\{P(L)h^{2/3}-c d/L\}\right)|v|^2
                       +O_*(h^{157/150})\|v\|^2\\
  &\le(e^{-w}-c' h^{7/10})\|v\|^2,\qquad
                                  \operatorname{supp}v\subset\mathcal O .
 \end{split}                                                       \tag{P4}
\]
最后一步用 \(d\ge a_0\gg L P(L)h^{2/3}\) 及 \(\theta d/L=C_1w\)。两测试权均为规范不变量。本法允许 \(G\) 局部只有 Lipschitz 正则性，并未在有重根的值点二次求导。

## 3　用阈值处的首返保持谱计数

记 \(T=\mathcal B/\ell_0,\ \mathcal A=\bigcup\mathcal A_\epsilon\)。由 (P4)，在物理空间上
\[
      \|T_{\mathcal O\mathcal O}\|\le t-c'h^{7/10},\qquad
      \left\|e^{\varphi/h}(t-T_{\mathcal O\mathcal O})^{-1}
                               e^{-\varphi/h}\right\|\le C h^{-7/10}.
\]
首式由核非负，对绝对值的二次型有 \(\cosh\ge1\)，次式由实部下端。对
\[
  \mathcal R(t)=T_{\mathcal A\mathcal A}
     +T_{\mathcal A\mathcal O}(t-T_{\mathcal O\mathcal O})^{-1}
                       T_{\mathcal O\mathcal A}
\]
在两个不同井之间取 \(\epsilon^{-1}\epsilon'=\xi\)，任选 \(\xi_i\ne1\)。对 \(i,\xi_i\) 的权用中心平移使两井成为上述起点和目标点。每个端井到相应权值的差不超过
\(P(L)b^{3/2}\le P(L)(h^{7/10}+w)\)。(P3) 再花 \(P(L)w\)。由原电半价，\(\|T^\varphi\|\le\exp(O_*(1))\)。从首返核两端撤权，得
\[
   \|1_{\mathcal A_{\epsilon'}}\mathcal R(t)1_{\mathcal A_\epsilon}\|
    \le \exp\!\left\{[-A_i(\xi_i)+P(L)w+O_*(h^{7/10})]/h\right\}.  \tag{P5}
\]
这在每个轴各自成立。没有把多轴的 \(A_i\) 相加。

对两中心特征 \(\chi_0,\chi_1\) 置 \(\chi=\chi_1/\chi_0\ne1\)。在两个物理扇区中将 \(T\) 的正值按非增顺序写成 \(p_j,q_j,\ j\ge0\)。有限尾补零。取 \(w_j=-\log\max(p_j,q_j)\)，全零项略去。则
\[
 \boxed{
 |p_j-q_j|\le
     \exp\!\left\{[-A_\chi+P(L)w_j+O_*(h^{7/10})]/h\right\}.}       \tag{P6}
\]
证明。\(w_j>c_1/L\) 时增大多项式，使上端不小于一。否则取 \(t=e^{-w_j}\)，从较大者扇区取前 \(j+1\) 个向量。该空间上 \(T-t\) 非负，其限制到 \(\mathcal A\) 单射，否则有向量只在 \(\mathcal O\) 上。对固定 \(x\) 为 \(\mathcal A\) 的分量，在 \(\mathcal O\) 变动剩余分量，\(T-t\) 二次型的最大值是 \(\langle x,(\mathcal R(t)-t)x\rangle\)，在
\(y=(t-T_{\mathcal O\mathcal O})^{-1}T_{\mathcal O\mathcal A}x\)
取得。这一步是块配方，保留重数和等号。

在各井按相应相对特征乘模一相位将这个 \(x\) 空间送入另一扇区。相位只有在 \(\chi(\xi)\ne1\) 的井对上改变二次型，此时至少一轴满足 \(\chi_i(\xi_i)\ne1\)。用该轴的 (P5)，所得负误差至多 (P6) 右端乘 \(\|x\|^2\)，固定井数常量已吸收。再以最大值的 \(y\) 延拓，因 \(\|(x,y)\|\ge\|x\|\)，Rayleigh 商至少为 \(t\) 减相同误差。若仍为正，由极小极大得另一扇区的第 \(j\) 值下端，否则 (P6) 自动成立。

## 4　多长的正扭转积分足够

令 \(\chi_0=1,\chi_1=\chi\ne1\)。在两个扇区有 \(w_0=0,\ w_j\ge c\kappa\ (j\ge1)\)。由 (P6)，存在 \(P_2(L)\) 使 \(n\ge P_2(L)/h\) 时
\[
 \sum_{j\ge1}|p_j^n-q_j^n|
       \le n\exp[(-A_\chi-c\kappa nh+O_*(h^{7/10}))/h].             \tag{P7}
\]
事实上令 \(n-3-P(L)/h\ge n/2\)，对各项先留 \(\exp(-2w_j)\) 由二步迹总计 \(e^{O_*(1)}\)，再用 \(w_j\ge c\kappa\)。负谱用两步迹与 \(O_*(h^{49/25})^{n-2}\) 一同控制，增大 \(P_2\) 使 \(P_2\ge1+\max_{i,z}|A_i(z)|\)。于是 (P7) 的误差也足以吸收全部负谱。

特别对原核及所有比较核均有
\[
     0\le \frac{Z_\chi(\mathcal B)}{\ell_0^n}
          \le n\exp[(-A_\chi+O_*(h^{7/10}))/h].                    \tag{P8}
\]
零阶用 (P6)，非负用路径表示。只要该核另有
\[
             1-q_0\ge\exp[(-A_\chi-O_*(h^{7/10}))/h]              \tag{P9}
\]
且 \(n\) 上限为任一固定逆幂，就有
\[
      \frac{Z_\chi(\mathcal B)}{Z_0(\mathcal B)}
             =n(-\log q_0)(1+O_M(h^M))                            \tag{P10}
\]
对所有固定 \(M\) 成立。因为 \(\kappa\gg P(L)(1+|\log h|)^C h^{7/10}\)。未标记的真实上层核由 [中心直路](../small-bridge78/SPLIT.md) 及 [ORBITS (R3)](../small-bridge79/ORBITS.md) 给 (P9)。大步标记只需要 (P8)，下层拉回价的截断核另由 [SHORT](SHORT.md) 处理。这里给出时间的多项式上端。对 \(SU(2)\) 更精确的门槛仍见 [ROUND](../spatial-block78/ROUND.md)。
