# 最短中心直路的常边曲率

取紧连通矩阵群 \(G\)，李代数 \(\mathfrak g\) 简单非阿贝尔，度量由固定忠实酉表示的归一实迹给出。取三个空间周期 \(4\le L_i\le L=\max_i L_i=h^{-o(1)}\)，\(V=\prod_i L_i,\ h=\beta^{-1/2},\ \kappa=(h^2/V)^{1/3}\)。原核 \(B_h\) 及振子首值 \(\Lambda=e^{-F_0}\) 按 [第 71 轮 (1002)–(1003)](../small-flat71/TRANSFER.md)。沿用 [QUARTIC](QUARTIC.md) 的 \(O_*\) 并写 \(A\lesssim B\) 表示 \(A\le P(L,1+|\log h|) B\)，多项式可逐处改变。所有边、面表都用全表二范数。群与表示固定。

## 1　全程静止的半单子空间

选 \(1\ne z\in Z(G)\) 及一条最短对数 \(a,\ e^a=z\)。第 \(i\) 向每条边置 \(\exp(sa/L_i)\)，其余边为单位，记此表为 \(\Gamma(s),\ 0\le s\le1\)。令
\[
 \mathfrak h=\ker\operatorname{ad}a,\qquad
 \mathfrak k=[\mathfrak h,\mathfrak h],\qquad
 m=3\dim\mathfrak k,\qquad
 J:\mathfrak k^3\to \mathfrak g^{3V},\quad
               (Jw)_l(v)=w_l/\sqrt V .                               \tag{G1}
\]
这是固定的等距嵌入。紧李代数的 \(\mathfrak h\) 是其中心与半单理想 \(\mathfrak k\) 的正交和。度量始终限制自 \(\mathfrak g\)，包括赋予 \(\mathfrak k\) 的度量。

按 [AXIS (1)–(6)](../spatial-flux76/AXIS.md) 与 [第 76 轮 (C2)](../small-bridge76/CENTRE.md)，\(\operatorname{ad}a\) 的本征值只取 \(0,\pm 2\pi\mathrm i\)。这也可直接由中心性与最短性得到。实根值除以 \(2\pi\) 为整数。若某根取值至少二个周期，减一次 \(2\pi\) 倍对应余根会给更短的同端对数。记非零本征值总重数为 \(q_z\)，则
\[
 \begin{split}
 W(s)&=\operatorname{Tr}\omega(\Delta_{\Gamma(s)})-F_0
                 =q_z\Phi_i(2\pi s),\qquad \ell=\sqrt V |a|/L_i,\\
 dt&=\ell\,ds/\sqrt{2W(s)},\qquad
 S_i(z)=\ell\int_0^1\sqrt{2W(s)}\,ds,\qquad
 T_i(z)=\ell\int_0^1\frac{ds}{\sqrt{2W(s)}} .
 \end{split}                                                         \tag{G2}
\]
这里 \(q_z=C_{\rm ad}|a|^2/(4\pi^2)>0\)，\(\omega(v)=2\operatorname{arsinh}(\sqrt v/2)\)，
\(\Delta_{\Gamma}\) 为伴随协变格 Laplace 算子。由 (3) 的横动量零项，\(W(s)\ge c\,d(s)/L_i\)，其中 \(d(s)=\min(s,1-s)\)。其 Lipschitz 常数至多空间多项式，可直接逐动量用 \(|1-e^{\mathrm it}|\) 分量的二范数和 \(\operatorname{arsinh}\) 的 Lipschitz 性。还由 (3) 得 \(W\) 随 \(\sin^2(\pi s)\) 单调。因此 [PIN (P2)–(P3)](../small-bridge77/PIN.md) 原样适用，包括整段两端的停驻和任意子段。记采样点为 \(\Gamma_j=\Gamma(s_j)\)，首尾 \(j=0,n\)。

置 \(\mathcal F_s(y)=(P_p(e^y\Gamma(s))-I)_p\)，其中 \(P_p\) 为真实有向面群积。取
\[
 C_s=D\mathcal F_s(0),\qquad H_s=D^2\mathcal F_s(0),\qquad
                        \Pi_s=\operatorname{proj}_{\ker C_s}.
\]
选全程实正交标架 \((O_s,J)\)，其中 \(O_s\) 的列张成 \((\operatorname{im}J)^\perp\)，满足
\[
 C_s J=0,\qquad O_s^*C_s^* C_s O_s=\operatorname{diag}(\mu_b(s)),
 \qquad \|\partial_s O_s\|\lesssim 1,\qquad
        \tfrac12\sum_b\omega(\mu_b(s))=F_0+W(s).                      \tag{G3}
\]
证明。实化前，格动量 \(p\) 与颜色 \(2\pi\mathrm i\sigma\) 的三分量块上，
\(k_l=1-\exp(\mathrm i(p_l+2\pi \sigma s\,1_{l=i}/L_i))\)，
\(C_s\) 的块为 \(x\mapsto(k_j x_l-k_l x_j)_{l<j}\)，故平方为 \(|k|^2I-kk^*\)。颜色 \(\sigma=0\) 的块全程固定，常模选 \(\mathfrak k\) 和其在 \(\mathfrak h\) 中的正交补。其余各色照 [PIN (P4)–(P5)](../small-bridge77/PIN.md) 输运纵横标架。非零横动量使 \(|k|\ge c/L\)，无横动量用固定空间坐标轴，即使到端点也不换标架。重根先选固定的颜色基，共轭块成对实化即可。每个 \(\mu_b\) 只需固定个数的单调段。\(0<s<1\) 时正奇异值均至少为 \(c\,d(s)/L\)，两端则为零或至少 \(c/L\)。每块的两个横向频率和 [平坦恒等式 (1017)](../small-flat71/SPECTRAL.md) 给出末式。

## 2　保留常边交换子

对 \(w\in\mathfrak k^3\) 定义常值面表
\[
       K(w)_{lj}(v)=[w_l,w_j]/V,\qquad l<j .
\]
对任意边表 \(x\) 与 \(0<s<1\)，有
\[
 \boxed{\quad
 K(J^*x)\perp\operatorname{ran} C_s,\qquad
    \tfrac12 H_s[\Pi_s x,\Pi_s x]-K(J^*x)
                       \in\operatorname{ran} C_s .
 \quad}                                                            \tag{G4}
\]
第一式因为这是 \(\sigma=0,p=0\) 的面表，而该块的一阶旋度为零。为看第二式，(G3) 的 Fourier 块给出
\[
      \Pi_s x=A_s v+b,\qquad
      (A_s v)_l(y)=v(y)-\operatorname{Ad}\Gamma_l(s)v(y+e_l),
      \qquad b_l\in\mathfrak h \text{ 为常边}.
\]
确实在 \(k\ne0\) 块上纵线就是规变像。内点只有 \(\sigma=0,p=0\) 的块满足 \(k=0\)。故 \(b_l\) 的半单正交分量恰为 \((J^*x)_l/\sqrt V\)。

先取常边 \(\exp(t b_l)\Gamma_l(s)\)，再用顶点规变 \(\exp(t v(y))\) 作用，沿此真实曲线在 \(\Gamma(s)\) 左图中的坐标为 \(t\Pi_s x+t^2 q+O(t^3)\)。由于各 \(b_l\) 与所有 \(\Gamma_j(s)\) 对易，规变前的面为
\(\exp(t b_l)\exp(t b_j)\exp(-t b_l)\exp(-t b_j)\)。
规变仅作共轭，故两次取到的二阶面系数同为 \([b_l,b_j]=K(J^*x)_{lj}\)。对左图做 Taylor 展开得到
\[
               C_s q+\tfrac12 H_s[\Pi_s x,\Pi_s x]=K(J^*x).
\]
这里只使用曲线证明值域恒等式，构造核时无需估计所选 \(v\) 或 \(q\) 的范数。

## 3　剪切与标度

取 \(b_0=1/5,\ \nu=7/10\)。当 \(d(s)\ge h^{b_0}\) 令
\[
 D_s(x,x')=-\tfrac12 C_s^\dagger H_s[\Pi_s x,\Pi_s x'],
\]
其余处定义 \(D_s=0\)。在开启区由 (G4) 得
\[
 \begin{split}
 C_sD_s(x,x)&=K(J^*x)-\tfrac12 H_s[\Pi_s x,\Pi_s x],\\
 \|D_s\|&\lesssim h^{-b_0},\qquad
                \|\partial_s D_s\|\lesssim h^{-4b_0}.
 \end{split}                                                         \tag{G5}
\]
依旧用 (G3) 的正频率逆平方表示 \(C_s^\dagger\)，同 [KERNEL (K3)](../small-bridge77/KERNEL.md)。\(D_s\) 只读核向，值在核向正交补中，故 \(x\mapsto x+hD_s(x,x)\) 是绝对 Jacobian 一的全局双射，且 \(J^*D_s=0\)。

特别地令 \(u=\sqrt\kappa\,w\)，对 [QUARTIC (Q1)](QUARTIC.md) 的 \(Q\) 有
\[
         \frac{h^2}2|K(w)|^2
                =\frac{h^2}V Q(w)=\kappa Q(u).                       \tag{G6}
\]
这里 \(V\) 张同向面各给 \(1/V^2\) 倍的交换子平方。同一 \(V\) 还出现在 \(J\) 的电等距归一中。中心化子的阿贝尔部分没有四次势，仍须保留其完整电积分。

