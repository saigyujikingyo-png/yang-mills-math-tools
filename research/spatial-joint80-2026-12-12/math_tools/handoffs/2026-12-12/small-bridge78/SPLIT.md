# 真实物理中心分裂的直路下端

取 [CENTRALIZER](CENTRALIZER.md) 的紧连通简单李代数矩阵群及任意非平凡中心元 \(z\)，在第 \(i\) 轴作用中心缝记为 \(\xi_i(z)\in Z(G)^3\)。取到 \(z\) 的最短对数 \(a\)，令 \(\mathfrak k_a=[\ker\operatorname{ad}a,\ker\operatorname{ad}a]\)。记 \(h=\beta^{-1/2}\to0,\ L=\max_i L_i=h^{-o(1)},\ L_i\ge4,\ V=\prod_i L_i,\ \kappa=(h^2/V)^{1/3}\)，\(O_*\) 允许 \(L,1+|\log h|\) 的固定多项式。对非平凡中心特征标 \(\chi\)，令 \(\lambda_\chi\) 为原物理转移 \(T_h=P B_h P\) 在该等型空间上的首值，\(\lambda_0,\psi>0\) 为真空首值和归一真空。则
\[
 \boxed{\displaystyle
 -h\log(1-\lambda_\chi/\lambda_0)
   \ \le\
 \min_{\substack{i,z,a\\\chi(\xi_i(z))\ne1}}
    \left\{S_i(z)-\kappa(E_{\mathfrak g}-E_{\mathfrak k_a})T_i(z)\right\}
      +O_*(h^{7/10}).}                                               \tag{S1}
\]
\(S_i(z),T_i(z)\) 为 (G2) 的完整定时积分。上式只对最短对数取最小，在一份极大环面中候选有限。由 [ORDER (D1)](ORDER.md)，括号内的能量差严格为正。

## 1　两端真实场

用 [第 77 轮 SPLIT §1](../small-bridge77/SPLIT.md) 同样的近井集合
\[
 \mathcal H_\eta=\{d_\eta\le M L^4 h^{2/3},\ S\le M V h^2\},
                   \qquad\eta\in Z(G)^3 .
\]
\(d_\eta\) 按 [ROOTS (1019)](../small-flat71/ROOTS.md) 定义，\(M\) 是固定充分大的数。设 \(\xi=\xi_i(z)\)，两端取在 \(\mathcal H_\eta\times\mathcal H_{\xi\eta}\)。同时移走中心缝 \(\eta\) 后，先将两端各规变到对应缝附近，再把第二端的缝摊成 \(i\) 方向的常边。得到 \(X'=\exp(p)\Gamma(0),\ Y'=\exp(p')\Gamma(1)\)。各自满足
\[
 |p|\lesssim h^{2/3},\qquad |C_s p|\lesssim\sqrt S+|p|^2\lesssim h ,
\]
其中第二式在右端对 \(p'\) 使用。由两端最小正奇异值 \(\ge c/L\)，这正给出 [KERNEL (B1)](KERNEL.md) 的 \(c+v\) 分解。每端各顶点半径 \(h\) 的规变扰动只使对数再变 \(O(h\sqrt V)\)，可放入 \(v\)。两端取此规变邻域的总负对数乘 \(h\) 为 \(O_*(h)\)，用 \(P B_h^nP=T_h^n\) 独立平均即可。

记 \(n=2\lceil h^{-1/2}\rceil+\lceil T_i(z)/h\rceil\)。由 (B1) 在上述集合上
\[
 T_h^n(X,Y)\ge
     \Lambda^n\exp[-(S_i(z)+\kappa E_{\mathfrak k_a}T_i(z)
                         +C_*h^{7/10})/h] .                           \tag{S2}
\]
这里及下式 \(C_*\) 为可变的正多项式费用。注意 (S2) 中的 \(E_{\mathfrak k_a}\) 增加穿越费用。

## 2　真空回收

由 [REDUCE (12)](../spatial-shape72/REDUCE.md) 的一阶式，
\[
 -\log(\lambda_0/\Lambda)=\kappa E_{\mathfrak g}+O_*(\kappa^2),\qquad
 h\log(\Lambda^n/\lambda_0^n)
       =\kappa E_{\mathfrak g}T_i(z)+O_*(h^{7/6}).
\]
对各角色的首值也有同一一阶式。取对应归一首态 \(f\)。由 [GAP (1032)](../small-flat71/GAP.md) 和磁端半权，
\[
 \int \min(1,\min_\eta d_\eta)|g|^2\,dX\le C L^4 h^{2/3},\qquad
 \|1_{\{S>MVh^2\}} g\|_2\le e^{CV-MV/2},\qquad g=f,\psi .
\]
因此可固定 \(M\) 使两波在全部近井的并中各有至少 \(7/8\) 的平方质量。近井两两不交且质量等分。正本征式给 \(\log\|\psi\|_\infty\le CV(1+|\log h|)\)。于是 (S2) 的右端可改为
\[
  \lambda_0^n\psi(X)\psi(Y)
  \exp\!\left[-\frac{S_i(z)-\kappa(E_{\mathfrak g}-E_{\mathfrak k_a})T_i(z)
                         +C_*h^{7/10}}{h}\right].
\]
按 [第 76 轮 CENTRE §3](../small-bridge76/CENTRE.md)，在 \(T_h^n\) 的真空 Dirichlet 型中只取 \(\mathcal H_1\times\mathcal H_\xi\)。把第二个变量平移回 \(\mathcal H_1\)，令 \(u=f/\psi,\ d\mu=\psi^2 dX\)，则 \(n(1-\lambda_\chi/\lambda_0)\) 至少为上式指数因子乘
\[
 \tfrac12\iint_{\mathcal H_1^2}
       |u(X)-\overline{\chi(\xi)}u(Y)|^2\,d\mu(X)d\mu(Y)
 \ge (1-\max(0,\operatorname{Re}\chi(\xi)))\,
                 \mu(\mathcal H_1)\int_{\mathcal H_1}|f|^2\,dX .
\]
对 \(\chi(\xi)\ne1\) 这是固定正下界。\(h\log n=O_*(h)\)，故可逐候选取最小，得到 (S1)。

## 3　\(SU(N)\) 的直接读法

令 \(N\ge2\) 固定，度量为 \(\alpha\) 倍的基本表示归一实迹，\(\alpha>0\)。以 \(E_r^{\rm fund}\) 表示 \(SU(r)\) 用自己的基本表示归一实迹所得的慢基态能量，\(E_1^{\rm fund}=0\)。对 \(z=e^{2\pi\mathrm i k/N}I,\ 1\le k<N\)，最短对数的两个实角为 \(2\pi k/N,\ 2\pi(k/N-1)\)，重数分别是 \(N-k,k\)。因此
\[
 \begin{split}
 \mathfrak k_a&=\mathfrak{su}(N-k)\oplus\mathfrak{su}(k),\quad
 q_z=2k(N-k),\quad C_{\rm ad}=2N^2/\alpha,\\
 E_{\mathfrak g}&=\alpha^{-1/3}E_N^{\rm fund},\\
 E_{\mathfrak k_a}&=
      \left(\frac{N}{\alpha(N-k)}\right)^{1/3} E_{N-k}^{\rm fund}
      +\left(\frac{N}{\alpha k}\right)^{1/3} E_k^{\rm fund}.
 \end{split}                                                       \tag{S3}
\]
确实每个 \(r\) 维块的内积因子为 \(\alpha r/N\)。度量增为 \(c\) 倍后，正交坐标中的括号系数缩为 \(c^{-1/2}\)，四次振子的能量因子为 \(c^{-1/3}\)。\(C_{\rm ad}\) 也可在对角元上用 \(\sum_{j,l}(\theta_j-\theta_l)^2=2N\sum_j\theta_j^2\) 验证。

在每个检测到的轴上，基本中心生成元及其逆必被检测到。由 (G2) 换角到 \(t=2\pi s\)，令 \(c_i=\sqrt V/(L_i\sqrt{C_{\rm ad}})\)，得
\[
  S_i(z)=q_z c_i\int_0^{2\pi}\sqrt{2\Phi_i(t)}\,dt,\qquad
  T_i(z)=T_i^*=c_i\int_0^{2\pi}\frac{dt}{\sqrt{2\Phi_i(t)}} .
\]
\(k=1,N-1\) 同时最小化 \(q_z\)，且对同轴其他更大的 \(q_z\) 主作用至少差 \(1/P(L)\)，由 \(\Phi_i(t)\ge c\,\operatorname{dist}(t,2\pi\mathbb Z)/L_i\) 即得。各 \(T_i^*\) 至多多项式。故对小 \(h\) 可只取 \(k=1\)，写 \(S_i=S_i(e^{2\pi\mathrm i/N}I)\)。由 (S1)
\[
 \boxed{\displaystyle
 -h\log(1-\lambda_\chi/\lambda_0)
 \le \min_{i:\chi_i\ne1}
      \left[
        S_i-\kappa\alpha^{-1/3}
          \left(E_N^{\rm fund}-
               \left(\frac{N}{N-1}\right)^{1/3}E_{N-1}^{\rm fund}\right)
                    T_i^*\right]
                    +O_*(h^{7/10}).}                                \tag{S4}
\]
由 [ORDER (D1)](ORDER.md)，带 \(\alpha^{-1/3}\) 的整个能量差至少为 \(e_D(4N^2(N-1)/\alpha)^{1/3}\)。\(N=2\) 时没有半单常边贡献，与 [第 77 轮 (S1)](../small-bridge77/SPLIT.md) 完全一致。这里只给真实分裂量的下界。慢桥积分的双边式 (Q2) 不能代替对完整原核的另一方向证明。


## 4　原卷积和适用域复核

以 \(d=\dim G,\ D=3Vd\) 计。原磁作用为 \(S=\sum_p|I-P_p|^2/2\)，逐边电因子为 \(z_\beta^{-1}\exp[-|X_e-Y_e|^2/(2h^2)]\)。由 [TRANSFER (1006)](../small-flat71/TRANSFER.md)，单群概率 Haar 在原点的坐标密度为 \(j_G\)，
\(z_\beta=j_G(2\pi h^2)^{d/2}(1+O_G(h^2))\)。故 \(n\) 份电核及 \(n-1\) 份内部体积的常数恰给
\[
 z_\beta^{-3Vn}(j_G h^d)^{3V(n-1)}
   =(j_G h^d)^{-3V}(2\pi)^{-nD/2}\exp[O_G(nVh^2)] .
\]
余下的逐点 Haar 变动在 [KERNEL §2](KERNEL.md) 已付。\(K(w)\) 的磁价用完整的内部 \(S/h^2\)，只有最外两点为半价。每一实边变量的 \((2\pi)^{-1/2}\) 在每个时间步出现一次，(Q4) 中额外的 \(\kappa^{m/2}\) 来自固定两个钉点。\(P B_h^n P\) 的中间投影已由对易和幂等性合并，端点两份规球费用与 \(n\) 无关。

这里固定群、表示及 \(M\)，再取 \(h\) 足够小。\(L=h^{-o(1)}\) 保证 (1032) 需要的 \(\beta\ge C L^9\)、图的单射半径、近井分离以及 \(nh=O_*(1)\) 同时成立。没有对秩随 \(h\) 增长、固定幂律体积增长或任意规下的未投影端点宣称 (S2)。同一计算在基本 \(SU(2)\) 上有 \(q_z=2,\ C_{\rm ad}=8\)，故 \(2\pi\sqrt{q_z/C_{\rm ad}}=\pi\)，(G2) 的速度正好回到 [第 77 轮 (P1)](../small-bridge77/PIN.md)。

