# 把边表比较还原到原 Wilson 律

仍取 [MARGINAL](MARGINAL.md) 的四条偶周期、固定形状范围及 \(m\asymp\sqrt\beta\)。本页用 [ANALYTIC (17)](../spatial-third69/ANALYTIC.md) 对原配分的常数项和 [INTEGRAL (9)](../spatial-low70/INTEGRAL.md) 的真实图内积分。由此只需计算一个单射像的质量，不把条件高模律当成未经换元的原场。以下 \(d=\dim G,\ z=\dim\mathfrak z,\ n=d-z,\ \mathfrak s=[\mathfrak g,\mathfrak g]\)，\(Z_c=Z(G)\)。

## 1　明确的 Gaussian 比较律

令 \(\nu=N/m^4,\ Q_0(X)=\sum_{i<j}|[X_i,X_j]|^2\)。固定 \(a_*>0\) 充分小，允许依赖 \(A\)。独立取

* 全部中心 \(a=(a_i)\in Z_c^4\) 的概率 Haar，包含所有连通分支，
* \(X\in\mathfrak s^4\) 在 \(\max_i|X_i|<a_*\) 上以 \(e^{-\beta\nu Q_0(X)/2}dX\) 归一的分布 \(\pi_m\)，置 \(b_i=X_i/m\)，
* 固定根 \(o\) 的 \(h_o=I\)，其余顶点 \(h\) 取独立概率 Haar，
* 零均值横向实空间 \(E\) 上的标准 Gaussian \(\xi\)。

在无扭转的 \(E\) 上取原作用的 \(R_b=\iota_E D_b^{-1/2}\)。中心缝的伴随作用为恒等。按
\[
      U_i(t)=h_t^{-1}
       \exp((\tau R_b\xi)_{t,i})\,e^{b_i}\,
                        a_i^{\mathbf1_{t_i=l_i-1}} h_{t+\hat i}
                                                                  \tag{P17}
\]
生成参照律 \(\mathbb G_m\)。在中心参数为零维时取对应的计数 Haar 或单点测度。比较律保留群指数、中心和常值背景及其影响下的真实二阶精度。

以 \(\mathbb P_m\) 表原 Wilson 概率。对任意确定边集 \(\mathcal I_m\)，有
\[
 \boxed{\quad
     |\mathcal I_m|=o(\beta)\quad\Longrightarrow\quad
     d_{\rm TV}\big((\mathbb P_m)_{\mathcal I_m},
                               (\mathbb G_m)_{\mathcal I_m}\big)\to0 .
 \quad}                                                            \tag{P18}
\]
反向若 \(c_{\mathfrak g}>0\)，[PROBE (P7)、(P16)](PROBE.md) 对 \(\mathbb P_m,\mathbb G_m\) 成立。特别 \(\Theta(\beta)\) 根边的一些确定集合已经能区分两律，\(k/\beta\to\infty,\ k=o(N)\) 的多块检验有全变差趋一。该断言针对所列 Gaussian 比较律，未宣称每个相同大小的集合均可区分。

## 2　单射像的相对质量

将 (P17) 中的 \(\xi\) 换为真实的合并条件输入 \(\zeta\sim\lambda_m(b)\)，使用 [MARGINAL §1](MARGINAL.md) 的定义及真实常值末列。称得到的概率为 \(\mathbb P_m^\circ\)。我们证明
\[
                        d_{\rm TV}(\mathbb P_m,\mathbb P_m^\circ)
                                                  \longrightarrow0. \tag{P19}
\]
这里只需对原测度的一份子测度作比较。所选 \(a_*\) 令 \(l_i|b_i|\) 在 [UNIQUE §3](../bulk-ten70/UNIQUE.md) 与 [ASPECT (A2)–(A4)](../spatial-pressure68/ASPECT.md) 的角半径内。对 \(|x|\le m^{11/20}\)、\(\|\tau R_b\eta'\|_8\le M\tau N^{1/8}\)，低频满足 \(m\|\tau R_b x\|_\infty\le C_B\tau |x|\to0\)。[FP](../pressure-ghost70/FP.md) 与 [UNIQUE](../bulk-ten70/UNIQUE.md) 给真实完整 Jacobian 和全中心单射。可再限制
\[
                     \mathcal K_m=\{\beta\nu Q_0(X)\le\log(2m)\}.
\]
在这里 \(m^2 f_b\to0\)，满足图内积分的背景条件。若只在此集合定义 \(\lambda_m(b)\)，其余 \(b\) 的 \(\mathbb P_m^\circ\) 条件律可任取，例如直接用 (P17)。

由 [CONSTANT (C2)](../pressure-ghost68/CONSTANT.md)，
\[
     I_m=\int_{\max|X_i|<a_*} e^{-\beta\nu Q_0(X)/2}dX
       =(1+o(1))(\beta\nu)^{-n}(\log\beta)^{u_{\mathfrak g}}
                                              C_{\mathfrak s}.
\]
这里 \(u_{\mathfrak g}\) 是 \(\mathfrak{su}(2)\) 简单理想数。在 \(\pi_m\) 下 \(X\to0\) 依概率成立，\(\beta\nu Q_0(X)\) 紧。后者也可将参数减半后用两积分之比估指数尾，故 \(\pi_m(\mathcal K_m)\to1\)。[SHAPE §2](../pressure-ghost68/SHAPE.md) 的小交换子逐边展开给
\(N f_b^2=\nu Q_0(X)(1+O(1/m))\)。

用 [CENTRE (C6)](../pressure-ghost68/CENTRE.md) 的全中心、固定根 Jacobian。该式的商列消元是逐点等式，在现用较大四次球内，换元可逆性及单射性由前述两份新估计保证。提出中心和常值因子后，真实子测度对 \(\mathbb P_m^\circ\) 的参数测度的密度只依赖 \(X\)，为
\[
 \begin{split}
   D_m(X)={}&
       \frac{j_G^{3N+1}\operatorname{vol}(Z_c)^4
              N^{-d/2+z}(\sqrt N/m)^{4n} I_m}{Z^{\rm raw}_\beta}\,
       1_{\mathcal K_m}\ e^{\beta\nu Q_0(X)/2}\,\mathscr I_m(b),\\
 \mathscr I_m(b)={}&
    \int_{\rm domain}e^{-\beta\mathscr S(e^y e^b)}
                      |\det\widetilde M_b(y)|\,dy .
 \end{split}                                                       \tag{P20}
\]
域由上面 \(x,\eta'\) 的截断给出，\(dy\) 为 \(E\) 的正交体积。\(j_G\) 为概率 Haar 对度量体积的密度。因参数化单射，\(E_{\pi_m}D_m\le1\)。

在 \(\mathcal K_m\) 上按 [INTEGRAL (9)](../spatial-low70/INTEGRAL.md)、[VACUUM §1](../spatial-low70/VACUUM.md) 对固定形状的误差核算以及 [FP (F5)](../pressure-ghost70/FP.md)，
\[
 \begin{split}
 \log\mathscr I_m(b)
   ={}&\tfrac{3dN-3d}{2}\log(2\pi/\beta)
       -\tfrac12\beta N f_b^2
       +N(\tau^2c_G^{(1)}+\tau^4c_G^{(2)})\\
     &+\log|\det M_b(0)|-\tfrac12\log\det D_b+o(1).
 \end{split}
\]
这里 \(D_b\) 是原作用 Hessian 的压缩，与密度 \(D_m(X)\) 分开。由 [DET (929)](../bulk-nine69/DET.md) 把末两个行列式换成 \(-\log\det\Delta_b\)，误差为
\(O_A(N\log(2m)(f_b/m^2+f_b^2))=o(1)\)
在 \(\mathcal K_m\) 上一致。再由 [SHAPE (C9) 的标量平移步骤](../pressure-ghost68/SHAPE.md)，
\[
     |\log\det\Delta_b-d\log\det{}'\Delta|
            \le C_A\big(|X|^2+N f_b^2\log(2m)\big)
                       =o_{\pi_m}(1).
\]
此处只取该步骤，实际 Hessian 已先用了 (929)。不可退回旧的 \(N f_b/m\) 误差。

按 [ANALYTIC (17)](../spatial-third69/ANALYTIC.md) 及 [标量周期乘积](../pressure-ghost68/VACUUM.md)，原配分为
\[
 \begin{split}
 \log Z^{\rm raw}_\beta={}&
    N\big(3\log j_G+\tfrac{3d}{2}\log(2\pi/\beta)
                   +\tau^2c_G^{(1)}+\tau^4 c_G^{(2)}\big)
          -d\log\det{}'\Delta+\tfrac d2\log N\\
    &+(d/2+z)\log\beta+u_{\mathfrak g}\log\log\beta
      +\log\big(j_G\operatorname{vol}(Z_c)^4(2\pi)^{-3d/2}
                                     C_{\mathfrak s}\big)+o(1).
 \end{split}
\]
代回 (P20)，\(N^{-d/2+z}(\sqrt N/m)^{4n}\nu^{-n}=N^{d/2}\)，且 \(3d/2-n=d/2+z\)。故 \(D_m(X)\to1\) 在 \(\pi_m\) 概率下成立。由 \(E D_m\le1\)，
\[
             E|D_m-1|\le2 E(1-D_m)_+\longrightarrow0 .
\]
这也说明原概率在该单射像之外为 \(o(1)\)，推出 (P19)。此论证不用假定每个非中心图都与中心图不交。

## 3　边读数与真实局部下端

给定 \(a,b,h\)，(P17) 只对所选边的至多 \((\dim G)|\mathcal I_m|\) 个实线性变量作共同可测变换。由 [MARGINAL (P4)](MARGINAL.md) 可比较 \(\mathbb P_m^\circ\) 与 \(\mathbb G_m\) 的条件边缘，误差在 \(\mathcal K_m\) 上一致。混合并用 (P19) 即得 (P18)。同理 [PROBE](PROBE.md) 的统计量单独是规范不变量，支架避开缝。两条件极限不依赖中心和背景，故 (P7) 和 (P16) 可以先混合再按 (P19) 退回原律。只在有界事件或有界连续测试上作这一转移，未由 \(o(1)\) 的漏失率断言任意增长矩收敛。
