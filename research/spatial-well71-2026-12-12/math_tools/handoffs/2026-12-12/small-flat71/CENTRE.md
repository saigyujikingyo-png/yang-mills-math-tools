# 真转移的中心角色分裂

令 \(\mathcal Z=Z(G)^3\)，以 \(z\in\mathcal Z\) 乘三条中心缝定义 \(z\cdot X\)。此作用与顶点规变可交换，并保持 [原一步 (1002)](TRANSFER.md) 的两个算子。以 \({\cal U}_z f(X)=f(z^{-1}\cdot X)\) 表示其酉作用。对每个角色 \(\chi\) 令 \(\lambda_\chi\) 表物理 \(T_\beta\) 在 \({\cal U}_z f=\chi(z)f\) 子空间上的最大谱值。平凡角色包含整个真首态。

**固定三个空间周期时**，对全部非平凡角色同时有
\[
      \boxed{\qquad
      e^{-C_L\sqrt\beta}\le1-\lambda_\chi/\lambda_0
                          \le e^{-c_L\sqrt\beta}.\qquad}             \tag{1042}
\]
下端适用于任意非首特征值，包括没有非平凡中心的群。上端用到 \(\mathcal Z\ne1\)。证明给出一个增长版本。取 \(L=\max L_i,\ V=\prod L_i\)，若 \(\beta\ge C L^{12}\)，则
\[
 \begin{split}
  1-\lambda_\chi/\lambda_0
       &\le C\exp[-c\sqrt\beta/(L^{3/2}\sqrt V)]\qquad(\chi\ne1),\\
   1-\lambda/\lambda_0
       &\ge \exp[-C V(\sqrt\beta+L^8\beta^{1/3})]\qquad(\lambda\ne\lambda_0).
 \end{split}                                                       \tag{1043}
\]
特别 \(L\le\beta^{1/100}\) 时第二行右端可改为 \(\exp[-C V\sqrt\beta]\)。这些比较只给指数的阶，未计算作用量常数、前因子或每个中心井内部的激发隙。

## 1　由真首态切出各角色

取 \(0<d_0<1/4\) 小于不同中心元素最小弦距的四分之一，\(\Omega_z=\{d_z(X)<d_0\}\)，记 \(Q=\bigcup_z\Omega_z\)。由 [ROOTS (1019)](ROOTS.md)，这些开集不交且按 \(\mathcal Z\) 的正则作用互换。它们全为规范不变集。由 [GAP (1035)](GAP.md) 和 [AGMON (1037)](AGMON.md) 对真首态 \(\psi\) 有
\[
       \|(1-1_Q)\psi\|_2
                 \le C\exp[-c\sqrt\beta/(L^{3/2}\sqrt V)].
\]
这里 \(E\) 可取充分大的固定数，\(\beta\ge C L^{12}\) 的常数使 \(z_*<d_0/2\)。若 \(X\in\Omega_z,Y\in\Omega_{z'}\) 且 \(z\ne z'\)，则
\((\sum_e|X_e-Y_e|^2)^{1/2}\ge c/L\)
由中心距离分离及 Lipschitz 界得到。于是
\[
       \|1_{\Omega_z}B_\beta1_{\Omega_{z'}}\|
                 \le e^{C V-c\beta/L^2}\|B_{\beta/2}\|
                 \le \lambda_0 e^{-c'\beta/L^2}.
\]
第一步比较两份逐点正核及其电归一，第二步只需 \(\lambda_0\ge e^{-C V}\)。取
\(f_\chi=\sum_{z\in\mathcal Z}\overline{\chi(z)}1_{\Omega_z}\psi\)，
它满足物理投影 \(P f_\chi=f_\chi\)，角色为 \(\chi\)，范数与 \(1_Q\psi\) 相同。它与 \(1_Q\psi\) 的 Rayleigh 分子只差这些非同井交叉项。由 \(\|B_\beta\|=\lambda_0\) 及上式，Rayleigh 商给 (1043) 第一行。特别各角色的正首值确实存在。这里没有假定不同井的支架转移独立。

## 2　连接两个井的真实多步下端

对任意中心三元组，所有相应平坦轨道之间可由逐边速度有共同上端的**平坦路径**连接。先将顶点规变沿最短测地线同时复原，之后逐轴改变缝的三个常值群元。每次只改变一个，另外两个均为中心，故整条路径的每张面仍为单位元。最后到达给定另一轨道上的规点。群连通、直径有限，所需分段数固定。此处改变的是实际群连接，允许中间点在中心井外。该构造没有要求全部平坦三元组能相连。

记 \(r=\beta^{-1/3}\)，固定充分大的 \(M\)，取
\[
         \mathcal G=\{D(X)\le M L^4r\},\qquad n=\lceil\sqrt\beta\rceil .
\]
增大 (1043) 中的常数保证 \(M L^4r<1\)。对任意 \(X,Y\in\mathcal G\)，各取 (1019) 的一个最近代表，在两份代表之间用上述平坦路径。于 \(n\) 等分的中间 \(n-1\) 站，各边积分限到半径 \(c/\sqrt\beta\) 的测地球。每个中间表的 \(S\le C V/\beta\)，相邻两中间表的 \(E\le C V/\beta\)。真实首尾两步允许逐边多出 \(C M L^4 r\) 的距离，两端 \(S\) 和多出的 \(E\) 均至多 \(C_M V L^8 r^2\)。每个中间标量群球有 Haar 体积至少 \(c_G\beta^{-d/2}\)，由 (1006) 电归一每根每步至少 \(c'_G\beta^{d/2}\)。故
\[
        B_\beta^n(X,Y)\ge
                    \exp[-C_M V(\sqrt\beta+L^8\beta^{1/3})]
                          \qquad(X,Y\in\mathcal G).                 \tag{1044}
\]
这用未投影的正核逐步积分。对高低谱的比较只在其真实规不变本征函数上使用同一个核。

## 3　由真空变换得到下端

由 (1035)，若 \(\lambda\le \lambda_{\rm osc}(1-E L^3r)\) 且 \(E\) 取充分大的固定常数，则 \(1-\lambda/\lambda_0\ge c L^3 r\)，足够强。否则取与 \(\psi\) 正交的归一特征函数 \(f\)，在未投影 \(B_\beta\) 上满足同一特征方程。用 (1032) 对 \(\psi,f\) 各自得到
\(\int D_1 |f|^2,\int D_1\psi^2\le C(1+E)L^4r\)。
先选 \(M\) 使两者在 \(\mathcal G\) 外的质量均至多 \(1/8\)。又由首态方程和 (1006)，
\[
         \|\psi\|_\infty\le \lambda_0^{-1} z_\beta^{-3V}
                                            \le e^{C V\log(2\beta)}.
\]
于是 (1044) 的右端可在增大常数后乘 \(\lambda_0^n\psi(X)\psi(Y)\)。因为 \(\psi\) 严格正，令 \(u=f/\psi\)。有精确恒等式
\[
  1-(\lambda/\lambda_0)^n=
       \frac1{2\lambda_0^n}\iint
        \psi(X)B_\beta^n(X,Y)\psi(Y)|u(X)-u(Y)|^2\,dX\,dY .
                                                                    \tag{1045}
\]
在 \(\mathcal G\times\mathcal G\) 上使用刚得的下端，剩余积分及二分之一恰为
\[
 \left(\int_{\mathcal G}\psi^2\right)\left(\int_{\mathcal G}|f|^2\right)
                    -\left|\int_{\mathcal G}\psi f\right|^2
                         \ge (7/8)^2-(1/8)^2 ,
\]
其中交叉项用全空间正交及补集 Cauchy。由 \(1-x^n\le n(1-x)\) 消去步数，其代价并入指数常数，即得 (1043) 第二行，对固定空间得到 (1042)。

由于非平凡中心角色的测试函数是对全部缝位置同时变化的全局读数，(1042) 既不提供局域中性算子的慢谱下端，也不判断固定物理体积极限的真空简并。这里的 \(L\) 按格步计，证明中的增长条件与固定物理长度的细化次序不同。
