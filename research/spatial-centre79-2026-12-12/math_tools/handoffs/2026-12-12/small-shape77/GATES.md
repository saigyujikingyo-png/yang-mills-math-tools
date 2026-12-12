# 从真实端点到轴桥所用的共动小球

本轮 \(h=\beta^{-1/2},\ L=\max_i L_i=h^{-o(1)},\ V=\prod_i L_i\)，空间周期均至少 4，含任意固定周期。写 \(D=3V\dim G,\ \kappa=h^{2/3}V^{-1/3}\)。沿用 [第 76 轮 RELATIVE](../small-shape76/RELATIVE.md) 的固定紧连通简单李代数、忠实酉表示及 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 的电归一 \(B_h,\Pi,\psi,\Lambda,\lambda_0\)。特别包括 \(SU(2)\) 基本度量、\(C_{\rm Ad}=8,\ |a_{-I}|=\pi\)。\(h^{\alpha-o(1)}\) 作为上端时表示对每个 \(\epsilon>0\) 可由 \(C_\epsilon h^{\alpha-\epsilon}\) 控制，常数不随待积分的点改变。

## 1　逐端点结论

取 [CAPS (1243)](../small-shape76/CAPS.md) 的同一真实集合
\[
 \mathcal G_\eta=
    \{X:d_\eta(X)\le C_0 L^4 h^{2/3},\
                       S_{\rm mag}(X)\le C_1 V h^2\}.
                                                                    \tag{1274}
\]
对任意指定轴 \(i\)、\(z\in Z(G)\) 及最短 \(a_z\)，取
\(\Gamma(s)\) 在轴向所有边为 \(\exp(s a_z/L_i)\)，其他为单位。置 \(\xi\) 在中心缝上只沿 \(i\) 乘 \(z\)。允许 \(\Gamma\) 整条再乘任意中心缝 \(\eta\)。固定
\[
       \frac49<\rho\le\frac12,\qquad
       0\le s_*\le h^{\rho-o(1)},\qquad
       N=\lceil h^{-1+\rho/2}\rceil,\quad m=2N+2 .
\]
定义端点 \(Y_-(w)=\eta\Gamma(s_*)\exp(hw)\)，
\(Y_+(w)=\eta\Gamma(1-s_*)\exp(hw)\)。
对任意 \(0\le\sigma<1/6,\ |w|\le h^{-\sigma-o(1)}\)，均有物理外端、原表内端的逐点下端
\[
 \boxed{\begin{split}
  (\Pi B_h^m)(X,Y_-(w))
      &\ge \lambda_0^m\psi(X)\exp[-\varepsilon_h/h],
                           &&X\in\mathcal G_\eta,\\
  (B_h^m\Pi)(Y_+(w),X)
      &\ge \lambda_0^m\psi(X)\exp[-\varepsilon_h/h],
                           &&X\in\mathcal G_{\xi\eta},\\
 \varepsilon_h
      &\le h^{3\rho/2-o(1)}+h^{1-2\sigma-o(1)}
                       =o(h^{2/3}) .
 \end{split}}                                                       \tag{1275}
\]
两行的 \(\lambda_0^m\) 都可改为 \(\Lambda^m\)。两端可用不同 \(s_*\)。若内桥以 \(dw\) 为参考测度，乘上内端的一个 Haar 半密度后仍满足相同结论。特别在 \(\rho=9/20,\ |w|\le1\)，误差为 \(h^{27/40-o(1)}\)，优于 \(h^{2/3}\) 一个固定幂 \(h^{1/120}\) 乘次幂损失。\(s_*=0\) 也允许。

真实质量由 [COUNT (1246)](../small-shape76/COUNT.md) 保证。无需另证在尺度 \(h\) 的整表小球内已有真空质量。

## 2　先用规变分出常值成分

先剥掉 \(\eta\)，把初端井还原为单位井。对末端 \(\eta\Gamma(1-s_*)\)，先剥掉 \(\eta\)，再以固定顶点规变
\(g_x=\exp(x_i a_z/L_i)\) 把 \(\Gamma(1)\) 变为中心缝 \(U^\xi\)。同一规变把 \(\Gamma(1-s_*)\) 变为 \(U^\xi\Gamma(-s_*)\)，因为同一一参子群的各因子对易。剥去 \(U^\xi\) 后规变也只逐边正交搬运 \(w\)。两端的真实磁价、Haar、\(\psi\) 和外部集合相应保持，故只证初端且允许 \(s_*\) 变号。

给 \(X\in\mathcal G_1\)，在其规轨道上以乘积测地距离取到单位表最近的代表 \(\exp y\)。由 \(d_1\) 的定义和紧群上弦长、测地距可比，
\[
        \|y\|\le C\sqrt V L^4h^{2/3}=h^{2/3-o(1)} .
\]
这里 \(d_1\) 表单位井距离，下文用 \(d_{\rm curl}\) 表线性格旋度。沿每个顶点规变求第一变分，得 \(d_{\rm grad}^* y=0\)。这是精确恒等式，因为边上平方测地距离的一半在两端的平凡化微分都以小对数 \(y_e\) 表示，\(\operatorname{Ad}_{\exp y_e} y_e=y_e\)。

令 \(\widehat q\) 为按方向取普通平均后的常值边表。磁弦的一次近似给
\(\|d_{\rm curl}y\|\le C\sqrt{S_{\rm mag}}+C\|y\|^2\)，由局部四边乘积 Taylor 及有限交叠。非零普通 Fourier 模在横向的旋度奇异值至少 \(c/L\)，故
\[
   \boxed{\qquad
      \|\widehat q\|\le h^{2/3-o(1)},\qquad
      \|y-\widehat q\|\le C L
          (\sqrt{S_{\rm mag}}+\|y\|^2)\le h^{1-o(1)} .
   \qquad}                                                         \tag{1276}
\]
这一步避免在单步电差中直接支付常值规模 \(h^{2/3}\) 的平方。

在 \(\Pi\) 的外端规变积分内，只留上述最优规变的各站点半径 \(h\) 球。其质量至少 \(e^{-C V|\log h|}\)，每条边的额外误差至多 \(C h\)，磁价不变。因此外端只用一真步即可进入 \(\exp(\widehat q)\exp(hv)\) 的单位球 \(|v|\le1\)，电磁负对数至多 \(h^{-o(1)}\)。这里 \(\exp(\widehat q)\) 未必平坦，但它的磁弦表范数为 \(O(\|\widehat q\|^2)\)，已比 \(h\) 小。对给定外端点只需这样的一份积分下端，不要求最优规变依赖外点光滑。

## 3　两段路径

令 \(\widehat c\) 仅在方向 \(i\) 取常值 \(s_*a_z/L_i\)，所以 \(\|\widehat c\|\le h^{\rho-o(1)}\)。以
\[
 p_j=\begin{cases}
     (1-j/N)\widehat q,&0\le j\le N,\\
     ((j-N)/N)\widehat c,&N\le j\le2N
 \end{cases}
 ,\qquad U_j=\exp p_j,\qquad
 v_j=h^{-1}\log(U_j^{-1}U_{j+1})
\]
为确定底表。两段在单位表相接，避免将非对易的 \(\widehat q\) 和轴背景同时打开。段内逐边均在同一一参子群中。若 \(F(X)\) 表全部 \(P_f(X)-I\) 的实矩阵弦向量，则
\[
 \max_j\|p_j\|\le h^{\rho-o(1)},\qquad
 \max_j\|v_j\|\le h^{\rho/2-o(1)},\qquad
 \max_j\|F(U_j)/h\|\le h^{1/3-o(1)} .
                                                                    \tag{1277}
\]
最后一项在第二段恒为零，在第一段用常边磁旋度的一次项消失。两段内的 \(2N\) 步见 [FIXED](FIXED.md)。

与内桥接头时，从 \(U_{2N}\exp(hv)\) 的 \(|v|\le1\) 再走一真步至 \(U_{2N}\exp(hw)\)。其电磁负对数至多 \(h^{-2\sigma-o(1)}\)。因为 \(U_{2N}\) 平坦，磁弦至多是两端扰动的常倍。单边归一在此步只提高下端。乘 \(h\) 后这正是 (1275) 的第二个误差项。
