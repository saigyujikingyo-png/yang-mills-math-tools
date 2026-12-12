# 任意长宽比下的共动 Gaussian 链与多步端帽

沿用 [RELATIVE (1229)–(1238)](RELATIVE.md)。这里的 \(A_i\) 是轴作用尺度，\(R\) 是快变量的截断半径，\(\Pi\) 是全部顶点的 Gauss 正交投影。先连接中心井 \(1\) 与只沿轴 \(i\) 乘 \(z\ne1\) 的井 \(\xi\)。其他起井按中心对称性平移。所有常数可在固定有限的中心值上一致选取。

## 1　任意轴的整条链

取 [RELATIVE (1238)](RELATIVE.md) 的 \(\Gamma_j,v_j,N\)，写
\[
  D=3V\dim G,\qquad R=h^{-7/30},\qquad \delta=h^{4/15},\qquad
             X_j=\Gamma_j\exp(h w_j),\quad |w_j|\le R .
                                                                    \tag{1239}
\]
\(D\) 是全实维数，包含纵向和普通零模。令 \(C_j\) 为 \(\Gamma_j\) 处的一次面微分，\(H_j=C_j^*C_j,\ Q_j=H_j+\delta^2 I\)。有
\(\|H_j\|\le C,\ \|H_{j+1}-H_j\|\le C h\)，因为每张面长固定，交叠有界，**逐边**速度有一致上端。把概率 Haar 的尺度密度平方根分别乘在核两端，以 \(dw\) 为积分测度，记新核为 \(\widehat B_j\)。由 [BRIDGE (14)](../spatial-flux76/BRIDGE.md)，在截断内
\[
 \begin{split}
 \widehat B_j(v,w)&\ge
   \exp\left(-|v_j|^2/2-v_j\cdot(w-v)-C V h(R+1)^3\right) K_j(v,w),\\
 K_j(v,w)&=e^{-v^*Q_jv/4}(2\pi)^{-D/2}
                       e^{-|v-w|^2/2}e^{-w^*Q_jw/4}.
 \end{split}                                                       \tag{1240}
\]
确实每条电差的首项是 \(h(v_j+w-v)\) 的相应分量，磁弦在底场严格为零。弦平方除以 \(h^2\) 的总余项由逐边、逐面 \(C h(R+1)^3\) 相加得到。右端磁二次型从 \(H_{j+1}\) 换到 \(H_j\) 只加 \(O(hR^2)\)。加 \(\delta^2 I\) 只使所求下端变小。由 [TRANSFER (1006)](../small-flat71/TRANSFER.md)，每一步的电归一与 Haar 零点常数精确给标准 Gaussian，密度余项 \(O(V h^2(R+1)^2)\) 已包括。交叉项先对全部 \(w_{j+1}-w_j\) 分部求和，由速度总变差控制，整条链至多损失 \(C_\epsilon R\sqrt{\sigma}\)。

设
\[
     G_j=(Q_j+Q_j^2/4)^{1/2},\qquad
     \varphi_j(v)=e^{-v^*G_jv/2},\qquad
     \Lambda_j=e^{-\frac12\operatorname{Tr}\omega(Q_j)}.
\]
逐坐标可验 \(K_j\varphi_j=\Lambda_j\varphi_j\)，平坦时横向重数二给
\[
 \log\Lambda_j\ge\log\Lambda-{\cal D}(\Gamma_j)-C V\delta,\qquad
             \|G_{j+1}-G_j\|\le C h/\delta .
\]
前者用 \(\omega(u+\delta^2)-\omega(u)\le\delta\)。后者由
\(G_{j+1}(G_{j+1}-G_j)+(G_{j+1}-G_j)G_j=G_{j+1}^2-G_j^2\)，两侧半群积分的范数至多 \(1/(2\delta)\)。

用 \(K_j(v,w)\varphi_j(w)/(\Lambda_j\varphi_j(v))\) 作概率过渡密度。转移均值和协方差依次为 \(D_jv,D_j\)，
\(D_j=(I+Q_j/2+G_j)^{-1}\preceq(1+\delta)^{-1}I\)。
从任意 \(|w_0|\le1\) 出发，所有边缘 Gaussian 均值模至多一，协方差范数至多 \(C/\delta\)。不需要不同 \(G_j\) 对易。故联合逃出概率至多
\[
         N e^{C D-c\delta R^2}=o_\epsilon(1),
\]
因为 \(\delta R^2=h^{-1/5},\ D=o(h^{-1/5}),\ N\le C_\epsilon L/h\)。路径概率还原为核积分时，
\(\varphi_0(w_0)\ge e^{-C},\ 1/\varphi_{N-1}(w_N)\ge1\)，中间所有比值的总负对数损失不超过 \(C N h R^2/\delta\)。

由此对 \(|w_0|\le1\)，有
\[
 \int_{|w_1|,\ldots,|w_N|\le R}\prod_{j<N}\widehat B_j(w_j,w_{j+1})
                            \,dw_1\cdots dw_N
     \ \ge\
 \lambda_0^N \exp\!\left\{-\frac{S_i(z)}h
                     (1+C\sqrt\epsilon+o_\epsilon(1))\right\}.
                                                                    \tag{1241}
\]
逐项核对 (1241) 的相对误差如下。在 (1238) 的 \(C\sqrt\epsilon\) 之外，用 \(S_i(z)\asymp A_i,\ N h\le C_\epsilon T_*\) 和 (1232)，额外上端是
\[
 C_\epsilon\left\{
     \frac{h}{A_i}+\frac{hR}{\ell_*}+\frac h{T_*}
     +\frac{T_*}{A_i}\left[V h(R+1)^3+V\delta+
                       hR^2/\delta+L^3 h^{2/3}\right]\right\}.
                                                                    \tag{1242}
\]
其中 \(hR/\ell_*\le C h^{23/30}\sqrt L\)，且 \(T_*/A_i\le L\)。方括号乘此比后的四项依次不超过常数乘
\(L^4 h^{3/10},\,L^4h^{4/15},\,Lh^{4/15},\,L^4h^{2/3}\)，均趋于零。末项就是把 \(\Lambda^N\) 换成 \(\lambda_0^N\) 的乘法损失。没有按整表速度上端放大每一根边的 Taylor 余项。

## 2　真实质量集与端点尺度

设 \(D_1,d_\eta\) 如 [ROOTS (1019)](../small-flat71/ROOTS.md)，\(S_{\rm mag}\) 表原磁面弦平方和的一半。取固定充分大 \(C_0,C_1\)，令
\[
  r_0=C_0 L^4 h^{2/3},\qquad
  \mathcal G_\eta=\{d_\eta\le r_0,\ S_{\rm mag}\le C_1 V h^2\}.
                                                                    \tag{1243}
\]
\(r_0=o(1)\)，各集合互不相交。真空及所需的高谱向量在这组集合的并上有统一正质量，证明在 [COUNT §1](COUNT.md)。这里必须另限真实磁作用，不能只用逐边距平坦很小。

对 \(X\in\mathcal G_1\) 和 \(Y\in\mathcal G_\xi\)，可各取一组顶点变换使每条边分别到 \(\Gamma_0,\Gamma_N\) 的普通群距离至多 \(C r_0\)。这是因为中心缝与相应常边场规等价。在两端 \(\Pi\) 的积分内，各站点再取上述变换的半径 \(h\) 球，所需 Haar 质量至少 \(e^{-C V|\log h|}\)。逐边误差增加 \(O(h)=O(r_0)\)，磁作用保持不变。

以任一规变后的端点 \(X_{\rm end}\) 及其平坦中心 \(\Gamma\) 写
\[
   X_{\rm end}=\Gamma\exp y,\qquad
   \Gamma(t)=\Gamma\exp(t y),\qquad
   k=\left\lceil\frac{r_0}{h+r_0^2}\right\rceil .
\]
每条边 \(|y_e|\le C r_0,\ k\le1+(2\sqrt h)^{-1}\)。沿任一面，弦向量与连接其端点弦向量的直线相差 \(O(r_0^2)\)，由群字对 \(t\) 的二次导数直接得出。故整个中间路径满足
\[
          S_{\rm mag}(\Gamma(t))\le C V(h^2+r_0^4).
\]
即使每步中间点各边再扰动普通距离 \(h\)，同式仍成立。以 \(1/k\) 为步长，保留这组逐边小球，相邻电作用至多 \(C V(h^2+r_0^2/k^2)\)。在与 (1241) 拼接的最末一步，允许 \(\Gamma\exp(hw)\) 取 \(|w|\le R\)，仅此一步把总电磁指数增加 \(C V(R+1)^2\)。

## 3　多步端帽与同井核

各端帽有 \(k\) 步，\(k-1\) 层逐边小球。单球质量至少 \(c h^{\dim G}\)，电归一的相反幂逐站抵消。有界的每步乘子只付 \(C V k\) 的负对数。连同原端点 Gauss 平均、两端的尺度半密度和左端 \(|w_0|\le1\) 的 \(D\) 维球体积，全部端帽负对数上端为
\[
 C V\left\{|\log h|+\log(2+D)+(R+1)^2+
           k(1+r_0^4/h^2)+\frac{r_0^2}{k h^2}\right\}.
\]
尺度半密度只在两端各出现一次。若使用原核点态下端，\(\|\psi\|_\infty\le e^{C V|\log h|}\) 由 [CENTRE §3](../small-flat71/CENTRE.md) 的正本征式给出，吸收它仍在此界内。由 (1223)，有
\(V/A_i=n^2 T_*\le L^3\)，对 \(A_{\min}\) 也成立。用 \(k\le1+r_0/(h+r_0^2)\) 和 \(k\ge r_0/(h+r_0^2)\)，上式乘 \(h/A_{\min}\) 至多
\[
 \begin{split}
  C L^3\left[h|\log h|+h(R+1)^2+r_0+r_0^3/h\right]
    &\le C'\left[L^3h^{8/15}+L^7h^{2/3}+L^{15}h\right]\\
    &=o(1).
 \end{split}                                                       \tag{1244}
\]
其中取整的额外 \(r_0^4/h\) 由 \(r_0^3/h\) 控制，且 \(\log(2+D)\le C|\log h|\)。若只用一步端点并按逐边粗距离估计磁作用，不能得到同一增长范围。

拼回两端和 (1241)，以 \(\lambda_0\le1\) 补足额外步数，得到逐点的物理核下端
\[
 \begin{split}
  (\Pi B_h^{N+2k}\Pi)(X,Y)
    &\ge\lambda_0^{N+2k}\psi(X)\psi(Y)
       e^{-(1+C\sqrt\epsilon+o_\epsilon(1)) S_i(z)/h}
     &&(X,Y)\in\mathcal G_\eta\times\mathcal G_{\xi\eta},\\
  (\Pi B_h^{2k}\Pi)(X,Y)
    &\ge\lambda_0^{2k}\psi(X)\psi(Y)
       e^{-o(1) A_{\min}/h}
     &&(X,Y)\in\mathcal G_\eta\times\mathcal G_\eta.
 \end{split}                                                       \tag{1245}
\]
第二行直接把两份端帽接到同一平坦中心，不需要 \(N\) 个共动步。共用的一个中间点在各边半径 \(h\) 的球中积分，合计 \(2k-1\) 层小球，费用仍满足 (1244)。第一行的中心平移和第二行的任意起井都保持 Haar、作用及 \(\psi\)。两行只在给定外端点的积分中选择近规变，不将这种选择作为额外可观测量。
