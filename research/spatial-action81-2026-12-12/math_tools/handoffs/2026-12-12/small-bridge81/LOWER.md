# 定时平坦路的原 Wilson 扭转迹下端

取 [TRANSFER (1002)–(1003)](../small-flat71/TRANSFER.md) 的紧连通群、固定忠实酉表示与实内积。李代数非阿贝尔简单，三条空间周期 \(L_i\ge4\)，\(L=\max_i L_i=h^{-o(1)}\)，\(h=\beta^{-1/2}\)，\(V=\prod_i L_i\)，\(N=3V\dim G\)。沿用 [ACTION (A1)](../spatial-action81/ACTION.md) 的 \(\tau=nh\in[P_0^{-1},P_0]\)，其中 \(P_0\ge1\) 是 \(L,1+|\log h|\) 的固定多项式，\(O_*\) 允许乘这两个量的固定多项式。所有距离 \(d_E\) 为实际正边表 \(\mathcal X=G^{3V}\) 上的乘积 Riemann 距离，\(|X-Y|\) 为弦长。

给任意实际平坦路 \(\Gamma\in H^1([0,\tau],\mathcal X)\)，逐面群积为单位，令
\[
 \Gamma(\tau)=g_*\cdot(\zeta\Gamma(0)),\qquad
 K=\tfrac12\int_0^\tau|\dot\Gamma|^2dt,\qquad
 \mathcal A(\Gamma)=K+\int_0^\tau D(\Gamma(t))\,dt.
\]
这里 \(g_*\in G^V\) 任意，\(\zeta\in Z(G)^3\) 乘三条末缝，\(D(X)=\operatorname{Tr}\omega(\Delta_X)-F_0\)，\(\omega(u)=2\operatorname{arsinh}(\sqrt u/2)\)。用真实首值 \(\lambda_0\)，令 \(T=PB_\beta P/\lambda_0\)，\(Y_n(\zeta)=\operatorname{Tr}(U_\zeta T^n)\)。记 \(\mathscr Y_n(\Gamma,b)\) 为下方 (W2) 积分限制在
\[
  d_E(X_j,\Gamma(jh))\le b\quad(0\le j\le n),\qquad
  \max_v d_G(g_v,g_{*,v})\le h^2
\]
的部分。对 \(b=C h^{3/4}\sqrt{N+1+|\log h|}\)，\(C\) 充分大，有
\[
 \boxed{\quad
      -h\log Y_n(\zeta)
         \le -h\log\mathscr Y_n(\Gamma,b)
         \le \mathcal A(\Gamma)+O_*(h^{1/2})(1+K).
 \quad}                                                           \tag{W1}
\]
此式允许不在公共极大环面中的 \(\Gamma\) 和沿途改变的核秩，常数与 \(g_*\) 无关。还可在 (W1) 的两份积分中同时固定 \(g=g_*\)，省掉外层的 \(g\) 积分，同一上界仍然成立。

## 1　末片只作一次规变

按 \(U_\zeta f(X)=f(\zeta^{-1}X)\)。由 \(P\) 对易、幂等以及 \(B_\beta\) 实对称，
\[
  Y_n(\zeta)
   = \lambda_0^{-n}\int_{G^V}dg
          \int_{\mathcal X^n}\prod_{j=0}^{n-1}dX_j
                 \prod_{j=0}^{n-1} B_\beta(X_j,X_{j+1}),
       \qquad X_n=g\cdot(\zeta X_0).                               \tag{W2}
\]
取迹时可先将初片改变变量为 \(\zeta X_0\)。全部 Haar 均为概率测度。积分保留各边 \(d_G(X_{0,e},\Gamma(0)_e)\le h^2\)，各站点 \(d_G(g_v,g_{*,v})\le h^2\)。乘积体积至少 \((c h^{2\dim G})^{4V}\)。双不变性给
\[
 R:=|X_0-\Gamma(0)|+|X_n-\Gamma(\tau)|
       \le d_E(X_0,\Gamma(0))+d_E(X_n,\Gamma(\tau))
       \le C h^2\sqrt V .
\]
这两个端点受同一 \(X_0\) 约束。以下界对每个这样的端点对同时使用，故无需独立积分末片。

## 2　给定格步数的实际管内积分

将 \(\Gamma_j=\Gamma(jh)\) 代入 [BLOCK (B1)–(B2)](../small-bridge76/BLOCK.md)。取整数 \(1\le m\le\lceil h^{-1/2}\rceil\)。其证明的每个内部点都在半径 \(h\sqrt{8m(N+\log(2m))}\) 内，半径趋零，指数坐标合法。由绝对连续及 Cauchy，
\[
 K_{\rm d}=\frac1{2h}\sum_{j=1}^n|\Gamma_j-\Gamma_{j-1}|^2\le K,
 \qquad \ell=\int_0^\tau|\dot\Gamma|\le\sqrt{2\tau K}.
\]
离散频率和换为积分至多付 \(C h\sqrt N\,\ell\)。端点误差 \(C(R^2/h+R\sqrt{K/h})\le O_*(h^{3/2})(1+K)\)，故不需添原位步。其余误差由
\[
 C\big[(h+\tau/m)N\log(2m)+hm\sqrt N(\ell+R)
                       +h^2m^3K+h^2m^2N\tau\big]
\]
控制。由 [GAP (1035)](../small-flat71/GAP.md)，把 \(e^{-nF_0}\) 换成 \(\lambda_0^n\) 在 \(-h\log\) 中至多付 \(O_*(h^{2/3})\)。两份端点球总共只付 \(O_*(h)\)。于是有更一般的式子
\[
 \begin{split}
 b_m&= C h\sqrt{m(N+\log(2m))},\\
 -h\log \mathscr Y_n(\Gamma,b_m)
    &\le \mathcal A(\Gamma)+ O_*(m^{-1})(1+K).
 \end{split}                                                       \tag{W3}
\]
取 \(m=\lceil h^{-1/2}\rceil\) 即得 (W1)。若要更窄的管，可取 \(m=\lceil h^{-p}\rceil\)，\(0<p<1/2\)，此时半径 \(O_*(h^{1-p/2})\)，代价为 \(O_*(h^p)(1+K)\)。

## 3　商空间上的下端

[原表与商路 (1482)–(1485)](../small-shape81/SPEED.md) 给每条商路一份保速实际提升，允许全部被 \(\zeta\) 保持的平坦分支。取反向归一约定时可颠倒时间。势非负，且 \(\mathcal I_\zeta(\tau)\le O_*(1)\)，可在同一环面中将各轴从单位匀速送往 \(\zeta_i\)，动能至多 \(CV\sum_i L_i^{-2}/\tau\)，势积分至多 \(CV\tau\)。所以在 (W1) 中取下确界得到
\(-h\log Y_n(\zeta)\le\mathcal I_\zeta(\tau)+O_*(h^{1/2})\)。
给定任一保持的分支也可在该分支单独取下确界，只需替换为该分支的有限作用上界。对 \(|\tau'-\tau|\le h\) 作匀速重参数，动能乘 \(\tau/\tau'\)，势积分乘 \(\tau'/\tau\)，对作用 \(O_*(1)\) 的路影响为 \(O_*(h)\)。

有界变差速度路的独立改进见 [MARKOV](MARKOV.md)。较强的误差估计使用较宽的管。
