# 端段采用原点固定振子

沿用 [GATES (1274)–(1277)](GATES.md) 的两段底表 \(U_j\)。本页使低势区不必逐时刻跟踪近零本征空间。保留全部边坐标，在原点的固定 Gaussian 律下对真实核比取一次 Jensen。约束后仍有整体反号与全局颜色共轭两种精确对称。

## 1　参考链与截断

令 \(C_\circ\) 为单位表处的线性磁旋度，取值为每面 \(P_f-I\) 的实矩阵环境空间，\(H=C_\circ^*C_\circ\)。取
\[
  \delta=h^\rho,\quad Q=H+\delta^2 I,\quad
  G=(Q+Q^2/4)^{1/2},\quad R=(I+Q/2+G)^{-1},\qquad
  K(v,w)=e^{-v^*Qv/4}(2\pi)^{-D/2}
                     e^{-|w-v|^2/2}e^{-w^*Qw/4}.
\]
令 \(\phi(v)=c_G e^{-v^*Gv/2}\) 在欧氏 \(L^2\) 中归一，此处 \(c_G\) 只表示 Gaussian 归一常数。由一维振子卷积在固定本征基中逐坐标求积，
\[
 \begin{split}
 K\phi&=\Lambda_*\phi,\qquad
  \log\Lambda_*=-\tfrac12\operatorname{Tr}\omega(Q),\qquad
  0\le\log(\Lambda/\Lambda_*)\le C V\delta,\\
 d\mathbb P(w_0,\ldots,w_{2N})
     &=\Lambda_*^{-2N}\phi(w_0)\phi(w_{2N})
                      \prod_{j<2N}K(w_j,w_{j+1})\prod_{j=0}^{2N}dw_j .
 \end{split}                                                       \tag{1278}
\]
这里用了平坦横向重数二和 \(\omega(u+\delta^2)-\omega(u)\le\delta\)。该律是平稳可逆 Gaussian 链，单时协方差 \(\Sigma=(2G)^{-1}\)，给定 \(v\) 的下一步均值和协方差为 \(Rv,R\)。所以
\[
   \|\Sigma\|\le C/\delta,\qquad
   \|C_\circ\Sigma C_\circ^*\|\le C,\qquad
   \operatorname{Cov}(w_{j+1}-w_j)=2\Sigma(I-R)\preceq I .
                                                                    \tag{1279}
\]
最后的标量式为 \((1-e^{-\omega})/\sinh\omega\le1\)。

取 \(B=(D+1+|\log h|)^2=h^{-o(1)}\)。定义事件 \(\mathcal E\)，要求两端 \(|w_0|,|w_{2N}|\le1\)，以及所有相应时刻的
\[
      |w_j|\le B/\sqrt\delta,\qquad
      |C_\circ w_j|\le B,\qquad |w_{j+1}-w_j|\le B .
\]
有
\[
                \mathbb P(\mathcal E)
       \ge \exp[-C D(1+|\log h|+\log(2+D))] .
                                                                    \tag{1280}
\]
确实单时单位球质量 \(p\) 至少是上述形式，由 \(\delta I\preceq G\preceq C I\) 和球内边长 \(2/\sqrt D\) 的立方体积分得到。只限两端时概率为 \(\|\mathsf P^N1_{\rm ball}\|^2_{L^2(\phi^2)}\ge p^2\)，其中 \(\mathsf P\) 是链的可逆概率核。未使用两端独立。另三种限制的总失败概率由 (1279) 至多
\(C N\exp(CD-cB^2)=o(p^2)\)，即得 (1280)。

条件律 \(\mathbb E_{\mathcal E}\) 的均值在每一时刻仍为零，且条件律在每条边、每一时刻同时作用 \(\operatorname{Ad}g\) 时保持不变。原因是 \(H\) 为线性格旋度平方与颜色单位阵的张量积，三个范数限制和两端单位球均保持这些对称。特别地若另加切向约束，须重验这两项对称及 (1280)。

## 2　原核与参考核的期望对数

在每时刻 \(X_j=U_j\exp(h w_j)\) 用概率 Haar 密度的平方根搬到 \(dw_j\)，记真实一步的双侧搬运核为 \(\widehat B_j\)。则有一致下端
\[
 \mathbb E_{\mathcal E}
       \log\frac{\widehat B_j(w_j,w_{j+1})}{K(w_j,w_{j+1})}
                   \ \ge\ -h^{\rho-o(1)} .
                                                                    \tag{1281}
\]
以下各项只对一个时间步核算。\(h B/\sqrt\delta=o(1)\) 保证小图单射。Haar 与单边电归一的对数误差由 [TRANSFER (1006)](../small-flat71/TRANSFER.md) 至多
\(C h^2(V+B^2/\delta)\)。

**电价。** 逐边把原弦差左乘 \(U_j^{-1}\)，再除以 \(h\)。在归一实矩阵空间中得到
\[
 v_j+w_{j+1}-w_j+\mathfrak r_j,\qquad
          |\mathfrak r_j|\le h^{1-\rho-o(1)} .
\]
因为 \(U_j^{-1}U_{j+1}=\exp(hv_j)\)，各指数二次余项总范数可用 \(C h(B^2/\delta+|v_j|^2)\)。与 \(K\) 的电平方相比，速度交叉项因条件反号对称期望为零，\(|v_j|^2\le h^{\rho-o(1)}\)。余项和主项交叉只需 \(h^{1-\rho-o(1)}\)，这里需要 \(|w_{j+1}-w_j|\le B\)，不能用 \(2B/\sqrt\delta\) 代替。

**磁价。** 定义 \(C(p)\) 为 \(u\mapsto F(\exp p\exp u)\) 在 \(u=0\) 的微分，\(C(0)=C_\circ\)，\(C'[p]\) 是它在 \(p=0\) 的一次变分。每面只碰四边，因此
\[
 \begin{split}
 \frac{F(U_j\exp(hw_j))}{h}
   &=b_j+C(p_j)w_j+\mathfrak s_j,\qquad
           b_j=F(U_j)/h,\quad |\mathfrak s_j|\le C h B^2/\delta,\\
 C(p_j)&=C_\circ+C'[p_j]+O_{\rm op}(\|p_j\|^2).
 \end{split}
\]
\(b_j\) 与线性项的交叉期望为零，\(|b_j|^2\le h^{2/3-o(1)}\)。
最容易损失阶数的是
\(\langle C_\circ w_j,C'[p_j]w_j\rangle\)。条件期望作为 \(p_j\) 的线性泛函，在所有边同时作颜色共轭时不变。因为面映射在该变换下整体共轭，条件律不变，实环境内积也不变。对群取 Haar 平均后，每根边的 \(p_j\) 平均为零，故
\[
          \mathbb E_{\mathcal E}
               \langle C_\circ w_j,C'[p_j]w_j\rangle=0 .
                                                                    \tag{1282}
\]
这里不需要边之间独立，且不能把 \(C(p_j)\) 的误差逐点取绝对值后再求和。

其余二次型差至多 \(C\|p_j\|^2 |w_j|^2\le h^{\rho-o(1)}\)。
在乘 \(\mathfrak s_j\) 的交叉中，
\(|C(p_j)w_j|\le B+C\|p_j\|B/\sqrt\delta=h^{-o(1)}\)；
因此取绝对值后代价仍只有 \(h^{1-\rho-o(1)}\)。两端的半磁权分别同样处理。参考核额外的 \(\delta^2 I\) 半权只降低分母。由 \(1-\rho\ge\rho\) 合并各项即得 (1281)。

## 3　总核与两次归一

对两端单位球和内部的上述事件积分，(1278) 用真概率还原。端点 \(\phi(w_0)\phi(w_{2N})\) 的倒数至少 \(e^{-CD}\) 因为 \(\|G\|\le C\)。在条件律上只作一次 Jensen，由 (1280)–(1281) 得
\[
 \int_{\mathcal E}
        \prod_{j<2N}\widehat B_j(w_j,w_{j+1})\prod_{j=0}^{2N}dw_j
       \ge \Lambda^{2N}
               \exp\{-h^{3\rho/2-1-o(1)}\}.
                                                                    \tag{1283}
\]
确实 \(h N\le C h^{\rho/2}\)，每步的 \(V\delta\) 和 (1281) 乘 \(hN\) 后为 \(h^{3\rho/2-o(1)}\)，端点体积和事件概率只加 \(h^{1-o(1)}\)。这不是逐步 Schur 范数的乘积下端。

接上 [GATES](GATES.md) 的两个单步时，两端 Haar 的另一个平方根各出现一次，其负对数是 \(h^{-o(1)}\)。真实首态的上端
\(\sup\psi\le e^{C V|\log h|}\) 来自正本征式和 (1006)，所以可在下端中再乘外端 \(\psi(X)\)，相同量级的对数费用即可。由 \(\Lambda\le1\) 补上另两步，并用 [GAP (1035)](../small-flat71/GAP.md)
\[
          hm\,|\log(\lambda_0/\Lambda)|
                    \le C h^{\rho/2} L^3 h^{2/3}
                    \le h^{3\rho/2-o(1)} .
\]
故同样结论可按 \(\lambda_0^m\) 归一。由核的对称性及两端的固定规变即证 [GATES (1275)](GATES.md) 两行。

对固定 \(\rho\) 的阈值 \(4/9\) 来自 \(3\rho/2>2/3\)。当 \(\rho=4/9\) 时，这份上端不再给 \(o(h^{2/3})\)。在固定盒上，由 \(\Phi_i(\theta)\asymp|\theta|\) 于零点，真实轴路从中心到 \(s=h^{4/9}\) 的几何费用本身已是 \(h^{2/3}\) 量级。
