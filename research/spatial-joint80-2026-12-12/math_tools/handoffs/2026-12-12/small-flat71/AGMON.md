# 低态的加权估计及整个谱窗

使用 [GAP (1032)–(1035)](GAP.md)。令 \(\mathbb P_E\) 为 \(B_\beta\) 或 \(T_\beta\) 从下列正阈值起的谱投影，\(f\) 为其像内任一单位向量，
\[
          \lambda_*=\lambda_{\rm osc}(1-E L^3 r)>0,\qquad
                   r=\beta^{-1/3},\qquad E\ge0,\qquad \beta\ge C L^9.
\]
实际转移的正谱空间包含于 \(P\) 的像，且 \(B_\beta\) 与两种 \(\mathbb P_E\) 均交换。令 \(z(X)=D_1(X)\)，取
\[
      \alpha=\frac{c}{L^{3/2}\sqrt V},\qquad
      z_*=C_*(1+E)L^4r,\qquad
      w(X)=\exp\{\alpha\sqrt\beta\,(z(X)-z_*)_+^{3/2}\}.
\]
有只依群的 \(c>0,C_*<\infty\)，使
\[
      \boxed{\qquad
       \|wf\|_2^2\le2,\qquad
       \|1_{\{D\ge\rho\}} f\|_2^2
           \le 2\exp[-2\alpha\sqrt\beta\,(\rho-z_*)_+^{3/2}]
                                 \quad(0<\rho\le1).\qquad}          \tag{1037}
\]
若 \(z_*\ge1\)，第一项中权为一。固定空间时，对任意固定 \(k\) 可推出 \(\int D^k |f|^2\le C_{k,L,E}\beta^{-k/3}\)，由积分尾和 \(D\) 有固定上端得出。

## 1　电核稍减参数后的相对误差

若谱窗非空，在它的有限维像内取单位向量 \(f\) 使 \(\|wf\|_2^2=M\) 最大。只须证明 \(M\le2\)。由 \(\mathbb P_E w^2\mathbb P_E f=M f\) 和 \(B_\beta f\in\operatorname{im}\mathbb P_E\)，
\(\operatorname{Re}\langle B_\beta f,w^2 f\rangle=M\langle B_\beta f,f\rangle\ge M\lambda_*\)。
写 \(\varphi=\log w,\ s=(\sum_e|X_e-Y_e|^2)^{1/2}\)。利用核对称性，
\[
 \begin{split}
 \operatorname{Re}\langle B_\beta f,w^2 f\rangle-\langle wf,B_\beta wf\rangle
   &=\tfrac12\iint B_\beta(X,Y)\operatorname{Re}
                 (\overline f(X) f(Y))(w(X)-w(Y))^2\,dX\,dY\\
   &\le\iint B_\beta(X,Y) F(X)F(Y)
                    [\cosh(\varphi(X)-\varphi(Y))-1]\,dX\,dY ,
 \end{split}                                                        \tag{1038}
\]
\(F=w|f|\)。没有除以可能随体积很小的首态值。由 (1019)，\(|z(X)-z(Y)|\le Ls\)，于是
\[
 |\varphi(X)-\varphi(Y)|
       \le C\alpha L\sqrt\beta\, s(\sqrt{z(X)}+\sqrt{z(Y)}).
\]
置 \(\beta'=(1-1/V)\beta\)，由 (1006)，
\[
        B_\beta(X,Y)e^{\beta s^2/(2V)}
            \le (z_{\beta'}/z_\beta)^{3V} B_{\beta'}(X,Y)
            \le C B_{\beta'}(X,Y).
\]
这里 \(z_\beta\) 仅指单根电归一。磁权非负价格使第一步成立。第二步用 \(V\log(\beta/\beta')=O(1)\) 和 \(V/\beta\le C\)。又 \(z(X)+z(Y)\le2\sqrt{z(X)z(Y)}+L s\)。对 \(\cosh u-1\le C u^2 e^{|u|}\) 用 \(\alpha L\sqrt V\le1\)，在变量 \(s\sqrt{\beta/V}\) 上由二次指数吸收二、三次幂，得到
\[
 \begin{split}
 B_\beta(X,Y)[\cosh(\varphi(X)-\varphi(Y))-1]
  \le C\alpha^2 L^2 V\, B_{\beta'}(X,Y)
       \left(\sqrt{z(X)z(Y)}+L\sqrt{V/\beta}\right).
 \end{split}                                                       \tag{1039}
\]
必要时把原假设的 \(C\) 增大，使 (1035) 也适用于 \(\beta'\)，且 \(\|B_{\beta'}\|\le C\lambda_{\rm osc}\)。于是 (1038) 上端为
\[
   C\lambda_{\rm osc}\alpha^2 L^2 V
               \left(\int z F^2 +L\sqrt{V/\beta}\,\|F\|_2^2\right).
\]
对左侧用 (1032) 和上面的 \(M\lambda_*\) 下端，取 \(\alpha\) 中的 \(c\) 足够小，第一项被 \(c'\lambda_{\rm osc} L^{-1}\int z F^2\) 吸收。余下的 \(\sqrt{V/\beta}\) 至多 \(C L^3 r\)。因此
\[
              \int z F^2\le C(1+E)L^4r\,\|F\|_2^2 .
\]
令 \(C_*\) 至少为这个常数的两倍，至多一半的 \(F^2\) 质量在 \(z>z_*\)，其余处 \(w=1\)，故 (1037) 成立。

## 2　一个增长的空间尺度

取 \(L\le\beta^{1/100}\)，\(E\) 固定，\(\rho=c_0\beta^{-1/4}/\sqrt V\)，\(c_0>0\) 固定。代入 (1033)、(1037) 得
\[
 \begin{split}
     L^{12}\rho^{-3}/\beta&\le C_{c_0}\beta^{-17/200},\\
     z_*/\rho&\le C_{c_0,E}\beta^{-17/600},\\
     \alpha\sqrt\beta\,\rho^{3/2}
                  &\ge c_{c_0}\frac{\beta^{1/8}}{L^{3/2}V^{5/4}}
                    \ge c_{c_0}\beta^{29/400}.
 \end{split}                                                       \tag{1040}
\]
在这个范围还能直接控制整个正谱窗。令 \(\mathbb P_E\) 为 \(B_\beta\) 或 \(T_\beta\) 在 \([\lambda_{\rm osc}(1-E L^3r),\infty)\) 的谱投影。对 \(\beta\) 充分大有
\[
        \big\|1_{\{D\ge\rho\}}\mathbb P_E\big\|
                      \le C e^{-c_{c_0}\beta^{29/400}} .             \tag{1041}
\]
直接对 (1037) 取上确界即可，无谱窗维数因子。还可以把下阈值放宽到 \(\lambda_{\rm osc}(1-c_1\rho/L)\)，其中 \(c_1>0\) 只依群且足够小。取 \(E=c_1\rho/(L^4r)\) 代回 (1037)，仍有 \(z_*\le\rho/2\)，因为 \(C_*c_1\le1/4\) 且 \(L^4r=o(\rho)\)。即使 \(E\) 随格增加，(1037) 的常数仍一致。

若与各中心平坦轨道的乘积测地距离都至少为 \(c_1\beta^{-1/4}\)，由测地和弦长可比及 \(\ell^2\) 到逐边最大值的比较，必有 \(D\ge c_0\beta^{-1/4}/\sqrt V\) 对某个固定 \(c_0>0\)。因此 (1041) 也适用于这样的井外。
