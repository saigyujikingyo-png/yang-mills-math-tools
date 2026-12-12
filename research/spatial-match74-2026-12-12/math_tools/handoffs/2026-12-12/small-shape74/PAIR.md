# 动能与磁能逐对合并

用 [TANGENT (1143)](TANGENT.md) 的 \(C=C_{\rm Ad}, R_\rho=t_\rho/d\)，\(u=\sum\ell_i,\ g=\omega'(u)\)。每个无序对 \(i<j\) 计一次，\(Q_{ij}=|[x_i,x_j]|^2/2,\ Q=\sum_{i<j} Q_{ij}\)。本页把 [第 73 轮 ANGULAR (1132)–(1137)](../small-shape73/ANGULAR.md) 的四次动能与 [SLICE (1157)](SLICE.md) 的交换子项合到同一慢簇，得到适用于一般紧单群、任意给定忠实酉表示的常数。

## 1　真正压到慢簇的组合

记 \(K_i=-\Delta_{x_i}/2\)，\(K=\sum_i K_i,\ H=K+Q\)。在原 \(D_4\) 按体积除过的系数中，定义 \(A_i\) 乘 \(K_i\)，\(c_{ij}\) 乘 \(Q_{ij}\)，另留完全对称迹 \(v_{\rm sym}\) 和 \(-\nabla Q\cdot\nabla V_2/(12V)\)。由 (1132) 和 (1157)，
\[
 \begin{split}
  A_i&=\frac{R_\rho}2-\frac C8+\frac1V\sum_{p\ne0}\left[
       \left(-\frac{R_\rho}2+\frac C{12}\right)g\cdot(u-\ell_i)
       +C(u+2)g\big(\tfrac12 m_i-4 s_i^2 g^4\big)\right],\\
  c_{ij}&=\frac2V\sum_{p\ne0} z_{ij}(p),\qquad
  \mathcal V_{\rm sym}=\frac1V\sum_{p\ne0}v_{\rm sym}(p;x),\qquad
  W_{ij}=A_i+A_j+c_{ij}.
 \end{split}                                                       \tag{1158}
\]
函数 \(g=\omega'(u)\) 始终以 \(u\) 为自变量。\(A_i\) 的第一份常数在原点也保留，求和部分去掉整个 \(p=0\)。\(A_i\) 与 [同轮上游动能式 (E35)](../small-coulomb73/AXIS.md) 相差归一因子 \(1/V\)。

取 \(H\) 的任一固定慢等能簇 \(E\)，以 \([B]_E=P_EBP_E\) 压缩。慢算子同时共轭不变空间上，三条单轴伸缩 \(\mathcal D_i=x_i\cdot\nabla_{x_i}+d/2\) 分别保持这一不变性。由齐次性在 Schwartz 域有
\[
 [H,\mathcal D_i]=2K_i-2\sum_{j\ne i}Q_{ij},\qquad
 \left[\sum_i A_iK_i+\sum_{i<j} c_{ij}Q_{ij}\right]_E
       =\sum_{i<j} W_{ij}[Q_{ij}]_E .                              \tag{1159}
\]
这里取 \(Q_{ji}=Q_{ij}\)。压缩交换子为零对所有交叉矩阵元成立。无需选择立方对称本征向量，也无须单个慢本征值简单。

## 2　逐方向抵消及精确的可积余项

置
\[
   w=\ell_i+\ell_j,\quad v=\ell_i\ell_j,\quad
   \sigma=s_i^2+s_j^2,\quad \tau=s_i^2 c_j+s_j^2 c_i .
\]
有对每个有限格的恒等式
\[
 \begin{split}
 W_{ij}
   &=R_\rho\left(1-\frac1V\sum_{p\ne0}u g\right)
      +C\left\{\frac{11}{3V}\sum_{p\ne0}(-g')
                 +\frac1V\sum_{p\ne0}J_{ij}(p)-\frac1{4V}\right\},\\
 J_{ij}&=-\tfrac14+\tfrac{u+2}{4}g
     +\left(4-\tfrac w2\right)\frac gu
     +g'\left(8-\tfrac76w+\tfrac v3+4g^2\sigma\right)
     +\tfrac23 g''\tau .
 \end{split}                                                       \tag{1160}
\]
本页 \(J_{ij}(p)\) 是标量，与 [TANGENT](TANGENT.md) 内的面算子用自变量区分。为核对，把 (1157) 乘二，再按 (1158) 加两条轴。表示项在每个非零动量为 \(-R_\rho g[(2u-w)+w]/2=-R_\rho u g\)。在余下部分用
\[
 m_i+m_j=\tfrac16+(2-w/3)/u-\sigma/u^2,\qquad
 c_i c_j=1-w/2+v/4,\qquad
 g'=-(u+2)g^3.
\]
含 \(\sigma\) 的四项
\(-g(u+6)\sigma/(2u^2)+2g\sigma/u^2-2g'\sigma/u-g'\sigma/2\)
恰好相消，剩下的动能回返是 \(4g^2g'\sigma\)。把 \(13g'/3\) 写成 \(8g'-11g'/3\)，补齐常数 \(-1/4\) 在被删原点上的一份，即得 (1160)。

在 \(r=|p|\to0,\ \theta=p/r\) 下，各方向实际的奇异主项按 \(C r^{-3}\) 提出后为
\[
 \begin{split}
 r^3 (u+2)g(m_i/2-4s_i^2g^4)&\longrightarrow\tfrac12-\tfrac34\theta_i^2,\\
 2 r^3 z_{ij}/C&\longrightarrow
                  -\tfrac1{12}+\tfrac34(\theta_i^2+\theta_j^2),\\
 \left(\tfrac12-\tfrac34\theta_i^2\right)
   +\left(\tfrac12-\tfrac34\theta_j^2\right)
   -\tfrac1{12}+\tfrac34(\theta_i^2+\theta_j^2)&=\tfrac{11}{12}.
 \end{split}                                                        \tag{1161}
\]
上两行的余量均为 \(O(r^2)\)，允许某方向的主项为零。因 \(-g'\) 的相同读数为 \(1/4\)，(1160) 的分离在**每一对及每一个方向**消去全部 \(r^{-3}\) 奇性。

也可用下列式子完全避开逐频相减，尤其在数值计算中。由 \(g''=(2u^2+8u+12)g^5,\ \tau-\sigma=-v(1-w/8)\) 得
\[
\begin{split}
 J_{ij}={}&-\tfrac14+\tfrac{u+2}4g-4u g^3+
               \tfrac13\left[(2u+1)w-(u+2)v\right]g^3\\
   &+\tfrac43\left[u(u+1)\sigma
               -(u^2+4u+6)v(1-w/8)\right]g^5 .
\end{split}                                                        \tag{1162}
\]
故 \(J_{ij}=O(r^{-1})\)，各 \(p\) 导数满足 \(O_k(r^{-1-k})\)。各轴对的积分相同，而有限格有形状依赖。由 [ANGULAR (1135)](../small-shape73/ANGULAR.md) 的可积部分，取 \(\max_i L_i/\min_i L_i\le A\) 时，\(V^{-1}\sum_{p\ne0}J_{ij}\) 与归一环面积分之差为 \(O_A(L^{-2})\)。同样结论适用于 \(ug\)，原点延拓为零。

## 3　两次分部积分

用 \(\langle\cdot\rangle_3\) 表三维归一动量环面积分，\(\langle\cdot\rangle_4\) 表再加一条独立同分布轴 \(p_0\)。设
\[
   D=\ell_0+u,\qquad Z_0=\langle D^{-1}\rangle_4.
\]
由一维积分及四轴互换，
\[
   \langle g\rangle_3=Z_0,\qquad
   \langle ug\rangle_3=\tfrac34,\qquad
   \left\langle \frac{g}{u+4}\right\rangle_3=\frac{Z_0}8 .
\]
最后一式用 \(\int \ell_0 D^{-2}\,dp_0/(2\pi)=g+ug'=2g/(u+4)\)，该四维量的积分为 \(Z_0/4\)。

先在 (1160) 中把 \(2g''\tau/3\) 拆成 \(2g''\sigma/3+2g''(\tau-\sigma)/3\)。后者具有积分恒等
\[
 \left\langle \tfrac23g''(\tau-\sigma)\right\rangle_3
       =\left\langle \tfrac16g'(w-v)\right\rangle_3 .
\]
确实对 \(s_i(c_j-1)g'\) 求 \(p_i\) 导，另加互换项。两向量分量近原点 \(O(1)\)，小球通量趋零。未将未相消的 \(r^{-3}\) 函数单独积分。用 (1162) 同样整理，得到在积分下等价的式子
\[
  -\tfrac14+\tfrac{u+2}4g
    +g^3\left[-4u+\tfrac12uw-\tfrac16(u+2)v\right]
                  +\tfrac43 u(u+1)g^5\sigma .
\]
再平均三个无序对。令 \(\sigma_0=\sum_i s_i^2\)，则 \(w,v,\sigma\) 的对均值依次为 \(2u/3,(u^2-4u+4\sigma_0)/6,2\sigma_0/3\)。此时 \(\sigma_0\) 的系数恰等于
\[
     2F'(u)=\frac{u(2-u)}{9(u+4)}g^3,\qquad F(u)=u^2g^3/18 .
\]
积分 \(\sum_i\partial_{p_i}(s_i F(u))\) 为零，因其通量分量在原点 \(O(r^2)\)。故可将 \(2\sigma_0 F'(u)\) 换为 \(-(3-u/2)F(u)\)。整理只余
\[
 \boxed{\quad
   \langle J_{ij}\rangle_3
     =\left\langle-\frac14+\frac{u+2}4g
                    +\frac{2(u-17)}9\frac{g}{u+4}\right\rangle_3
     =-\frac1{16}+\frac5{36}Z_0 .
 \quad}                                                            \tag{1163}
\]
这个推导对各对先取积分再互换坐标。若 \(L_i\) 不同，不能把有限和上的三对直接视为相同。

## 4　全群和全形状的终式

设 \(\alpha_i=L_i/L\)，以 [ANGULAR (1135)–(1136)](../small-shape73/ANGULAR.md) 的形状泛函定义
\[
   \mathcal E_\alpha=\mathcal F_\alpha(-g'),\qquad
   \frac1V\sum_{p\ne0}(-g')
       =\frac{\log L}{8\pi^2}+\mathcal E_\alpha+O_A(L^{-2}) .
\]
这里 \(-g'=(u+2)[u(u+4)]^{-3/2}\)，原点主项为 \(1/(4r^3)\)。定义
\[
 \boxed{\quad
    W_\alpha=\frac{R_\rho}{4}+
             C\left(\frac{5Z_0}{36}-\frac1{16}
                         +\frac{11}{3}\mathcal E_\alpha\right).
 \quad}                                                            \tag{1164}
\]
由 (1160)–(1163)，对三对有同一个有限部
\[
   W_{ij}=\frac{11 C}{24\pi^2}\log L+
                       W_\alpha+O_{A,G,\rho}(L^{-2}).                \tag{1165}
\]
在立方 \(A_i=A_K,\ c_{ij}=c_Q\) 的简写下，\(W_{ij}=2A_K+c_Q\)。一般形状在逐对求和前已得到 (1165)。进一步令 \(\mathcal V_{{\rm sym},\alpha}\) 为 \(v_{\rm sym}\) 的 (1136) 形状泛函。其主方向多项式球均值零，因为完全对称张量使四阶项可由交换标量角的四次项极化，而标量 \(|p+x|\) 的四次项球均值为零。也可由 (1134)、(1161) 两次求均值相减。于是
\[
 \boxed{\quad
 \left[\frac{D_4}V\right]_E
      =\left(\frac{11 C}{24\pi^2}\log L+W_\alpha\right)\frac{E I_E}{3}
                +[\mathcal V_{{\rm sym},\alpha}]_E
                +O_{A,E,G,\rho}(L^{-2}).
 \quad}                                                            \tag{1166}
\]
这是 (1159) 加 \([Q]_E=E I_E/3\)，并用 \(V_2/V=O_A(L^{-2})\) 处理梯度势项。若要求 \(B_{4,E}/V\)，仍需加上 [ANGULAR (1137)](../small-shape73/ANGULAR.md) 的三次 \(W_\rho\) 慢回返。这里 \(\rho\) 专指标记群表示，那里 \(W_\rho\) 的下标则指本页的 \(\alpha\)。不能将该回返和完全对称色迹一并视作纯能级倍数。
