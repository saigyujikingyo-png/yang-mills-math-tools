# 用真实平均方差控制完整后验

## 1　允许交叉和前缀的有限圆行

保持 [AUDIT](AUDIT.md) 的原圆、初始对跖两片和一次实际端点布局 \(E\)。有 \(M\) 个实源 \(U_i\)，各自 \(|U_i|\le1\)，读正半圆。设 \(\|\Pi_E U_i\|^2=D>0\) 对各位置相同。噪声观测 \(Y\) 给定真实端点后与源侧无关。取每个位置所用的 \(Y\) 的子域 \(\mathscr Y_i\)，可用全体、各自前缀或任意子表。写
\[
 m_i=E[U_i\mid\mathscr Y_i],\quad q=M^{-1}\sum_i E m_i^2,\quad
 {\cal I}=I(\Omega;Y).
\]
\(m_i\) 是实际源后验，故 \(|m_i|\le1\)。若直接检验 \(q\) 且 \(\mathscr Y_i\) 可看整个路径的噪声标记，可把下文的反射误差改为普通联合平方误差；若 \(H_i=U_i\)，不要求端点条件独立。

对每个位置及每步给定实函数 \(g_{ij}\)，记
\[
 \begin{split}
 F_{ij}(X)&=E_\xi g_{ij}(X+\xi/\sqrt\beta),\quad
 d_{ij}(X)=\mathrm{Var}_\xi g_{ij}(X+\xi/\sqrt\beta),\\
 H_i&=\sum_{j=0}^{N-1}[F_{ij}(X_j)-F_{ij}(X_{j+1})],\quad X_N=X_0,\\
 {\cal C}&=M^{-1}\sum_{i,j} E\,d_{ij}(X_j),\qquad
 e^2=M^{-1}\sum_i E[\Theta(U_i-H_i)(U_i-H_i)].
 \end{split}                                                        \tag{8}
\]
为用反射误差，合成后的 \(H_i\) 须可在初始正半圆读出。可有跨出半圆后精确抵消的辅助费用。各 \(g_{ij}\) 沿环境顶点作用不变。取位置冲突图的分数着色，总权 \(\chi\)。同一颜色组内在**每一切口**上各位置的活动高斯坐标不交，允许同一位置的多个试词任意共边。普通着色足够。分数覆盖可先拆小组使每点恰覆盖一次。令 \(L\) 控制各 \(g_{ij}\) 的振幅 \(\sup-\inf\)，
\[
       \Phi(t)=(e^t-1-t)/t^2,\qquad \Phi(0)=1/2.
\]
对每个 \(u>0\) 有
\[
 \boxed{\quad
 q\ \le\ e\sqrt q+{\chi\,{\cal I}\over M u}+u\Phi(uL){\cal C}.
 \quad}                                                             \tag{9}
\]
费用 \({\cal C}\) 只用未倾斜的原单片边缘。\(L\) 没有乘时间步数。将最后两项之和记 \(b\)，可直接取
\(\sqrt q\le(e+\sqrt{e^2+4b})/2\)。

**证明。** 固定 \(Y=y\)，对一组位置在每步取 \(g_j=u\sum_i m_i(y)g_{ij}\)。此时 \(m_i(y)\) 为数，不在原圆积分内变化。用 [TILT (4)–(5)](TILT.md) 丢掉 \(J_g\) 后的指数式。对固定 \(\mathscr Y_i\) 允许 \(m_i\) 为整个 \(y\) 的不同函数。原后验律 \(\mu_y\) 对原律 \(\mu\) 的熵变分不等式给
\[
 u\sum_i m_i(y)E_{\mu_y} H_i
 \le D_{\rm KL}(\mu_y\Vert\mu)+
   \tfrac12 E_{\mu_y}\sum_j[\log m_{j,-}(X_j)+\log m_{j,+}(X_{j+1})] .
\]
这里 \(m_{j,\pm}\) 是 (5) 中的指数矩，与源后验 \(m_i\) 不同。组内高斯独立使对数可加。对每一项，零均值的噪声偏差 \(Z=g_{ij}-F_{ij}\) 满足
\[
 \log E_\xi e^{\pm u m_i(y) Z}
      \le u^2 m_i(y)^2\,\Phi(uL)d_{ij}
      \le u^2\Phi(uL)d_{ij}.
\]
先去掉有界系数，再对真实 \(y\) 积分。原场边缘从而恢复，同一切口的两端 \(d_{ij}\) 均值相同。各组带权求和，熵按 \(\chi\) 付，平均方差按每个位置一次付。左端替换 \(H_i\to U_i\) 的误差由端点投影、[AUDIT 的初始对跖平方](AUDIT.md)和 Cauchy 至多 \(uMe\sqrt q\)。证毕。

**无需分色的版本。** 对有重叠支架的整组，仍可直接用真实
\(\log E_\xi\exp[\pm u\sum_i m_i(y)(g_{ij}-F_{ij})]\)。
若以 \(C_j(X)\) 一致上控所有 \(|m_i|\le1\) 的此对数除 \(u^2\)，则 (9) 中 \(\chi=1\)，并把 \(\Phi(uL){\cal C}\) 换成 \(M^{-1}\sum_j E C_j(X_j)\)。仅有各坐标无条件期望不能给此替换。

## 2　有符号平方可积的逆像

若 \(g_{ij}\) 只在每个给定场的高斯二范数内有界，仍有第二种选择。设
\[
 A=\max_{ij}\|F_{ij}\|_{\infty,G},\qquad
 T_1=M^{-1}\sum_{ij}\|F_{ij}-F_{i,j-1}\|_{\infty,G}
\]
均在真实群上取值，时间下标按圆计算。对 \(0<uA<2\)，
\[
 \boxed{\quad q\le e\sqrt q+{\chi{\cal I}\over Mu}
       +{u{\cal C}\over2(1-uA/2)^2}
       +{u^2A^2 T_1\over4(1-u^2 A^2/4)} .\quad}                    \tag{10}
\]
\(A=0\) 可直接丢掉试词。证明按 (7) 取每位置 \(s_i=u m_i/2\)，每步保持同一系数。两端对数成本各自用 \(\log(1+x)\le x\)。对
\(R_i(x)=2\operatorname{artanh}(s_i x)-2s_i x\) 有
\(\sup_{|x|\le A}|R_i'(x)|\le u^3 A^2/[4(1-u^2A^2/4)]\)。
沿时间合并同一片的两次误差后按 \(T_1\) 支付。余同 (9)。这给多项式和变号的高斯逆像同样的原场平均方差入口。

## 3　原空间差的单独检验

取 \(V_i=(F_i(X_0)-F_i(X_k))/2\)，\(0<k\le N/2\)，\(|F_i|\le1\)，每个 \(F_i=E_X g_i\)。若 \(Y\) 是任意观测，此节 \(m_i=E[V_i\mid\mathscr Y_i]\)。把 (7) 中系数取 \(s m_i\)，\(0<s<1\)。用
\(|\operatorname{artanh}x-x|\le |x|^3/[3(1-x^2)]\)
及 \(|m_i|^3\le m_i^2\)，直接得
\[
 \begin{split}
 4s\!\left(1-{s^2\over3(1-s^2)}\right)q
 &\le {\chi{\cal I}\over M}+
      {2k s^2\over(1-s)^2}\,D_{\rm pay},\\
 D_{\rm pay}&=M^{-1}\sum_i E d_i(X)
       \quad\text{或}\quad D_{\rm pay}=q\max_{i,X} d_i(X).
 \end{split}                                                        \tag{11}
\]
两种费用可取小，不相加。为第二种费用保留 \(m_i^2\) 到最后一步，故均匀小费用给 \(q\) 线性于信息密度。特别地，原观测为全体独立弱符号时
\({\cal I}/M\le r/[2(1-r)]\)。
例子见 [RADIAL](RADIAL.md)。这里是未加额外标签时的原链，加入已有观测 \(Z\) 不能把 \({\cal I}\) 直接替换为 \(I(\Omega;Y\mid Z)\)。

## 4　带符号时间表的精确费用

设 \(H_i=\sum_{l,\alpha}c_{l\alpha}F_{i\alpha}(X_l)\)，每列 \(\sum_l c_{l\alpha}=0\)。用真实共同噪声取 \(g_{ij}=\sum_\alpha b_{j\alpha}g_{i\alpha}\)，其中
\[
 b_{j\alpha}=\sum_{l\le j}c_{l\alpha}-N^{-1}\sum_{r}\sum_{l\le r}c_{l\alpha}.
\]
定义 \(G_{\alpha\gamma}=M^{-1}\sum_i E\,\mathrm{Cov}_\xi(g_{i\alpha},g_{i\gamma}\mid X)\)。由于平移不变，同一 \(G\succeq0\) 适用于所有步。在所有给出同一差的常数平移中，这一居中选择最小化
\[
 \begin{split}
 {\cal C}=\sum_j b_j^\top G b_j
   =-\tfrac12\sum_{l,r}c_l^\top G c_r\,|l-r|(1-|l-r|/N).
 \end{split}                                                        \tag{12}
\]
第一式由加常数时增加 \(N v^\top Gv\) 得到，奇异时仍成立。第二式可将居中前缀表按单个脉冲展开，两脉冲前缀差的平方正是环的电阻距离。\(k\) 步半差只付 \(k(1-k/N)G_{11}/4\)。这只保证平均方差最小，(9) 中的振幅或 (10) 的分母也要重算。若仅有一段可用的平行移动框，须在开弧配对，不能沿闭圈任意居中。
