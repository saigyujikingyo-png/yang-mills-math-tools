# 原电核逐层归一与有符号非线性倾斜

目标是把[分析侧的单切口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12/math_tools/handoffs/2026-12-12/temporal-tilt/KERNEL.md)接到有界后验。第一式与主控的 strip-tilt59 共享，第二、三式允许有符号且只在高斯二范数内可积的读数。在期望内逐端扣款，后面只用真实原场的平均费用。

## 1　时间规与闭迹

普通 \(N\ge2\) 层热圆，任选真实时间键沿开弧 \(j=0,\dots,k-1\) 作共同平行移动，\(k<N\)。终端不等于初端。对规范不变的量可在任意 \(N\) 个切口上操作。实坐标取矩阵表示的归一 Frobenius 内积，\(X\) 为全片空间边的直和，电核 \(K(X,Y)=e^{\beta X\cdot Y}\)，边常数可统一恢复。\(W\) 为实际磁权，\(P\) 为顶点 Haar 平均，\(T_b=W^{1/2}K W^{1/2}\)，\(T=PT_bP\)。\(P\) 与 \(T_b\) 交换。以下同一律均以 \({\rm Tr}\,T^N\) 归一。

每个活动切口各取两份特征 \(a_X,b_X\)。若两同侧核绝对值逐点不超过 \(K\)，异侧核非负且逐点不小于 \(K e^{L(X,Y)}\)，则
\[
 \log E\exp\sum_j L_j(X_j,X_{j+1})
 \ \le\ \begin{cases}
 0 &\text{逐端规范不变},\\
 (k/N)\log{\cal R}_N &\text{同一真实开弧的平行框},
 \end{cases}\quad
 {\cal R}_N={\operatorname{Tr}T_b^N\over\operatorname{Tr}T^N}.        \tag{4}
\]
第一行要求 \(L\) 在两端各自独立的顶点规变下不变。把同一双侧 Gauss 投影作用于三个核，加回两侧磁权，点态绝对支配保留在 \(T\) 上。第二行不投活动边，补弧保留 \(T^{N-k}\)。将与磁权及相应投影合成的特征算子记 \(A,B\)。同侧各自 \(N\) 次迹展开闭链逐项取绝对值，给出
\(\|A^*B\|_N\le\|A\|_{2N}\|B\|_{2N}\le\|T\|_N\)
或 \(\|T_b\|_N\)。异侧逐点支配先在原圆积分，后用 \(N\) 因子 Schatten Hölder。未投影比的幂为 \(k/N\)。这里使用连续有限范数核或可测特征的 Hilbert–Schmidt 分解，后者直接由有限对角积分及 Fubini 得到闭迹公式。没有将逐点支配改成 Loewner 序。

## 2　非线性指数半核

写 \(E_X h=E_\xi h(X+\xi/\sqrt\beta)\)，\(\xi\) 为环境标准高斯。给定实 \(g\)，\(\bar g(X)=E_Xg\)，\(m_\pm(X)=E_X e^{\pm(g-\bar g(X))}\)，假定两者有限。以独立变量 \(z\sim N(0,I)\) 定义
\[
 v_X=e^{\sqrt\beta X\cdot z-\beta|X|^2/2},\qquad
 a_X=v_X{e^{(\bar g(X)-g(z/\sqrt\beta-X))/2}\over\sqrt{m_-(X)}},
 \quad
 b_X=v_X{e^{(g(z/\sqrt\beta-X)-\bar g(X))/2}\over\sqrt{m_+(X)}} .
\]
按 \(v_Xv_Y/K(X,Y)\) 改权后，\(z/\sqrt\beta=X+Y+\xi/\sqrt\beta\)。第一半的随机项因而读取加噪的 \(Y\)，第二半读取加噪的 \(X\)，两边共用同一 \(\xi\)。同侧用 Cauchy，两个分母相乘正好消去。异侧给 (4) 中可用的
\[
 L=\bar g(X)-\bar g(Y)-\tfrac12\log m_-(X)-\tfrac12\log m_+(Y)
      +J_g(X,Y),                                                     \tag{5}
\]
\[
 J_g=\log E_\xi\exp\!\left({g(X+\xi/\sqrt\beta)-\bar g(X)
                    -g(Y+\xi/\sqrt\beta)+\bar g(Y)\over2}\right)\ge0.
\]
可丢掉 \(J_g\)。保留时须在同一平行框中结算，或另外验证它逐端规范不变。对线性 \(g\) 此项为零。若 \(g\) 是环境 Lipschitz，\(\log m_\pm\le{\rm Lip}(g)^2/(2\beta)\)。对 \(g(X+B_t/\sqrt\beta)\) 的末值作 Brownian 条件平均，鞅二次变差由梯度收缩控制在 \({\rm Lip}(g)^2/\beta\)，指数鞅即证。无须按支架着色，必须用整组带符号和的 Lipschitz 常数。

## 3　直接放一个有符号的二次可积函数

让 \(w\) 为实可测函数，\(F(X)=E_Xw>0,\ d(X)=E_X w^2-F(X)^2<\infty\)。\(w\) 可以变号。取
\[
       a_X=v_X,\qquad b_X=v_X{w(z/\sqrt\beta-X)\over\sqrt{E_X w^2}} .
\]
同侧 Cauchy 仍成立，异侧恰为 \(K F(X)/\sqrt{E_Y w^2}\)。故
\[
             L=\log F(X)-\log F(Y)
                   -\tfrac12\log(1+d(Y)/F(Y)^2).                   \tag{6}
\]
相反朝向交换 \(X,Y\)。单侧可直接使用全片任意实函数的正高斯均值。若给群上的正多项式指定了环境延拓 \(F\)，可用有限多项式 \(w=\exp(-\Delta_{\rm amb}/(2\beta))F\)。这里指数是有限 Taylor 和。任意两种选择的费用可大不相同。

## 4　同时保留正反两端的符号

取实 \(w\)，\(|F|=|E_Xw|\le1\)，\(w\) 不必有界。令
\[
 w_X(z)=v_X(z)w(z/\sqrt\beta-X),\qquad
 D_X=v_X\otimes\big(w(X+\xi/\sqrt\beta)-F(X)\big).
\]
\(D_X\) 的高斯坐标 \(\xi\) 与 \(z\) 分离。两次点积中出现**同一**协方差
\[
 \langle w_X,w_Y\rangle=K\,[F(X)F(Y)+\Gamma(X,Y)],\quad
 \langle D_X,D_Y\rangle=K\Gamma(X,Y),\quad
 \Gamma=\mathrm{Cov}_\xi(w(X+\xi/\sqrt\beta),w(Y+\xi/\sqrt\beta)).
\]
\(\Gamma(X,X)=d(X)\)。对实 \(|u|<1\)，取
\[
 a_X={(v_X-u w_X)\oplus uD_X\over
         \sqrt{(1-uF(X))^2+2u^2 d(X)}},\qquad
 b_X={(v_X+u w_X)\oplus uD_X\over
         \sqrt{(1+uF(X))^2+2u^2 d(X)}}.
\]
异侧导数协方差恰消掉，同侧多出两份协方差，按 Cauchy 得 (4)。写 \(\ell_u(x)=2\operatorname{artanh}(ux)\)，则精确可取
\[
 \begin{split}
 L={}&\ell_u(F(X))-\ell_u(F(Y))\\
 &-\tfrac12\log\!\left(1+{2u^2d(X)\over(1-uF(X))^2}\right)
  -\tfrac12\log\!\left(1+{2u^2d(Y)\over(1+uF(Y))^2}\right).          \tag{7}
 \end{split}
\]
\(F,d\) 规范不变时直接用普通圆。各不共边的词用特征张量积。其余边用未改的 \(v_X\)。同切口多把共边词要先合成一个 \(w\)，或者分色。不能将共边的多个特征各自乘一份完整电核。

当 \(w\) 为多项式，Hermite 正交给
\(d(X)=\sum_{\nu\ne0}|\partial^\nu F(X)|^2/(\nu!\beta^{|\nu|})\)，重复边的高阶项都在内。一般二次可积时上面直接算条件方差，避免逆热算子的定义域问题。非负且有界的后验均值可用 (5)，有符号逆多项式只要求 (6) 或 (7)。
