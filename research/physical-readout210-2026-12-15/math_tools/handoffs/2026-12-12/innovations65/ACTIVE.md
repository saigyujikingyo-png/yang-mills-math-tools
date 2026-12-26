# 原切口的规范轨道与条件方差

固定同一真实四维 Wilson 圆。写矩阵环境的实内积为
\(\langle A,B\rangle=\operatorname{Re}\operatorname{tr}(AB^*)/q\)，
\(q\) 为给定忠实酉表示的维数。用乘积概率 Haar 作参考，几何面逐张计
\(s_p=|I-U_p|^2/2\)，密度正比于 \(\exp(-\beta\sum_p s_p)\)。
本页每条式子都先在固定的有限格上证明。

## 1　两个原边界和一次观测

取顶点盒 \(D\) 及每轴各外扩一步的 \(D'\)。允许某轴已绕满且保持不动。以下用四维局部盒或全空间的时间带，时间带的**两端同时外扩**。外扩时未绕满的各轴还须留出外弧。两端均在 \(D\) 内的边组成内场，余边组成外场。矩形盒的每一张跨界面上恰有一条内边。记其值为 \(A_p\)，同端点、同方向的三条外边积为 \(B_p\)。令
\[
       X=\text{这些内边的全表},\quad
       X'=\text{下一盒的相应全表},\qquad W_p=A_p+B_p .
\]
同一条内边在 \(X\) 只记一次，\(W\) 逐面记。\(X'\) 只读外场。取只读内场的实源 \(F\)，\(|F|\le1,\ EF=0\)，设
\[
      f=E[F\mid X],\qquad f'=E[F\mid X'],\qquad
      u=Ef^2,\quad u'=E(f')^2.
\]
因为给 \(X\) 后所有跨界项只剩外场变量，\(E[f\mid X']=f'\)，
\(E[ff']=u'\le u\)。

在所有跨界面上用独立的环境标准 Brownian 运动 \(B_s^0\)，与原场独立，令
\[
               Y_s=sW+B_s^0,\qquad 0\le s\le\beta .                 \tag{A1}
\]
在 \(s=\beta\) 给定 \(Y_\beta=y\)，每张面的权和似然的含场部分为
\[
 e^{-\beta|A_p-B_p|^2/2}
 e^{\langle A_p+B_p,y_p\rangle-\beta|A_p+B_p|^2/2}
       =e^{-2\beta}e^{\langle A_p,y_p\rangle}e^{\langle B_p,y_p\rangle}.
\]
所以 \(f,f'\) 条件独立。这是 [SHELL (N1)](../innovations64/SHELL.md) 的同一切口。未对 \(s<\beta\) 作独立性假设，亦未在时间带上把两电缝的报告当成独立随机表。

## 2　只计能传到规范不变量的部分

设 \(K\) 是边界顶点的独立规范群，作用在 \(W_p\) 两个端点。对局部规范不变源，则 \((f,f',W)\) 的律在
\((f,f',kW)\) 下不变。证明只需将这组旋转延拓为原场规范变换，并用条件期望的唯一性。对时间带和空间支撑可缩的源，还可同时加入三个空间方向的平坦中心变换。各方向选穿过周期的一条对偶截面，所有正向过截面边都左乘同一中心元，截面可以避开源。每张面不变，两个前沿要用**同一**变换。这时 \(K\) 指扩大后的紧作用群。

写 \(O\) 为 \(W\) 的 \(K\)-轨道，条件均值
\[
 m(O,y)=\frac{\int_K kW\,e^{\langle y,kW\rangle}\,dk}
               {\int_K e^{\langle y,kW\rangle}\,dk},\qquad
 C_s(y)=\operatorname{Cov}\big(m(O,y)\mid Y_s=y\big),\qquad
 \lambda_s(y)=\|C_s(y)\|_{\rm op}.                                    \tag{A2}
\]
内积对全部面求和，\(dk\) 为概率 Haar。轨道上的平方范数固定，故分子分母可同时略去 \(\exp(-s|W|^2/2)\)。对任何有界 \(H=H(f,f')\)，给定 \(H,O\) 后，未观测的 \(W\) 仍按轨道 Haar 律分布。这可直接对任意检验函数作群平均得到。于是
\[
 \operatorname{Cov}(H,W\mid Y_s)
       =\operatorname{Cov}(H,m(O,Y_s)\mid Y_s),\qquad
 |\operatorname{Cov}(H,W\mid Y_s)|^2
       \le\lambda_s(Y_s)\operatorname{Var}(H\mid Y_s).                \tag{A3}
\]
\(C_s\) 为正半定矩阵，且
\(C_s\le\operatorname{Cov}(W\mid Y_s)\)。未观测时，两个端点可独立旋转，
\(m(O,0)_p=2P_{\rm triv}\)，其中 \(P_{\rm triv}\) 是表示的不变向量投影，故 \(C_0=0\)。这一步除掉的全部是给出轨道后仍在转动的条件方差。

## 3　精度积分和上尾

令 \(v_s=E\operatorname{Var}(H\mid Y_s)\)。观察至 \(s\) 的整条路径和只给 \(Y_s\) 产生同一后验，因为相对于零漂移路径，似然为
\(\exp(\langle W,Y_s\rangle-s|W|^2/2)\)。沿观测路径，\(h_s=E[H\mid Y_s]\) 是鞅，对 \(y\) 的梯度恰为 \(\operatorname{Cov}(H,W\mid Y_s)\)。用平方鞅的等距式，或直接对似然商用 Itô 公式，得
\[
                -v_s'=E|\operatorname{Cov}(H,W\mid Y_s)|^2 .        \tag{A4}
\]
在此 \(W,H\) 有界，导数和积分在各有限格合法。取 \(0<\delta\le1\)，定义
\[
 L_\delta(s)=\inf_{b\ge0}
       \left[b+\frac{E(\lambda_s(Y_s)-b)_+}{\delta}\right],\quad
       A_\delta=\int_0^\beta L_\delta(s)\,ds,\qquad r=e^{-A_\delta}.  \tag{A5}
\]
\(L_\delta\) 是最高 \(\delta\) 概率质量的平均值，有原子时按比例切分。若 \(|H|\le1\)，则点态条件方差至多一，故
\[
    -v_s'\le b v_s+E(\lambda_s-b)_+
           \le\max(v_s,\delta)\left[b+\delta^{-1}E(\lambda_s-b)_+\right].
\]
取下确界再用 \(\max(v_s,\delta)\le v_s+\delta\)，得
\[
                 v_\beta\ge(v_0+\delta)r-\delta .                   \tag{A6}
\]
若用确定上界 \(\lambda_s\le b(s)\)，可直接令 \(r=\exp(-\int b)\) 并在 (A6) 取 \(\delta=0\)。也可任取可测阈值 \(b(s)\) 用更精确的加性式
\[
 v_\beta\ge v_0 e^{-\int_0^\beta b(t)dt}
          -\int_0^\beta e^{-\int_s^\beta b(t)dt}E(\lambda_s-b(s))_+\,ds.
                                                                         \tag{A7}
\]
不能在 \(v_s\) 小于 \(\delta\) 后继续无代价地用相对速率 \(L_\delta\)。[核验与限制](LIMITS.md) 给出两态例子。

## 4　两侧合用的系数

若 \(u'>0\)，置
\[
          U=f/\sqrt u,\quad V=f'/\sqrt{u'},\quad
          \rho=E[UV]=\sqrt{u'/u},\quad H=\sqrt{u'}(U+V)/2 .
\]
有 \(|H|\le1\)，\(v_0=u'(1+\rho)/2\)。在终点记 \(\widehat U,\widehat V\) 为给 \(Y_\beta\) 的条件期望。两侧条件独立给
\[
   E[\widehat U\widehat V]=\rho,\qquad E(\widehat U+\widehat V)^2\ge4\rho,
   \qquad \frac{v_\beta}{v_0}\le\frac{1-\rho}{1+\rho}.
\]
因此
\[
 \boxed{\quad
      \log\frac{u}{u'}\ \ge\
           4\operatorname{artanh}
                    \left(\left[r-\frac{2\delta}{u'}\right]_+\right).
           \quad}                                                    \tag{A8}
\]
这里通过两个原边界投影的**和**来检验一次报告。分别对一侧应用数据处理会损失系数。[LIMITS](LIMITS.md) 的高斯例子在无尾误差时达到上述双曲函数的系数。整体乘以小常数可保持被测量有界，却不能让 (A6) 的相对误差自动消失。

(A2)–(A5) 仅含未插源的真实原律及独立噪声。\(f,f'\) 和谱窗均不参与这些量的定义。下一页 [物理限序](PHYSICAL.md) 利用 \(u'\) 在固定物理半径的下端，消除 (A8) 中的加性误差。
