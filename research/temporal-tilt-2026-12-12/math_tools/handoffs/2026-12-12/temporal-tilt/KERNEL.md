# 单切口的指数矩，完整规范投影与热迹

这一节直接用原四维 Wilson 作用。给定任意空间平移表，先验证每个试词使用的空间链接集两两不交。允许共顶点、共磁面和任意空间磁耦合。每一项是同片的实标量多项式，在规范群上不变。时向传播的步数是整数，以下没有把粗化律当作新的 Wilson 律。

## 1. 原作用上的量

固定紧矩阵群 \(G\)，取幺正表示 \(g\mapsto U(g)\)，用
\(\langle X,Y\rangle=\operatorname{Re}\operatorname{tr}(X^\dagger Y)/d\) 把表示放在实欧氏单位球面。可将实坐标限制在一个保持群乘法作用的线性子空间中，例如 \(SU(2)\) 的四元数。所有偏导均按这套度量的正交归一坐标计算。单个实多项式 \(F\) 的**延拓也要指定**，要求 \(|F|\le1\) 只在群构型上成立。定义
\[
 d_F(X)=\sum_{\nu\ne0}
  {\beta^{-|\nu|}\over\nu!}\,|\partial^\nu F(X)|^2,\qquad
 D_F=\sup_{X\in G^S}d_F(X).                                       \tag{1}
\]
\(S\) 为词支架，\(\nu\) 遍历所有实坐标的多指标，包含同边的重复偏导。取原时间耦合 \(\beta>0\)。求导后才限制到群。这里 \(D_F\) 是费用，后文的 \(D\) 是另一项反射平方。

在普通 \(N\) 层热圆上，\(X_j\) 是第 \(j\) 片的全部空间链接。取上述不共边的 \(F_1,\ldots,F_M\)，实 \(u_i\in(-1,1)\)，记
\[
 L(X)=\sum_i\log{1+u_i F_i(X)\over1-u_i F_i(X)},\qquad
 c_i={2u_i^2 D_{F_i}\over(1-|u_i|)^2}.
\]
则对 \(0\le k\le N\) 有
\[
 \boxed{\displaystyle
  \log E\,e^{L(X_0)-L(X_k)}
              \le \min(k,N-k)\sum_i\log(1+c_i).}                  \tag{2}
\]
期望使用同一未改动的普通圆。费用随真实位移增长，不乘热圆总长。静态条件分离或混合性均非前提。固定有限空间先令 \(N\to\infty\) 也成立。

## 2. 两个半核

只取一个支架，\(K(X,Y)=\exp(\beta X\cdot Y)\)，略去正的边常数。记
\(\Gamma_F(X,Y)=\sum_{\nu\ne0}\beta^{-|\nu|}\partial^\nu F(X)\partial^\nu F(Y)/\nu!\)。
以下是有限多项式和整函数的恒等式。令
\[
 v_X(z)=\exp(\sqrt\beta\,z\cdot X-\beta|X|^2/2),\quad
 w_X=F(\beta^{-1}\partial_X)v_X,\qquad z\sim N(0,I).
\]
在实高斯二范数内
\[
 \langle v_X,v_Y\rangle=K,\quad
 \langle w_X,v_Y\rangle=K F(Y),\quad
 \langle w_X,w_Y\rangle=K\,[F(X)F(Y)+\Gamma_F(X,Y)] .             \tag{3}
\]
第一式为高斯积分，第二式对第一式求导。为得第三式，对两个变量分别作 \(X\to X+s/\beta,Y\to Y+t/\beta\)，除回 \(K\)，得
\(\exp(s\cdot Y+t\cdot X+s\cdot t/\beta)\)。分别施 \(F(\partial_s)\) 和 \(F(\partial_t)\) 再取零，即有全部 \(\nu!\)。多项式阶有限，邻域内的高斯可积上界允许求导。

\(K\Gamma_F\) 是正半定核，取特征向量
\(d_X=v_X\otimes(\partial^\nu F(X)/\sqrt{\nu!\,\beta^{|\nu|}})_{\nu\ne0}\)。
同一个附加分量放在两个半核的同一侧，
\[
  a_X={ (v_X-u w_X)\oplus u d_X\over 1-u F(X)},\qquad
  b_X={ (v_X+u w_X)\oplus u d_X\over 1+u F(X)} .
\]
于是
\[
\begin{split}
 \langle a_X,b_Y\rangle/K
       &= {1+u F(X)\over1-u F(X)}
                          {1-u F(Y)\over1+u F(Y)},\\
 \langle a_X,a_Y\rangle/K
       &=1+{2u^2\Gamma_F(X,Y)\over(1-u F(X))(1-u F(Y))}.
\end{split}                                                       \tag{4}
\]
\(b,b\) 将 \(u\) 换号。异侧交叉中的导数项被抵消，两个同侧成本都含因子二。用 \(|\Gamma_F(X,Y)|\le\sqrt{d_F(X)d_F(Y)}\) 逐点控制两个同侧核的**绝对值**。不能将它们逐点替换视为 Loewner 比较。

## 3. 整圆上的付款

未投影的电卷积 \(K_{\rm all}\) 是所有空间边核的积。各支架的半核张量相乘，未使用的边用 \(v\)。将它们看作从片上 \(L^2\) 送入特征空间的积分算子 \(A_0,B_0\)。恢复原电核的正标量后，
\[
 A_0^*B_0=e^L K_{\rm all} e^{-L},\qquad
 |A_0^*A_0|_{\rm entry},\ |B_0^*B_0|_{\rm entry}
                       \le K_{\rm all}\prod_i(1+c_i).
\]
记 \(P\) 为站点 Gauss 平均，\(W\) 为空间磁权。原转移为
\(T=W^{1/2} P K_{\rm all} P W^{1/2}\)。
因为 \(L,W\) 规范不变，令 \(A=A_0 P W^{1/2}\)，\(B=B_0 P W^{1/2}\)，得
\[
 A^*B=e^L T e^{-L},\qquad
  |A^*A|_{\rm entry},\ |B^*B|_{\rm entry}\le C T,
       \qquad C=\prod_i(1+c_i).                                  \tag{5}
\]
这里投影是正概率平均，毋须假设每个未投影的半核规范不变。保留全部中心扇区。加带符号的中心或旋转权时不直接沿用。

所有原格积分核连续，\(A,B\) 为 Hilbert–Schmidt 算子。整数 \(N\ge2\)，沿闭链逐项取绝对值，得
\(\operatorname{Tr}(A^*A)^N,\operatorname{Tr}(B^*B)^N\le C^N\operatorname{Tr} T^N\)。
对 Schatten 范数两次用 Hölder，
\[
 \|e^L T e^{-L}\|_N\le\|A\|_{2N}\|B\|_{2N}\le C\|T\|_N ,
 \qquad
 { \operatorname{Tr}[(e^L T e^{-L})^kT^{N-k}]\over\operatorname{Tr}T^N}
 \le C^k.                                                       \tag{6}
\]
左比值恰为 (2) 的原期望。换用补弧并将 \(u_i\) 全部换号即可取小。没有用算子范数冒充热范数，也没有用其他长度的配分函数。逐步扩大时间表时，若每个单步上另有可用的不共边组及单独 \(L_j\)，同一证明给
\(\log E e^{\sum_j(L_j(X_j)-L_j(X_{j+1}))}\le\sum_{j,i}\log(1+c_{ji})\)。
只有同一 \(L\) 连用时才会消去中间项。

**保留真实原场的改写。** 可先对每项的环境多项式作顶点规范平均，群上原值不变。顶点作用在环境坐标上正交，完整导数张量按阶正交变化，Jensen 保证 \(D_F\) 不增。此后 \(d_F\) 也规范不变。令
\[
 G_\pm(X)=\prod_i\left(1+{2u_i^2 d_{F_i}(X)\over(1\pm u_i F_i(X))^2}\right).
\]
由 (4) 和二元向量 Cauchy，同侧绝对值分别由
\(G_\pm(X)^{1/2}T(X,Y)G_\pm(Y)^{1/2}\) 支配。再用 (6) 的两次 Hölder 可将 (2) 的上端换为
\[
 { \min(k,N-k)\over 2N}
    \sum_{\pm} \log E\prod_{j=0}^{N-1}G_\pm(X_j).                 \tag{7}
\]
这两项四维真实压力可比一致最大值更省。要保留乘积的指数矩，不能直接换成 \(E\,d_F\)。若每个 \(G_\pm\) 都有确定性下端，(7) 本身也会有成本下端。见 [LOOPS](LOOPS.md)。

## 4. 可复算范围

[check.py](check.py) 在有限 Abel 群和非交换四元数群上分别保留 Gauss 投影、磁权和整圈，直接核验了交叉因子、两个同侧的逐点约束及热比值。复算只是符号和归一诊断。上面的有限格证明不靠数值误差或群的阶数。它给真实 Wilson 的时间差压力上端，尚未给短圆热熵本身的上端。
