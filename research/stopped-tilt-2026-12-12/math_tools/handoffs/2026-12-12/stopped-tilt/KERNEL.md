# 真实电核可在一个端点单独停用校正

以下在普通四维 Wilson 原格上证明。取紧矩阵群的幺正表示，时间耦合 \(\beta>0\)，任意正的空间磁权。包括 Gauss 平均、所有中心扇区和真实 \(N\ge2\) 层原圆的单一归一。时间差跨 \(k\le N/2\) 格，另一方向可沿补弧处理。

## 1　两个依场而变的半核

把表示按实归一迹内积放在欧氏单位球面，允许取保持双边作用的实线性子空间。取 \(M\) 个同时刻的实规范不变空间词 \(F_i\)，各自的链接集两两不交，允许共顶点及共作用面。在群上 \(|F_i|\le1\)。先指定它在环境空间的一个多项式延拓，并对空间顶点作规范平均。此平均保持链接集且不改群上读数。以下导数用正交归一实坐标，多指标涵盖同边的重复导数。

暂略 \(i\)，令
\[
 K(X,Y)=e^{\beta X\cdot Y},\qquad
 \Gamma(X,Y)=\sum_{\nu\ne0}\frac{\partial^\nu F(X)\,\partial^\nu F(Y)}
                                      {\nu!\,\beta^{|\nu|}},
 \qquad d(X)=\Gamma(X,X).
\]
坐标表示整个支架，原电核为各边核之积。规范作用正交，故 \(d\) 规范不变。定义 \(v_X(z)=e^{\sqrt\beta z\cdot X-\beta|X|^2/2}\)，\(z\) 标准实高斯。
\(w_X=F(\beta^{-1}\partial_X)v_X\)。令 \(l_X\) 为 \(v_X\) 张量乘归一后的非零导数列。直接对高斯核求导得
\[
 \langle v_X,v_Y\rangle=K,\quad \langle w_X,v_Y\rangle=K F(Y),
 \quad\langle w_X,w_Y\rangle=K(F(X)F(Y)+\Gamma(X,Y)),\quad
 \langle l_X,l_Y\rangle=K\Gamma(X,Y).
\]
多指标阶乘来自
\(K(X+s/\beta,Y+t/\beta)/K(X,Y)=e^{s\cdot Y+t\cdot X+s\cdot t/\beta}\)。
[常系数版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12/math_tools/handoffs/2026-12-12/temporal-tilt/KERNEL.md)以一致导数上端或全圆压力付费。

对 \(|s|\le1\) 写 \(u=s/4\)，令
\[
 b=\log\frac{1+|u|}{1-|u|},\qquad
 c_0(d)=\tfrac12\log\left(1+\frac{2u^2d}{(1-|u|)^2}\right),
 \qquad c_s(d)=\min(c_0(d),2b).
\]
在单端 \(X\) 读到 \(c_0(d(X))\le2b\) 时令 \((\xi_X,r_X)=(u,c_0(d(X)))\)，否则取 \((0,b)\)。后一种情形称为停用。若 \(u\ne0\)，保留条件等价于
\[
             d(X)\le \frac{4(1+u^2)}{|u|(1-|u|)^2}.             \tag{1}
\]
定义
\[
 a_X=e^{-r_X}\frac{(v_X-\xi_X w_X)\oplus \xi_X l_X}{1-\xi_X F(X)},\qquad
 b_X=e^{-r_X}\frac{(v_X+\xi_X w_X)\oplus \xi_X l_X}{1+\xi_X F(X)} .
\]
每个特征向量只读本端。令 \(\ell_s(X)=\log[(1+uF(X))/(1-uF(X))]\)。有
\[
 \begin{split}
 |\langle a_X,a_Y\rangle|,\ |\langle b_X,b_Y\rangle|&\le K(X,Y),\\
 \langle a_X,b_Y\rangle&\ge
 K(X,Y)e^{\ell_s(X)-\ell_s(Y)-c_s(d(X))-c_s(d(Y))}.             \tag{2}
 \end{split}
\]

**核对。** 去掉 \(K e^{-r_X-r_Y}\) 后，异侧核为
\[
     \frac{(1+\xi_Y F(X))(1-\xi_X F(Y))}
          {(1-\xi_X F(X))(1+\xi_Y F(Y))}.
\]
两端均保留时是完整的指数比。停用一端会少一个至多为 \(e^b\) 的因子，另收归一 \(b\)。两端均停用时按两份收。导数交叉 \(\Gamma\) 在异侧精确消去。

同侧以 \(a,a\) 为例，去掉同一正因子后为
\[
     \frac{(1-\xi_X F(Y))(1-\xi_Y F(X))+2\xi_X\xi_Y\Gamma(X,Y)}
          {(1-\xi_X F(X))(1-\xi_Y F(Y))}.
\]
两端均保留时，用 \(|\Gamma|\le\sqrt{d(X)d(Y)}\) 和
\(1+ab\le\sqrt{(1+a^2)(1+b^2)}\) 控制绝对值。仅停一端时第一项至多为 \(e^b\)，第二项为零。全停时第一项为一。将 \(u\) 换号即得 \(b,b\)。若只把 \(\xi\) 归零而抹去停用端归一，单停一端的第一项可达 \(5/3\)。随一对端点的联合信息临时选择 \(\xi\) 也失去这里的特征分解。

## 2　同一真实圆的指数比较

原空间片为 \(X_j\)，\(V_i=(F_i(X_0)-F_i(X_k))/2\)。设 \(0<\lambda\le1,\ |s_i|\le\lambda\)，并定义
\[
 \psi_\lambda(d)=c_\lambda(d)/\lambda
        \le\min(\lambda d/9,16/15),\qquad
 D_\lambda=\frac1M\sum_{i=1}^M\sum_{j=0}^{k-1}
     [\psi_\lambda(d_i(X_j))+\psi_\lambda(d_i(X_{j+1}))].
\]
\(c_\lambda\) 在上一定义中取 \(u=\lambda/4\)，\(c_s\) 随 \(|s|\) 非减。上端用 \(\log(1+x)\le x\) 和 \(\operatorname{artanh} x\le x/(1-x^2)\)。原圆律下
\[
 \boxed{E\exp\left\{\sum_i s_i V_i
             -\lambda\sum_i s_i^2/45-\lambda M D_\lambda\right\}\le1.}       \tag{3}
\]

证明时各支架的两个向量分别张量相乘，余边用 \(v\)，再加回电核的标量。所得积分算子各在输入端乘 \(P W^{1/2}\)，\(P\) 为整片站点 Gauss 平均，\(W\) 为空间磁权，记成 \(A,B\)。原转移为 \(T=W^{1/2}P K_{\rm all}P W^{1/2}\)。式 (2) 经正平均仍成立，因为 \(\ell_s,c_s(d)\) 规范不变。按核逐点取绝对值，
\[
 |A^*A|_{\rm entry},|B^*B|_{\rm entry}\le T .
\]
有限格的特征向量有界可测，停用界处不需连续。各半核均为 Hilbert–Schmidt 算子。对 \(N\ge2\) 的循环乘积使用有界核的迹积分，得到
\(\operatorname{Tr}(A^*A)^N,\operatorname{Tr}(B^*B)^N\le\operatorname{Tr}T^N\)。
Schatten Hölder 给 \(\|A^*B\|_N\le\|T\|_N\)，从而
\[
 \operatorname{Tr}[(A^*B)^kT^{N-k}]\le\operatorname{Tr}T^N.
\]
左边逐因子用 (2) 的正下端。相同 \(\ell_{s_i}\) 沿路径相消，费用保留每一步两端的重数。
将两个末端的 \(2\operatorname{artanh}\) 换回线性式，每个 \(i\) 共付
\(4|u_i|^3/[3(1-u_i^2)]\le \lambda s_i^2/45\)。由此得 (3)。全过程中没有把原场改成按费用筛选后的场。

## 3　总费用再截一次

若用 \(\widehat D_\lambda=\min(D_\lambda,1)\) 代替 (3) 中的 \(D_\lambda\)，右端可取 2。原来 \(D_\lambda\le1\) 的那部分由 (3) 支付，其余部分用 \(\sum s_i V_i\le M\lambda\) 逐点控制。也可将 2 换为 \(1+\Pr(D_\lambda>1)\)。

给原路径 \(\Omega\) 的任意观测通道 \(Y\)，令 \(a_i(Y)=E[V_i\mid Y]\)，则
\[
 \boxed{
 (1-\lambda^2/45)\,\frac1M\sum_i E|a_i|^2
 \le \frac{I(\Omega;Y)+\log2}{M\lambda}
        + E\,\widehat D_\lambda .}                                \tag{4}
\]
先对固定 \(y\) 令 \(s_i=\lambda a_i(y)\)，在原路径律上用截断版 (3)。再在后验律对原律的相对熵变分不等式中取此检验函数，按 \(y\) 积分。线性项恰给 \(\lambda\sum E a_i^2\)。总费用不再含 \(y\)，所以用的是原路径期望。信息量无限时不等式平凡。若保留 \(E D_\lambda\)，直接用 (3) 可删 \(\log2\)。

这给出两个不同的节约。单端费用自动截至 \(2b\)，罕见的高阶导数不再以原值计价。总路径再截一次，允许一小部分完整场同时在大量层和位置超过上限。这里没有把每步平均错当作指数矩，也无随机停止时刻定理的额外前提。
