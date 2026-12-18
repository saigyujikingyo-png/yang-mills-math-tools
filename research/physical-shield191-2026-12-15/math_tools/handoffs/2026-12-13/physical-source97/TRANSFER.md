# 两条空弧的全带生成

仍用 [FLOOR](FLOOR.md) 的 \(r_\epsilon,P,S\)。以下每一步在同一只原圆上进行。
设 \(R\) 为周长，格距为 \(a\)，\(T_s=T^{s/a}\) 是正的对称 Gauss 转移，
按时间方向积分全部时间边。所有时长都按格距的整数倍选取。
单步的空间磁面权在两个端点各分一半，片的底测度是积 Haar 概率 \(\lambda\)。
记 \(K_R=\operatorname{Tr}T_R\)。

## 1　厚带本身就是两对端点的问题

顺着圆走过厚带 \(X\) 的首尾 \(x_0,x_1\)，宽 \(w_X\)，再过长 \(b\)
的空弧，接厚带 \(Y\) 的首尾 \(y_0,y_1\)，宽 \(w_Y\)，再过长 \(d\) 的空弧。
故 \(R=w_X+b+w_Y+d\)。两带包含本带的所有空间边和带内的时间边。
令 \(\sigma_X,\sigma_Y\) 为各自开带的未归一测度，用与 \(T\) 相同的端点半权约定。
逐面拆分并积分空弧得
\[
 P=\sigma_X\sigma_Y\,T_b(x_1,y_0)T_d(x_0,y_1)/K_R,\qquad
 \ell=\log\frac{dP}{d(P_X\otimes P_Y)}
 =\log\frac{K_R\,T_b(x_1,y_0)T_d(x_0,y_1)}
    {T_{R-w_X}(x_0,x_1)T_{R-w_Y}(y_0,y_1)}.                       \tag{24}
\]
例如 \(P_X=\sigma_X T_{R-w_X}(x_0,x_1)/K_R\)，由沿另三段的卷积给出。
带宽为零时首尾是一片，取 \(\sigma_X=\lambda\) 或 \(\sigma_Y=\lambda\) 即可。
这些式子也说明，给定四个端点后，剩余带内变量由各自的开带条件律独立恢复。
投影、恢复都是本地概率核，总变差不增。因此全带与这四片按原两栏划分的
\(r_\epsilon\) 对每个误差**精确相等**。只读厚带的可测报告，则其项数不增。
若原问题的厚带读取还包括某些跨界边，可以先把相应边纳入带宽，再重算两个空距。

在不附加相选择或其他非局部条件的原圆上，片边缘和任意两片联合律为
\[
 \pi(x)=T_R(x,x)/K_R,\qquad
 P_s(x,y)=T_s(x,y)T_{R-s}(y,x)/K_R,\qquad 0<s<R .                  \tag{25}
\]
密度分别相对于 \(\lambda,\lambda^{\otimes 2}\)。
记 \({\cal H}=L^2_0(\pi)\)，\(C_s\) 为 \({\cal H}\) 上相应条件期望算子，
即 \(\langle h,C_s k\rangle=E_{P_s}h(x)k(y)\)。
设 \(C_0=I\)，有 \(C_s=C_{R-s}\)，\(0\le C_s\le I\)。
收缩由条件期望给出，正性由 (25) 两个正半定核逐点相乘给出。
连续正半定可用小球逼近点质量，再作有限矩阵 Schur 积，最后积分验证。

## 2　只算单弧的上界

令 \(\mathcal L_s\) 为 (8) 的去均值逐点对数，用物理时长下标。
在任意固定的有限 Wilson 格上它为迹类。确实，紧矩阵群是有限维紧李群。
核及其对数在两端光滑，正下界在该格可用。取有限张坐标图和光滑单位分解，
分别在两侧局部化，延拓为坐标环面上的光滑函数。每块的双重傅里叶系数绝对可和，
由任意多阶分部积分即得。各个指数函数在图内延拓为零时的单侧二范数至多一。
这给出绝对可和的秩一展开，去均值是二范收缩。**这个存在性证明没有均匀常数。**

记非零本征对为 \((\lambda_{sj},u_{sj})\)，用实正交归一系。
定义
\[
 q_{sj}=\langle u_{sj},C_s u_{sj}\rangle\in[0,1],\qquad
 {\cal B}_s=\frac12\sum_j\log\!\left(
  1+2|\lambda_{sj}|(1+\operatorname{sgn}(\lambda_{sj})q_{sj})\right).
\]
对任意 \(0<\delta<1/2\) 得到
\[
 \boxed{\quad
 \log r_{2\delta}(P)
    \le 1+\log\frac1{2\delta^2}+\frac{{\cal B}_b+{\cal B}_d}{\delta},
 \qquad
 {\cal B}_s\le\tfrac12\sum_j\log(1+4|\lambda_{sj}|)
                    \le 2\|\mathcal L_s\|_{\mathcal S_1} .
 \quad}                                                            \tag{26}
\]
证明只需在 (24) 去掉单侧项。对 \(b\) 弧取
\(f_{bj}=\sqrt{|\lambda_{bj}|}\,u_{bj}(x_1)\)，
\(g_{bj}=\operatorname{sgn}(\lambda_{bj})\sqrt{|\lambda_{bj}|}\,u_{bj}(y_0)\)。
对 \(d\) 弧取 \(x_0,y_1\)。两列拼接即 (1)，相应的 \(B\) 正是两份
\({\cal B}\) 之和，因为每个坐标的真实平方平均只涉及该弧的两个端点。
代 (4) 并向上取整即得。无需让两条弧独立，也未把 \(b\) 改成 \(b/2\)。
若 \({\cal B}_b+{\cal B}_d\to0\)，还可直接用数据处理
\(I(X:Y)\le I(Z:X,Y)\) 及 Pinsker 不等式，得一项误差至多
\(\sqrt{({\cal B}_b+{\cal B}_d)/2}\)。

## 3　保留两条空弧之间的相关

以下给只用单弧数据合并全部奇异值的公式。定义
\[
 A_X(h,k)=h(x_1)+k(x_0),\quad A_Y(h,k)=h(y_0)+k(y_1),\quad
 G_X=A_X^*A_X=
   \begin{pmatrix}I&C_{w_X}\\ C_{w_X}&I\end{pmatrix},\qquad
 G_Y=\begin{pmatrix}I&C_{w_Y}\\ C_{w_Y}&I\end{pmatrix}.
\]
两个 \(A\) 分别从 \({\cal H}^{\oplus2}\) 到两带的零均值二范空间。
记 \({\cal C}_{XY}\) 为从 \(Y\) 到 \(X\) 的真条件期望。直接由 (25) 得
\[
 J=A_X^* {\cal C}_{XY} A_Y
 =\begin{pmatrix} C_b&C_{b+w_Y}\\ C_{b+w_X}&C_d \end{pmatrix}.
\]
由 (24) 可见 (6) 的整表核为 \(D=A_X\operatorname{diag}(\mathcal L_b,\mathcal L_d)A_Y^*\)。
对 \(A_X=U_X G_X^{1/2},A_Y=U_Y G_Y^{1/2}\) 作极分解，得到
\[
 D=U_X W U_Y^*,\qquad
 W=G_X^{1/2}\operatorname{diag}(\mathcal L_b,\mathcal L_d)G_Y^{1/2}.   \tag{27}
\]
非零奇异值相同。设 \(W=\sum s_j h_j\otimes k_j\)，取正奇异值，
则经 \(U_X,U_Y\) 送往两端仍为正交归一系。写
\[
 q_{ij}=\langle U_Xh_i,{\cal C}_{XY}U_Yk_j\rangle
 =\lim_{\eta\downarrow0}\langle h_i,
 (G_X+\eta I)^{-1/2} J (G_Y+\eta I)^{-1/2}k_j\rangle .
\]
极限成立，因为 \(A_X(G_X+\eta I)^{-1/2}\to U_X\) 强收敛，另一栏同理。
这也容许宽度为零时的奇异 \(G_X,G_Y\)。
在 (4) 中可直接按下式使用 \(B_*\)，它来自合并后的那一套高斯系数，
\[
 \Sigma_{ij}=2s_i{\bf1}_{i=j}+\sqrt{s_i s_j}(q_{ij}+q_{ji}),\qquad
 B_*=\tfrac12\sup_n\log\det(I+\Sigma_{1:n,1:n}).                     \tag{28}
\]
这是 \(m_j=\sqrt{s_j}[(U_Xh_j)(X)+(U_Yk_j)(Y)]\) 的真协方差。
所有输入都只读若干单片上的算子。没有同时对角化 \(C_s,\mathcal L_t\) 的假设。
(6) 保证合并后平均平方最优。(26)、(28) 两个信息上端可逐盒取较小者。

## 4　不对角化时的桥表示

令 \((U h)(x,x')=(h(x)-h(x'))/\sqrt2\)，把 \({\cal H}\) 等距送入
\(L^2(\pi^{\otimes2})\)。则 \(U\mathcal L_s U^*\) 的核为
\[
 \tfrac12\log\frac{T_s(x,y)T_s(x',y')}{T_s(x,y')T_s(x',y)}.          \tag{29}
\]
取 \(s\ge2a\)。给定切开的空弧内部所有边 \(\omega\) 后，
去掉两片磁半权的剩余密度写成
\(\exp\{A(x,\omega)+B(y,\omega)\}\,d\Lambda(\omega)\)。
首末两层电面各归一端，其余面权放入有限测度 \(\Lambda\)。
设 \(\Delta A=A(x)-A(x'),\Delta B=B(y)-B(y')\)。
用 \(A(x')+u\Delta A+B(y')+v\Delta B\) 加权并归一，得内桥期望 \(E_{u,v}\)。
直接对归一因子的对数作两次微分再积分，(29) 等于
\[
       \tfrac12\int_0^1\!\int_0^1
                 \operatorname{Cov}_{u,v}(\Delta A,\Delta B)\,du\,dv. \tag{30}
\]
微分合法，因为固定有限格上一切面能量有界。
例如按空间区域拆成 \(\Delta A_i,\Delta B_j\)。若每个
\(K_{ij}^{u,v}=\operatorname{Cov}_{u,v}(\Delta A_i,\Delta B_j)\)
看成从 \((y,y')\) 到 \((x,x')\) 的核，其迹范数和可控，则
\[
 \|\mathcal L_s\|_{\mathcal S_1}\le
    \tfrac12\sum_{i,j}\int_{[0,1]^2}\|K_{ij}^{u,v}\|_{\mathcal S_1}\,du\,dv . \tag{31}
\]
四个端点始终在同一份插值桥中。右边也可用显式可分离展开的二范乘积和上控。
只知数值协方差点态小给 Hilbert–Schmidt 控制，通常还差迹范数所需的求和。
[小裸参数证明](TUBE.md) 直接在对数中作连通展开，避免了这一损失。

## 5　上游需要哪种统一性

若沿原提取能在 \(b=C\log R+O(1)\) 且实际长弧 \(d\) 上使
\({\cal B}_b+{\cal B}_d\le R^{\alpha+o(1)}\)，\(\alpha\ge0\)，
则取 \(\delta\to0\) 的倒数次多项式，(26) 即给同指数的原圆全带上端。
例如 (31) 中首端若只有 \(R^{3+o(1)}\) 个**物理**区域，
且每区对所有末区的积分迹范数和至多 \(R^{o(1)}e^{-m s}\)，
\(d\ge b\)，便可取 \(\alpha=\max(0,3-Cm)\)。
这里是可追问的估计，格点数 \((R/a)^3\) 不能直接充当物理区数。
裸参数随细化变动时，本卷还没有上述统一估计。

若上游另在每个能激发 \(0<E<g\) 的相上证明固定小误差的
\(\log r_\epsilon\ge R^{3-Cg-o(1)}\)，且只在 \(Cg<3/2\) 有效，
那么对同一提取、同一源或其本地报告，比较两端可排除
\(0<g<\min\{3/2,3-\alpha\}/C\)，前提是 \(\alpha<3\)。
这一步要用到低窗源在**未改律的原圆两栏**上可读，或另有足够强的转移论证。
直接换成任意事后条件化的相律时，(24) 未必仍成立。
若能对任意中间 \(C'\le C\) 另证同一 \(m\) 的物理区估计，
可选 \(C'\) 足够小作比较，排除一切 \(g<m\)。此处不预设这些上游输入。
