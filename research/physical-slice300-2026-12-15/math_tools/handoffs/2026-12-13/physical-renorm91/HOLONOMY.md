# 固定物理方盒上正裸位移的热迹下端

本页只需在一个中间层有原样的核推前和活动上端。具体怎样在同一盒上取得该层，见 [截取时钟](SUFFIX.md)。无须全程转移的正性传到粗场。

## 1　精确假设

\(G\) 是十月 Gauge 所用的紧矩阵群，\(D=\dim_\mathbb R G>0\)。群距取 \(q(g^{-1}g')=\|g-g'\|_{\rm Frob}/\sqrt{\mathrm{repDim}}\)。用概率 Haar，在单位元邻域以颜色坐标 \(X\in\mathbb R^D\) 的指数为图，密度 \(j(X)=j_0(1+O(|X|)),\ j_0>0\)。这些事实由闭子群的局部指数图给出，参见 [FILL §1](../../2026-12-12/physical-rg83/FILL.md)。也可直接取 Lie 正交补 \(W\)，由局部逆函数定理将单位邻域唯一写作 \(\exp X\exp Y,\ Y\in W\)。若有群元素的 \(Y_k\ne0\) 趋零，则取 \(Y_k/|Y_k|\) 收敛子列及 \(\exp Y_k\) 的整数幂即得 \(W\) 中非零生成元，矛盾。局部左不变体积归一给出 Haar 密度。此处不要求 \(G\) 连通。十月 Gauge/Colors 的归一使
\[
 q(\exp X)=|X|+O(|X|^2),\quad
 \mathrm{curvature}(\exp X)=X+O(|X|^2),\quad O(g)=\operatorname{Ad}g
\]
中的 \(O(g)\) 为实正交阵，且随矩阵元 Lipschitz。

给定真实 Wilson 方盒，物理边长 \(R>0\) 固定，\(R\) 为 4 的倍数，原格距 \(1/d_N\)。按 [原局部核 (P7)](../../2026-12-12/physical-rg83/INPUT.md) 将场从 \(N\) 推到 \(m\)。假设随 \(h\to+\infty\)，
\[
 \begin{gathered}
 n=R d_m=(\log h)^{10+o(1)},\quad V=n^4,\quad
 X=x_m\asymp h,\quad \beta=\beta'_m\in [X/2,2X],\\
 y=2+\log b_m=O(1+\log\log\log h),\quad
 J_m+C_m+\sigma_m^{-1}+\lambda_m^{-1}\lesssim y,\\
 M=\exp[(\log\log X)^2],\quad t=X^{-1/2}M,\quad
 \delta=X^{-11/10},\quad w=\exp(-M^{1/5}),\quad \Lambda\le2M .
 \end{gathered}                                                        \tag{H1}
\]
\(C_m,\sigma_m,\lambda_m\) 分别是 paths、width、clip.linear。上方各步 \(L_i\ge3,\ J_{i+1}\le J_i+1\)。在层 \(m\) 有 [原活动 (P9)](../../2026-12-12/physical-rg83/INPUT.md) 及原路径预算、标量分离和逐点精确密度，价格按 (H1) 计。设 \(S^{\rm bare}(s;R,R,R)\) 为原格时间转移除以最高特征值后，时长 \(s\) 的迹的对数，含完整 Gauss。将证
\[
 \boxed{\displaystyle
 2S^{\rm bare}(R/2;R,R,R)-S^{\rm bare}(R;R,R,R)
 \ \ge\ (D/2-o(1))\log h .}                                       \tag{H2}
\]
特别 \(S^{\rm bare}(R/2;R,R,R)\ge(D/4-o(1))\log h\)。所有 \(o(1)\) 对满足上述统一上端的族一致，与还剩多少层无关。

## 2　无旗区的全局控制

将场无关常数去掉，粗场权记 \(e^{-\mathcal A}\mathcal G\)，积分为 \(Z\)。推前密度严格正。有旗时也有 \(|\mathcal G|\le e^{Vw}\)，由强制活动每点绝对和预算，放开所有互斥和库存条件即得。无旗时精确为 1。正则项绝对值至多 \(V\delta\)。带掩膜的原子在未被置零时每个面槽的颜色范数至多 \(t\)。在所有场上三次、四次、loop 总费用至多
\[
 V[\beta C_m(t^3+t^4)+\Lambda t^2]=o(1).
\]
此处 loop 没有 \(\beta\) 因子。clip 直接项至少为 \(\lambda_m\min(q^2,tq)\)，行平方非负，带符号通道只是重排全部面并可能逆向或共轭。对所有边 \(q\le(10X)^{-1}\) 的小球，所有面健康，行范数 \(O(C_m/X)\)，给 \(Z\ge\exp(-CV\log X)\)。和 [CELLS (P14)](../../2026-12-12/physical-rg83/CELLS.md) 相同，
\[
 \mathbb E\exp\bigg[\frac{\beta\lambda_m}{2}\sum_f\min(q_f^2,tq_f)\bigg]
 \le e^{CV\log X}.
\]
记 \(\mathcal H=\{\max_f q_f\le t\}\)。因 \(\beta\lambda_m t^2\gtrsim M^2/y\) 压过 \(\log h\) 的每一固定幂，
\[
 \Pr(\mathcal H^c)=o(h^{-A})\quad\text{对任意固定 } A.                \tag{H3}
\]
在 \(\mathcal H\) 上，所有 kept 判断为真，剩下要计入指数的仅为直接项与行平方，误差一致 \(o(1)\)。

## 3　树坐标与四个整圈

用 [DET §1](DET.md) 的无绕回树，规变固定树边为一，根取单位。按树深顺次以路径积替换树边，再对余边作左右平移，是乘积 Haar 换元。实际粗场律因原核同步规变而规变不变，四条 \(W\) 上的值 \(H_i\) 正是从原点起的四个轴向整圈。令
\[
 A^H_{(x,i)}=H_i^{\mathbf1_{x_i=n-1}},\qquad
 A_{e}=\exp Z_e\,A^H_e,\qquad Z|_{T\cup W}=0 .
\]
在 \(\mathcal H\) 上此式唯一给出小图中的 \(Z_e,\ e\in S\)，并有
\[
 \max_e |Z_e|+\max_{i,j} q([H_i,H_j])\le r=C n^2 t=h^{-1/2+o(1)}.   \tag{H4}
\]
内边用规范路径末步交换，跨缝边沿横向移动至 \(W\)，每步费用是一个面加两条内边，和 [DET §2](DET.md) 用双不变群距作完全同一估计。两个整圈的交换子由 \(n\times n\) 面矩形填充，逐面交换两段路径即证。对数坐标在小图中与 \(q\) 等价。树坐标下
\[
 \prod_{e\in S} j(Z_e)\,dZ_e\,\prod_{i=1}^4dH_i
   =j_0^{3V-3}e^{o(1)}\,dZ\,dH,\quad V r=o(1).
\]
空间三圈 \(F_0=(H_1,H_2,H_3)\) 与在第四轴时间 \(n/2\) 处同样读取的 \(F_1\)，经同一条时间连接路共轭后，各自相差至多 \(r\)。这是三个 \(n\times(n/2)\) 矩形的边界估计。记同时共轭商上的距离为 \(d_{\rm orb}(F,F')=\min_g\max_i q(F_i^{-1}gF'_ig^{-1})\)。

## 4　实际行槽的高斯型

在 \(\mathcal H\) 上各 \(O(H_i)\) 的交换子范数为 \(O(r)\)。按 [DET §5](DET.md) 取复颜色上两两交换的酉矩阵 \(U_i\)，误差 \(O_D(r^{1/8})\)。这里只作固定 \(H\) 的积分估计，毋需可测选择。令 \(C_H\) 为背景 \(A^H\) 各正面环积的小图对数，\(\|C_H\|_\infty\lesssim r\)。用 [DET](DET.md) 的 \(d,E_S,T_i\)，置 \(F=C_H+dE_S Z\)。

逐面说明近似。正面 \((x,i,j)\) 的四个一阶边增量在从左至右相乘时，前两项为 \(Z_i(x), O(A^H_i(x))Z_j(x+e_i)\)，第三、四项为
\[
 -O(A^H_f A^H_j(x)) Z_i(x+e_j),\qquad -O(A^H_f)Z_j(x).
\]
这是把反向边的左指数移至面首得到的式子。\(A^H_f\) 距 1 至多 \(O(r)\)。乘法及对数的二阶余项 \(O(r^2)\) 一致，换成 \(U_i\) 又损失 \(O(r^{1+1/8})\)。故面颜色与 \(F\) 的差、以及 \(q_f\) 与 \(\|F_f\|\) 的差，都至多 \(O(r^{1+1/8})\)。

对一个带符号坐标变换 \(s\)，将起点从 \(x\) 改记成原环格的 \(s x\)。输入的正面变为某个正面的共轭或逆共轭，根点的改动只需绕该正面走至多四步，逆向给颜色一个负号。十月 Lattice/Path 的 square、pull 和 RG/PathActions 的 Slot.eval 逐步给出这件事。每个行槽于是用一条新路径把一个正面颜色搬到行首，路径字长 \(\le\mathrm{Slot.length}\)。将真实边的 Ad 改成背景 Ad，再改成 \(U_i\) 的绕回平移，正反步每步误差至多 \(O(r+r^{1/8})\)，且全为等距。故字长 \(l\) 的一个槽与把 \(F\) 代入相应的带符号平移字之差 \(\lesssim(1+l)r^{1+1/8}\)。此误差允许任意多次绕回。

行槽系数的 \(\exp(\sigma_m l)\) 加权绝对和 \(\le C_m\)。因此所得六行组成的矩阵 \(L_s(T)\) 是实系数平移字的绝对收敛和，字长至五阶的加权绝对和 \(\le y^{O(1)}\)。全部通道在取平方后再平均，二次型为
\[
 M_{\rm row}(p)=a I+\frac1{|\mathrm{Signed}|}\sum_s L_s(p)^*L_s(p),
 \quad a=\mathrm{clip.direct},\qquad 16\lambda_m<a\le1 .
\]
末两不等式由 kink 及 metric_zero。故 \(M_{\rm row}\) 满足 [DET (1)](DET.md)。在 \(\mathcal H\) 上精确权为
\[
 \exp\left[-\frac{\beta}{2}\langle F,M_{\rm row}(T)F\rangle+o(1)\right].
                                                                        \tag{H5}
\]
这里的内积取复 Hermite 内积，\(Z\) 仍是实坐标。上述误差除第 2 节已去掉的项外至多
\(\beta V y^{O(1)}r^{2+1/8}=o(1)\)。符号函数是本层同一组路径数据的读数，不能随 \(H\) 另行挑选。

## 5　同一行列式下的分子与分母

令 \(K_U,K_I\) 如 [DET](DET.md)，\(q_0=D(3V-3)\)，
\[
 Z_* =j_0^{3V-3}(2\pi/\beta)^{q_0/2}(\det K_I)^{-1/2}.
\]
由 [DET (2)、§5](DET.md)，\(\det\operatorname{Re} K_U/\det K_I=h^{o(1)}\)，因为 \(y^C\log(ny)=o(\log h)\) 对每个固定 \(C\) 成立。固定 \(H\)，(H5) 为非负仿射平方的负指数。完成平方后扔掉非负最小值，在全部 \(\mathbb R^{q_0}\) 上积分，故
\[
 \int_{\mathcal H(H)} e^{-\mathcal A}\mathcal G\,\prod_{e\in S}j(Z_e)\,dZ_e
 \le Z_*h^{o(1)} .                                                    \tag{H6}
\]
若该切片为空则左边为零。

为得下界，先以 \(\beta K_I\) 的实中心高斯取 \(\|Z\|_2\le h^{-1/2}(\log h)^A\) 的球。由 [DET (2)](DET.md) 估二阶矩，固定足够大的 \(A\) 后质量至少 \(1/2\)。再限制各 \(q(H_i)\le h^{-1/4}(\log h)^{-B}\)，\(B\) 取比 \(A\) 充分大。背景面距 1 至多 \(C h^{-1/2}(\log h)^{-2B}\)，整个球均在 \(\mathcal H\) 上。此处可直接以 \(U_i=I\) 代替，误差甚至小于 \(O(r^{1/8})\)。将 (H5) 的 \(C_H\) 去掉，指数损失至多
\[
 C\beta y^{O(1)}\|C_H\|_2(\|C_H\|_2+\|Z\|_2)=o(1)
\]
因为 \(\|C_H\|_2\lesssim \sqrt V h^{-1/2}(\log h)^{-2B}\)。四个群球的 Haar 体积乘积为 \(h^{-D-o(1)}\)。由正性得
\[
 Z\ge Z_* h^{-D-o(1)} .                                              \tag{H7}
\]
这里 \(Z\) 在左边指去掉真空标量的配分函数，与边变量的同名字母按上下文区分。

## 6　同时共轭商上的小球估计

给定任意三元组 \(g\in G^3\)，考虑 \(d_{\rm orb}(F_0,g)\le r\) 且 \(q([H_4,H_i])\le r\) 对 \(1\le i\le3\) 的四元组。其乘积 Haar 体积至多 \(C r^{3D}\)，常数对稳定子跳变一致。事实上置
\[
 A_g=\{v:\max_i q(g_i^{-1}v g_i v^{-1})\le 3r\},\qquad p=|A_g|>0 .
\]
固定一个合格三元组，选一个 \(u\) 使其距 \(u g u^{-1}\) 至多 \(r\)。则 \(u^{-1} H_4 u\in A_g\)，第四元可用体积至多 \(p\)。同时所有 \(u A_g\) 中的共轭者都能把 \(g\) 带到该三元组的 \(4r\) 邻域。以 Haar 对共轭者积分，三元组管状邻域的体积至多 \(C r^{3D}/p\)。相乘即证，无须把不同尺度的近似稳定子体积相比。

用 (H3)、(H4)、(H6)、(H7) 得
\[
 \sup_{g\in G^3}\Pr(d_{\rm orb}(F_0,g)\le r)
    \le h^{D+o(1)} r^{3D}+o(h^{-A})\le h^{-D/2+o(1)} .
\]
真实联合律下，事件 \(d_{\rm orb}(F_0,F_1)\le r\) 的概率趋于 1，而独立边缘积下至多 \(h^{-D/2+o(1)}\)。把两律映到该二值事件，二元熵至多 \(\log 2\)，故
\[
 I(F_0:F_1)\ge (D/2-o(1))\log h .                                  \tag{H8}
\]
可直接以共轭商变量取互信息。选取树规时仅用根处空间圈作小球上界，未把树规的时间连接路当作单端局部读数。

## 7　原 Wilson 转移

两组三圈各只依赖对应时间邻域内的原边与该侧独立种子。按 (P7)，读取锥半径至多
\[
 \frac C{d_m}\sum_{k\ge0}(1+J_{m+1}+k)3^{-k}=o(1).
\]
可放入两条长 \(R/4\)、相距半圈的完整原路径段，含端片和内部时间边。端点按格距对齐，必要时两段一起平移不足一格使中心对齐到一格以内。给两段后两端读数独立生成，数据处理给 (H8) 不超过路径互信息。

为独立核实上端，记 \(K_t\) 为原转移的最高特征值归一幂，\(S(t)=\log\operatorname{Tr}K_t\)，\(\pi(x)=e^{-S(R)}K_R(x,x)\)，
\[
 p_t(x,y)=e^{-S(R)}K_t(x,y)K_{R-t}(x,y),\quad
 h_t=\int p_t\log(K_t/\sqrt{\pi(x)\pi(y)}).
\]
两原路径的联合律与边缘积相除只余两条空弧及两条长补弧，故互信息为 \(2h_{R/4}-2h_{3R/4}+S(R)\)。\(p_t\) 相对 \(e^{-S(2t)}K_t(x,y)^2\) 的散度非负，给 \(h_t-h_{R-t}\le S(2t)-S(R)\)。这里平方指逐点平方，归一由对称性和半群律。这也是 [DROP (A36)](../../2026-12-12/physical-audit84/DROP.md) 的最后一项。取 \(t=R/4\)，得到 (H2)。

