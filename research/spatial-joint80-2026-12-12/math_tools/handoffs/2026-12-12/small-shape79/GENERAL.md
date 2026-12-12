# 任意紧简单群的有向中心化子坐标

本页和 [ENTRY](ENTRY.md) 将 [第 78 轮横截证明](../small-shape78/README.md) 用到一般中心轨道。取紧连通矩阵群 \(G\)，李代数 \(\mathfrak g\) 非阿贝尔简单，实内积由固定忠实酉表示的归一实迹给出。允许群本身为中心商，但始终要求本页的中心元 \(z\ne1\) 在**实际所用的群**中非平凡。下文只处理轴内域几何，不从覆盖群的谱推断商群的谱。

## 1　中心方向和稳定子

取 \(a\) 为满足 \(\exp a=z\) 的最短对数，
\(J=a/(2\pi)\)。定义
\[
 \begin{split}
 C_t&=\exp(tJ),\quad 0<t<2\pi,\qquad
 d(t)=\min(t,2\pi-t),\\
 H&=Z_G(J),\qquad \mathfrak h=\ker\operatorname{ad}J,\qquad
 \mathfrak k=[\mathfrak h,\mathfrak h],\quad
 \mathfrak m=\mathfrak h^\perp,\qquad Q=\dim\mathfrak m .
 \end{split}                                                       \tag{1350}
\]
按 [GEODESIC (1251)](../small-shape76/GEODESIC.md) 把 \(J\) 放到闭正腔。所有根在 \(J\) 上的值是 \(0,\pm1\)。最高根的每个简单根系数为正，故恰好一个简单根在 \(J\) 上为一，其余均为零。于是
\[
  \mathfrak h=\mathbb R J\ \overset{\perp}{\oplus}\ \mathfrak k,
  \qquad Q=C_{\rm ad}|J|^2,\qquad
 (\operatorname{ad}J)^2|_{\mathfrak m}=-I,\qquad
     \operatorname{Ad}_{C_\pi}|_{\mathfrak h\oplus\mathfrak m}
                    =I\oplus(-I).
                                                                    \tag{1351}
\]
中心只占一维，因为与 \(J\) 值为零的简单根有秩 \(\operatorname{rank}G-1\)。这里 \(H\) 连通。确实取含 \(J\) 的极大环面代数，对应极大环面 \(T\subset H^\circ\)。任一 \(g\in H\) 将 \(T\) 送到 \(H^\circ\) 的另一极大环面，左乘 \(H^\circ\) 中元素后可令其正规化 \(T\)。所得 Weyl 元固定 \(J\)，由过 \(J\) 的根壁反射生成。这可在 \(J\) 的小球中取一般折线连接两邻腔，只穿过含 \(J\) 的壁。各反射的秩一代表均在 \(H^\circ\) 内，余下元素在 \(T\)，得到连通性。根约定和各族核算分别见 [CENTRES](../small-shape76/CENTRES.md) 和 [ORBITS](../small-bridge79/ORBITS.md)。

对每个 \(0<t<2\pi\)，有 \(Z_G(C_t)=H\)。其李代数由 (1351) 自动是 \(\mathfrak h\)。若 \(g\) 固定 \(C_t\)，它保持 \(\mathfrak h\) 和其一维中心，因而把 \(J\) 送到 \(\pm J\)。负号将迫使 \(C_{2t}=1\)，由非零根值为一知只能 \(t=\pi\)，此时 \(C_{2\pi}=z\ne1\)。正号恰是 \(H\)。

这一论证不允许用 \(\operatorname{Ad}_{C_t}\) 替代 \(C_t\) 作最后的判别。在 \(t=\pi\) 时，\(\operatorname{Ad}_{C_\pi}=\operatorname{Ad}_{C_{-\pi}}\)，而原群中两点差一个非平凡中心元。即使 \(J\) 与 \(-J\) 本身共轭也一样。

## 2　管内的标准表达

记 \(\mathcal L=G/H\)，用 \(kH\leftrightarrow \operatorname{Ad}_k J\) 视为伴随轨道。商度量与这个嵌入的诱导度量一致，由 (1351)。两点间的商距与在 \(\mathfrak g\) 中的弦距可比。令
\[
 \mathscr N(J;\theta,\eta_1)=
    \big\{g:\ \operatorname{dist}(g,\operatorname{Conj}(C_s))
                 \le\eta_1\text{ 对某 }d(s)\ge\theta\big\},
       \qquad 0<\theta\le1,\quad 0\le\eta_1\le c_0\theta.
                                                                    \tag{1352}
\]
以下常数只依群、内积和有限的中心候选。\(c_0>0\) 取充分小。在这个集合每一点有
\[
 \boxed{\quad
  g=k C_t e^B k^{-1},\quad B\in\mathfrak k,\quad
            |B|\le\eta_1,\quad |t-s|\le C\eta_1,\qquad
      \Xi(g)=\operatorname{Ad}_k J\in\mathcal L .
 \quad}                                                             \tag{1353}
\]
其中 \(t,\Xi(g),\,\operatorname{Ad}_k B\) 唯一，只允许 \(k\) 右乘 \(H\) 及 \(B\) 相应共轭。反过来，形如 (1353) 且 \(d(t)\ge\theta,\ |B|\le\eta_1\) 的点当然在 (1352) 内。

先证存在。固定符合 (1352) 的 \(s\)，在该共轭类中选到 \(g\) 最近的 \(kC_s k^{-1}\)。最短测地在起点垂直于共轭轨道，该点的右平凡化法空间就是
\(\operatorname{Ad}_k\mathfrak h\)。故
\(k^{-1}gk=C_s\exp(bJ+B)\)，其中
\(b^2|J|^2+|B|^2\le\eta_1^2\)。由 (1351) 两项交换，得到 \(t=s+b\)。

其次，\(\operatorname{Ad}_g\) 在
\(\operatorname{Ad}_k\mathfrak h\) 上距 \(I\) 至多 \(C\eta_1\)，在
\(\operatorname{Ad}_k\mathfrak m\) 上距 \(I\) 的最小奇异值至少为
\[
            2|\sin(t/2)|-C\eta_1\ \ge\ c_1 d(t).
                                                                    \tag{1354}
\]
因此 \(\mathfrak h_g=\operatorname{Ad}_k\mathfrak h\) 是 \(\operatorname{Ad}_g\) 在 \(1\) 附近的完整实谱空间，中心线由它唯一决定。若从两个选择读出同一方向 \(+J\)，即同一 \(kH\)，比较 \(C_t e^B\) 与 \(C_{t'}e^{B'}\)。这里
\[
    \operatorname{dist}(C_x,1)\ \ge\
       c\min(|x|,1)\quad (|x|\le2\pi),\qquad
    \operatorname{dist}(C_x,1)\ \ge\
       c\min(x,4\pi-x,1)\quad (0\le x\le4\pi).
                                                                    \tag{1355}
\]
因为 \(\operatorname{Ad}_{C_x}=I\) 要求 \(x\in2\pi\mathbb Z\)，且 \(C_{2\pi}\ne1\)。端点若是单位则有非零一阶速度，余下闭集用紧性。第一式给 \(|t-t'|\le C\eta_1\)，取小对数并按 (1351) 分解，可知 \(t=t'\) 和 \(B=B'\)（已对齐标架）。若两选择的中心方向相反，第二式给
\(\operatorname{dist}(C_t,C_{-t'})\ge c\max(d(t),d(t'))\)，
这大于 \(2\eta_1\)，矛盾。这样就排除了 \(\pm J\) 同在一条伴随轨道引起的歧义。

## 3　两端的定量比较

所选映射 \(\Xi\) 光滑且共轭等变，\(t\) 光滑且共轭不变。对管内任意两点有
\[
 \boxed{\qquad
  \operatorname{dist}_{\mathcal L}(\Xi(g),\Xi(g'))
       \le C\operatorname{dist}(g,g')/\theta,\qquad
  dt_g(vg)=\langle \Xi(g),v\rangle/|J|^2 .
 \qquad}                                                           \tag{1356}
\]
为证光滑，可在固定的局部 \(G/H\) 短截面上微分 (1353)。在 \(k=1\) 处，轨道速度 \(v\in\mathfrak m\) 的右平凡化像为
\((I-\operatorname{Ad}_g)v\in\mathfrak m\)，奇异值下端见 (1354)。余下两项的像分别为 \(\mathbb R J,\mathfrak k\)，其中小指数图在 \(\mathfrak k\) 上的微分及逆有界。反函数定理和前面的唯一性给出光滑性、导数公式，并给
\(\|d\Xi_g\|\le C/d(t)\)。若两点群距至多 \(c_2\theta\)，连接它们的短测地全在扩大到 \(\eta_1+c_2\theta\) 的管中。可预留常数让上述唯一性仍成立。沿短测地积分，得 (1356)，同时
\(|t(g)-t(g')|\le C\operatorname{dist}(g,g')\)。若两点更远，(1356) 第一式用轨道直径即得。这里不要求在远距离跨过两个端点时也沿任意测地提升实角。

还有用固定初标架作比较的形式。对短测地取 \(G\to G/H\) 的水平提升 \(k(\tau)\)，即 \(k^{-1}\dot k\in\mathfrak m\)。将 (1353) 逐时刻微分，用上段三份正交像，得
\[
 \begin{split}
 |k^{-1}\dot k|&\le C|\dot g|/d(t),\\
 |\dot t|+|\dot B|&\le C|\dot g| .
 \end{split}                                                       \tag{1357}
\]
所以实角、半单对数本身的局部估计不付逆隙。只有搬运标架需要逆隙。水平提升可先用任意短截面，再以 \(H\) 的一阶常微分方程消去其 \(\mathfrak h\) 速度。

## 4　不同中心候选

在上述尺度，若 \(J,J'\) 代表不同的 Weyl 轨道，两份 (1352) 互不相交。若交于同一点，(1354) 识别出同一子代数及其中心线，故在同一标架下 \(J'\) 与 \(J\) 共线。由于最大根值的绝对值均为一，只能是正负号。正号给同一 Weyl 轨道，负号已由 (1355) 排除。此处对每条轴路均以单位为共同起点。若所有路同时乘同一中心元，先将它剥离即可。

若在覆盖群中选择了商到单位的中心步，上述原群的方向断言不适用。例如 \(SU(2)\to SO(3)\) 下 \(J=\operatorname{diag}(\mathrm i,-\mathrm i)/2\)，\(C_\pi\) 和 \(C_{-\pi}\) 在商群中相等，绕正交轴转半圈的共轭保持这个点却交换两方向。这说明 (1355) 的非平凡条件必不可少。
