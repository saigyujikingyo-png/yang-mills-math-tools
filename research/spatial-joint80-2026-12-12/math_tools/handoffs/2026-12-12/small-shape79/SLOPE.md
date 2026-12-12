# 破缺根斜率和频率迹的同点消去

取 [GENERAL](GENERAL.md) 的固定 \(J,\mathfrak k,\mathfrak m\)，轴与尺度用 [TUBE (1358)–(1359)](TUBE.md)。写
\(\mathfrak m^+\) 为 \(\operatorname{ad}J\) 在 \(\mathfrak m_{\mathbb C}\) 上 \(+\mathrm i\) 本征空间，复维数 \(Q/2\)，另一半为共轭。对 \(B\in\mathfrak k\) 置
\[
       L_B=-\mathrm i\,\operatorname{ad}B|_{\mathfrak m^+},
      \qquad L_B^*=L_B,\qquad \operatorname{Tr}L_B=0 .
                                                                    \tag{1365}
\]
最后一式由 \(\mathfrak k\) 半单和交换子迹为零。它还说明无需逐型另证颜色的一次项相消。

## 1　整圈权及其导数

记 \(c_i=\sqrt V/(m\sqrt{C_{\rm ad}})\)。设 \(\ell\) 为实函数，\(w=\ell'\)，在所用的内域满足
\[
  |\ell^{(j)}(t)|\le P(L)d(t)^{3/2-j},\qquad j=1,2,3 .
\]
允许该函数依赖 \(h,L\)，只需此处的多项式一致。用 (1353) 的分解定义
\[
 r(g)=2c_i\operatorname{Tr}_{\mathfrak m^+}\ell(t I+L_B),\qquad
   \bar w(g)=\tfrac{2}{Q}\operatorname{Tr}_{\mathfrak m^+}w(t I+L_B),
       \qquad \phi(X)=\frac1M\sum_y r(U_y(X)).
                                                                    \tag{1366}
\]
各量在剩余 \(H\) 标架下不变，因为 \(H\) 保持 \(\mathfrak m^+\)。将 \(B\) 在 \(H\) 内共轭到极大环面，迹即为对 \(\alpha(J)=1\) 的各根取 \(\ell(t+\alpha(B))\) 求和，各根仅计一次。由 \(|B|\le C\eta=o(\theta)\)，各角在 \((0,2\pi)\) 且到端点的距离与 \(d(t)\) 可比。在空间表上只要求 \(\phi\) 在含 (1359) 及其 \(C\delta\) 邻域的地方用 (1366)，其余处允许任何全局 \(P(L)\)-Lipschitz 的规不变延拓。

令右平凡化速度为 \(v=\dot g g^{-1}\)，相应梯度为 \(\nabla^R\)。则在管中有
\[
 \begin{split}
   \nabla^R r(g)&=c_i C_{\rm ad}\bar w(g)\,\Xi(g)
                            +\operatorname{Ad}_k R_{\mathfrak k}(t,B),
                      && R_{\mathfrak k}(t,B)\in\mathfrak k,\\
   |\bar w(g)-w(t)|&\le P(L)|B|^2/d(t)^{3/2},&
   \qquad |R_{\mathfrak k}(t,B)|&\le P(L)|B|/\sqrt{d(t)},\\
   |\nabla^R r(g)|&\le P(L)\sqrt{d(t)},&
      \qquad \|d\nabla^R r(g)\|&\le P(L)/\sqrt{d(t)} .
 \end{split}                                                       \tag{1367}
\]
第一行用 \(k\) 为 (1353) 给定的标架代表。证明在此标架中进行。共轭方向在 \(\mathfrak m\) 中张满，由 (1354) 可见，该方向的导数为零。沿 \(J\) 的导数为 \(c_i Q\bar w\)，再用 \(|J|^2=Q/C_{\rm ad}\)。标量 Taylor 中的 \(\operatorname{Tr} L_B\) 消失，给出第二行首式。在半单对数方向 \(C\in\mathfrak k\)，微分为
\(2c_i\operatorname{Tr} w(tI+L_B)L_C\)。
这里的常数项 \(w(t)I\) 也配零。余项用 \(\sup|w'|\le P(L)/\sqrt{d(t)}\)，换到右平凡化速度时只乘 \(\mathfrak k\) 小指数的逆微分，有一致上界。

为核对重根处，Hermitian 矩阵函数的导数在本征基中为标量一阶差商乘对应矩阵元，重根取导数值。先对多项式逐项微分，再将连续一阶导数在紧区间用多项式一致逼近并积分即得。故对 \(w(tI+L_B)\) 的微分范数有 \(P(L)/\sqrt{d(t)}\) 上端，不需要簇内任何本征值分离。半单指数的逆微分在小邻域的一阶导数也有界。因此标架内的整份梯度对 \(t,B\) 有相同微分上端。沿 (1357) 的水平标架搬回时，增加的角速度至多为 \(C|\dot g|/d(t)\)，乘梯度的 \(P(L)\sqrt{d(t)}\) 后仍得到 (1367)。在群的原弦环境中还要乘一次基点矩阵，不改变该界。

## 2　先保留整份斜率

不同轴线没有公共边，逐边乘积的导数均为等距搬运。由 (1367) 两项正交并按 \(m c_i^2 C_{\rm ad}/M=1\) 化简，
\[
 \begin{split}
 \frac m{2M}|\nabla^R r(g)|^2
     &=\frac Q2\bar w(g)^2+\frac m{2M}|R_{\mathfrak k}(t,B)|^2
        =\frac Q2 w(t)^2+O(P(L)\eta^2/\theta),\\
 b(X):=\tfrac12|\nabla\phi(X)|^2
     &=\frac1M\sum_y \frac m{2M}|\nabla^R r(U_y(X))|^2
       =\frac Q2 w(t_A)^2+O(P(L)h^{11/15}) .
 \end{split}                                                       \tag{1368}
\]
这里 \(t_A\) 是 (1364) 的任一指定轴圈实角。最后一步用
\(\|(w^2)'\|\le P(L)\)，(1364) 的搬运误差以及
\(\eta^2/\theta=O(h^{11/15}),\ \delta/\theta^2=O(h^{257/300})\)。
一次导数中 \(\bar w-w(t)\) 的独立上端只到 \(h^{7/10}\)。必须在原点乘回 \(\sqrt{d(t)}\) 并保留半单方向正交性，才有 (1368) 所需的严格余量。

由 (1367) 和每根圈乘积微分的一致多项式界，[第 78 轮 SHIFT (1331)](../small-shape78/SHIFT.md) 的短步假设可取 \(M_2=P(L)/\sqrt\theta\)。连接短步各点的弧段仍在增大常数的管内，因为每根圈移动至多 \(P(L)\delta\)。故 (1332) 的定向比较对本权成立。此比较之后才将 \(b(X)\) 按 (1368) 移到底表。

## 3　协变 Laplace 的同一根表

在非空纤维的底表 \(A\in H^E\) 上取
\(\Delta_A=D_A^*D_A\) 于 \(\mathfrak m^V\)，
\(\omega(s)=2\operatorname{arsinh}(\sqrt s/2)\)，
\(D_0=\sum_p\omega(\sum_j(2-2\cos p_j))\)。
对 \(U_x(A)=C_{t_{A,x}} e^{B_{A,x}}\)，在 \(\mathfrak m^+\) 上的作用为
\(e^{\mathrm i(t_{A,x} I+L_{B_{A,x}})}\)。用 [AXIS (2)](../spatial-flux76/AXIS.md) 于这个实正交表示，其证明只用热迹积分、轴向平移和横向正交路径上端，并未用伴随表示的额外结构。因而有
\[
 \begin{split}
 \operatorname{Tr}_{\mathfrak m^V}\omega(\Delta_A)
       &\ge Q D_0+
          \frac2M\sum_y\operatorname{Tr}_{\mathfrak m^+}
                       \Phi_i(t_{A,y} I+L_{B_{A,y}})\\
       &\ge Q D_0+ Q\Phi_i(t_A)-P(L)h^{11/15}.
 \end{split}                                                       \tag{1369}
\]
\(\Phi_i\) 是 [SHAPE (1224)](../small-shape76/SHAPE.md) 的单色势。小角二阶导数至多 \(P(L)/d(t)\)，可在原有限频表逐项求导。单项是 \(2\operatorname{arsinh}(\|u\|/2)\)，其中 \(u\) 的分量为 \(1-\exp(\mathrm i(p_j+t1_{j=i}/m))\)，范数至少 \(c d(t)/m\)。其一阶导数至多多项式，二阶只多付一次 \(1/d(t)\)。故 (1365) 精确消掉迹的一次项，余量是 \(P(L)\eta^2/\theta\)，跨平行圈再按 (1364) 支付小于此项的变动。此处保留了全部共轭颜色，第一行的二只来自两份共轭谱。
