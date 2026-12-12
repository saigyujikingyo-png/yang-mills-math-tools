# 有限时间的极小路　存在性、速度和尖点方程

采用 [SPEED (1485)](SPEED.md) 的自由末规变，势为 [POTENTIAL (1504)](POTENTIAL.md)，时长 \(T>0\) 任取。下文 \(a_i=\sqrt V/L_i,\ m=\min L_i,\ L=\max L_i\)。写
\[
        U_T=m^{-2}+(mT)^{-1},\qquad A_D=C_G\sqrt V/m^3 .
\]
取 \(A_D\) 至少为 (1506) 的带权 Lipschitz 常数。每个保持分支分别优化，也可以对所有保持分支取最小值。

## 1　极小路确实存在

每个 \(\zeta\) 保持的分支都有
\[
  0\le I_{A,\zeta}(T)
     \le C V\left(T/m^4+1/(Tm^2)\right).                            \tag{1509}
\]
取 (1477) 一份 \(n\) 和任一起点，择 (1483) 一份最近的实终点，逐轴实差至多 \(C\)。匀速直线的动能加上 (1506) 的势上界即给结论。对不超过此上界两倍的竞争路径，可将起点用一次整格平移放到固定紧基本域，按 (1478) 同时更新 \(\gamma\)。由 Cauchy，
\[
 \sup_{0\le t\le T}|x_i(t)-x_i(0)|
        \le C L_i (1/m+T/m^2),\qquad
    |\gamma_i|\le C\{1+L_i (1/m+T/m^2)\}.
                                                                    \tag{1510}
\]
因此只需有限个标号，个数至多
\(C(1+L/m+TL/m^2)^{3\dim K}\)。每份实路在 \(H^1\) 弱紧、有一致收敛子列，极限满足末端条件。势积分连续、动能弱下半连续，故极小值达到。这里的基本域只用于紧性，变分时不约束起点所在的基本域。零维分支见 (1485)。

## 2　带扭转的 \(C^{1,1}\) 正则性

令 \(x\) 为任一实提升极小路，\(\widetilde R(x)=O x+c+\gamma\) 为它的末端变换。\(O=O_n\) 共同作用三个坐标。则
\[
 \boxed{\quad
  x\in C^{1,1},\quad \dot x(T)=O\dot x(0),\quad
  |\ddot x|_a\le A_D\ {\rm a.e.},\qquad
  \sup_t|\dot x(t)|_a\le C\sqrt V\,U_T,\quad
  \sup_t|\dot x_i(t)|/L_i\le C U_T .
 \quad}                                                            \tag{1511}
\]
对任意光滑 \(\psi\) 满足 \(\psi(T)=O\psi(0)\)，用 \(x\pm r\psi\) 变分，仅利用势的 Lipschitz 界得到
\[
      \left|\int_0^T\langle\dot x,\dot\psi\rangle_a\,dt\right|
                        \le A_D\int_0^T|\psi|_a\,dt .
\]
先取内支撑函数。分布 \(\ddot x\) 便是 \(L^\infty\) 函数且范数至多 \(A_D\)，故 \(x\in C^{1,1}\)。再对上述一般变分分部积分，令端点支撑向两端压缩而取值 \(\psi(0)=v,\ \psi(T)=Ov\) 固定，得到速度对接式。

等价地可作扭转延长
\[
  x(t+T)=\widetilde R x(t),\qquad
             \tfrac12|\dot x(t)|_a^2-D_A(x(t))=\mathcal E
                                         \quad\text{为常数}.       \tag{1512}
\]
延长后仍 \(C^{1,1}\)，且每个长 \(T\) 的窗口能量积分相同，仍是同一问题的极小路。能量守恒直接由定时重参数变分得到。给光滑内支撑 \(\tau\)，将新时间定义成 \(s=t+r\tau(t)\)，保持路值不变。动能在原参数下多除 \(1+r\dot\tau\)，势多乘 \(1+r\dot\tau\)。微分得 \(\int \mathcal E\,\dot\tau=0\)，连续性给逐点恒等，无需微分势。于是 \(\mathcal E\le I_{A,\zeta}(T)/T\)，用 (1506)、(1509) 得 (1511) 的速度界。

## 3　共同稳定元对速度的约束

以下对**整份分支扭转问题**的极小路成立，允许在所有 \(n,\gamma\) 中竞争。令
\(B(t)=A\exp x(t),\ H_t=Z_G(B(t))\)。则
\[
    \operatorname{Ad}_h \dot x_i(t)=\dot x_i(t)
           \quad(h\in H_t,\ \text{每个 }i,\ \text{每个 }t).
                                                                    \tag{1513}
\]
先取 \(\Gamma_A\) 中固定 \(\exp x(t)\) 的元素，选其一份实仿射提升 \(R\) 使 \(R x(t)=x(t)\)。在一个含 \(t\) 于内部的长度 \(T\) 窗口，保持前半段到 \(t\) 不变，对后半段施 \(R\)。接点路值不变，势与动能不变，且末端变换成 \(R\widetilde R\)，仍为同一 \(\zeta\) 允许的标号。因此新路也极小，由 (1511) 接点速度连续，得到 \(R\) 的线性部分固定每个 \(\dot x_i(t)\)。这论证使用了允许改变标号的条件。再按 [JET (1492)](JET.md) 同一稳定元论证，从 \(N_{H_t}(K)\) 先得到 \(H_t^\circ\) 固定，再得到整个 \(H_t\) 固定。

特别地，若 (1504) 某个色方向在 \(t_0\) 有零频，即全部
\(\theta_{\nu i}+\lambda_\nu(x_i(t_0))\in2\pi\mathbb Z\)，则该本征方向属于 \(\operatorname{Lie}(H_{t_0})_{\mathbb C}\)，(1513) 蕴含
\[
    \lambda_\nu(\dot x_i(t_0))=0,\qquad
    \left|\lambda_\nu\big(x_i(t_0+r)-x_i(t_0)\big)\right|
                    \le C L_i r^2/m^3 .                            \tag{1514}
\]
第二项用 (1511) 积分。因而每个新出现的零频在极小路上至多按时间差平方打开。

## 4　碰撞时按什么力演化

记 \(\mathcal Z(x)\) 为 (1504) 中使变动频率恰为零的指标 \((\nu,p)\)。设
\(B_\nu v=(\lambda_\nu(v_i)/L_i)_i\)，\(b(x)\) 为 (1504) 中**删去当点零频项后**其余光滑项在该点的带权梯度。则
\[
 D_A'(x;v)=\langle b(x),v\rangle_a+
                      \sum_{(\nu,p)\in\mathcal Z(x)} |B_\nu v|,\qquad
                \ddot x(t)=b(x(t))\quad\text{几乎处处}.
                                                                    \tag{1515}
\]
第一式取右导数，来自 \(\Omega(z)=|z|+O(|z|^3)\)。第二式也适用于有正测度的零频时间集。

具体地，\(b\) 是对称差商给出的线性部分。因势仿射不变，\(b\) 被每个参数稳定元的线性部分固定，故如 (1513) 被 \(H_t\) 固定，属于
\[
     W(x)=\bigcap_{(\nu,p)\in\mathcal Z(x)}\ker B_\nu .
\]
又在某一角条件成立的时间集上，(1514) 说明各 \(\lambda_\nu(\dot x_i)\) 恒为零。其导数几乎处处也为零，因可微函数在某一等值集的非孤立点若导数存在则必为零。于是 \(\ddot x(t)\in W(x(t))\) 几乎处处。最后，对 \(x+r\psi\) 作 \(r\downarrow0\) 的内支撑变分，Lipschitz 上端允许积分内取极限。分部积分后，用 \(\psi(t)\) 为任一固定向量乘非负测试函数，再取可数稠密向量族，给出几乎处处、同时对所有 \(v\) 有
\[
       \langle\ddot x-b(x),v\rangle_a
                         \le\sum_{(\nu,p)\in\mathcal Z(x)}|B_\nu v| .
\]
取 \(v=\ddot x-b\in W(x)\) 即证第二式。这里没有把 \(|z|\) 当成在原点可微。

## 5　短段的唯一性

实空间内固定两个实端点的能量泛函，在时长 \(\delta<c_G m\) 上严格凸。事实上对两条路用 (1506) 的半凸性，其差 \(v\) 两端为零。中点严格凸的差额至少为
\[
 \frac18\int_0^\delta
       \big(|\dot v|_a^2-C m^{-2}|v|_a^2\big)\,dt
 \ \ge\ \frac18\left(1-\frac{C\delta^2}{\pi^2 m^2}\right)
                     \int_0^\delta|\dot v|_a^2\,dt .                \tag{1516}
\]
末步用区间 Dirichlet Poincaré。因此任意最优实提升上的这种短子段，在保持两实端点时唯一。也可在扭转延长中取任意长度不超过 \(T\) 且满足上述短段条件的子段。这里未对只给两个规商端点而不指定实标号的问题断言唯一性。
