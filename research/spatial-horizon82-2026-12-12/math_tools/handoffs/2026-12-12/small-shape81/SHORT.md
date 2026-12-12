# 短时间的精确静态公式与各绕数的漂移费用

仍按 [SPEED (1485)](SPEED.md) 以末规变可优化的定时问题为准。取 \(G\) 紧连通简单型，\(\zeta\in Z(G)^3\)。对每个被 \(\zeta\) 保持的平坦分支，令
\[
       D_{A,\zeta}^*=\min\{D(q):q\in \mathcal F_A/G^V,\
                                                   \zeta q=q\}.
\]
此处 \(D(q)\) 为 [POTENTIAL (1504)](POTENTIAL.md) 的 \(\mathcal D\) 沿规商下降。下文先证明集合非空。

## 1　每个保持分支都有扭转不动点

在 [COMPONENT (1476)](COMPONENT.md) 中记 \(\mathcal W\subset O(\mathfrak a)\) 为 \(\Gamma_A\) 的线性像。若 \(O_0\) 是 (1478) 某份扭转的线性部分，则
\[
          \frac1{|\mathcal W|}\sum_{w\in\mathcal W}
                           \det(1-wO_0)=1.                          \tag{1521}
\]
先看 \(\operatorname{Ad}_K\) 在 \(\mathfrak g_{\mathbb C}\) 中的所有非零权。它们张成 \(\mathfrak a^*\)，因为被全部权消去的 \(u\in\mathfrak a\) 与整个 \(\mathfrak g\) 交换，李代数中心为零。对每个权 \(\lambda\) 选一份包含它的共同本征方向，其 \(\operatorname{Ad}_{A_i}\) 相位为 \(\theta_i\)。可选 \(x_i\) 使 \(\theta_i+\lambda(x_i)=0\) 对三个方向同时成立。于是 \(\lambda\) 是共同中心化子相对 \(\mathfrak a\) 的根，由 (1475) 及 [ACTUAL §1](ACTUAL.md)，对应反射属于 \(\mathcal W\)。

现在任一正次外幂 \(\bigwedge^k\mathfrak a\) 的 \(\mathcal W\) 不变向量为零。对每个上述反射不变就迫使沿该权的内积收缩为零，所有权张满便给结论。将 \(\det(1-wO_0)\) 展开为各次外幂迹的交替和，平均 \(\bigwedge^k w\) 正是投影到不变向量，只剩零次项，得 (1521)。这也包括 \(\mathfrak a=0\)，约定空行列式为一。

故某个允许的线性部分 \(O=wO_0\) 无固定向量。对该份 (1478)，任取格向量 \(\gamma\)，三份实方程
\((1-O)x_i=c_{n,i}+\gamma_i\)
均可解，给出所需固定商点。由紧性，\(D_{A,\zeta}^*\) 达到。若 \(\zeta\ne1\)，每个固定商点的某个绕圈 \(B_i\) 与 \(\zeta_i B_i\) 共轭且 \(\zeta_i\ne1\)。对每个中心元 \(z\)，有
\(d_G(1,\zeta_i)\le 2d_G(B_i,z)\)，由共同共轭保持 \(z\) 可得。因此 (1505)、(1506) 给
\[
       c_G/L\ \le\ D_{A,\zeta}^*\ \le\ C_G V/m^4
                                  \qquad(\zeta\ne1).                \tag{1522}
\]
中心元只有有限个，常数可对 \(\zeta\) 统一选取。

## 2　按允许的真实仿射末标号计算

固定一份 \(\widetilde R(x)=Ox+b\) 的 (1483)，其中 \(b=c_n+\gamma\)。存在 \(q_0\le C_G\)，使
\(O^{q_0}=1,\ \widetilde R^{q_0}\) 是整格平移。确实扭转是有限阶的，取其阶乘以 \(|\Gamma_A|\) 即可。令 \(P\) 为到
\(F=\ker(1-O)\subset\mathfrak a^3\) 的正交投影，三个坐标均用同一线性部分，故未加权和带权正交投影相同。记
\[
 \begin{split}
 d&=P b,\qquad x_*=(1-O)^{-1}_{F^\perp}(b-d),\\
 \widetilde R^{q_0}x&=x+q_0 d,\qquad q_0 d\in\Lambda^3,\qquad
          d\ne0\ \Longrightarrow\ |d|_a\ge c_G\sqrt V/L .
 \end{split}                                                       \tag{1523}
\]
这是 \(\sum_{j=0}^{q_0-1}O^j=q_0 P\) 和固定整格最短向量的结果。\(d\) 为沿固定子空间的实漂移，区分 \(d=0\) 与 \(d\ne0\) 需要保留 \(\gamma\)。

满足这份实末条件的所有路恰可写成
\[
 \begin{split}
 x(t)&=x_*+\mu+(t/T)d+u(t),\qquad \mu\in F,\\
 u(T)&=O u(0),\qquad \int_0^T P u(t)\,dt=0,\qquad
 \int_0^T|u|_a^2\,dt\le
     \left(\frac{q_0T}{2\pi}\right)^2\int_0^T|\dot u|_a^2\,dt .
 \end{split}                                                       \tag{1524}
\]
取减去前两份已知项 \(x_*+(t/T)d\) 后的投影均值作为 \(\mu\)。将 \(u(t+jT)=O^j u(t)\) 组成长度 \(q_0 T\) 的周期路，总均值零，故有最后一条 Poincaré 界。动能中交叉项完全消失，因为 \(d\in F\)。

令 \(I_{\widetilde R}(T)\) 表只在这一个实标号内取最小值，且
\[
  M_{\widetilde R}=\min_{\mu\in F}\int_0^1 D_A(x_*+\mu+s d)\,ds .
\]
因 \(O\) 保持格，\(F\cap\Lambda^3\) 是 \(F\) 的满格，故均值只需取一个紧基本域。确实 \(q_0 P\Lambda^3\subset F\cap\Lambda^3\) 且张满 \(F\)。同一理由结合 (1524) 和直接法给这份标号的极小路存在。对全部 \(T>0\)
\[
  0\le \frac{|d|_a^2}{2T}+T M_{\widetilde R}-I_{\widetilde R}(T)
                              \le C_G V T^3/m^6.                    \tag{1525}
\]
取 \(u=0\) 给左侧。对任一 \(u\)，相较同一 \(\mu\) 的匀漂路，势积分减少量至多
\(A_D\sqrt T\|u\|_{L^2_a}\le C A_D T^{3/2}\|\dot u\|_{L^2_a}\)。
补回 \(\|\dot u\|_{L^2_a}^2/2\) 后平方配方即给右端。最小路因此满足
\(\|\dot u\|_{L^2_a}\le C A_D T^{3/2}\)、\(\sup|u|_a\le C A_D T^2\)，后一项再用 (1524) 及绝对连续性。若给定 \(\mu\) 且 \(T<c_G m\)，由 (1506) 和 (1524) 的严格凸性，这份 \(u\) 唯一。

## 3　短时间的最小值逐支精确等于静态势乘时长

若 \(d=0\)，则 \(y=x_*+\mu\) 是 \(\widetilde R\) 的实不动点。按 (1524) 将 \(u\) 延长。\(D_A(y+O^j u)=D_A(y+u)\)，故在长度 \(q_0T\) 的总路上对 (1506) 中的凸函数使用 Jensen，得
\[
 \int_0^T\left(\tfrac12|\dot x|_a^2+D_A(x)\right)\,dt
 \ \ge\ T D_A(y)+
   \frac12\left(1-\frac{C q_0^2 T^2}{4\pi^2m^2}\right)
                    \int_0^T|\dot x|_a^2\,dt .                     \tag{1526}
\]
因此在该标号且 \(T\le c_G m\) 时，所有最优路都常值，(1525) 的误差恰为零。这里的关键是均值在实不动点集内，并且延长路的势逐周期不变。

若 \(d\ne0\)，单是动能就至少 \(c V/(L^2 T)\)。当 \(T\le c_G m^2/L\) 时，取 \(c_G\) 足够小，这个下界的一半已超过 \(T D^*_{A,\zeta}\)，由 (1506) 即可比较。合并 (1526)，得
\[
 \boxed{\qquad
  T\le c_G m^2/L\quad\Longrightarrow\quad
       I_{A,\zeta}(T)=T D^*_{A,\zeta},\qquad
       \mathcal A_T(X)-T D^*_{A,\zeta}
                     \ge \tfrac14\int_0^T|\dot X|_E^2\,dt .
 \qquad}                                                           \tag{1527}
\]
\(\mathcal A_T\) 是 (1485) 内的作用，第二项对该分支内所有允许的实际路成立。由 (1482) 提升时亏掉的动能按全额再加回，故可保留实际速度。反向取固定商点的实际常表，选相应末规变即可。特别地，全部极小路在这一段时间内都为实际常路。没有使用非环面分支势高于其它分支静态极小值的假设。

## 4　全分支静态区的终点

取全体保持分支的 \(D_\zeta^*=\min_A D_{A,\zeta}^*\)，\(\zeta\ne1\)。对时长一的允许商路 \(r\)，写
\(K(r)=\frac12\int_0^1|\dot r|_Q^2,\ B(r)=\int_0^1 D(r)\)，商度量为 (1498) 的同支距离。则
\[
 \begin{split}
   T_{\rm st}^2
       &=\inf_{B(r)<D_\zeta^*}
                      \frac{K(r)}{D_\zeta^*-B(r)},\qquad
         c_G m^2/L\le T_{\rm st}\le C_G V L/m^3,\\
    \mathcal I_T(\zeta)=T D_\zeta^*
       &\quad\Longleftrightarrow\quad 0<T\le T_{\rm st}.
 \end{split}                                                       \tag{1528}
\]
确实时间重参数给
\(\mathcal I_T(\zeta)/T=\inf_r(B(r)+T^{-2}K(r))\)，常路取到 \(D_\zeta^*\)。逐竞争路比较便给公式，下界由 (1527)。上界在单位分支从中心 \(1\) 到 \(\zeta\) 走一条时间 \(m\) 的匀速环面直线，其余时间停在 \(1\)。当 \(T\ge m\) 时作用至多 \(C V/m^3\)，由 (1522) 得结论。特别在立方形 \(T_{\rm st}\asymp L\)。此处测量的是自由起点的有限时作用何时离开静态取值。它没有计算扭转迹相对长时间首谱渐近式何时达到某个精度。

## 5　消除短时的速度上界损失

按 (1521)，每份保持分支都有一条实际静止竞争路，适用于所有 \(T>0\)。因此对分支整体优化的极小路，在 (1509) 的上端可直接删去第二项，即
\[
   I_{A,\zeta}(T)\le T D^*_{A,\zeta}\le C V T/m^4 .
\]
再用 (1512) 可知 (1511)、(1520) 中的 \(U_T\) 均可替换为 \(m^{-2}\)。这是逐边速度界 \(C/m^2\)，对任意 \(T>0\) 成立。随之，(1517) 的分段数可改为 \(C(1+TL/m^2)\)，[QUADRATURE (1541)、(1545)](QUADRATURE.md) 的误差均可改为 \(CVT\Delta^2/m^6\)。在限制某个预定 \(n,\gamma\) 或实际末规变之后另行优化时，不能借用其它标号的静态路取得该加强。
