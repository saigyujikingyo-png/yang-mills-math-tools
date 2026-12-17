# 由原曲率构造横向代表

沿用 [FIELD](FIELD.md) 和 [FILTER](FILTER.md)。所有路径从同一根起，先在含试面及其固定倍数邻域的盒内取坐标树规，直至试面的距离留出 \(4R\) 以上。用树规中的边对数
\[
                  \alpha_e=\epsilon^{-1}\log U_e^o .
\]
在小图外取零，图内取主支。面和所用全部边进入小图的事件有补概率小于 \(O_j(R^{-j})\) 对每个固定 \(j\)。更精确地，任意固定 \(p\) 阶误差可以利用高阶矩支付，所有越界方向有 \(O_m((\epsilon R)^m)\) 的概率上端，允许 \(m\) 任意固定。故
\[
           \|\alpha_e\|_p\le C_p R,\qquad
           \|d\alpha-B\|_{p,\infty}\le C_p\epsilon R^2 .            \tag{13}
\]
这里及下文 \(\|Z\|_{p,\infty}=\sup_i\|Z_i\|_{L^p}\)，指标为逐个方向和位置。第二式是在乘法的四个因子都靠近一时的一阶展开，逐面取范数后再取上确界。

## 1　分解

在包含原试面的另一固定倍数小盒上取
\[
 A=d^*(g_R*B),\quad A'=d^*(g_R*d\alpha),\qquad
                      L=\mathcal H(r_R*d\alpha).
\]
\(\mathcal H\) 是以下只用于闭二形式的线性算子。若 \(b=da\)，沿根到各点的坐标树积分 \(a\) 得 \(\varphi_b^a(x)\)。置
\(\mathcal H b=a-d\varphi_b^a\)。这个量只取决于 \(b\)，在单连通盒内成立。把末边与树路交换可见任一 \((\mathcal H b)_e\) 是至多三条坐标线段上 \(b\) 的带向和，每条长 \(O(R)\)。逐项作差，若 \(b\) 的 \(j\) 次差上控为 \(C_j R^{-2-j}\)，线段内项的每次差会作用于 \(b\)，端点项则少一次差、少一个求和。因此
\[
                \|\nabla^j L\|_{p,\infty}\le C_{p,j}R^{-1-j}.
                                                                    \tag{14}
\]
这里零长度和反向段以带符号和定义，整数端点差恒等式过零时仍成立。输入界来自 (12)、(13) 与 (9) 对 \(r_R\) 的导数估计，\(\epsilon R^2=O(R^{-2})\)。

另一方面，\(\|A'-A\|_{p,\infty}=O_p(\epsilon R^3)\)。为控制 \(A\) 及其大范围部分和，在 (10) 改用 \(M=R\)。单个 \(A_e\) 的系数是 \(g_R\) 的一阶差，故
\(\|z\|_2\le C,\ \|z\|_1\le CR\)。对同向边的任意矩形部分和，系数由卷积 Young 得
\(\|z\|_2\le CR^3,\ \|z\|_1\le CR^5\)。这两类的 (10) 最后一项都先将 \(r_R\) 卷到 \(B\) 上，使用 (12)。连同 (8) 和 (6) 得
\[
             \|A\|_{p,\infty}\le C_p,\quad
             \sup_{\mathcal R}\left\|\sum_{x\in\mathcal R}A_i(x)\right\|_p
                              \le C_p R^3.                          \tag{15}
\]
矩形留在上述小盒内。交换支撑及根路径时均在最初的坐标树上，未作额外随机标架平均。

由 \(d\alpha\) 严格闭合及 \(\Delta g_R=\delta-r_R\)，有
\[
   dA'=d\alpha-r_R*d\alpha,\qquad dL=r_R*d\alpha .
\]
故 \(\alpha-A'-L=d\phi\)；取根值零的树积分 \(\phi\)，\(\|\phi\|_{p,\infty}\le C_p R^2\)。整个构造在用到的内部有余量，无需周期盒中一形式恰当。

## 2　纵向场

给每点独立标准李高斯 \(\zeta\)，与原构形独立。取 \(\xi=0\) 时完全删去本步骤。设 \(Z=g_R*\zeta,\ B'=d Z\)。核 (9) 给
\(\|Z\|_{p,\infty}\le C_p\sqrt{1+\log R}\)。对 \(B'\) 每个边及任意矩形和有 (15)，用确定系数的二范数即可。把所有试面所及的树规边同时换为
\[
 V_{xy}^\xi=\exp(\epsilon\theta_x)U^o_{xy}\exp(-\epsilon\theta_y),
                        \qquad \theta=\phi-\sqrt\xi Z .
\]
在根变换时，各李高斯也同作正交旋转。这个取法给规范不变的联合标量律。横向标架选择是一个局部确定函数。此处的 \(\theta\) 不在整体位置规范变换前固定，也没有用此规变的 Haar Jacobian 作采样。

在小图内令 \(a_e=\epsilon^{-1}\log V_e^\xi\)，其余取零。有
\[
       \|a-A-L-\sqrt\xi B'\|_{p,\infty}\le C_p\epsilon R^4 ,
                       \qquad\|a\|_{p,\infty}\le C_p .             \tag{16}
\]
只须以 (13) 和 \(\theta\) 的高矩对三项乘积作一次 Taylor 估计。越界事件在每个固定 \(m\) 下被 \(C_m(\epsilon R^2)^m\) 控制，故即使乘 \(\epsilon^{-2}\) 和 \(O(R^4)\) 个位置也可取任意高幂小。这里没有假定先前的大标架在整盒的上确界是确定小量。

## 3　有序的四边项

令 \(a_1,\ldots,a_4\) 按边界路径的起始边 \(i\)、次边 \(j\)、逆 \(i\)、逆 \(j\) 取值，逆向取对应负号。记
\[
    \mathcal M_p(a)=\tfrac12\sum_{r<s}[a_r,a_s],\qquad
    W_R^\xi(w,c)=\sum_p w_R(p)\langle c,\mathcal M_p(A+\sqrt\xi B')\rangle .
\]
若场逐点为常值，\(\mathcal M_{ij}=[a_i,a_j]\)。这可检查有序项的符号和二倍因子。沿操作的真实次序，
\[
      X_R^\xi(w,c)=W_R^\xi(w,c)+O_{L^p}(1) .                         \tag{17}
\]
证明如下。反 Hermite 对数的平方为 Hermitian，因此 \(\pi\) 投影在二阶恰只留有序括号。线性项为 \(\epsilon^{-1}\langle w_R c,da\rangle\)，逐场消失。余下三阶误差 \(O_{L^p}(\epsilon R^2)\)。同一结论适用于 [FIELD (4)](FIELD.md)。在二次项内用 (16) 可花 \(O_{L^p}(\epsilon R^6)=o(1)\) 删去误差。两个 \(L\) 的贡献由 (14) 逐个支付 \(O_{L^p}(1)\)。

对一个 \(L\) 和一个 \(A\) 或 \(B'\) 的交叉，权 \(w_R L\) 的一次混合四差逐点为 \(O_{L^{2p}}(R^{-7})\)，全支撑至多 \(C R^4\) 项。作四次求和分部，各位置的部分和用 (15) 和 Hölder，故 \(C R^4 R^{-7} R^3=O(1)\)。四边错开一格时同一计算仍成立。所有 \(O(1)\) 都在除以 \(\sqrt{\log R}\) 之前，交叉没有先平均或擅自消去。
