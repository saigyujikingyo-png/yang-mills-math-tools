# 三根短周期同时提升时的高频强凸性

2026-12-30。独立核查四维纯基本表示 \(SU(2)\) Wilson 盒内作用。记号与
[H5、H8–13、H22](../physical-heat144/README.md)、
[T2、T3、T6](../physical-liftclock306/Trace.md)
和 [S3–7](Strip.md) 对应。这里用局部标架中各边距一的上界，允许 \(r^2\max_p |F_p|\) 增长。**真开端可保留全部高频列。**

## 1　命题与尺度

取四维积盒 \(Q\)，轴为周期或开段，顶点数 \(m=\prod N_i\)。每根周期轴只按原正向标签计边，允许周期一和二。置
\[
 r\ge2,\qquad \tau=1/r,\qquad
 v(t)=\prod_i\min(N_i,t),\qquad
 \mathscr B=1+\log(2+r)\, r^2/v(r),\qquad
 J=\log(2+r)\,r^4/v(r).
\]
假设至少一轴长 \(\ge r\)。若另三轴均长 \(\ge n\)，\(1\le n\le r\)，下文的 \(\mathscr B\) 也可取 \(1+r/n^3\)。令 \(U^0\) 是中心场。对任意边长至多 \(20r\) 的格盒，在所有周期轴可重复提升、开轴截在原壁后，假设有同一套点标架使盒内每条中心边的弦距满足 \(|U_j^0-1|\le k\)。不同局部盒可用不同标架。考虑
\[
 U_j=\exp(a_j)U_j^0,\qquad \|a\|_\infty\le d,\qquad
 \kappa=k+d,\qquad r\kappa=o(1).                                      \tag{G364.1}
\]
\(a_j\) 是纯虚四元数。这个条件允许 \(d\) 为 \(k\) 的固定倍或更大。S3 的一步矩形只用于提供该标架。由三角不等式，在中心标架下 \(|U_j-1|\le\kappa\)。

对 \(i<j\) 的面按两条正路取
\(F_p(U)=U_i(x)U_j(x+\hat i)-U_j(x)U_i(x+\hat j)\)，
\(S(a)=\|F(U)\|_2^2/2\)。令 \(B_U\) 为 \(F\) 的左平凡化导数，即边方向 \(u_j U_j\)。用
\[
 (D_U h)_i(x)=h(x)-X_i(x)h(x+\hat i),\qquad X_i=\operatorname{Ad}U_i,
 \qquad \Delta_U=D_U^*D_U,\qquad G_U=B_U^*B_U+D_U D_U^* .
\]
方向块阵 \(\mathcal A_U\) 是边阵列的两种协变差分能量的平均。在 \(i\) 边阵列上沿 \(j\) 的运输分别为
\(X_j(x)\) 和 \(X_i(x)X_j(x+\hat i)X_i(x+\hat j)^*\)。
沿本向开轴的边阵列两端外接零，异向开轴用自由端。设
\[
 E_U(u)=\langle u,(\mathcal A_U+\tau^2 I)u\rangle .
\]
则在**全边空间**有
\[
 \begin{split}
 |\langle u,(G_U-\mathcal A_U)u\rangle|&\le C\kappa r E_U(u),\\
 |S''(a)[u,u]-\|B_U W(a)u\|^2|&\le C\kappa r E_U(u).
 \end{split}                                                       \tag{G364.2}
\]
其中 \(W(a)\) 是逐边指数映射的左平凡化导数。第一行加强了 H9。

取点阵 \(\Delta_0\) 上 \(\lambda\ge4\tau^2\) 的正交列基 \(P\)，
\(H=D_0P(P^*\Delta_0P)^{-1/2}\)，在 \(\ker H^*\) 中取 \(B_0\) 奇异值 \(\ge2\tau\) 的全部右列 \(T\)，置 \(A=B_0T\)。固定其余低坐标，写 \(a=a_{\rm lo}+Tz\)，令
\[
 N_a=H^*W(a)^{-1}D_U P,\qquad
 w(a)=\det W(a)\,|\det N_a|,\qquad
 p(z)\propto w(a)e^{-\beta S(a)}
\]
于非空开凸截面。则有
\[
 \begin{split}
 |S''(a)[T\xi,T\xi]-\|A\xi\|^2|&\le C\kappa r\|A\xi\|^2,\\
 \big|\partial_\xi^2(-\log p)-\beta\|A\xi\|^2\big|
   &\le C\beta(\kappa r+\mathscr B r^2/\beta)\|A\xi\|^2.
 \end{split}                                                       \tag{G364.3}
\]
在 \(\mathscr B r^2/\beta=o(1)\) 下，内区 Hessian 下限可取 \(\tfrac12\beta A^*A\)。在凸域外给负对数势赋值 \(+\infty\) 保持该强凸性。这里是固定低坐标下的**无源**密度。整圈指标源由外层比较另行处理。

若 \(n\asymp\beta^\nu,\ 1/17<\nu\le7/100,\ r\asymp\beta^{1/4+\nu/4-\varepsilon}\)，\(0<\varepsilon\) 固定并使 \(n\le r\)，
\(e=\beta^{-1/2}(\log\beta)^{O(1)}\)，\(k=Cer/\sqrt n\)，\(d\le k(\log\beta)^{O(1)}\)，则
\[
 r\kappa\le\beta^{-2\varepsilon}(\log\beta)^{O(1)},\qquad
 \mathscr B r^2/\beta\lesssim
 \beta^{-1/2+\nu/2-2\varepsilon}+\beta^{-1/4-9\nu/4-3\varepsilon}.
\]
这里 \(er^2\) 的幂 \(\nu/2-2\varepsilon\) 可以为正。目标短轴 \(M\le10R\) 不需另付重数。对更大的最短横周可以下取 \(\nu\)。结论对给定图成立。若仅知中心 \(rk=o(1)\) 而允许任意截面半径，仍要单独验证 \(rd=o(1)\)。实际好场到该图的覆盖及点规收缩未由本命题断言。

## 2　局部化和 H9

将每根周期轴提升到至少 \(100r\) 的整数倍长度，度数之积记 \(b\)。场、边向量及扰动按原标签拉回。面作用、其一二阶变分、\(G,\mathcal A\) 的二次型与平方范数全都乘 \(b\)，因为每个局部求和按有向出现次数定义。散度在每个提升点也是原散度。即使一个原面同一根边出现两次，两项导数都保留。开轴完全不动。以下在提升盒作二次型证明，最后同除 \(b\)。谱计数始终在原盒作。

取实帽 \(\zeta_\alpha\)，平方和为一，重叠有界，支撑的边长至多 \(6r\)，相邻差 \(O(1/r)\)。例如按长 \(\lfloor r\rfloor\) 到 \(2\lfloor r\rfloor\) 的段分格，短开段取整段，向外扩 \(\lfloor r\rfloor\) 格作线性帽，取积再除以逐点平方和的平方根。边上读起点值。对有界近邻且每行列有界个非零块的对称矩阵 \(K\)，若块范数至多 \(a_K\)，则
\[
 \left|\sum_\alpha\langle\zeta_\alpha u,K\zeta_\alpha u\rangle
                      -\langle u,Ku\rangle\right|
       \le C a_K r^{-2}\|u\|^2 .                                \tag{G364.4}
\]
逐块的乘数差为 \(-\tfrac12\sum_\alpha(\zeta_\alpha(x)-\zeta_\alpha(y))^2\)。

每张帽连同四层邻点选定一套中心标架 \(g\)，将点、边向量分别按点、起点的 \(\operatorname{Ad}g\) 变换。面差按首尾两点分别左乘和右乘逆。为求导，固定标架并将 \(a,u\) 同时按起点变换。记 \(w_\alpha\) 为如此变换的 \(\zeta_\alpha u\)，在帽外补零。用 \(\nabla_E\) 表示平坦边阵列上的所有一阶差分，含本向 Dirichlet 端项。平坦格上
\[
 \|B_{\bf1}w\|^2+\|D_{\bf1}^*w\|^2=\|\nabla_E w\|^2 .
\]
确实写 \(D_i f(x)=f(x)-f(x+\hat i)\)，旋度为 \(D_j w_i-D_i w_j\)，不同轴的差分及转置在积格上可交换，交叉项精确消去。留下 \(\sum_{i\ne j}\|D_j w_i\|^2+\sum_i\|D_i^*w_i\|^2\)，末和给本向端项。

两套差分因子 \([B_U;D_U^*]\) 和 \(\mathcal A_U\) 的平方根因子（把两种运输差分各除以 \(\sqrt2\) 后堆叠）在该规中与平坦因子相差至多 \(C\kappa\)，由局部重数有界及光滑性。结合 G364.4 对 \(\mathcal A_U\) 的应用，
\[
 \sum_\alpha \|\nabla_E w_\alpha\|^2
 \le C\left[E_U(u)+\kappa^2\|u\|^2\right]\le C'E_U(u).
                                                                    \tag{G364.5}
\]
单帽两平方范数的差至多
\(C\kappa\|w_\alpha\|\|\nabla_E w_\alpha\|+C\kappa^2\|w_\alpha\|^2\)。
对 \(K=G_U-\mathcal A_U\)，平坦时每一块为零，局部规和正交变换给原块范数 \(O(\kappa)\)。故将单帽比较求和再用 G364.4，余项仅 \(C\kappa r^{-2}\|u\|^2\)。由 G364.5 及 \(\|u\|\le r E_U(u)^{1/2}\) 得 G364.2 第一行。对 \(U,U^0\) 的差分因子直接相减也给 \(E_U(u)\asymp E_0(u)\)，因为逐边差 \(O(d)\)。

## 3　非 Gram 项及真开端

记 \(\mathcal F(a)=F(U(a))\)。逐面微分得
\[
 S''(a)[u,u]=\|B_U W(a)u\|^2+
          \sum_p\langle\mathcal F_p(a),\mathcal F_p''(a)[u,u]\rangle.
\]
后一项为局部对称二次型，各块 \(O(\kappa)\)，因为 \(|F_p|\le4\kappa\) 且指数映射的二阶导一致有界。故 G364.4 可把它分为单帽的和，另付 \(C\kappa r^{-2}\|u\|^2\)。

固定一张帽，写 \(w=w_\alpha\)。在该标架中令 \(b_i(x)=\operatorname{Im} U_i(x)\)，帽及其邻域外设零，\(\|b\|_\infty\le\kappa\)。记 \(\delta_i f(x)=f(x+\hat i)-f(x)\)。在涉及 \(w\) 的面上，
\[
 \mathcal F_{ij}(a)=\delta_i b_j-\delta_j b_i+O(\kappa^2).
\]
这是因为单位四元数的实部偏离一等于弦距平方的一半。把 \(\mathcal F''(a)\) 换成 \(U^0=1,a=0\) 的二阶导，误差每面至多 \(C\kappa\sum_{e\subset p}|w_e|^2\)。其平坦虚部恰为
\[
 L_{ij}(x)=2\{w_i(x)\times w_j(x+\hat i)
                    -w_j(x)\times w_i(x+\hat j)\}.
\]
两条边上各自的指数二阶导在平坦点均为实数。故该帽的非 Gram 项为
\[
 \sum_{i<j,x}(\delta_i b_j-\delta_j b_i)\cdot L_{ij}(x)
                  +O(\kappa^2\|w\|^2).                          \tag{G364.6}
\]

逐条 \(i\) 向直线看 \(\delta_i b_j\) 项。周期时移差无余项，开段 \(0,\ldots,N_i-1\) 时精确等于
\[
 b_j(N_i-1)\cdot L(N_i-2)-b_j(0)\cdot L(0)
       +\sum_{t=1}^{N_i-2} b_j(t)\cdot[L(t-1)-L(t)] .
\]
只有存在相应面的直线参与。内项逐个叉积取差，得到一根 \(w\) 乘一根沿 \(i\) 的邻差，位置平移重数有界。因此所有内项绝对和至多 \(C\kappa\|w\|\|\nabla_E w\|\)。**每个端点叉积恰含一根法向 \(i\) 边**，在起层 \(0\) 或末层 \(N_i-2\)。这些法向边的平方和已由 \(\|D_i^*w_i\|^2\) 控制。切向边仍用 \(\|w\|^2\) 控制，Cauchy 给同一上端。对 \(\delta_j b_i\) 交换轴名即可。真开壁相交时，逐线公式只在已有的面上求和，不产生额外角点项。

于是单帽损失至多 \(C\kappa\|w\|\|\nabla_E w\|+C\kappa^2\|w\|^2\)。用 G364.5 求和，再加局部化余项，得 G364.2 第二行。这个估计使用了有向和。若一开始换为 \(\max_p |F_p|\,\|u\|^2\)，一般会多损失一个 \(r\)。

## 4　逆迹与截面

令 \(X=\Delta_U\) 或 \(\mathcal A_U\)。在原积盒有
\[
 \begin{split}
 [1_{X\le C_0/t^2}]_{jj}&\le C(C_0)/v(t),\qquad 1\le t\le r,\\
 [(X+\tau^2)^{-1}]_{jj}&\le C\mathscr B,\qquad
 [(X+\tau^2)^{-2}]_{jj}\le C J .
 \end{split}                                                       \tag{G364.7}
\]
证明用 \(I-X/16\) 的非负谱。其每步运输的块范数受标量懒游走支配。方向块的运输为两正交阵的平均，Dirichlet 端的行和只会减小。标量周期、自由、Dirichlet 一维归一基分量平方至多 \(C/N_i\)，沿本向开轴的边阵列有 \(N_i-1\) 项。按频数从小到大，标量根有下界 \(c j^2/N_i^2\)，下标从零起。用 \((1-\lambda/16)^l\le e^{-l\lambda/16}\)，在 \(l\asymp t^2\) 的对角得到 \(C/v(t)\)。在低谱上这一次幂有正下界，有界小 \(t\) 直接用恒等阵。逆幂按 \(1,2,4,\ldots,r\) 的尺度分段，分别求和 \(Ct^2/v(t),Ct^4/v(t)\)，末段覆盖 \(\lambda\le C/r^2\)。第二项随 \(t\) 非减。第一项在第二短轴之前 \(\le1/t\)，之后非减。若给定 \(n\)，前段 \(t\le n\) 用 \(v(t)=t^4\)，后段 \(v(t)\ge n^3 t\)，即得两种 \(\mathscr B\)。

G364.2 用逆序、极小极大原理给
\[
 \#\{\lambda(G_U)\le C_0/t^2\}\le C(C_0)m/v(t),\quad
 [(G_U+\tau^2)^{-1}]_{jj}\le C\mathscr B,\quad
 \operatorname{Tr}(G_U+\tau^2)^{-2}\le CmJ .                   \tag{G364.8}
\]
这里只转移平方逆的迹。由正定序直接平方得逐点估计通常会失败。

在 \(\ker H^*\) 上 \(\|D_0^*u\|\le2\tau\|u\|\)。因此 \(B_0\) 的低奇异子空间上 \(G_0\le8\tau^2\) 按压缩二次型成立，维数 \(O(m/v(r))\)。点阵低根数也是这一量级。在 \(T\) 的像上
\[
 E_U(T\xi)\le C E_0(T\xi)\le
 C'(\|A\xi\|^2+5\tau^2\|\xi\|^2)\le C''\|A\xi\|^2 .
\]
对逆二次型用变分公式或将上式写成算子范数，得
\[
 C_T:=T(A^*A)^{-1}T^*\preceq C(\mathcal A_0+\tau^2)^{-1},
 \quad (C_T)_{jj}\le C\mathscr B,\quad
 \operatorname{Tr}C_T\le Cm\mathscr B,\qquad
 \operatorname{Tr}C_T^2\le CmJ .                               \tag{G364.9}
\]
最后一式再次按有序特征值比较。由 \(\|(B_UW(a)-B_0)T\|\le Cd\)，Gram 项相对误差 \(O(rd)\)。合并 G364.2 即得 G364.3 第一行。若把 \(A\) 换成均值处 \(B_*W_*T\)，两 Gram 也以相同精度比较。

## 5　轨道权与强凸

有 \(N_0=(P^*\Delta_0P)^{1/2}\)，\(N_a=(I+O(rd))N_0\)，因为 \(V_a=W(a)^{-1}D_U\) 与 \(D_0\) 之差的算子范数为 \(O(d)\)。于是 \(PN_a^{-1}\) 的行二范至多 \(C\sqrt{\mathscr B}\)，由 \(PN_0^{-2}P^*\preceq C(\Delta_0+\tau^2)^{-1}\) 和 G364.7。

沿边向量 \(u\) 取方向导数，\(V_a'\)、\(V_a''\) 在每根边仅有两端点块，分别为 \(O(|u_j|),O(|u_j|^2)\)。故
\[
 \|H^*V_a'PN_a^{-1}\|_{\rm HS}^2\le C\mathscr B\|u\|^2,\qquad
 |\operatorname{Tr}H^*V_a''PN_a^{-1}|\le C\sqrt{\mathscr B}\|u\|^2,
\]
第二式按边行与 \(H\) 的行配对。对数行列式的二阶导等于第二式中迹减去第一式中矩阵平方的迹，\(\log\det W\) 的二阶导另付 \(C\|u\|^2\)。取 \(u=T\xi\)，\(\|u\|^2\le r^2\|A\xi\|^2/4\)，得到 G364.3 全式。按 G23 的凸域高斯比较，随之有
\[
 \operatorname{Cov}_p z\preceq C\beta^{-1}(A^*A)^{-1},\qquad
 E_p|a_j-E_pa_j|^2\le C\mathscr B/\beta .
\]

**与行列式的接口。** 对 \(\widehat A=\max(\mathcal A_U,\tau^2 I)\)，由 G364.2 第一行和 \(\mathcal A_U+\tau^2 I\preceq2\widehat A\)，
\[
 \big\|\widehat A^{-1/2}(G_U-\mathcal A_U)\widehat A^{-1/2}\big\|
 \le 2C\kappa r=o(1).
\]
故 S8 处的相对扰动可直接用 \(\log(1+x)\ge x-Cx^2\)。配合那里沿 H14 的一次迹和平方迹上界，曲率项可取 \(C J\|F\|^2\)，抬低根及补周秩费用照旧。

**边界。** 以上足以替换 T6 中的强凸性和逆迹输入。T9 的压缩体积、HT8 的整圈排序、S2 的带源矩形尾均是分开的命题。特别，G364.2 没有给出 \(r^2\|B_U D_U\|=o(1)\)。

## 6　有限复算与反查

从本目录执行下列命令，仅需 Python 3 与 NumPy。使用固定种子和单线程，不读写数据文件。

~~~sh
python3 -IB gauge.py
~~~

1. 在 \(1\times2\times3\) 周期乘五点开段上，用整数边阵列核对平坦 Hodge 及 G364.6 的分部求和。平坦能量为 \(17942\)，分部前为 \(584\)，内项 \(54\)，端项 \(530\)。三轴分别重复 \(2,3,2\) 次后各数乘十二。略去端项会立刻使等式失败。
2. 取 \(1\times2\times1\) 周期乘 24 点开段，\(r=24,\ \beta=10^5\)，共 190 根正边。背景沿三周期的每步分别为 \(\exp(\mathbf i\theta_j)\)，\(\theta=(0.24,-0.12,0.18)\)，由覆盖格标架 \(\exp(\mathbf i\sum_j x_j\theta_j)\) 消掉。左乘对数最大模为 \(0.0035\) 的非平坦扰动得到中心。将另一固定随机向量正交投到截面并缩至 \(d=0.00125\)。程序对周期一的自环和周期二的异向行程按方向累加矩阵项。此例有 424 个高坐标，\(r^2\max_p|F_p|\simeq 3.4444\)。
3. 下表对整组矩阵做广义特征值分解。用四元数指数的一、二阶导组装作用 Hessian，轨道权用 \(L=[a]_\times\) 和 \(c=(1-|a|\cot |a|)/|a|^2\)，由 \(W^{-1}=I-L+cL^2\) 对行列式逐行求导。另在三个投影方向上用五点中心差分核对两种导数。小角函数用原点级数求值。下表保留六位小数，属于浮点对照。

|被测二次型|比较二次型|最小值|最大值|
|---|---|---:|---:|
|\(G_U+\tau^2 I\)|\(\mathcal A_U+\tau^2 I\)|0.911091|1.084102|
|非 Gram 项|\(\mathcal A_U+\tau^2 I\)|−0.090457|0.082617|
|\(T^*S''T\)|\(A^*A\)|0.979128|1.019134|
|\(\nabla_z^2(-\log p)\)|\(\beta A^*A\)|0.979949|1.019893|

\(C_T\) 对 \((\mathcal A_0+\tau^2)^{-1}\) 的最大同坐标对角比约为 \(0.85928\)，平方迹比（先平方后取迹）约为 \(0.01156\)。程序还检验 \(0\preceq C\preceq R\) 但 \((C^2)_{11}=25.25>(R^2)_{11}=1\) 的二阶矩阵对照，以及全一联络的常数根对逆对角贡献至少 \(r^2/m\)。这些检查用于查符号、重数、边界与矩阵求导，未模拟原 Wilson 概率，也不验证无界尺度的结论。
