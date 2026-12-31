# 四块切割的独立端点核查

2026-12-30。对象为 [Cusp394 的 C1–C5](Cut.md)。**修订版的三线插值有条件通过。首轮审计把部分迹误看成完整矩阵，撤回旧版单次序 Cauchy 推导的通过意见。**在其正耦合、无扭转全迹、同一实表及 [N8](../physical-plateau313/Disk.md) 和 [N12](../physical-plateau313/Angle.md) 前件下，未发现方向、缝、归一化或 Cauchy 步骤的反例。下面逐个写明容易混淆的对应。末节给出只依靠普通双向热迹的形状估计。

## 有限边核

把 $R$ 定为复二维基本表示的实化，则 $\mathrm{Tr}(R(g)^{\otimes r})=(2\Re\mathrm{Tr}\,g)^r$。写 $R_r=R^{\otimes r}$。凡一面逆向经过正边 $A\to B$，其贡献为 $R_r(g^{-1})_{i_B i_A}=R_r(g)_{i_A i_B}$。因此同一端点上的两个面指标均按该端点记录。反射法向边时只互换端点，切向边则互换所邻的两面。

对一条旁观边，$\mathrm{Tr}R_r(ss'^{-1})=\sum_{ij}R_r(s)_{ij} R_r(s')_{ij}$。各系数非负，故所有旁观边的乘积 $K$ 是有限秩实正半定核。令 $U_g f(s)=f(g^{-1}\!\cdot s)$，则 $K$ 与 $U_g$ 交换。指定所有相邻平面面的阶后，真实边算子为
\[
 (K\otimes I)\int (U_g\otimes\rho(g))\,dg.
\]
核里出现 $K(s,g\cdot s')\rho(g)_{i_A i_B}$，不需要把 $\rho$ 换成逆矩阵。Haar 平均为正交投影，和第一因子交换。直和上保留换面算子 $J$ 同时交换阶和指标，它与正平方根交换。有限支撑上取实正交基即可。奇数阶截断的面权可能出现负值，纯旁观面留在格点张量内，后续用绝对值形式的 Cauchy。故全过程无须截断权逐点非负。也可只取偶数阶截断。

## C2 的四份原张量

对 $a\times d$ 整块，记 $X=(L,R)$，$H=(D,U)$，各侧从下至上或从左至右编号。$S$ 交换一对，$P$ 在上下每边反序并逐边施加 $J$，$Q$ 在左右每边同样处理。$P,Q$ 各自和对应的 $S$ 交换。用 $A(X,H)$ 表示张量，则
\[
 A(X,H)=A(SX,PH)=A(QX,SH).
\]
$P,Q$ 可同时按各腿的 $J$ 本征基理解为反序和符号。在
$\sum A(X,H)A(Y,H)A(Y,K)A(X,K)$ 中，四项选成下列格局
\[
\begin{array}{cc}
 A(QY,SH)& A(SQY,SPK)\\
 A(X,H)& A(SX,PK).
\end{array}
\]
每个横缝粘相反的左右侧，每个竖缝粘相反的上下侧。外部两对边也这样粘。$Q$ 在整条上排、$P$ 在整个右列的配对中消去，余下均为普通内积。因此确为周期 $2a\times2d$，没有 Klein 瓶闭合或残余 $J$。写成一般正交基时用两份 $Q$ 和两份 $P$ 的正交性求和即可。

## C3 的四组端点

仍用原文 $u=a-c$、$v=b-d$。设 $i=(i_0,i_1)$ 各长 $u$，$j=(j_0,j_1)$ 各长 $v$。令 $X=(l,r)$ 各长 $d$，$H=(z,t)$ 各长 $c$，$\Vert$ 表示同一边内的连接。按原格点张量 $[L,R,D,U]$ 的固定顺序定义
\[
 (A_i)_{X,H}=A[l,r,z\Vert i_1,i_0\Vert t],
 \qquad
 (B_j)_{H,X}=B[r\Vert j_1,j_0\Vert l,t,z].
\]
于是 $X$ 在同下标的 $A,B$ 间求和，$H$ 在异下标的 $A,B$ 间求和。$i^*=(i_1,i_0)$，$j^*=(j_1,j_0)$。例如 $A$ 顶部 $[0,u)$ 平移 $-f$ 对到另一份 $A$ 的底部 $[c,a)$，顶部 $[u,a)$ 平移 $-e$ 对到另一份 $B$ 的底部整边。$B$ 右下余段平移 $f$ 对到另一份 $B$ 的左上余段。各段内部顺序始终不变。

### C3 的修订是必要的

令 $A$ 的行标为 $X$，列标为 $(H,i)$。$B$ 作反方向排列，行标为 $H$，列标为 $(X,j)$。因此
\[
 P=\sum_i A_i A_i^t=AA^t,\qquad Q=\sum_j B_j B_j^t=BB^t.
\]
$B$ 的这种排列相对 C2 取了转置和整边排列，四次迹不变。另一方面 $\sum_j B_j^t B_j=\mathrm{Tr}_j(B^tB)$，其 Hilbert–Schmidt 范数可能严格大于 $\|B^tB\|_{\rm HS}$。

一个同时破坏两种固定次序的精确例子是 $a=b=2,c=d=1$，四腿指标为 0 或 1，实格点张量取
\[
 T_{l r d u}=\mathbf 1_{l+r=d+u}\,(l+r).
\]
它有两种反射和转轴对称。此时
\[
 P=Q=\begin{pmatrix}4&0&0&4\\0&8&0&0\\0&0&8&0\\4&0&0&20\end{pmatrix},
 \quad \mathrm{Tr}P^2=\mathrm{Tr}Q^2=576 .
\]
两种原次序的 $\sum_{i,j}\|B_j A_i\|_\mathrm{HS}^2$ 及 $\sum_{i,j}\|A_i B_j\|_\mathrm{HS}^2$ 都等于 656。真实四块迹为 516，故修订后的 C3 此处正确。该张量只检验代数，无须由 Wilson 原格实现。

### 三线插值的独立核对

在 $P,Q$ 的正支撑上取 $U_i=P^{-1/2}A_i,\ V_j=Q^{-1/2}B_j$，核上恒取零。$\mathrm{ran}\,A_i\subset\mathrm{ran}\,P$，因为 $\ker P=\bigcap_i\ker A_i^t$，$B$ 亦同。因此 $\sum U_iU_i^t=\Pi_P$、$\sum V_jV_j^t=\Pi_Q$ 是支撑投影，$A_i=P^{1/2}U_i$ 及 $B_j=Q^{1/2}V_j$ 精确成立。令
\[
 A_i(z)=P^zU_i,\qquad B_j(z)=Q^{1-z}V_j .
\]
零本征值对应项在整个闭条带恒零，包括虚轴。有限矩阵每一项都是有限个指数的和，在 $0\le\Re z\le1$ 上一致有界。用这些矩阵替换原四次迹，所得 $g(z)$ 全纯，迹中无共轭。下文用 $\dagger$ 表示厄米共轭，$i^*,j^*$ 仍只表示端点置换。

在 $\Re z=0$ 取 $M_{ij}=B_j(z)A_i(z)$。由 $|\mathrm{Tr}(MN)|\le\|M\|_{\rm HS}\|N\|_{\rm HS}$ 及置换对全和作 Cauchy，得到
\[
 |g(z)|\le\sum_{ij}\|M_{ij}\|_{\rm HS}^2
 =\sum_j\mathrm{Tr}(B_j(z)\Pi_P B_j(z)^\dagger)
 \le\mathrm{Tr}Q^2 .
\]
在 $\Re z=1$ 循环移一次，改取 $N_{ij}=A_i(z)B_{j^*}(z)$，则
$g(z)=\sum_{ij}\mathrm{Tr}(N_{ij}N_{i^*j^*})$，因为 $j^{**}=j$。这次 $\sum_j B_j(z) B_j(z)^\dagger=\Pi_Q$，同样得 $|g(z)|\le\mathrm{Tr}P^2$。若支撑为空则 $g=0$，其余情形三线定理在 $z=1/2$ 正好给 C3 的几何平均。复幂只用在有限矩阵内。未复化真实缝或原格权。

面积核算为 $2(ad+bc)=xT-uv$。同号负偏移由一个普通坐标反射并反转该周期列得到，两个右端矩形只交换次序。先有限格取截断极限，之后才用共同减法和相容格步。C1 可写成绝对值平方，符号问题就完全消失。

## C4–C5 和普通形状导数

在 C4 中 $Y=R_0+th/s$。因为 $-(q-w)+j=w-\delta$，$Y/s=q-w+jw/q$，所以 $sY-th=sR_0$。$w=-\delta$ 时 $t=-2s\delta$、$h=-s\delta/q$，可取右端两个矩形 $(Y-h,s+t)$ 和 $(Y+h,s-t)$。$w=+\delta$ 时 $t=0$，才读普通短热时间的角。$w=0$ 时读普通长热时间的角。三者均为同一实斜缝。

形状二阶可直接由普通双向热迹取得。设 $L=\log Z$，$S\asymp T$，$c\asymp1$，定义
\[
 G(\xi,\eta)=Z(S+\xi,c+\eta/T)/Z(S,c).
\]
在固定实方盒上，逐轴割线给 $|G|\le C$。只令一变量复化，另一变量保持实，用对应的普通热迹及三角不等式仍有同一上端。按 [Disk §1.3](../physical-plateau313/Disk.md) 的两向 Chebyshev 展开，系数至多 $C\rho^{-\max(m,n)}$，$\rho>1$ 固定。两变量在缩小的共同复方盒内全纯有界。$G(0,0)=1$，故再缩到统一无零盘。Cauchy 直接给
\[
 |\partial_S^m\partial_c^n L(S,c)|\le C_{mn} T^n,\qquad m+n\ge1 .
\]
这里不需要带标记实支的混合导数。取 $\delta\to0$ 时 $Y-S=O(\delta^2/T)$，$s-c=O(\delta^2/T^2)$，两矩形的线性项相消，其余至多 $CT^2\delta^2$。若 $T\delta$ 超出复盘，逐轴割线 $O(T\delta)$ 已足够。N8 只在零点使用一次，N12 保证有下支撑。$\tau_\pm=\pm\operatorname{arctanh}(\delta/q)$ 给目标角亏 $O(T^2\delta^2)$。取 $s=T/j-h$ 时 $q=js/(s-h)$、$\delta=jh/(s-h)=O(Th)$，故补时后为 $O(T^4h^2)$。最后 Fatou 读取 $2\pi^2 E k^2/T^2$，得到 C5。这里的 C5 仍为 $O(T^6)$。

单独运行 [check.py](squares.py) 的命令为 `python3 -IB squares.py`。穷举 729 个保两向反射与转轴对称的二元腿张量，全部满足 C3，104 个同时违反两种固定次序的中间上端。上述 516 另以 $\mathbb Z/8$ 上 $x-3y$ 的商格坐标直接穷举 $2^{16}$ 个边指派复核。

复跑原有例程 `python3 -IB cut.py` 得 8,281 组铺砌、1,539 组 C4、15 组直接二元网络均通过。该例程只检验有限代数，以上有限边核和同史极限的条件推理需单独核对。

保留余段指标的推广见 [插入矩阵与任意阶检验](OPEN.md)。
