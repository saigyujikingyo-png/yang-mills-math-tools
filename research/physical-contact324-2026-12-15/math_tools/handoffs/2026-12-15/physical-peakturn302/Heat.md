# 下穿斜率与换轴热容的严格余量

沿 [本页首页](Audit.md) 的记号。先以 A277.2、9–12 及同史实表复算熵，再在 \(m\) 固定、\(L\to\infty\) 时使用 [负窗稿 L2–4](Negative.md) 和 [#142 PK11](../physical-peak142/README.md)。常数不要求对 \(m\) 一致。

## 一　保留峰头熵

沿 A277.7 让立方物理边长 \(u\) 连续变动，以本立方为单位，用 \(\tau=mL(u)\) 和
\[
                 \mathcal D(u)=\log Z_u(\tau,1)-L(u).
\]
与 A277.9 证明的穿越函数相差 \(-b\tau=O(T/X)\)，首末端仍分处 \(\log 2\) 两侧。取最后一次等于 \(\log 2\) 的位置。单轴热表、正中心二差和稍宽紧集上的割线使各偏导由差商一致逼近，故可沿物理实表求导。点表示 \(\log u\) 导数，\(\dot L=O(1/X)\) 来自固定短圆。三个短轴可交换，故
\[
 0\ge(\tau+m\dot L)\partial_t\log Z_u(\tau,1)
                   +3\partial_x\log Z_u(\tau,1)-\dot L .
\]
取最近的 A277.8 网格点并用该层 \(T_j\)，仍满足 A277.9。为同时转回两个偏导，可比较两份
\(\log Z_u(\tau+y,x)\) 与 \(\log Z_{\rm grid}(T+y,x)\)。
固定 \(|y|\le 2,\ |x-1|\le1/8\)，两份差为 \(O(T/X)\)，因物理空间和时间的相对误差各为 \(O(1/X)\)，长时割线界分别为 \(O(T),O(1)\)。在稍内段 \(\partial_x^2\log Z=O(T^2)\)、\(\partial_t^2\log Z=O(1)\)，分别用短边步 \(1/T\)、时间步一的双侧指数矩。取差商步 \(1/(T\sqrt X),1/\sqrt X\)，空间导误差与 \(T\) 倍时间导误差均为 \(O(T^2/\sqrt X)\)。因此在网格点上有
\[
                 -3 E_p\mu\ge T\partial_t\log Z(T,1)-o_m(1).       \tag{13}
\]
没有说每个仅满足 A277.9 的网格点都有这个符号。

取 A277.11 的峰头 \(\mathcal I=\{i:c-w_i\ge c/2\}\)。记 \(U=\sum_{\mathcal I}e^{T\lambda_i(1)}\)，\(\pi_i=e^{T\lambda_i(1)}/U\)。由 A277.11 及其固定复小圆上的导数控制，\(U=X+O_m(T^2\sqrt X+T)\)，且
\[
  T\partial_t\log Z(T,1)
   =\frac{U}{Z(T,1)}(\log U-H(\pi))+o_m(1)
   =\frac{L-H(\pi)}2+o_m(1).
\]
从 \(F\) 换回 \(Z\) 只减 \(bT=O(T/X)\)，\(\pi\) 不动。原表按 A277.2 有 \(|\mathcal I|\le C m^2\)。代入 (13)，使用
\[
 H(p)=\log Z(T,1)-E_p\mu=L+\log2+DL/2+o_m(1)
\]
即得 (1) 的熵和第一个 \(D\) 下端。由 (13) 也知整个过程的换轴均值为严格负的 \(L\) 量级或更低。

仅需原热容常数时，[窗口证明 (4)](Windows.md) 已足够。该式的二阶中心差商取步长 \(L^{-1/4}\)，四阶导数用稍宽段上的指数矩控制。故 \(2E_p V^j=E_{p'}(V')^j+o_m(1)\) 对 \(j=1,2\) 成立。于是
\[
 C_\perp/L^2=D^2/4+\tfrac12\operatorname{Var}_{p'}V'+o_m(1).
\]
这也复核了 #302 OB6 的系数。若 \(C_\perp/L^2\to1/36\)，对角选列上 \(D\to1/3\)，\(V'\to1/3\) 于均方。对固定 \(m\) 的 (4) 作子列极限或用 OB5 的紧区间连续测试，原 \(V\) 的弱极限是零和 \(1/3\) 各一半。该结论不要求原 \(V\) 的零点附近只有整数个精确零根。

## 二　碰撞时的矩阵表达

对固定 \(m\) 的任一晚层列，先取子列，使原时间谱 \(\lambda_i(1)\) 的前 \(d\) 份趋于 \(a_*=1/m>0\)，其余低一固定正量。存在这样的 \(d\)，因为 \(A(1)\to a_*\)，而 A277.2 给 \(\lambda_i(1)\ge a_*/2\) 的重数上端。保留这些趋于首值的全部副本，哪怕在 \(T\) 的热权已经微小。

按 负窗稿 L2，在 \(z=x-1\) 的固定小复盘，前 \(d\) 份有全纯系数的首一多项式表示，记根为 \(\alpha_i(z)\)，在实轴全实。对 \(t=T\) 有
\[
 Z(T,1+z)=h_n+\sum_{i=1}^d e^{T\alpha_i(z)}
                         +O(e^{T(a-\epsilon)}),\quad \epsilon>0 .
\]
这里 \(h_n\) 表示当前网格所属层的 A277.2 平台，\(h_n=X+O(1)\)。这一步用平台扣除后的复矩形上端和实段谱隙，未要求下穿点 \(A'_+(1)<0\)。由 Cauchy 估计余项的前两阶导也满足同一指数上端。按 PK11 取实轴厄米的多项式矩阵 \(H_n(z)\)，其无序谱与上述根组配对误差 \(O(|z|^4)\)。每层先固定 \(T\)，故首簇指数和在零点的值、前两阶导与 \(\operatorname{Tr}e^{T H_n(z)}\) **相同**。不需要先对变化的 \(T\) 统一求这一配对误差的导数。

对矩阵作常酉共轭，使
\[
 H_n(0)=\operatorname{diag}(\lambda_i(1))_{i\le d},\quad
 J_n=H_n'(0),\quad K_n=H_n''(0),\quad
 \sigma_n=e^{T H_n(0)}/\operatorname{Tr}e^{T H_n(0)}.
\]
取 \(\ell_n=\operatorname{Tr}\sigma_n J_n,\ U_n=J_n-\ell_n I\)，定义
\[
 W_n=\int_0^1\operatorname{Tr}
           (\sigma_n^r U_n\sigma_n^{1-r}U_n)\,dr\ge0 .
\]
由指数幂级数微分和迹的循环性，首簇对数的前两阶导为 \(T\ell_n\) 和 \(T\operatorname{Tr}\sigma_n K_n+T^2 W_n\)。首簇在原 \(Z(T,1)\) 的比例为 \(1/2+O(e^{-cT})\)，这里 \(c>0\) 可依赖当前子列，因 \(Ta=L+O_m(1)\)。因此
\[
\begin{split}
 E_p\mu&=\tfrac12T\ell_n+O(e^{-c'T}),\\
 C_\perp-(E_p\mu)^2
   &=\tfrac12 T(\operatorname{Tr}\sigma_n K_n+T W_n)+O(e^{-c'T}).
\end{split}                                                       \tag{14}
\]
确实 \(w=1/2\) 时，混合的二阶对数导含 \(w(1-w)(T\ell_n)^2=(wT\ell_n)^2\)。有界矩阵和 \(T^2\) 因子可吸收到稍小的 \(c'\) 中。

## 三　两向压强给出的改进

由 P3 有 \(A(1+r)\le q(1+r)+(a-q)/(1+r)\) 对 \(r\ge0\) 成立。令 \(r=T^{-1/2}\)。PK11、首根上端及矩阵 Taylor 式给
\[
 \operatorname{Tr}\sigma_n H_n(0)+r\ell_n
   \le \lambda_{\max} H_n(r)+O_m(r^2)
   \le a+(2q-a)r+O_m(r^2).
\]
沿当前子列，\(0\le a-\operatorname{Tr}\sigma_n H_n(0)\le\log(d)/T\)，由对数迹和熵的恒等式。故 \(\ell_n\le2q-a+O_m(T^{-1/2})\)，代入 (14) 得
\[
                 D\ge1-2q/a-O_m(L^{-1/2}).                       \tag{15}
\]
这里 \(aT=L+O_m(1)\)，\(q/a\le1\)。若固定 \(m\) 时不存在统一的 \(C_m\)，便可取 \(\sqrt L(1-2q/a-D)\to+\infty\) 的列，其按上法取得的子列已与 (15) 矛盾。合并 (13) 即有 \(B-D=O_m(L^{-1/2})\)。该证明仅是一条短轴上的定量估计，不用 混合稿 的混合曲率或多向支撑假设。

## 四　为何热容余量严格为正

反设固定 \(m\) 时 \(2[C_\perp-(E_p\mu)^2]/T\) 可沿晚层列取到上极限非正。按 §二取子列，再取列使 \(H_n\) 系数收敛到 \(H\)，\(\sigma_n\to\sigma,\ \ell_n\to\ell\)。矩阵有固定次数和一致系数上端。\(H(0)=a_*I\)，由 (13)–(14)，
\[
             \ell\le-1/(3m)<0 .
\]
因 \(\operatorname{Tr}\sigma_n K_n\) 有界，反设及 (14) 迫使 \(T W_n=O(1)\)。

写 \(p_{ni}=(\sigma_n)_{ii}>0\)。在此基中
\[
 W_n=\sum_{i,j}|(U_n)_{ij}|^2
              \int_0^1 p_{ni}^{\,r}p_{nj}^{\,1-r}\,dr .
\]
若 \(\sigma_{ii}>0\)，则对每个 \(j\le d\)，
\[
 T\int_0^1 p_{ni}^{\,r}p_{nj}^{\,1-r}\,dr
   \ \ge\frac{T p_{ni}}{1+T|\lambda_i(1)-\lambda_j(1)|}
     \ \longrightarrow\ +\infty.                               \tag{16}
\]
这是由 \((1-e^{-u})/u\ge1/(1+u)\) 及整簇能级差趋零。即使 \(p_{nj}\to0\) 也成立。因而所有这些 \(i\) 的 \(U_n\) 行都趋零。厄米性给
\[
                    \operatorname{Ran}\sigma
                        \subset\ker(H'(0)-\ell I).
\]
这一步不能把 \(W_n\) 粗换成只有对角项的经典方差，后者看不到非对角的耦合。

按 负窗稿 L3–4，极限根的实解析芽写为 \(a_*+s_j z+b_j z^2/2+O(z^3)\)，每一份 \(s_j<0\) 都有 \(b_j>0\)。由 PK11 的四阶配对，\(H''(0)\) 压到 \(\ker(H'(0)-\ell I)\) 后的谱恰是 \(s_j=\ell\) 组的 \(b_j\)。为直接核对，取正实 \(z\downarrow0\) 及对应的一组标准正交特征向量，取列使向量同时收敛。方程先减 \(a_* I\) 再除 \(z\)，得极限向量是相应斜率空间的基，再投到该空间、减去一次项、除 \(z^2/2\)，得压缩的二阶特征值。故
\[
     \lim\operatorname{Tr}\sigma_n K_n
         =\operatorname{Tr}\sigma H''(0)>0 .
\]
与 \(W_n\ge0\)、(14) 和反设矛盾。按同样的逐列反证，对固定 \(m\) 有统一的 \(c_m>0\)，充分晚时 \(C_\perp-(E_p\mu)^2\ge c_m L\)。对角取得足够晚可写成至少 \(L^{1-o(1)}\) 的余量。未从 L4 抽出关于 \(m\) 的统一模数。
