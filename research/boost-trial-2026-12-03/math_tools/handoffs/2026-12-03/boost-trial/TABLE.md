# 三时间和固定有限表

## 一　时间真空中的一步损失

记 $I=(n_1<\cdots<n_m)$ 为固定非负整数表，$G=(P^{n_i}v)_i$，$A=G^*G,\ B=G^*PG$。沿用 [时间稿](TIME.md) 的同一十二次面词，允许任意给定的紧耦合区间 $0<\beta_-\le\beta\le\beta_+<\infty$。由 [STRIP](STRIP.md) 和 [NORMAL](NORMAL.md)，有依赖 I、耦合区间的 $c_I>0$，在各空间偶周期至少四的时间真空上
\[
                A-B\succeq c_I I_m,\qquad
                A-B\succeq [c_I/(5m)]A .                            \tag{9}
\]
证明用反证紧性。若有单位方向使一步损失趋零，令 $w=\sum a_iP^{n_i}v$。正收缩给 $\|(I-P)w\|^2\le\langle w,(I-P)w\rangle$。而 $(I-P)w$ 是正臂插入 $\sum a_i(v_{n_i}-v_{n_i+1})$ 对完整过去的预测。有限空间柱的条件独立由时间转移给出。取系数、耦合及局部场分布的收敛子列，每根空间周期可分别固定或趋于无穷。原作用有限组条件律连续且局部，故极限保留 [STRIP](STRIP.md) 所需条件。对任一有界连续过去柱词，配对趋零，故极限对全部过去的条件均值为零。极限系数多项式非零，乘 $1-x$ 后仍非零，违反 (1)。最后 $\|v\|_\infty^2<5$，故 $A\preceq 5m I_m$。此证明未交换无限条件期望与弱极限。

## 二　有限热圆上的完整矩阵

在普通 $2N$ 层热圆，$0\le n_1<\cdots<n_m<N$。$Y=(X_0,X_N),F_j=E[v_j|Y]$。目标 $F=(F_{n_i})$ 满足
\[
                     D=F^*F=(c_{n_i+n_j})\succeq d_I I_m ,
                       \qquad d_I>0 .                               \tag{10}
\]
其中 c 为同圆原矩。理由仍是紧性，若预测趋零，对每个外弧柱词配对都趋零。N 可固定，也可趋于无穷。前者极限外部为完整补弧，后者至少含全部固定过去，均违反 (1)。不用将有限热圆变为基态近似。时间真空和热圆 (9)、(10) 不是同一个矩阵。

若 $1\le n_1$，只取最早的 $m$ 把 $h=(F_0,\dots,F_{m-1})$ 即足够。下述下端不付未来位置之外的额外时间长度。记 $H=h^*F$，取 [TWELVE §2](../boost-prefix/TWELVE.md) 的同圆正矩测度 $\mu$，变量 $x\ge0$ 可大于一。$c_j=\int x^j\,d\mu,\ 0\le j<2N$。令
\[
 d\zeta=\frac1{m!}\prod_{i<j}(x_i-x_j)^2\prod_i d\mu(x_i),\quad
 J_a=\int(\prod x_i)^a\,d\zeta=\det(c_{a+i+j})_{0\le i,j<m}.
\]
$J_0,J_3\le5^m$，最后只到 $2m+1\le2N-1$。每个对角矩由平稳性和 Cauchy 上控。$J_2\ge d_{(1,\dots,m)}^m$ 来自 (10)，故 $J_1\ge J_2^2/5^m$。

设 $\gamma=m^{-1}\sum_i(n_i-i+1)\ge1$，i 从 1 起。交替行列式积分给
\[
 \det H=\int s_\lambda(x)\,d\zeta
 \ge \int(\prod x_i)^\gamma\,d\zeta
 \ge 5^m(J_1/5^m)^\gamma .                                       \tag{11}
\]
这里 $s_\lambda=\det[x_j^{n_i}]/\det[x_j^{i-1}]$，$\lambda$ 为 $n_i-i+1$ 的逆序。由 Schur 多项式的半标准表展开，所有单项式系数非负且对称，含重排后的首项。对这一轨道取算术几何平均即给第一处下界。亦可由交错幂行列式逐列相减导出的分支递推 $s_\lambda(x_1,\ldots,x_m)=\sum_{\lambda_i\ge\mu_i\ge\lambda_{i+1}}s_\mu(x_1,\ldots,x_{m-1})x_m^{|\lambda|-|\mu|}$ 得出。第二处用 Jensen。所需矩的有限性直接来自非负多项式比较，未要求存在 $2N$ 阶以后的矩。

## 三　整张负半墙的扣除

$\|F\|^2,\|h\|^2\le 5m$。令 $\lambda_*$ 是 (11) 下端除 $(5m)^{m-1}$，则 $\sigma_{\min}(H)\ge\lambda_*$。按 [PROJECT (2)](../boost-prefix/PROJECT.md) 在空间奇部有 $0\le S=QP_AQ\le1/2$。用同一个 J 取
\[
 Z=(I-P_A)\sum_{j=0}^J S^j h,\qquad 5m\,2^{-J}\le\lambda_*.
\]
则 $P_A Z=0$，$\|Z\|^2\le10m$，$\|Z^*F-H\|\le5m\,2^{-J-1}$，最终
\[
             F^*\Pi_ZF\succeq\frac{\lambda_*^2}{40m}I_m
                  \succeq\frac{\lambda_*^2}{200m^2}D .              \tag{12}
\]
第三行增量的零方向先用校正后的响应取，不借用未校正的叉积。第三个试词先对前两个试词做正交化，零方向的配对不变。也可用无限级数精确保留 H。校正项使用原作用的精确条件均值。若表含时刻 0，可用 h=F 和 (10)，此时不声称最早 m 把已有相同下端。

(9)–(12) 的下端由紧性选出。没有计算三时间常数或对应 J 的数值。若把固定时距整体右移、扩充时间表或使 $\beta\to\infty$，这里没有共同下端。有连续尾直达一的无隙正矩律仍能逐表通过。建议独立反查 (2) 的外部穷竭、(7) 的全降首项与非共振衔接。
