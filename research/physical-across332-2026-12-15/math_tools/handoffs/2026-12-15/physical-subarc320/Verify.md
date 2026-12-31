# 短圆小分母近邻的直接节点与两类矩形的共同指数

2026-12-31。沿 Arc 的同史、正核、共同四体积减法、整数、提取次序和解析输入。记 \(N=\Delta Y,\ \Delta=a-b,\ a\to a_*=1/m>0,\ x=1+O(Y^{-1})\)，\(Y/T\) 在预定正紧段。这里只核对标量扣平台陈述。下文给出两项可替换的论证，并记录原推导的核查。

## 1　第二张网可直接取整

保留 [Subarc (12)](Subarc.md) 的第一张网和非零尾界。只须考虑反射、平移后的最简 \(\alpha=p/q\in(0,1/2]\)，其中
\[
 2\le q\le K\sqrt{Y/N},\qquad |Y(\theta-\alpha)|\le d_*/q,\qquad
 1<d_*\le9/8.
\]
先固定 \(K\)，再取小的 \(\lambda>0\)。记 \(n=\lfloor\lambda N\rfloor\)，
\(H=\lambda^{3/4}\sqrt{N/Y}\)，令 \(H\le1/32,\ 32K\lambda^{1/4}\le1\)。只需 \(N\ge2/\lambda\) 及充分大的 \(Y\)，故 \(q\le Y/4\)。置
\[
 s_{\rm L}=Y(\theta-\alpha)+x,\qquad s_i=s_{\rm L}+(i+1/2)H/n,\qquad 0\le i<n .
\]
晚层有 \(1/3\le s_i\le2\)。取 \(up+vq=1\) 的整数解。固定 \(d=2^{\lceil\log_2 q\rceil}\in[q,2q)\)。对每个 \(i\)，取奇整数 \(m_i\)，使
\[
 j_i=q m_i-u d,\qquad
 \left|j_i-\frac{Yd}{q s_i}\right|\le q,\qquad
 l_i=p m_i+v d.
\]
所取 \(j_i\) 在步长 \(2q\) 的等差数列上，总能就近取到。由
\[
 ql_i-pj_i=d,\qquad u l_i+v j_i=m_i
\]
且 \(m_i\) 为奇数，\((l_i,j_i)=1\)。另有 \(Y/4\le j_i\le7Y\)。令
\[
 \widehat s_i=Y(l_i/j_i-\alpha)=\frac{Yd}{qj_i},\qquad
 \eta_i=l_i/j_i-x/Y .
\]
则
\[
 |\widehat s_i-s_i|\le s_i\,q/j_i\le 8q/Y\le H/(4n),
 \qquad \frac{nq}{HY}\le K\lambda^{1/4}.
\]
所以 \(Y\eta_i\) 都在 \([Y\theta,Y\theta+H]\)，相邻间距至少 \(H/(2n)\)，且
\[
 qY|\eta_i-\alpha|\le d_*+qH\le d_*+K\lambda^{3/4}<2.
\]
这就以 \(c_0=1/4,\ C_0=7,\ D=2\) 获得 Arc (3)。不需要统计平移后的 Farey 空隙。第一张网选好后再缩 \(\lambda\) 不改变节点估计的常数。

截尾取 \(L_*=\zeta nY/H\)。原 §5 第一条等式的右边要保留 \(\zeta^2\)，正确尺度为
\[
 \frac{L_*^2}{Y^3}=\frac{\zeta^2 n^2}{H^2Y}
 =\frac{\zeta^2 n^2}{\lambda^{3/2}N}
 \ge \frac14\zeta^2\sqrt{\lambda}\,N.
\]
对 \(0<\lambda,\zeta\le1\)，和 \(N\) 取小后该下界依旧有效。上述间距使 Lagrange 权绝对和至多
\[
 (2n)^{n-1}\frac{2^{n-1}}{(n-1)!}\le(4e)^n.
\]
截后第 \(n\) 阶导数由扣平台后的系数绝对和控制。余项至多 \(C(2\pi e\zeta)^n\)，复值时可把目标误差转到正实轴后取实部再用实插值公式。先定 \(2\pi e\zeta<1/2\)，再缩 \(\lambda\) 使 \(\lambda\log(4e)\) 小于节点和截尾两个指数率的一半。因截尾率只降至常数乘 \(\sqrt{\lambda}\)，这与前述各约束相容。对剩余有界的 \(N\) 用系数绝对和。

## 2　两类端点矩形可共用 \(3\Delta/4\)

以 \(d=1,2\) 表示普通矩形的一根旁观边。设 \(Z_d(u,L;\omega)\) 取热时 \(u\)、空间 \((L,d,1)\) 和任意真实空间平移。写 \(R=du,\ \gamma=a-3\Delta/4=b+\Delta/4\ge a_*/8\)，末式取晚层。若 \(RL\asymp Y,\ L\to\infty,\ R\ge2-D/Y\)，则
\[
 |Z_d(u,L;0)-h|+\sum_{\mathbf k_i\ne0} e^{u\mu_i}
       \le C_D e^{\gamma RL},\qquad
 |Z_d(u,L;\omega)-h|\le 2C_D e^{\gamma RL}.                  \tag{V1}
\]
这同时适用于 Arc §3 的 \(u=X,d=1\) 与 \(u=X/2,d=2\)。这里没有主张原式 (2) 的 \(d=1,\ 3/2\le u<2-D/Y\) 也有这个节省。

先在 \(R,L\ge2\) 证明无缝项。因 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 及单调性，
\[
 P(\infty,R/d,d,1)\le P(\infty,2,1,1)\le \gamma,\qquad
 P(\infty,L,d,1)\le\gamma .
\]
故 \(Z_d(R/d,L;0)\) 作为 \(L\) 或 \(R\) 的热迹，首指数分别至多为 \(\gamma R\) 或 \(\gamma L\)，后一项已把物理热时除以 \(d\)。取 \(R,L\) 中较大者 \(z>8\)，另一项记 \(w\)。依次把 \(z\) 换成 \(iz/4\)，记读数 \(F_i\)，置 \(r=e^{-\gamma RL/4},\ H_i=r^i|F_i-h|\)。按 [C5](../physical-plateau313/Cold.md) 的正二差，
\[
 0\le F_4-2F_3+F_2\le r^{-1}(F_3-2F_2+F_1),\qquad
 H_4\le(1+4r+2r^2)\max_{1\le i\le3}H_i .
\]
各子步仍有两轴至少二，且面积至多原面积的 \(3/4\)。末端两轴在 \([2,8]\)，用 [A277.2](../physical-peakrelay277/README.md)。反向面积至少几何增长，故沿任一路径 \(\sum r\) 一致有界，得无缝项。这里始终只调整一个参数，不需要 \(R,L\) 交换后迹不变。

若 \(R\ge4\)，取 \(p=2\lceil RL\rceil+1\)，按 [O1](../physical-plateau313/Odd.md) 在热时 \(u\) 和 \(3u/4\) 分别取乘子一、步长为起始热时除以 \(p-1\)。平台在两条正二差中均相消，三项的面积相差至多一。故两处的非零标记权先有 \(C(1+RL)^4\) 乘各自面积指数的上界。在 \(\mu_i\ge a_*L/16\) 上，\(u\) 处二差的逐根乘子至少 \((a_*/(64d))^2\)，直接用该正二差。对余下非零标记从 \(3u/4\) 回到 \(u\) 至多付 \(e^{a_*RL/64}\)，而 \(\gamma RL/4\ge a_*RL/32\)，可吸收多项式。

若 \(2-D/Y\le R\le4\)，用 [Sign §1 S5](../physical-coldgap319/Sign.md) 的紧段结论，记 \(A=R P(\infty,R/d,d,1)\)。当 \(A\ge a_*/16\)，S5 直接给 \(C e^{LA}\)，且 \(A\le R\gamma+O_D(Y^{-1})\)，由 \(L=O(Y)\) 得 (V1)。当 \(A<a_*/16\)，取 \(p=2\lceil L\rceil+1\)，热时 \(u,u+u/(p-1),u+2u/(p-1)\) 的长轴首指数均至多 \(a_*/16+O(1/L)\)。沿 \(L\) 从一时用 A277.2 的割线及二阶和积分两次，得到各项减平台后至多 \(C(1+L)^2e^{a_*L/16}\)。再用 O1，多项式由 \(R\gamma\ge 3a_*/16\) 吸收。最后真平移与无缝迹之差至多两倍非零标记权，得 (V1)。本节只使用 S5 的普通紧段论证，未用 Sign S1 的额外斜率前件。

由于 \(XL=xY(1-t^2)\le Y+O(1)\)，(V1) 使两端负号行的上端均可取 \(C e^{aY-3N/4}\)。结合下节同一条下支撑，Arc (4) 的节点率可取 \(3/4\)。经过尾界和插值后的全角指数率一般会减小。

## 3　切口、负号角色与余量核查

**伸缩与投影。** 原列 \(E=(x,Y\eta), F=(0,Y)\) 在普通坐标上同时乘 \(\left(\begin{smallmatrix}1&t\\t&1\end{smallmatrix}\right)\)。若 \(\eta+x/Y=l/j,\ a'l+b'j=1\)，置 \(B_1=a'E+b'F,\ B_2=-jE+lF\)。则 \(F=jB_1+a'B_2\)，斜坐标两列为
\[
 (U,\phi V),\ (0,V),\qquad
 U=Y/j,\quad V=2jx,\quad \phi=(U-2a'x)/V.
\]
斜行乘 \(1+t,1-t\) 后，\(F_t/2\) 的系数始终是 \((j/2,a'/2)\)。因 \((j,a')=1\)，它给二阶群元。实际减法对两张读数同为体积 \(xY(1-t^2)\) 乘共同密度。每个热时幂和只插入该群元一次，取负号角色后仍为正谱。

这里用 [Disk §1.3](../physical-plateau313/Disk.md) 的联合方盒。单独代入保面积曲线上的 N5 不足以得到本形变。无插入总行在 \(s/R_0\) 的指数率 \(CYs/R_0\) 对分母一致，\(R_0=8\lceil Y\rceil\)。插入行在同一相对内盘用 [Transfer (1)–(4)](../physical-rootmarks308/Transfer.md) 的两次单轴换时和张量 Chebyshev 展开，只需每层每分母各自的几何界。实径正谱在有限角色中按同一幂和恢复。行列式乘积恒等式把总行归一后的无零单位圆传给两角色。半热时负号行由实总行的 \(e^{CY}\) 控制，故 [Operator N1、N4](../physical-plateau313/Operator.md) 确实给同一线性项的两侧下支撑。这里全迹不会乘回扣平台后的节点上端。

**两端。** 取 \(C=fE+nF,\ A=cE+dF,\ cn-df=1\)。令 \(r=f\eta+n,\ t=-fx/(Yr)\)，则 \(C_t=(0,L),\ A_t=(X,s')\)，其中
\[
 L=Yr(1-t^2),\quad X=x/r,\quad s'=Y(c\eta+d)+tcx,\quad F_t=-f A_t+c C_t.
\]
左端可取 \((f,n,c,d)=(1,0,0,-1)\)。右端表中 \(J=1\) 的两行可取 \((c,d)=(1,0)\)，\(J=(k-1)/2\) 的一行可取 \((-2,1)\)。由表中奇数取整，若 \(k=3,\ \alpha<1/3\)，则 \(1-3\alpha\in[1/q,1/2]\)。若 \(k\ge5,\ \alpha<1/3\)，则 \(\alpha<1/6\)，有 \(1-k\alpha>1/6\)。在 \(1/3\le\alpha<1/2\) 上，\(k(1/2-\alpha)-1/2\in[1/6,1/2)\)。另核对 \(\alpha=1/2\)。这些区间均给 \(1/q\le r_0=f\alpha+n\le1/2\)，且 \(|f|\le14qr_0\)。故 \(|r-r_0|\le14Dr_0/Y\)，\(L\gtrsim Y/q\to\infty,\ X\ge2-O_D(Y^{-1})\)。

写 \(W=e_y+F_t/2\)。换成 \(B=W+(f+1)A_t/2,\ C_t,\ H'=2W-F_t\)，相对于 \(E_t,F_t,W\) 的矩阵是
\[
 \begin{pmatrix}c(f+1)/2&f&0\\d(f+1)/2&n&-1\\1&0&2\end{pmatrix},
 \qquad \det=(f+1)(cn-df)-f=1.
\]
显式逆式为 \(A_t=2B-cC_t-H'\)，\(E_t=nA_t-dC_t\)，\(F_t=cC_t-fA_t\)，\(W=B-(f+1)A_t/2\)。故 \(H'=2e_y\)，新时间列 \(B\) 的读数是热时 \(X/2\)、双向余缝 \(((s'+cL)/2,1)\)。在形式对偶格上，\(H'\) 标签为 \(2k_W-k_F\)，与 \(k_F\) 奇偶相同。这只是换基校验，没有跨切口配对热谱。原 \(D\) 的热时 \(X\) 保留余缝 \(s'\)。

**消去平台。** 左右两端分别是 \(t_-<0<t_+\)。用 (V1) 后，\(2P_-(t)=(D(t)-h)-(D'(t)-h)\)。若 \(P_-(0)\ge1/2\)，下支撑按 \(t_+/(t_+-t_-),-t_-/(t_+-t_-)\) 求和，代价为
\[
 CY|t_-t_+|\le C q^2/Y\le CK^2/N .
\]
若 \(P_-(0)<1/2\)，则直接用 \(\gamma>0\)。中央处 \(D'(0)\) 的长边、旁观边两列换为 \((Y/2,1),(0,2)\)，短时间 \(x\) 中的实际平移为 \(Y\eta\)。由 Subarc (2)、(4) 有 \(|D'(0)-h|\le C e^{aY-3N/4}\)。再用 \(D(0)-h=2P_-(0)+D'(0)-h\)。这里只对负号行取对数，避免放大 \(h\)。

**原网与实参数。** 原 §4 的 Farey 计数也可用。平移后的段离中心至少 \(1/3\)，与其余小分母中心的距离由 \(Y/(qJ_*)\gtrsim N\) 保证。分母 \([B,2B)\) 的小端点在外扩段中至多 \(1+4B^2(H+C/B)/Y\) 个，每个至多两格且每格长 \(O(1/B)\)，故二进求和损失为 \(O(H/B_*+c_0H+\log(2+Y)/Y)\)。这与 \(H\asymp_\lambda\sqrt{N/Y}\) 相容。§1 的直接取整省去这一步。先固定有理 \(x,Y\) 时，所选 \(\eta_i\) 均为有理数，即使目标 \(\theta\) 为实数。对固定周数用 [Review §2 A2](../physical-coldgap319/Review.md) 的长边连续性，再用稍宽热时的绝对可和性逼近 \(x\)。边界可先缩小 \(\epsilon\) 并扩大固定热偏置和倍数紧段。上述结论只及标量扣平台，不会消去真实中心硬删窗的 \(O(Y^{-1/2})\) 误差。

## 4　有限复算

在本目录运行 `python3 -IB verify.py`。共 55,086 组通过，其中有 873 个取整区间、4,074 个直接节点及 1,746 对端点。标准库有理数复算包括按奇数等差数列就近取整、插值至首次非精确次数的余项、斜基底反算普通切口、形式对偶格的奇偶、端点二次代价和矩形热步长。它不检验 Wilson 实现、正核极限、行列式延拓或层间一致性。
