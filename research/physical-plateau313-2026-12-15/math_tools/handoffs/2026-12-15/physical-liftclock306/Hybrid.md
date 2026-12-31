# 薄周期高频积分的两段点规

2026-12-30。核查 [HT6](Torus.md) 与 [HD3](Direct.md) 的拼合。点、边、面算子和轨道权沿用 [G9–29](../physical-gauge143/README.md)。下文给出截面内的解析估计，另列实际好场覆盖和分母所需的假设。

## 1　结论

四维积盒 \(Q\) 的轴长为 \(N_i\)，至少一轴长 \(\ge r\ge 2\)。轴为周期或长度至少 \(L\ge r\) 的开段，情形同 HT5。记
\[
 m=\prod N_i,\quad v(u)=\prod\min(N_i,u),\quad n=\min N_i,\quad
 a=\min(n,r)/8,\quad \tau=1/r,\quad q=m/v(r)+m/L .
\]
允许 \(n\ll r\)，特别 \(v(u)\ge \min(n,u)^3 u\) 对 \(1\le u\le r\) 成立。置
\[
 \Lambda=1+\log r,\quad R=1+\Lambda r^2/v(r),\qquad
 J=\Lambda r^4/v(r),\quad
 \ell(X)=\operatorname{Tr}\log\max(X,\tau^2 I).
\]
以下 \(r\le C\beta^{1/4}\)。中心 \(U^0\) 和 HT5 凸截面内皆有 \(\|F\|_\infty\le C e_1\)，边对数记为 \(b\)，满足 \(\|b\|_\infty\le d\)。只要求 \(dr+e_1r^2=o(1)\)，也可用充分小的常数。取四元数面差 \(F=Q_1-Q_2\)，以 \(B\) 表其左导数，\(D\) 表点规导数，\(\Delta=D^*D,\ G=B^*B+DD^*\)。下标 \(0,*\) 分别指中心和无源高频均值。取
\[
 P=\text{点阵 }\Delta_0\text{ 上 }\lambda\ge4\tau^2\text{ 的正交列基},\qquad
 H=D_0P(P^*\Delta_0P)^{-1/2}.
\]
以 \(T,T'\) 分别记 \(B_0|_{\ker H^*}\) 奇异值 \(\ge2\tau\) 和其余的右列，\(l=\dim T\) 为列数。固定任一使截面非空的低坐标，写 \(b=b_{\rm lo}+Tz\)，\(A=B_0T\)。用 G17 的逐边指数左导 \(W\) 和
\[
 w(b)=\det W\ |\det(H^*W^{-1}DP)|,\qquad
 Z=\int w(b)\exp(-\beta\|F\|^2/2)\,dz .
\]
归一后记为 \(p\)，取 \(z_*=E_p z,\ b_*=b_{\rm lo}+Tz_*\)。则
\[
 \boxed{\log Z\le \tfrac l2\log(2\pi/\beta)-\ell(\Delta_*)
  +C\left[q\log\beta+
   m\left(e_1^2J+e_1d\,\Lambda(a^{-1}+r^3/v(r))
                 +\frac{R(R+\Lambda)}{\beta}\right)\right].}        \tag{Y1}
\]
这给出 HT6 所需 \(O(q\log\beta)\) 误差。确实 \(v(r)/a\le8r^3\)，故前两项每点乘 \(v(r)\) 至多 \(C\Lambda[(e_1r^2)^2+e_1r^2\,dr]\)。又 \(r\le v(r)\le r^4\)，
\[
 v(r)R^2\le2v(r)+2\Lambda^2r^4/v(r)\le Cr^4,\qquad
 v(r)R(R+\Lambda)\le C\Lambda r^4 .
\]
若 \(d=O(\beta^{-1/2}r),\ e_1=O(\beta^{-1/2})\)，后三项每点乘 \(v(r)\) 的和至多 \(C\Lambda r^4/\beta\)。固定幂余量下也可用较粗的 \(C m\Lambda^2(1+r^2/v(r))^2/\beta\) 代替 Y1 的 Taylor 项。

## 2　谱计数与截面

G11 的逐面恒等式给 \(\|BD\|\le Ce_1\) 及
\(G=\mathcal A+\mathcal C+\mathcal R\)，其中 \(\mathcal A\) 是四个方向的边 Laplace 块，异向项 \(\|\mathcal C\|\le Ce_1\)，同向项 \(\|\mathcal R\|\le Ce_1^2\)。周期极短时按覆盖格的有向边和逐角贡献相加，重复标签合并前仍逐项成立。对 \(X=\Delta,\mathcal A\)，\(1\le u\le r\)，
\[
 [1_{X\le C_0/u^2}]_{xx}\le C(C_0)/v(u).
 \tag{Y2}
\]
用 \((I-X/16)^k\)，\(k\asymp u^2\)，在该谱段取下界即可，有界小 \(u\) 用恒等阵。搬运收缩使其对角受标量懒游走控制，每轴 Fourier 或开段余弦、正弦展开给 \(C/\min(N_i,u)\)，本向开轴 Dirichlet 只删去端项。由此低根数 \(\le Cm/v(u)\)。
按二进尺度求逆的对角，\(u^2/v(u)\) 在第二短轴之前至多 \(1/u\)，其后非减。\(u^4/v(u)\) 始终非减。故
\[
 \sup_x[(X+\tau^2)^{-1}]_{xx}\le CR,\qquad
 \sup_x[(X+\tau^2)^{-2}]_{xx}\le CJ .
 \tag{Y3}
\]
\(G+\tau^2\asymp\mathcal A+\tau^2\)，所以一阶逆对角和平方逆的**迹**可转给 \(G\)；平方逆的对角不从此算子序推出。对 \(G\) 的低根计数也随之转移。照 G14，把 \(\mathcal A\) 各块低根抬到 \(\tau^2\)，异向一次迹为零，其余至多 \(Ce_1^2mJ\)，抬根和开轴补周期均只改 \(O(q)\) 秩。周期方向块是点阵及其酉共轭的均值，抬低根后用对数行列式凹性，再付回秩差。得到
\[
 \ell(G)\ge4\ell(\Delta)-C(q\log\beta+me_1^2J).                 \tag{Y4}
\]
这里的一阶逆迹也在 \(CmJ\) 以内。

在 \(\ker H^*\) 上有 \(\|D_0^*x\|\le2\tau\|x\|\)。故 \(\dim T'=O(q)\)，且
\[
 T(A^*A)^{-1}T^*\preceq C(G_0+\tau^2)^{-1}
                  \preceq C'(G_*+\tau^2)^{-1}.                   \tag{Y5}
\]
第一步在 \(T\) 像上用 \(G_0+\tau^2\preceq C B_0^*B_0\)，再用逆二次型的变分式。第二步由 \(B,D\) 各自变化 \(O(d)\) 及 \(dr=o(1)\) 给出。因此 \((A^*A)^{-1/2}\) 的奇异值大于 \(ct\) 的个数至多 \(C(c)m/v(t)\)（\(1\le t\le r\)），由 Y5 和极小极大原理。

令 \(N_b=H^*W^{-1}DP=(I+O(dr))(P^*\Delta_0P)^{1/2}\)。由 Y3，\(PN_b^{-1}\) 的逐行二范不超过 \(C\sqrt R\)。逐边微分 \(W^{-1}D\)，一次项乘逆的 Hilbert–Schmidt 范数平方、二次项乘逆后与 \(H\) 配对的迹绝对值分别至多 \(CR\|v\|^2,C\sqrt R\|v\|^2\)。因此 G22 改成
\[
 |\partial_v^2\log w|\le CR\|v\|^2 .
\]
作用 Hessian 中的 Gram 部分与 \(A^*A\) 可比，余项 \(O(e_1)\)。因 \(Rr^2/\beta\le C(1+\Lambda r)r^2/\beta=o(1)\)，仍有 \(\partial_z^2(-\log p)\succeq c\beta A^*A\)。在凸截面照 G23 的高斯配方与对数凹边缘化，
\[
 \operatorname{Cov}_p z\preceq C\beta^{-1}(A^*A)^{-1}.           \tag{Y6}
\]

## 3　只移动最短周期以内的点规

取固定光滑 \(\chi\)，在 \([0,1]\) 为零，\([4,\infty)\) 为一，值在 \([0,1]\) 内。以下省略星号时均指均值场，令
\[
 L_s=\chi(s^2\Delta)\Delta^+D^*,\qquad Q_a=L_aWT,\quad
 h(z)=Q_a(z-z_*).
\]
谱分解给 \(\|L_s\|\le s\)，另有
\[
                        \|L_s\|_{\infty\to\infty}\le Cs
                          \qquad(0<s\le r).                         \tag{Y7}
\]

**Y7 的无幂损证明。** 按 \(u=s,s/2,\ldots\) 写
\[
 L_s=\sum_u u^2 g(u^2\Delta)D^*,\qquad
 g(y)=(\chi(y)-\chi(y/4))/y.
\]
\(g\) 支于 \([1,16]\)，\(u<1/4\) 无贡献，\(1/4\le u\le1\) 同下述单位尺度估计。对 \(u\ge1\)，由 Y2，\(g(u^2\Delta)D^*\) 的行二范至多 \(C/(u\sqrt{v(u)})\)。距行点 \(O(u)\) 内的绝对和至多 \(C/u\)。

对远处用 \(\lambda=8(1-\cos\theta)\)。令 \(f(\theta)=g(u^2\lambda)\)，其 Fourier 系数 \(c_j\) 的 \(i\) 次前差分满足
\[
 |\delta^i c_j|\le C_{i,N}u^{-1-i}(1+|j|/u)^{-N},\quad 0\le i\le4.
\]
因为被积函数乘了 \((e^{-i\theta}-1)^i\)，支长 \(O(1/u)\)，第 \(N\) 阶导数为 \(O(u^{N-i})\)。以偶光滑帽 \(\eta(j/M)\) 截系数，帽在 \([-1/2,1/2]\) 上为一，支于 \([-1,1]\)，\(M=16\cdot2^k u,\ k\ge0\)。尾系数的 \(i\) 次差分绝对和至多 \(C_N2^{-kN}u^{-i}\)，由离散乘积法则及上式取更高衰减阶即得。取 \(i=0,4\) 做分部求和，余乘子满足
\[
                 |E_k(\lambda)|\le C_N2^{-kN}(1+u\sqrt\lambda)^{-4}.
\]
用 Y2 在 \(\sqrt\lambda\le 1/u\) 及 \(\sqrt\lambda\asymp 2^j/u\) 上分别求和，谱投影对角不超过 \(C2^{4j}/v(u)\)，故
\[
 [\Delta |E_k(\Delta)|^2]_{xx}\le C_N2^{-2kN}/(u^2v(u)).
\]
保留部分是次数 \(\le M\) 的多项式，乘 \(D^*\) 后支撑至多 \(M+1\) 步。距行点在 \(M+1\) 与 \(2M+1\) 之间的边至多 \(C2^{4k}v(u)\) 根。由行二范和 Cauchy，该壳绝对和至多 \(C_N2^{-(N-2)k}/u\)。求壳，再乘 \(u^2\) 求尺度得到 Y7。整个证明仅用点阵及标量热核，不要求曲率梯度界。

按各面首尾做 \(\exp(-h)\) 点规，记所得面差为 \(\widetilde F\)。由 Y7 和 \(T(z-z_*)=b-b_*\) 有 \(\|h\|_\infty\le Cad=o(1)\)。在
\[
 Y_*=B(I-DL_a)WT
\]
的像中取正交列基 \(O\)。令 \(Y(z)=O^*\widetilde F,\ K_z=\partial_zY\)，则 \(K_*=O^*Y_*\)。由 \(\|Y_*-A\|\le C(d+e_1a)=o(\tau)\)，有 \(K_*^*K_*\asymp A^*A\)。全域逐面求导给
\[
 \|(K_z-K_*)K_*^{-1}\|\le C(dr+e_1ar+ad)=o(1).
\]
打在点规的导数由 \(\|F\|_\infty\|Q_a\|\|K_*^{-1}\|\) 控制，打在边上的导数用 \(\|B_{U(b)}W(b)TK_*^{-1}\|\le C\)。沿两点间线段积分给单射，同时 \(K_z^*K_z\asymp A^*A\)。

## 4　行范数及平均 Taylor 误差

Y5 给 \(TK_z^{-1}\) 的逐行二范 \(\le C\sqrt R\)。对 \(Q_a K_z^{-1}\) 的点坐标 \(x\)，令 \(y=L_a^*e_x\)。因 \(u\le a\) 时 \(v(u)=u^4\)（只计 \(u\ge1\)），按 Y2 在 \(\lambda\ge a^{-2}\) 分段，
\[
 \|y\|^2=[\chi^2(a^2\Delta)\Delta^+]_{xx}\le C,\qquad
 [\chi^2(a^2\Delta)(\Delta^+)^2]_{xx}\le C\Lambda .
\]
\(a<1\) 时只需有界高谱段。由 Y5、\(W-I=O(d)\)、\(G\succeq DD^*\)，该行二范平方至多
\[
 C\langle W^*y,(G+\tau^2)^{-1}W^*y\rangle
 \le C\langle y,(DD^*+\tau^2)^{-1}y\rangle+Cd^2r^2\|y\|^2
 \le C\Lambda.                                                   \tag{Y8}
\]
末步用奇异值分解，主项的点乘子为
\(\chi^2(a^2\lambda)/[\lambda(\lambda+\tau^2)]\)，在零根取零。

为避免两次支付 \(\Lambda\)，再估 \(Q_a\) 的总二矩。置 \(E=D^*WT\)，则
\[
 \|E\|\le\|D_0^*T\|+Cd\le C/r.
\]
把 \(\chi(a^2\Delta)\Delta^+\) 按 \(\sqrt\lambda\asymp1/s\) 分段，尺度 \(1\le s\lesssim a\)，最小尺度合并有界高谱。把 \((A^*A)^{-1/2}\) 按奇异值 \(\asymp t\) 分段，\(1\le t\le r\)，同样合并小值。可用二幂尺度，约定 \(a<1\) 时上限换为 1。由 Y2、Y5，每对分段乘积的秩至多 \(Cm/v(\max(s,t))\)。从而
\[
 \|Q_a(A^*A)^{-1/2}\|_{\rm HS}
 \le \frac{C\sqrt m}{r}\sum_{s,t}
             \frac{s^2t}{\sqrt{v(\max(s,t))}}
 \le C\sqrt{ma/r}.                                                \tag{Y9}
\]
确实 \(t\le a\) 的和按 \(u=\max(s,t)\) 分组，每组 \(\le Cu\)，共 \(O(a)\)。\(t>a\) 用 \(v(t)\ge a^3t\)，和 \(\le C\sqrt{ar}\)。尺度向上取整只改绝对常数。由 Y6，
\[
 E_p\|h\|^2\le Cm a/(r\beta),\qquad E_p\|z-z_*\|^2\le CmR/\beta .
\]

逐面写 \(K_z=O^*(M_1 T+M_2Q_a)\)。沿高坐标方向 \(\xi\)，记 \(u_f\) 为面 \(f\) 的四边 \(|T\xi|\) 和两端 \(|Q_a\xi|\) 的和。\(M_i\) 每行局部，方向一、二阶导的系数分别为 \(O(u_f),O(u_f^2)\)。由 Y8 与 \(TK_z^{-1}\) 的行界，
\[
 \|(\partial_\xi K_z)K_z^{-1}\|_{\rm HS}^2+
 |\operatorname{Tr}((\partial_\xi^2 K_z)K_z^{-1})|
 \le C(R+\Lambda)\big(\|T\xi\|^2+\|Q_a\xi\|^2\big).
\]
二次导数按面行与 \(O\) 的行配对，后者范数至多一。结合 \(\log w\) 的二阶界，在 \(z_*\) Taylor，一次项平均为零，得到
\[
 \left|E_p\log\frac{|\det K_z|}{w(b)}
            -\log\frac{|\det K_*|}{w(b_*)}\right|
             \le Cm R(R+\Lambda)/\beta .                         \tag{Y10}
\]

## 5　均值处的压缩和体积

以下 \(B,D,W,G,\Delta\) 仍在均值场，\(P,T,H\) 仍在中心选取。令
\[
 C_P=P^*\Delta P,\quad L_P=P C_P^{-1}P^*D^*,\quad\Pi=DL_P,\qquad
 Y_P=B(I-\Pi)WT.
\]
有 \(\sigma_{\min}(DP)\ge2\tau-Cd\ge\tau,\ \|L_P\|\le r\)。对压缩逆只用
\[
 \log\det C_P\le\ell(\Delta)+Cq\log\beta,\quad
 \operatorname{Tr}C_P^{-2}\le CmJ .
\]
第一式用低点删维和交错，第二式先用 \(C_P^{-2}\preceq4(C_P+\tau^2)^{-2}\)，再按特征值交错与 Y3 取迹。没有把 \(P\) 当作 \(\Delta\) 的谱投影。

为核对 HD3，写 \({\cal J}=[(I-\Pi)WT,DP]\)，\({\cal K}=[B;P^*D^*]\)。先恢复投影掉的列分量，再添 \(WT'\) 作方阵，得到
\(\operatorname{vol}{\cal J}\ge w(b_*)\)，因剪切体积不变、添列范数至多一。对 \(x=(I-\Pi)WTz\) 和 \(y=DPv\)，
\[
 \|Bx\|\ge(2\tau-Cd-Ce_1r)\|z\|\ge\tau\|x\|,\quad
 P^*D^*x=0,\quad \|P^*D^*y\|\ge\tau\|y\|,\quad
 \|By\|\le Ce_1r\|y\|.
\]
由 \(x\perp y\)，\({\cal K}\) 在 \({\rm im}\,{\cal J}\) 上最小奇异值 \(\ge\tau-Ce_1r\ge c\tau\)。\({\cal K}^*{\cal K}\) 与 \(G\) 相差 \(O(q)\) 秩，压缩再删 \(O(q)\) 维，故低于 \(\tau^2\) 的压缩根也至多 \(O(q)\) 个。交错给
\[
 \log\operatorname{vol}({\cal K}{\cal J})
 \ge\log w(b_*)+\tfrac12\ell(G)-Cq\log\beta .
\]
另一方面，第一组下块为零，第二组上下块为 \(BDP,C_P\)。按两组列体积次乘并用 \(\log\det(I+X)\le\operatorname{Tr}X\)，
\[
 \log\operatorname{vol}({\cal K}{\cal J})
 \le\log\operatorname{vol}Y_P+\log\det C_P+Ce_1^2\operatorname{Tr} C_P^{-2}.
\]
于是由 Y4，
\[
 \log\frac{\operatorname{vol}Y_P}{w(b_*)}
 \ge\ell(\Delta)-C(q\log\beta+me_1^2J).                         \tag{Y11}
\]

## 6　从 \(L_P\) 换到 \(L_a\)

先说明两处低秩。其一，
\[
 P^*\Delta(L_r-L_P)=P^*(\chi(r^2\Delta)-I)D^* .
\]
右边秩 \(O(q)\)，而 \(P^*\Delta\) 满行秩，核维数 \(O(q)\)，故 \(\operatorname{rank}(L_r-L_P)=O(q)\)。其二，\(P^*D_0^*T=0\)，故 \(D_0^*T\) 的秩也为 \(O(q)\)。置
\[
 f(\lambda)=\frac{\chi(r^2\lambda)-\chi(a^2\lambda)}{\lambda},
 \quad f(0)=0,\qquad E_1=(D^*W-D_0^*)T,\quad \|E_1\|\le Cd .
\]
则 \(L_r-L_a=f(\Delta)D^*\)，且
\[
 Y_PK_*^{-1}=O+Z_{\rm lo}-BD f(\Delta)E_1K_*^{-1},\qquad
 Z_{\rm lo}=BD\big[(L_r-L_P)WT-f(\Delta)D_0^*T\big]K_*^{-1}.
\]
两项低秩之和满足 \(\|Z_{\rm lo}\|_1\le Cq e_1r^2\)，下标 1 指核范数。这里用了 \(\|L_P\|+\|L_r\|\le2r,\ \|D_0^*T\|\le2/r,\ \|f\|_\infty\le Cr^2,\ \|K_*^{-1}\|\le Cr\)。

另一项按 Y9 相同方法分段。此时 \(f\) 支于 \(r^{-2}\le\lambda\le4a^{-2}\)，尺度 \(\max(1,ca)\le s\le r\)。\(K_*^{-1}\) 的奇异值计数仍由 Y5 控制。每对分段的核范数至多秩乘算子范数，故
\[
 \begin{split}
 \|BD f(\Delta)E_1K_*^{-1}\|_1
 &\le Cm e_1d\sum_{s,t}\frac{s^2t}{v(\max(s,t))}\\
 &\le Cm e_1d\sum_{\max(1,ca)\le u\le r}\frac{u^3}{v(u)}
 \le Cm e_1d\,\Lambda(a^{-1}+r^3/v(r)).                          \tag{Y12}
 \end{split}
\]
各和只走二进尺度。固定 \(u=\max(s,t)\)，\(\sum s^2t\le Cu^3\)。最后 \(u^3/v(u)\) 的对数是 \(\log u\) 的凸函数，最大值在端点，左端按 \(v(u)=u^4\) 支付。这里无须两组奇异向量对齐。

若 \(O\) 为正交列，任意同型 \(X\) 满足
\(\log\operatorname{vol}(O+X)\le\sum_i\log(1+\sigma_i(X))\le\|X\|_1\)，由奇异值极小极大原理。又 \(\operatorname{vol}(Y_PK_*^{-1})=\operatorname{vol}(Y_P)/|\det K_*|\)。故 Y11 换成均值处读数只须多付 Y12 和 \(Cq e_1r^2\)。最后由单射、\(\|Y\|\le\|F\|\) 和 Jensen，
\[
 Z\exp E_p\log(|\det K_z|/w)\le(2\pi/\beta)^{l/2}.
\]
结合 Y10 得 Y1。

## 7　与好场及平坦分母的接口

* [短轴整圈记录](Chart.md) 只给第一次规变后的半径 \(d_0=O(er)\)。构造 \(\ker H^*\) 的代表还要 G15 和 G §4.1。若 \(r\le\beta^{1/4-\delta}\)，\(\delta>0\) 固定，取 \(b_0=\beta^\eta,\ 0<\eta<\delta/5,\ e=b_0/\sqrt\beta,\ d=b_0^4er,\ e_1=b_0e\)。此时 \(b_0^3d_0=o(d)\)，\(b_0^6rd_0+b_0^3rd+d^2/e_1+e_1r^2=o(1)\)。G15 的光滑乘子截断在多项式盒长下沿用，低谱梯度估计只用 Y2 和 \(er^2=o(1)\)。故 Y1 足以接在 HT5 后。若仅知 \(r=o(\beta^{1/4})\)，Y1 仍是截面内估计，不能把 L2 直接当成最终截面半径。
* 全一平坦中心用 G18 下端和 G32 的体积恒等式。设 \(m\le(2\lceil\beta^2\rceil)^4\)，取 \(\alpha=C\sqrt{R\log\beta/\beta}\)。有 \(r\alpha=o(1)\)，满足 G18 的点网重数证明。高坐标高斯的协方差为 \(\beta^{-1}(A^*A)^{-1}\)，由 Y3、Y5 和求并，\(\|Tz\|_\infty<\alpha/2\) 的质量至少一半。低坐标取二范 \(\le\beta^{-40}\)。对 \(b,-b\) 整体配对，G22 的损失为 \(CR\|b\|^2\)，作用的四阶损失为 \(C\beta\sum_j|b_j|^4\)，三次项抵消。先配对再对保留高斯作 Jensen，非负二、四次矩至多为未截高斯相应矩的两倍（低坐标平移另计）。故总损失 \(\le CmR^2/\beta+o(1)\)，每点乘 \(v(r)\) 后 \(\le Cr^4/\beta+o(1)\)。G32 在平坦中心用 Y4 的双向版本，得到 HT7。这里没有把 \(\alpha\) 逐边代进四次损失。
* 一阶逆对角不能沿用有界常数。例如全一场三条长 \(n\) 的短周期和一条长 \(r\) 的周期，点阵常数根已贡献 \(r^2/v(r)=r/n^3\)。另当只有一条短轴且 \(n\ll r\)，在 \(n\le u\le r\) 有 \(u^3/v(u)=1/n\)，Y12 中对数不得靠几何求和无条件删去。
