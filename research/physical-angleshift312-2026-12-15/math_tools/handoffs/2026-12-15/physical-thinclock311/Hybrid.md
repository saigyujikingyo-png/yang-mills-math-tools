# 薄周期高频积分的两段点规

2026-12-30。核查 [HT6](../physical-liftclock306/Torus.md) 与 [HD3](../physical-liftclock306/Direct.md) 的拼合。点、边、面算子和轨道权沿用 [G9–29](../physical-gauge143/README.md)。下文给出截面内的解析估计，另列实际好场覆盖和分母所需的假设。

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
以 \(T,T'\) 分别记 \(B_0|_{\ker H^*}\) 奇异值 \(\ge2\tau\) 和其余的右列，\(l\) 为 \(T\) 的列数。固定任一使截面非空的低坐标，写 \(b=b_{\rm lo}+Tz\)，\(A=B_0T\)。用 G17 的逐边指数左导 \(W\) 和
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
\(G+\tau^2\asymp\mathcal A+\tau^2\)，所以一阶逆对角和平方逆的**迹**可转给 \(G\)。平方逆的对角不从此算子序推出。对 \(G\) 的低根计数也随之转移。照 G14，把 \(\mathcal A\) 各块低根抬到 \(\tau^2\)，异向一次迹为零，其余至多 \(Ce_1^2mJ\)，抬根和开轴补周期均只改 \(O(q)\) 秩。周期方向块是点阵及其酉共轭的均值，抬低根后用对数行列式凹性，再付回秩差。得到
\[
 \ell(G)\ge4\ell(\Delta)-C(q\log\beta+me_1^2J).                 \tag{Y4}
\]
这里的一阶逆迹也在 \(CmJ\) 以内。

在 \(\ker H^*\) 上有 \(\|D_0^*x\|\le2\tau\|x\|\)。故 \(\#\operatorname{cols}T'=O(q)\)，且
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

* [短轴整圈记录](../physical-liftclock306/Chart.md) 只给第一次规变后的半径 \(d_0=O(er)\)。§8 补上到 \(\ker H^*\) 的规约，仍为 \(O(er)\)。有固定幂余量时也可独立沿用 G15 和 G §4.1。设 \(r\le\beta^{1/4-\delta}\)，\(\delta>0\) 固定，取 \(b_0=\beta^\eta,\ 0<\eta<\delta/5,\ e=b_0/\sqrt\beta,\ d=b_0^4er,\ e_1=b_0e\)。此时 \(b_0^3d_0=o(d)\)，\(b_0^6rd_0+b_0^3rd+d^2/e_1+e_1r^2=o(1)\)。G15 的光滑乘子截断在多项式盒长下沿用，低谱梯度估计只用 Y2 和 \(er^2=o(1)\)。故 Y1 足以接在 HT5 后。
* 全一平坦中心用 G18 下端和 G32 的体积恒等式。在 HT7 的 \(L=\lceil\beta^2\rceil,\ m\le(2L)^4\) 下有 \(v(r)\le L\)，取 \(\alpha=C\sqrt{R\log\beta/\beta}\)。有 \(r\alpha=o(1)\)，满足 G18 的点网重数证明。高坐标高斯的协方差为 \(\beta^{-1}(A^*A)^{-1}\)，由 Y3、Y5 和求并，\(\|Tz\|_\infty<\alpha/2\) 的质量至少一半。低坐标取二范 \(\le\beta^{-40}\)。对 \(b,-b\) 整体配对，G22 的损失为 \(CR\|b\|^2\)，作用的四阶损失为 \(C\beta\sum_j|b_j|^4\)，三次项抵消。先配对再对保留高斯作 Jensen，非负二、四次矩至多为未截高斯相应矩的两倍（低坐标平移另计）。故总损失 \(\le CmR^2/\beta+o(1)\)，每点乘 \(v(r)\) 后 \(\le Cr^4/\beta+o(1)\)。G32 在平坦中心用 Y4 的双向版本，得到 HT7。这里没有把 \(\alpha\) 逐边代进四次损失。
* 一阶逆对角不能沿用有界常数。例如全一场三条长 \(n\) 的短周期和一条长 \(r\) 的周期，点阵常数根已贡献 \(r^2/v(r)=r/n^3\)。另当只有一条短轴且 \(n\ll r\)，在 \(n\le u\le r\) 有 \(u^3/v(u)=1/n\)，Y12 中对数不得靠几何求和无条件删去。

## 8　补齐 L2 到 HT5 的无幂损规约

本节给 §7 第一条的加强。设中心 \(U^0\) 与原场在 L2 首次规变后均满足 \(\|F\|_\infty\le e\)，后者写成 \(U(b^0)\)，\(\|b^0\|_\infty\le d_0=C_0er\)，其中 \(C_0\ge1\) 固定。若 \(er^2\) 充分小，两场之间还可再做点规变使
\[
       b\in\ker H^*,\qquad \|b\|_\infty\le C d_0 .              \tag{Y13}
\]
故在 HT5 取 \(d=C_1er,\ e_1=C_2e\) 即有内区代表，常数依次取大。该结论只控制规约半径，带源单面尾与坏盒比例仍须按实际 \(e\) 核算。

### 8.1　连续求解

本节 \(D_0,\Delta_0,B_0,L_r\) 全在中心取值。除 Y7 外，用
\[
 \|(I-\chi(r^2\Delta_0))D_0^*\|_{\infty\to\infty}\le C/r.       \tag{Y14}
\]
把 Y7 证明中单个 \(g\) 换成 \(1-\chi\)，取 \(u=r\)。其支在 \([0,4]\)，行二范仍由 \(\lambda\le4/r^2\) 及 Y2 控制，Fourier 尾的前差分估计只用支长和导数上界，在零点处仍成立。

令 \(t\in[0,1]\)，用点规 \(\exp h\) 作用在 \(U(tb^0)\) 上，所得边对数为
\[
 x=tb^0+D_0h+N(h,tb^0),\qquad y=tb^0+N(h,tb^0).
\]
在小量区，G §4.1 的局部展开给
\[
 \begin{split}
 \|N\|_\infty&\le C(\|h\|_\infty+d_0)(\|D_0h\|_\infty+d_0),\\
 \|\partial_h N[\eta]\|_2&\le C\big[(\|h\|_\infty+d_0)\|D_0\eta\|_2
                      +(\|D_0h\|_\infty+d_0)\|\eta\|_2\big].
 \end{split}
\]
这里把 \(\log(\exp u\exp z\exp(-v))\) 的非线性余项写成 \(u,z,u-v\) 的函数，它及其 \(u\) 偏导在 \(z=u-v=0\) 恒为零，所有一阶导在原点消失。取
\[
 \|h\|_{X_p}=r^{-1}\|h\|_p+\|D_0h\|_p,\qquad
 h=-L_r y,\qquad \|h\|_{X_\infty}\le K d_0.                     \tag{Y15}
\]
先固定足够大的常数 \(K\)，再令 \(er^2\) 充分小。整个闭球内 \(\|N\|_\infty\le CK^2r d_0^2\le d_0\)。又 \(\|L_r\|_{2\to2}\le r,\ \|D_0L_r\|_{2\to2}\le1\)，故右端对 \(h\) 的导数在 \(X_2\) 范数下至多 \(CKr d_0<1/2\)。方程的线性化可逆。\(t=0\) 时 \(h=0\) 是解。只须排除闭球边界上的解，存在解的参数集合就由有限维隐函数定理为开集、由紧性为闭集，因而包含 1。

### 8.2　边界先验

在闭球内任何解上，Y7、Y14 给
\[
 \|h\|_\infty\le Cr d_0,\quad
 D_0^*x=(I-\chi(r^2\Delta_0))D_0^*y,\qquad
 \|D_0^*x\|_\infty\le Cd_0/r .                                 \tag{Y16}
\]
常数不依赖 \(K\)。沿 \(t\) 的二阶微分逐面有界于 \(C d_0^2\)，故 \(F(U(tb^0))\) 与两端面差的线性插值相差 \(O(d_0^2)\)，全程 \(\|F\|_\infty\le Ce\)。点规保持这一界。把 \(F(U(x))\) 在零处展开，
\[
                \|B_0x\|_\infty\le Ce+C\|x\|_\infty^2.          \tag{Y17}
\]

在任一读数边周围提升到覆盖格。开段按 G15 镜像加倍，折返边为一，对数取零，反向边对数为原对数按中心逆搬运再取负，点函数偶延拓。因此 \(D_0^*x\) 偶延拓，关系 \(x=y+D_0h\) 保持。反射面为原面的换向或退化面，故扩大后的中心及 \(U(x)\) 小面仍有相同上界，Y17 可由展开重得。取读数边半径 \(3r+10\) 内的中心坐标树规，逐边偏差 \(O(er)\)。同时按起点伴随搬运边对数，按各顶点搬运点函数。普通点差分记为 \(\nabla\)，有向面旋度记为 \(d_1\)。此规中 \(D_0,\ D_0^*,\ B_0\) 分别和 \(\nabla,\nabla^*,d_1\) 逐行相差 \(O(er)\)，最后一项把三色旋度嵌入纯虚四元数。写 \(X=\|x\|_\infty\)，则局部有
\[
 \|\nabla^*x\|_\infty+\|d_1x\|_\infty
       \le C(d_0/r+e+X^2+er X).
\]
取读数边处为一、支于半径 \(2r\) 的标量帽 \(\zeta\)，邻差 \(O(1/r)\)，在边起点读帽，乘后补零。以上右端只再加 \(CX/r\)。另由 Y16，
\[
 \zeta x=\nabla(\zeta h)+g,\qquad
 \|g\|_\infty\le C(d_0+(er+1/r)\|h\|_\infty)\le Cd_0.           \tag{Y18}
\]
所有常数与 \(K\) 无关。

在无限格，普通边上有逐分量恒等式
\(\Delta_{\rm sc}=\nabla\nabla^*+d_1^*d_1\)。记 \(P_0=I-\Delta_{\rm sc}/16\)，取 \(J_0=\lfloor\epsilon^2r^2\rfloor\)，\(\epsilon\in(0,1)\) 为固定小常数。用恒等式
\[
 \zeta x=P_0^{J_0}(\zeta x)
 +\frac1{16}\sum_{j<J_0}P_0^j(\nabla\nabla^*+d_1^*d_1)(\zeta x).
\]
\(P_0^j\) 的任意一次差分核绝对和 \(\le C/\sqrt{1+j}\)，由单轴懒二项式分布及单峰性即得，见 G16。首项用 Y18，\(\sqrt{1+J_0}\ge\epsilon r\)，故至多 \(C d_0/\epsilon\)。和项分别将 \(\nabla\) 或 \(d_1^*\) 移到核上，合计至多 \(C\epsilon r(d_0/r+e+X^2+(er+1/r)X)\)。在最大模边取值给
\[
 X\le C d_0/\epsilon+C\epsilon(1+er^2+rX)X.
\]
先取 \(\epsilon\) 小。闭球上 \(X\le(K+2)d_0\)，故再使 \(er^2\) 充分小后 \(X\le C'd_0\)，\(C'\) 不依赖 \(K\)。由 Y16 和 \(D_0h=x-y\)，\(\|h\|_{X_\infty}\le C''d_0\)。于是预取 \(K>2C''\) 即排除边界，完成连续求解。Y16 的右端在 \(\Delta_0\ge4\tau^2\) 为零，故 \(H^*x=0\)，得到 Y13。最后 \(d^2/e=O(er^2)\)，实际小面与线性截断条件均有内区余量。

## 9　有限复算与反查

从本目录执行 `python3 -IB hybrid.py`。仅用 Python 3.10 以上标准库，不写文件。一次复算约一秒。

1. 在 2,271 个含非二幂短轴的几何上用有理数核 Y3、Y9 和 Y12 的分段预算。Y9 另用左右正交分段的 Hilbert–Schmidt 平方相加。三短轴常数根及单短轴平台各作反例对照。
2. 在精确有理矩阵上让均值点阵的低、高谱相对中心发生旋转。检查 \(P^*\Delta P\) 的压缩逆、列剪切、体积、低秩分离和 Y12 前的两项符号。该例同时见证 \((P^*\Delta P)^{-1}\ne P^*\Delta^+P\)。
3. 两开轴、周期一与周期二并存时，用非对称正交搬运检查梯度和散度的镜像延拓，另逐个核对 576 个普通边色坐标的 Hodge 恒等式。脚本不验证无限族估计、非线性延拓及 Wilson 积分，它们依赖上文解析证明。
