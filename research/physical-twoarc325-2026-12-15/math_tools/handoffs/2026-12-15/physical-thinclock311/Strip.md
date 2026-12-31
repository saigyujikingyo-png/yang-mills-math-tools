# 宽一矩形与超过四次根的角尺度

2026-12-30。沿用 #306 的 `Torus.md`、`Chart.md`、`Second.md`、`Support.md`、`Trace.md`、`Log.md`。G、H、GP 分别指 `physical-gauge143`、`physical-heat144`、`physical-fourpath286/Gaussian.md`。四维纯基本表示 \(SU(2)\) 各向同性 Wilson 原律，纵长 \(N\)，最短横周 \(n_0\)，固定横距，预定双表。以下将 T1 的充分条件换成
\[
 \boxed{\quad\liminf_{\beta\to\infty}
    \frac{\log n_0}{\log\beta}>\frac1{17},\qquad N\to\infty .\quad}    \tag{S1}
\]
这是解析改进，依赖上述稿中的原圆投影和拼合。E17 的镜像仍取绝对值。增益来自只在坐标树实际扫过的方向控制矩形，保留 T8 的均值场作用量，并把 HT8 的路径排序误差汇总到该作用量。

## 1　带源的一步矩形

先设 \(N\ge\beta\)。用 HT9 的带源原圆，目标横轴长度 \(M\)。取宽向 \(j\) 不等于目标轴，沿任意另一轴 \(i\) 走一段长 \(t\) 的正或负直路 \(P\)，\(1\le t\le\min(N_i,\beta/8)\)，允许完整一圈。宽向走一步，沿另一片的副本折回，得到有向矩形 \(\square\)。有
\[
  \Pr_{\rm src}\{|1-U_{\square}|>e\sqrt t\}
       \le C\exp(-c\beta e^2).                                   \tag{S2}
\]
无源同样成立。为说明源和长度的量词，把 \(j\) 当作转移轴。每片均包含完整目标圈，源只是两半磁权共同乘以相同的有界正规不变函数。令 \(K(X,Y)\) 为保留两半权的未投影核，\(P_0\) 为点规投影。宽边平凡化后 \(|1-U_{\square}|=|F_P(X)-F_P(Y)|\)。余程的算子 \(A=P_0 K^{N_j-1}\) 正半定且具有逐点非负核，分母为 \(\operatorname{Tr} KA\)。确实其余步保留真实点规积分，\(K\) 与 \(P_0\) 对易。所有周期最终至少为二。

任取实四维 \(\theta\)，置 \(\Phi(X)=\theta\cdot F_P(X)\)。因直路无重边，GP1–4 的高斯特征 \(a_X,b_Y\) 给
\[
 \langle a_X,b_Y\rangle\ge K(X,Y)e^{\Phi(X)-\Phi(Y)},\qquad
 \langle a_X,a_Y\rangle,\langle b_X,b_Y\rangle
              \le K(X,Y)e^{Ct|\theta|^2/\beta}.
\]
片源逐点乘回全部特征，不动高斯延拓。第一式与非负余程核积分，再用 \(A^{1/2}\) 右乘两特征算子作 Hilbert–Schmidt Cauchy，得到
\[
 E_{\rm src}\exp(\Phi(X)-\Phi(Y))
 \le \frac{(\operatorname{Tr}a^*aA\,\operatorname{Tr}b^*bA)^{1/2}}
           {\operatorname{Tr}KA}\le e^{Ct|\theta|^2/\beta}.
\]
四个坐标各取双尾给 S2。这只需一个时间步的比较，无需余程长度假设或源的 Fourier 正性。

## 2　图和提升

设 \(n\le n_0,\ n\le r,\ M<s/16\)，且 \(r\) 远小于 \(\beta\)。仍按 HT5 以 \(L=\lceil\beta^2\rceil\) 切盒。盒好指所有内部 S2 矩形在 \(t\le 200r\) 时均满足 \(e\sqrt t\) 上界。每盒只需多项式个事件。特别所有小面至多 \(e\)。选轴序为长轴在前、短轴在后、目标轴最后，短轴为长度小于 \(8r\) 的周期轴。比较坐标路与邻边时，只把较早的单位步逐段穿过后续整段，宽向一定不同于目标轴。若后续段超过一个周期，按整圈及一个余段切开，用双侧乘等距逐段比较。对任一长度 \(t\le 100r\) 的这种段，费用至多
\[
 Ce(\sqrt t+t/\sqrt n)\le C e r/\sqrt n=:k .                  \tag{S3}
\]
完整周期内负向步和逆向比较也只需同一批矩形。故每个提升盒边长至多 \(50r\) 时都有坐标规使各边距一至多 \(Ck\)。开轴截在真边界，作偶反射时可直接把相邻真盒的标架反射，折返边为一。

按 Chart 的长图和短轴双路记录，网格精度 \(e\)。对同表两场，固定图、固定走法的边误差为 \(Ck\)，沿长图交片传播得 \(C r k\)。只改一条短轴 \(i\) 的符号，路差为前缀搬运的完整 \(i\) 圈。把圈移回根处，每个前缀步早于 \(i\)，扫一张宽一长 \(N_i\) 的矩形。总费用 \(C r e\sqrt{N_i}+e\)，乘短权差 \(1/N_i\) 后至多 \(Ck\)。过缝按 Chart 的 \(N_i-1\to N_i\) 比较。长权差 \(O(1/r)\) 乘交片误差也只付 \(Ck\)。同点标架的直径 \(O(rk)=o(1)\)，可以单位化。得到 \(\exp(Cq\log\beta)\) 份实际中心和边半径 \(d_0=Ck\)，其中 \(v(u),v=v(r),m,q,\tau,B,J\) 均如 T2。

取 \(H=\log\beta\)，假设
\[
 r k H=o(1),\quad H d_0=o(d),\quad r d=o(1),\quad
                   Br^2/\beta=o(1).                           \tag{S4}
\]
只在中心使用 Z2–6。Z2 的局部差分误差由 \(O(ue_1)\) 换成 \(O(k)\)，帽移过散度付 \(C k\|f\|_\infty/u\)，所需吸收和余项只要 \(u k\log(2+u)=o(1)\)。于是 Z6 成立。以 \(r^{-1}\|h\|_\infty+H^{-1}\|D_0h\|_\infty\) 收缩如 `Local.md` §1，有严格内区代表。截面上只要求 \(\|a\|_\infty<d\)，不用 HT5 的第二个约束。G18/H7 上端只需代表余量、点阵低根计数及 \(rd=o(1)\)。在中心局部标架中，整个截面的边都距一 \(O(d)\)，但不要求 \(r^2d\) 小。

## 3　局部小规与作用 Hessian

点阵 \(\Delta_U\)、方向块 \(\mathcal A_U\) 仍有 T3，证明只需收缩搬运。中心和截面场均满足 H9 的比较
\[
 G_U+\tau^2\asymp \mathcal A_U+\tau^2 .                       \tag{S5}
\]
把每根短于 \(100r\) 的周期提升到其整数倍且至少 \(100r\)，向量、场和二次型也重复，末尾同除提升度数。开轴维持原壁。在此格取实帽 \(\eta_b\)，平方和一，支撑于边长 \(O(r)\) 的盒，交数有界，差分 \(O(1/r)\)。可用长 \(r\) 的分块、外扩 \(r\) 的线性截断并用平方和归一。边按起点乘帽。对任一对称局部阵 \(K\)，若行列仅有常数个有界近邻项，则
\[
 \left|\sum_b\langle\eta_b u,K\eta_b u\rangle-\langle u,Ku\rangle\right|
 \le C r^{-2}\|u\|^2 ,
\]
因为每个系数乘的差恰为 \(-\sum_b(\eta_b(x)-\eta_b(y))^2/2\)。

每张帽连同相邻层取 S3 标架，边向量按起点的伴随表示变换。\([B_U;D_U^*]\) 与平坦版在该帽上的算子差至多 \(Cd\)，\(\mathcal A_U\) 的两份搬运差分因子亦然。平坦时 G11 给两二次型相等，均为各边阵列的普通差分平方和，包括本向开端的 Dirichlet 项。逐帽两向比较，再付 \(C(d^2+r^{-2})\|u\|^2\) 即得 S5。由此对 \(G_U\) 有 \(O(q)\) 的低根数。点规正交列 \(P,H_0\) 及 \(\mathcal S=\ker H_0^*\) 按 G17，\(H_0=D_0P(P^*\Delta_0 P)^{-1/2}\)。

取 \(B_0|_{\mathcal S}\) 奇异值至少 \(2\tau\) 的右奇异子空间，再与所有开壁距离至多四的边分量均为零的子空间相交，取正交列基 \(T\)，补列记为 \(T'\)。额外至多删 \(O(m/L)\) 维。G20 的证明用 S5 和 \(\|D_0^*|_{\mathcal S}\|\le2\tau\)，得
\[
 \dim T'=O(q),\quad A=B_0T,\quad A^*A\succeq4\tau^2 I,\qquad
 T(A^*A)^{-1}T^*\preceq C(\mathcal A_0+\tau^2)^{-1}.
 \tag{S6}
\]
交集后的 \(T\) 只需列正交和上述比较。平坦分母仍用 T11 后及 G32 的全高频列，不删壁。


写 \(F(a)=F(U(a))\)，\(u=T\xi\)，固定任一截面点 \(a\)。有
\[
 \left|\langle F(a),F''(a)[u,u]\rangle\right|
 \le C d\|u\|\left(\langle u,(\mathcal A_0+\tau^2)u\rangle\right)^{1/2}
           + C(d^2+d/r^2)\|u\|^2=o(1)\|A\xi\|^2.           \tag{S7}
\]
同上重复提升和局部化，因为该项的系数至多 \(C d\)，帽误差只有 \(C d r^{-2}\|u\|^2\)。在一帽的中心标架中记 \(y\) 为该帽上的边向量，\(c_i(x)=\Im U_i(a,x)\)。点规变换固定，局部坐标变为 \(\operatorname{Ad}(g_x)a_i(x)\)，面差按首尾乘单位四元数，二次配对不变。此处 \(\|c\|_\infty\le C d\)。在一张 \(ij\) 面，\(F=(\mathrm d c)_{ij}+O(d^2)\)，\(\mathrm d\) 为普通有向旋度。面二阶导与全一中心、零坐标的二阶导之差至多 \(Cd\sum_{e\subset p}|y_e|^2\)。全一处的虚部为
\[
 P_{ij}(x)=2\{y_i(x)\times y_j(x+\hat i)-y_j(x)\times y_i(x+\hat j)\}.
\]
故局部主项是 \(\sum_{x,i<j}(\mathrm d c)_{ij}(x)\cdot P_{ij}(x)\)。在支撑外延零，因 \(T\) 在开壁四层为零，\(P_{ij}\) 连同相邻层均在真面区域内，按整数坐标移项没有边界项。每个差分落到 \(P_{ij}\) 后为一个平移的 \(y\) 乘一个平移的 \(\nabla y\)，绝对值求和至多 \(C d\|y\|\|\nabla y\|\)。其余为 \(C d^2\|y\|^2\)。按 S5 的局部差分比较，
\(\sum_b\|\nabla y_b\|^2\le C\langle u,(\mathcal A_0+\tau^2)u\rangle\)（提升度数按同一规则计）。求帽用 Cauchy，再用 S6 及 \(rd=o(1)\) 得 S7。

\(F'(a)T\) 与 \(A\) 相差 \(O(d)\)。G22 的 \(CB\|u\|^2\) 界只用点逆对角与 \(dr=o(1)\)。由 S4、S6–7，固定低坐标、无源高频权的负对数 Hessian 仍下控 \(c\beta A^*A\)。故 T6–8 的逐边协方差、固定正交面投影 \(Y=O^*F\) 以及以 \(E_pY\) 为高斯中心的 Jensen 均成立。不同低坐标可各选投影。高频列数记为 \(l\)，\(a_*\) 为该截面内均值，\(f_*=\|F(a_*)\|\)，\(K_*=O^*B_*W_*T\)。


## 4　均值场体积，不要求 \(r^2\|F_*\|_\infty\) 小

### 4.1　曲率平方费用

在星号处暂省下标，面导数写 \(B_U\) 以区别于 T2 标量 \(B\)。有
\[
 \ell(G)\ge4\ell(\Delta)-C(q+J f_*^2)\log\beta.             \tag{S8}
\]
证明沿 H14。将 \(\mathcal A\) 的低根抬至 \(\tau^2\)，记 \(\widehat A\)，由 T3 只改 \(O(q)\) 秩。置 \(V=\widehat A^{-1}\)，\(M=G-\mathcal A=\mathcal C+\mathcal R\)，\(Z=V^{1/2}M V^{1/2}\)。G11–12 逐面给 \(\mathcal C\) 仅异向且局部系数至多 \(C|F_p|\)，\(\mathcal R\) 局部系数至多 \(C|F_p|^2\)。故
\[
 |\operatorname{Tr}Z|\le C B f_*^2,\qquad
 \|Z\|_{\rm HS}^2\le\operatorname{Tr}(V^2 M^2)\le C J f_*^2 .
\]
一次迹的异向项为零。平方估计在 \(V\) 本征基中用两个逆权的平方平均，再以局部有界重叠给 \(M^2\preceq C\operatorname{diag}(\sum_{p\sim i}|F_p|^2)\)，用 T3 的平方逆逐点界。删去 \(Z\) 的 \(|\lambda|>1/2\) 部分，删去的秩及一次迹绝对值合计至多 \(CJf_*^2\)。余下用 \(\log(1+x)\ge x-Cx^2\)。恢复 \(G\) 时用截断对数，所改秩至多 \(C(q+Jf_*^2)\)，所有比较阵范数有界。按 G14 补开边成周期及四方向凹性即得 S8。

### 4.2　叠阵只补低根行

令 \(D=D_*\)，\(C_P=P^*\Delta P\)，\(\Pi_0=PP^*\)，
\[
 \Gamma=B_U^* B_U+D\Pi_0 D^*,\quad
 E_\Gamma=1_{\{\Gamma\le\tau^2\}},\quad
 \mathcal K=\begin{bmatrix}B_U\\P^*D^*\\\tau E_\Gamma\end{bmatrix},
 \qquad\mathcal J=[WT,DP].
\]
\(\Gamma\) 与 \(G\) 相差 \(O(q)\) 秩，由 S5 及 T3，\(E_\Gamma\) 秩也为 \(O(q)\)。\(\mathcal K^*\mathcal K=\Gamma+\tau^2 E_\Gamma\succeq\tau^2 I\)，普通对数行列式至少 \(\ell(\Gamma)\)。给 \(\mathcal J\) 添上 \(WT'\) 成方阵，行列式绝对值恰为 \(w(a_*)\)，添列范数至多一。将 \(\mathcal K^*\mathcal K\) 压缩到 \(\operatorname{im}\mathcal J\) 时至多删 \(O(q)\) 维、损失 \(O(q)\) 的对数下端，由全谱上界和交错。故
\[
 \log\operatorname{vol}(\mathcal K\mathcal J)
 \ge \log w(a_*)+\tfrac12\ell(G)-Cq\log\beta.               \tag{S9}
\]
补低根行避免在两组列的像上另证最小奇异值。

右乘 \(\operatorname{diag}(K_*^{-1},C_P^{-1})\)。由 \(P^*D_0^*T=0\) 及 \(DP\) 的最小奇异值至少 \(2\tau-O(d)\ge\tau\)，得
\[
 \begin{pmatrix}O&X\\Y_1&I\\Z_1&Z_2\end{pmatrix},
 \qquad X=B_U DP C_P^{-1},\quad
 Y_1=P^*D^*WT K_*^{-1},\qquad
 \|Y_1\|_{\rm HS}\le C d\sqrt{m B}.
\]
这里 \(O\) 为等距列阵，\([Z_1,Z_2]\) 秩至多 \(Cq\)。所有块的算子范数皆为 \(\beta\) 的多项式上界。置
\[
 \Lambda=\max(\Delta,\tau^2I),\qquad X_0=B_U D\Lambda^{-1}P .
\]
有
\[
 \operatorname{rank}(X-X_0)\le Cq,\qquad
 \|X_0\|_{\rm HS}\le C\sqrt J f_* .                           \tag{S10}
\]
确实 \(P C_P^{-1}P^*\Lambda-I\) 只含 \(I-\Pi_0\) 的行列及 \(\Lambda-\Delta\) 的低秩贡献。右乘 \(\Lambda^{-1}P\) 后即得秩界。按 T3，\(\Lambda^{-1}\) 每行二范至多 \(C\sqrt J\)，而 \(B_U D\) 在各面仅为首尾两点对 \(F_p\) 的左右乘，给第二式。该替换不把中心的 \(P\) 当成均值场的谱投影。

以第二组列消去第一组的 \(Y_1\)，总列体积不变。按组体积相乘取上端。第一组同 \([O-X_0Y_1;0;0]\) 只差 \(O(q)\) 秩，第二组同 \([X_0;I;0]\) 只差 \(O(q)\) 秩。取各组奇异值的 \(\log^+ x=\log\max(1,x)\) 之和作上端，按奇异值交错可用所列替换，每组只加 \(Cq\log\beta\)。由 \(s_j(O-X_0Y_1)\le1+s_j(X_0Y_1)\)，第一组对数费用至多 \(\|X_0Y_1\|_1\)，第二组至多 \(\frac12\|X_0\|_{\rm HS}^2\)，合计至多
\[
 Cq\log\beta+C J f_*^2+C d\sqrt{m BJ}\,f_* .
\]
这里 \(\|\cdot\|_1\) 为核范数。**无需假设 \(\|X\|\|Y_1\|\) 小。** 归一因子还原时用 \(\log\det C_P\le\ell(\Delta)+Cq\log\beta\)。合并 S8–10 和 T8，若 \(J\log\beta=o(\beta)\)，配平方后有
\[
 \boxed{\log Z_h\le \tfrac l2\log(2\pi/\beta)-\ell(\Delta_*)-
    \tfrac\beta8 f_*^2+C\left[q\log\beta+
             m(B^2+d^2BJ)/\beta\right].}                       \tag{S11}
\]
例如先以 \(\beta f_*^2/16\) 吸收线性项，再以同样额度吸收 \(CJ f_*^2\log\beta\)。


## 5　排序费用在盒内汇总

只用 \(M\le 10R+10\) 的绕圈估计，足以覆盖 E12 在 E14–24 用到的全部非零平移。令 \(M<s/16\)，后面的尺度自动满足。HT8 的热迹截断、内点选择、终点质量、排序面张数和多绕数平均都保持。把各终点概率先换成共同下端 \(cs^{-4}\)，合法性来自每项迹损失非负。对每一条已提升的步路作固定排序。路径每交换一次异向步，伴随迹改变至多 \(C|F_{*,p}|\)，面相对起点的位置只由步路和算法决定。在内点求和时每个固定偏移都是单射，故每一次交换的费用总和至多 \(C\sqrt m f_*\)。计算允许同一原面反复出现。对终点条件步路平均，每个终点的平均交换数至多 \(Cs^2\log(2+s)\)。共有 \(\asymp s^4/v(s)\) 个终点。于是
\[
 \begin{split}
 \ell(\Delta_*)-\ell(\Delta_{1,Q})\ \ge\
 &\frac{c}{v(s)}
    \sum_{x\in Q}1_{\{\sin\phi_x(U_*)\ge4M/s\}}
   -Cm\left(\frac1{v(r)}+\frac{s^2}{L v(s)}\right)\\
 &-\frac{Cs^2\log(2+s)}{v(s)}\,\sqrt m f_* .                  \tag{S12}
 \end{split}
\]
未用各面误差一致小于 \(s^{-2}\)。最后一项由 S11 负项吸收，另付每顶点 \(Cs^4\log^2(2+s)/(\beta v(s)^2)\)。乘 \(v(r)\) 后由 \(v(r)/v(s)\le (r/s)^4\) 和 \(v(s)\ge s\) 控至
\[
                          C r^4\log^2(2+s)/(\beta s).
\]

HT9 仍在高频截面用无源均值场，因 \(sd=o(1)\)，真实角的正弦与均值角的正弦相差至多 \(CMd=o(M/s)\)。取源系数小于 S12 的常数。S2 给有源圆的坏盒尾，删面后只在好盒用 S11–12。分母平坦中心沿用 T11 后的证明，\(\alpha=\sqrt{B/\beta}\log\beta\)，只需要 \(r\alpha=o(1)\) 和 \(v(r) B^2\log^4\beta/\beta=o(1)\)。故有 HT9–10，只要 S11 的正费用和上述余项满足下节幂次。

从一列到闭带，目标圈沿任一非目标方向平移一步后，真实圈的正弦差至多相应宽一长 \(M\) 的矩形弦距。由 S2 的无源版以多项式并集，带中一切相邻比较均可用 \(e\sqrt M\)。所以 HT11 的振幅至多 \(CDe\sqrt M=o(M/s)\)，条件为 \(Dse/\sqrt n=o(1)\)。其余仍在原周长按 DA53 扩张，含奇周期。

## 6　尺度与回接

取
\[
 \nu=\min(7/100,\log n_0/\log\beta),\quad n=\lfloor\beta^\nu\rfloor,\quad
 w=(\nu-1/17)/8,\qquad \zeta=w/20.
\]
S1 使 \(w\) 有固定正下界。用方括号表示 \(\beta\) 的指数，整数取整和常数略去。取
\[
 \begin{aligned}
 [R]&=a=1/4-3\nu/2+w,&[s]&=z=1/2-4\nu+3w,\\
 [r]&=h=z+w,& [D]&=h+w,\\
 [e]&=-1/2+\zeta,&[d]&=-1/2+h-\nu/2+6\zeta .
 \end{aligned}                                                    \tag{S13}
\]
此处 \(D\) 恢复 HT11 的带长。则 \([k]=[e]+h-\nu/2\)，
\([rd]=-60w+6\zeta\)，\([Dse/\sqrt n]=-60w+\zeta\)。特别 \(e r^2\) 可以增长。对目标 \(M\le 10R+10\)，有 \(v(r)\le C R r^3\)，\(v(u)\ge u\) 于 \(1\le u\le r\)。T2 给
\[
 B\le C H r,\quad J\le C H r^3,\quad
 v(r) B^2\le C H^2(v(r)+r^4/v(r))\le C' H^2 Rr^3 .
\]
故以下各项略对数后有严格负幂上端，
\[
\begin{array}{c|c}
 \text{量} & \text{上端幂次}\\ \hline
 Br^2/\beta,\ J/\beta & -1+3h\\
 v(r)B^2/\beta,\ \beta v(r)/L & -1+a+3h\\
 v(r)d^2 B J/\beta & -2+7h-\nu+12\zeta\\
 r^4/(\beta s)&-1+4h-z\\
 s^2v(r)/(Lv(s)) & -2+4h-2z
\end{array}
\]
负性逐端代入 \(1/17,7/100\) 即见。另有 \(r\alpha=o(1)\) 与 S4。S2 及无源坏面尾仍为 \(C\exp(-c\beta^{2\zeta})\)，而 \(v(r)/v(s)\ge r/s\) 和 \(v(D)/v(s)\ge D/s\)。HT10–11 于是给
\[
 \Pr\{\sin\phi_x>16M/s\}\le C\exp(-c\beta^{2\zeta}),\qquad
 \|\operatorname{Ad}H_M-I\|_p\le C_p M/s,\qquad M\le 10R+10.       \tag{S14}
\]
只针对预定起点和固定阶原场范数。

以 S14 进入 Second。E17 先作固定面旋度，再按 \(1/(s n^4)\) 取绝对值。E22 用 T14 的卷积而非 \(Q/n\) 粗界。令 \(Q=1+R/n\)、\(T=R^{-2}Q^{3/2}\)、\(\varepsilon=\beta^{-1/2}\)，则 T15 三项的指数仍为 \(-2w,-3w,-w\)。最短端点处 \(\varepsilon R^2/T,RT\) 的指数均为 \(-1/136\)。E7–25 的全部其余幂次见复算，E19、E25 所用无重复半径限在 \(\lfloor n/128\rfloor\)。因此 E3 至多 \(C_p\varepsilon\beta^{-w}\log(2\beta)\)。按 Support §3–4 的实际支撑二阶、固定阶矩和全长拼合即得 SP1 及原密度与容量推论。纵长 \(N/\beta\) 有界的子列照旧取固定段，不用 S14。

**界限。** 若 \(n\asymp\beta^{1/17}\)，绝对值 E17 需要 \(s\gg\beta^{1/2}n^{-4}\asymp\beta^{9/34}\)。S3–4 要 \(e r^2/\sqrt n=o(1)\)，即 \(r\ll\beta^{1/4}n^{1/4}\asymp\beta^{9/34}\)。两者与 \(r\gg s\) 不兼容。本页只扩大了充分条件。把目标轴移出树序的最后一位会引入该轴为宽向的带源矩形，S2 没有证明该情形。将 S14 写到任意目标周长会失去 \(v(r)\le C R r^3\) 这条条件，故此处仅给 E12 实际所需周长。


**复算。** 本目录中运行 `python3 -IB strip.py`，用有理数核对两端 58 项仿射或凸幂次预算、100 例开壁二次插色移项和 6 例压缩逆的秩界。脚本不涉及 Wilson 抽样和连续积分。
