# 任意网格体积下的热核比较与局部矩

沿用 [核对说明](AuditWindow.md) 的符号及 [Window W1–W8](../physical-tube288/Window.md) 的短端条件模型。令 \(\lambda_j=j(j+2),\ d_j=j+1,\ s_e=g\ell_e/\beta\)，并设
\[
 h_{e,j}=e^{-\lambda_j s_e/2}=w_e^{\lambda_j/3},\qquad
 A_{e,j}=E[\pi_j(Y_e)\mid o].
\]
下文的 \(H\) 是独立 \(k_{s_e}\) 热核边再作独立顶点 Haar 旋转的律。先求未旋转的单根基边，最后才比较整图。整个论证不限制 \(I\)，也不要求全表同时满足 W5。

## 1　单根边上的相对误差

可取同一个只读记录的群元 \(U_e\)，使每个固定 \(j\ge1,\ 1\le p<\infty\) 有
\[
 \left\|\,\big\|A_{e,j}/h_{e,j}-\pi_j(U_e)\big\|_{\rm op}\,\right\|_{L^p(o)}
 \le C_{j,p}\tau a_0 .                                             \tag{H1}
\]
记未旋转单根边的条件密度 \(1+f_e^o\)，并令
\(1+f_e^U(y)=k_{s_e}(U_e^{-1}y)\)。还有
\[
 \left\|\|f_e^o-f_e^U\|_\infty\right\|_{L^p(o)}\le C_p w_e\tau a_0,\qquad
 \|f_e^U\|_{C^1}\le Cw_e .                                         \tag{H2}
\]
这里并未假定 \(U_e\) 接近单位元。反向读边取 \(U_e^{-1}\)，相应矩阵取伴随。

**证明。** 在每步按 [Rows R1–4](../physical-tube288/Rows.md) 取截断李对数的条件中心并还原给定框架，按原次序夹入两端已知段得到 \(U_e\)。R4 在任一固定 \(L^p\) 成立。具体地，R2–3 原已在固定 \(L^q\) 中控制。三阶 Taylor 余项在给记录后用 Jensen 再取 R1 的 \(3p\) 阶，截断处同样支付三阶。二次项的协方差误差由 R3 给出。将 \(G_{D_r}(0,0)\) 换成 \(g\) 属于 \(O(1/r)\) 的系数误差。于是对 \(j\le\sqrt\beta\)，单步矩阵与所取单步中心乘 \(e^{-\lambda_jg/(2\beta)}\) 的算子范差在 \(L^p\) 中至多
\[
 C_p(j^3 r^5\beta^{-3/2}+j^2/(r\beta))\le C_p j^3 a_0/\beta.
\]
这是单步结论，无需整根边处在固定热时间范围。R1 在横盒内用 [Local L1](../physical-tube288/Local.md) 逐面三角即可。

令 \(L=\ell_e-4r-8\) 为活动步数，\(B_j=(1+(g-Ca_0)\lambda_j/\beta)^{-1/2}\)。该边好时，真实单步和所取热核单步的范都 \(\le B_j\)。对有序积作望远镜，乘好事件指标后得到
\[
 \left\|\mathbf1_{\rm good}\,\big\|A_{e,j}-h_{e,j}\pi_j(U_e)\big\|_{\rm op}\right\|_p
 \le C_p\left(j^3\tau a_0+j^2r/\beta\right)B_j^{L-1}.
                                                                    \tag{H3}
\]
第二项付两端少计的时间。固定 \(j\) 时 \(B_j^{L-1}/h_{e,j}\le \exp(C_j(\tau a_0+\tau/\beta+r/\beta))\)。坏事件概率 \(\le C b r^3 e^{-c\beta^{1/6}}\) 在取固定次根和乘 \(h_{e,j}^{-1}\) 后仍可忽略。这给 H1。

反演用 \(\sum d_j^2\) 乘算子范。分出 \(16\beta\) 步，有
\[
 B_j^{16\beta}\le(1+c\lambda_j)^{-8},\qquad
 B_1^{L-1-16\beta}\le Cw_e .
\]
于是 H3 的右端可求和。对 \(j>\sqrt\beta\)，好事件上直接用两项的 \(2B_j^L\) 上界，分出同样步数后剩下 \(O(e^{-c b})\)。任意记录上由 [Density D1](../physical-tube288/Density.md) 及 [Cycles CQ4](../physical-tube288/Cycles.md) 沿中心私键有
\[
 \|f_e^o\|_\infty\le q_0=C e^{-c\tau}.
\]
它足以支付坏事件。纯热核的一阶导数由 \(\sum_{j\ge1} d_j^2 j h_{e,j}\le C w_e\) 控制。由此得 H2，且好事件上 \(\|f_e^o\|_\infty\le Cw_e\)。

## 2　小支撑上的中心可以用树规消去

记 \(U_f\) 为 \(U_e\) 的有序方环积。H1 的 \(j=1\) 与条件独立，经四因子望远镜及 Hölder 给
\[
 \left\|C_f/\rho_f-\Re U_f\right\|_{L^p(o)}\le C_p\tau a_0,\qquad
 E_o|1-U_f|^2\le C\delta .                                         \tag{H4}
\]
末式用 \(|1-u|^2=2(1-\Re u)\) 及 W8。这里 \(E_o\) 表示对记录律取平均。

任取 \(k<m\) 条边的连通支撑，选一棵生成树作顶点换框，将树边上的 \(U_e\) 全化为一。每条余边的中心 \(U'_e\) 是长度不超过 \(k\) 的基本环积或其共轭、逆。这样的环不可能绕周期。提升到 \(\mathbb Z^d\) 后把坐标步排序，异轴相邻交换一次只付一个共轭单位方环，同轴相反步可消去。至多 \(k^2\) 次交换，投回周期格即得
\[
 \max_{e\ {\rm in\ support}}\|\,|1-U'_e|\,\|_{L^2(o)}
 \le C k^2\sqrt\delta .                                           \tag{H5}
\]
各个方环无需独立。对不连通支撑逐分支处理即可。无需在整个周期网格选择共同近恒等框架。

## 3　有限支撑的局部热谱矩

设 \(F\) 是固定有限粗边上的规范不变函数，在每根边上是一个指定不可约表示 \(\pi_{j_e}(Y_e)\) 的矩阵元的线性组合，对各边矩阵多线性，允许取逆向及固定系数张量收缩。记 \(\mathbf1\) 为所有边的单位构形。支撑大小、表示及系数固定，支撑位置可变。则
\[
 R_F(o)=
 \frac{E[F(Y)\mid o]}{\prod_e h_{e,j_e}}-F(\mathbf1),
 \qquad E_o|R_F|+E_o|R_F|^2\le C_F\delta .                         \tag{H6}
\]
分母正是独立热核期望中的普适因子。若 \(F(\mathbf1)=0\)，这里只给归一后绝对误差。结论在 \(I\to\infty\) 仍一致有效。

确实先用 H1、条件独立与有限因子 Hölder，归一期望和 \(F(U)\) 的 \(L^2\) 差至多 \(C_F\tau a_0\)。由规范不变性换成 H5 的 \(U'\)。\(F\) 在 \(\mathbf1\) 的每个一阶偏导都是 \(\mathfrak{su}(2)\) 上共轭不变的实线性泛函，故为零。二阶 Taylor 和紧性给 \(|F(U')-F(\mathbf1)|\le C_F\sum_e |1-U'_e|^2\)。取一阶矩用 H5，平方矩再用有界性。由此得 H6。一般固定词若在一根边重复出现，先逐边张量分解成有限个此类分量，不能把重边按独立边来乘热时间。

例如固定长度简单环 \(c\) 有
\[
 \frac{E[\chi_j(Y_c)/d_j]}{\rho_c^{\lambda_j/3}}=1+O_{j,c}(\delta).
                                                                    \tag{H7}
\]
原场粗顶点共轭不变，故矩阵期望为同一标量乘单位阵。给真实记录时归一特征标仍有 H6 的误差，给记录的未旋转矩阵本身只从 H5 得 \(O_{L^2}(\sqrt\delta)\)。H3 还给出一个增长表示范围。若 \(j^3\tau a_0+j^2\delta=o(1)\)，在固定长度环上 H7 的误差可取 \(O_c(j^3\tau a_0+j^2\delta)\)。因为
\[
 B_j^{L-1}/h_{e,j}\le
 \exp C\big(j^2\tau a_0+j^4\tau/\beta+j^2r/\beta\big)=1+o(1),
\]
且 \(j^2\tau=o(\beta^{1/12})\) 仍可支付坏事件。角偏差用 \(0\le 1-\chi_j(u)/d_j\le C j^2 |1-u|^2\)。该范围只针对归一特征标。

若方环 \(f,f'\) 正好共用边 \(a\)，外周 \(c\) 是六步环。基本表示张量平方分解为 \(0\oplus 2\)。在共享边对 Haar 积分的标量分量为 \(B_c/4\)，由
\(\int\Re(yA)\Re(y^{-1}B)\,dy=\Re(AB)/4\)。余项在全一处取值 \(3/4\)。于是
\[
 E[B_fB_{f'}]
 =\frac{\rho_c}{4}(1+O(\delta))+
   \frac{3\rho_c}{4}w_a^{8/3}(1+O(\delta)).                         \tag{H8}
\]
两项分别指两个不可约分量的估计。当 \(\delta\) 大于 \(w_a^{8/3}\) 时，不宜把第二项理解为对未分解矩已经分辨出的次阶系数。

## 4　整图热核比较

给读到的历史边集 \(G\) 和新边 \(e\)，写 \(p_{e,G}^o,p_{e,G}^H\) 为两个旋转模型的条件密度。下式强于只比较固定边际的结论。
\[
 X_e=\sup_G\left\|\ \|p_{e,G}^o-p_{e,G}^H\|_{\infty,\ {\rm history},\,Y_e}\right\|_{L^2(o)},
 \qquad
 \sum_e X_e^2\le C I\delta + C N(C_0w)^{2m}.                         \tag{H9}
\]
这里先固定 \(G\) 再对记录取范数，最后取各 \(G\) 的上确界。对固定揭边顺序，链式和密度的统一正下端给 [核对说明](AuditWindow.md) 所列的 \(\mathfrak D(H)\) 上界。

**证明。** 固定 \(G\)。沿 CQ1，对 \(D\in\{o,H\}\) 写
\[
 p^D_{e,G}-1=\sum_{S} a^D_S R^D_{S,G},\qquad
 a^D_S=\int\prod_{a=xy\in S} f_a^D(h_x^{-1}Y_a h_y)\,dh,\qquad
 R^D_{S,G}=\frac{Z^D_{G\setminus V(S)}}{Z^D_G}.
\]
\(f_a^H=k_{s_a}-1\)，\(S\subseteq G\cup\{e\}\) 含 \(e\)、连通、无叶，\(k=|S|\ge4\)。两模型单边密度差均至多 \(C e^{-c\tau}\)，故 CQ1 使任意历史的新边密度在 \([1/2,3/2]\)。删去 \(V(S)\) 至多删 \(\Delta(k+1)\) 条边。按固定顺序添回，配分比恰是这些回答密度倒数之积。因此若 \(X=\sup_a X_a\)，则
\[
 \|R^D_{S,G}\|_\infty\le C^k,\qquad
 \left\|\|R^o_{S,G}-R^H_{S,G}\|_\infty\right\|_{L^2(o)}
 \le k C^k X.                                                     \tag{H10}
\]
这一步允许 \(G\) 很大，并未以全部历史密度的下界代替局部配分比。

对固定 \(S\) 只需它自己的好事件。若 \(k<m\)，在该事件先用 H2 作逐因子替换，未替换的每边至多 \(Cw_a\)。中心热核的框架积分可把 \(U_a\) 换成 H5 的 \(U'_a\)，因为热核为中心函数，顶点积分的每个 \(h_x\) 可右乘一个固定群元。再用 H2 的导数估计、H5 和逐因子三角。若 \(k\ge m\) 只用好事件上的绝对上端。坏事件概率至多 \(Ck b r^3 e^{-c\beta^{1/6}}\)，坏时积的上端可直接取 \(q_0^k\)，按需加大 \(q_0\) 常数。合并为
\[
 \left\|\|a^o_S-a^H_S\|_\infty\right\|_{L^2(o)}
 \le C^k k^3 \left[
    \left(\sqrt\delta+\mathbf1_{k\ge m}\right)\prod_{a\in S} w_a
                 + q_0^k e^{-c'\beta^{1/6}}\right].               \tag{H11}
\]
这避免了先按全网格体积作坏事件并集的损失。

把差拆为 \((a^o_S-a^H_S)R^o_{S,G}+a^H_S(R^o_{S,G}-R^H_{S,G})\)。按 CQ1，给定新边的 \(k\) 边连通候选至多 \(\Delta^{2k}\) 个。四边项保留确切面权，其余用几何级数，第二项用 \(|a_S^H|\le C^k w^k\) 和 H10。得到
\[
 X_e\le C\left[
 \sqrt\delta\left(\sum_{f\ni e}\rho_f+w^5\right)
       +(C_0 w)^m +e^{-c''\beta^{1/6}}+w^4 X\right].
\]
取最大吸收，得 \(X\le C(w^4\sqrt\delta +(C_0w)^m+e^{-c''\beta^{1/6}})\)。再代回逐边式平方求和。因 \(I\ge cNw_-^8,\ w_-=w^{1+o(1)}\)，\(Nw^{10}\delta\) 与 \(Ne^{-c''\beta^{1/6}}\) 都被 \(CI\delta\) 吸收，得 H9。这里 \(Nw^{10}\) 只乘 \(\delta\) 出现，不产生独立误差项。

单个网格中 \(N=O(m^d)\)，所以 \(N(C_0w)^{2m}=o(1)\)。多片情形可逐片加此项，或在片数很多时单独核对总和。一般若只比较 \(H\)，绕周期项不能无条件并入 \(CI\delta\)。原场对垂直于某轴的一整个截面的跨面键同乘 \(-1\) 不变，每个原面受偶数次影响。沿该轴单绕一周的粗环 \(c\) 有 \(E_P B_c=0\)，而 \(E_H B_c=\rho_c\)。由 TV 及 Pinsker，两向边际 KL 各至少 \(\rho_c^2/2\)。例如等距格取 \(m=M=\lfloor\tau\rfloor,\ \log\beta\sim\tau^3\)，该下端远大于 \(I\delta\)。开放的可提升坐标盒所有环都可按 H5 填充，因绕周期而加的项便不需要。
