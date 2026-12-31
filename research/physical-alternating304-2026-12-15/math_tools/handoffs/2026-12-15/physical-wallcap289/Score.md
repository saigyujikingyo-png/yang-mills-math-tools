# 由真实 Wilson 作用的一阶导数检测整份局部墙差

接 [IA1–13](Arcs.md)，写 \(b_*=\rho E+\mu+\gamma\)，\(b_0=b_*+\rho m/D^2\)。以下 \(C_p\) 可逐式放大，独立于小常数 \(\lambda,\delta,\gamma\)。先在两端补齐的原场上证明确定不等式，再给自由原键的条件概率。不需要对一端选出的轴在另一端另抽样。

## 1　法向速度和二阶上端

在 \(j\ge0\) 的每侧用 \(p=(j,t-1/2)\)，记 \(r(p)=\max(1,|p|_2)\)。选分段线性 \(\zeta\) 等于一至 \(D/3\)，等于零自 \(D/2\) 起，中间线性。切向 \(\chi(i)\) 在同心半径 \(2n\) 内等于一、半径 \(3n\) 起等于零，中间按最大距离线性。在半平面
\[
 f(p)=\tfrac12+\pi^{-1}\arg(j+i(t-1/2)),\qquad
 \eta_l=\zeta(r(p))(f(p')-f(p)),\qquad l=(p,p').
 \tag{IS1}
\]
这里 \(i\) 在复数辐角内表虚单位。壁上 \(f=\mathbf1_{t\ge1}\)。每侧正边沿外向 \(j\)、正向 \(t\) 读，负 \(x\) 臂用逆键作该臂的外向原坐标。两臂共用一份墙，只有接缝时键有非零 \(\eta_l\)，恰为一。对 \(r(p)\asymp s\)，有 \(|\eta|\le C/s\) 且法向面的 \(|d\eta|\le C D^{-2}\mathbf1_{\{r(p)\asymp D\}}\)。后式因 \(df\) 绕面和为零。

对二幂 \(s\) 以 \(\lambda_s(p)\) 记 \(r(p)\) 在二幂节点上的线性帽函数，首档含端点一。仅在 \(r(p)\le D/2+4\) 内及相接邻点使用。独立均匀抽 \(a\in I_s,\ b\in[4s,5s)\)，整数。按
\[
 (0,-a)\ \longrightarrow\ (b,-a)\ \longrightarrow\
 (b,t)\ \longrightarrow\ (j,t)                                    \tag{IS2}
\]
搬运 \(X_a\)，路记为 \(P_{a,b,p}\)。在每端各自的原场上定义
\[
 U_s(p)=E_{a,b}\mathcal T_{P_{a,b,p}}X_a,\qquad
 U(p)=\sum_s\lambda_s(p)U_s(p),\qquad D_l(i)=\eta_l\chi(i) U(p,i).
\]
这里 \(U(p)\) 仅作虚场符号，与用上标区分的全场 \(U^\tau\) 不同。墙接缝另令 \(D_l=A\)，两侧完全相同。切向边不动。IS2 右端 \(j=0\) 时最后一段退回首墙，未读取墙上接缝。其余层的接缝都没有读。原场在参数 \(z\) 下对每根活动边作
\(U_l(z)=\exp(zD_l)U_l\)，这里以 \(z=0\) 的原场冻结所有速度。此换元只为估计端点的导数，不用它构造 RB21 的词。

**法向相邻差。** 记 \(\nabla^{\rm n} U\) 为沿单步法向边的真实协变差，切向点取二范。在每个二幂壳 \(r(p)\asymp s\) 按固定倍数重叠，求和限于用到的点和邻域。则
\[
 \begin{aligned}
 \rho\sum_s s^{-2}\sum_{p\asymp s}\|\nabla^{\rm n} U(p)\|_2^2
                        +\rho\|U(0,0)-A\|_2^2 &\le C_p b_*,\\
 \rho\sum_s s^{-2}\sum_{p\asymp s}\|\partial_{Y(p)}U(p)\|_2^2
                                          &\le C_p,\\
 \rho\sum_s s^{-4}\sum_{p\asymp s}\|\partial_{Y(p)}U(p)\|_2^2
                                          &\le C_p b_* .
 \end{aligned}                                                       \tag{IS3}
\]
\(U(0,0)\) 表 \(j=t=0\) 的值。以下逐项给出计数。

* 固定 \(s,a,b\)，沿 \(j\) 移动最后一段精确相消。沿 \(t\) 移一格，比较只剩 \([j,b]\times[t,t+1]\) 矩形。角模至多 \(\gamma\)，故平方误差至多 \(C\gamma^2 s\) 乘其中的纯法向面弦距平方和。每个面在 \(j\) 求和中出现 \(O(s)\) 次，\(s^{-2}\) 恰相消。矩形在离根壳内，因为 \(j\) 或 \(|t-1/2|\) 至少为 \(c s\)，固定首档单计。
* 相邻帽交替时多付 \(C/s\) 倍相邻档的 \(U_s-U_{2s}\)。比较时先把 \(X_a\) 换成 \(A_a\)，每点二范平方乘 \(\rho\) 付 \(a^2 M_a\)。其余是两条从根点到 \(p\) 的路，闭合后按 IA6 付 \(C\gamma^2\|N_s\|_2^2\)。按 \(O(s^2)\) 个 \(p\) 求和，再乘 \(s^{-4}\rho\)，由 IA11 及 IA6 即得第一行。根点例外同样由有限首档支付。
* 对 IS2 中的单路，有
\[
 \sum_s \frac{\rho}{s^2}\sum_{p\asymp s}
       E_{a,b}\|\mathcal T_{P_{a,b,p}}Y_a-Y(p)\|_2^2
                              \le C\mathcal S .                    \tag{IS4}
\]
路长 \(C s\)。前两段的位置 \(-a,b\) 各有最大原子 \(1/s\)，末段位置 \(t\) 沿 \(p\) 求和有 \(O(s)\) 种 \(j\)，除 \(s^2\) 后最大权 \(C/s\)。所有段都在离根壳内。沿路用混合面的 Cauchy 即证。故 IS3 第二行相应每个 \(s\) 的贡献至多 \(C\bar K_s\) 加上 \(C\gamma^2\) 倍 IS4 的对应项，帽函数只多固定邻档。第二行用 IA9，第三行改用 IA11 的上确界及 \(\sum_s s^{-2}<\infty\)。
* 插入 \(\chi\) 后前述各界不变。切向差新增项只在远离 \(Q_0\) 的区域上乘 \(C/n\)，那里 \(A_a=0\)，用 \(\rho\|X_a-A_a\|_2^2=a^2M_a\) 和 IA11。接缝的 \(A\) 与未修正的 \(\chi U(0,0)\) 之差由首行支付。

记 \(S_\tau(z)\) 为整个普通圆的真实作用损失和，不含 \(\beta\)。在 IA3 的面价上限内，
\[
             \rho\sup_{|z|\le1}|S_\tau''(z)|\le C_p(1+b_0).
                                                                    \tag{IS5}
\]
确实 [RB17](../physical-fourpath286/Interpolation.md) 对同一面的共轴展开给 \(C(N_f^2+M_f^2v_f)\)，\(v_f=H_f^2/2\)。所有边速度模至多 \(\gamma\)，故 \(M_f^2v_f\) 的 \(\rho\) 倍总和 \(\le C\gamma^2\mathcal S\)。纯法向面中的 \(N_f\) 由 IS3 的第一行以及 \(d\eta\) 所在壳的截断费支付，截断费至多 \(C\rho m/D^2\)，因每点 \(\|U(p)\|_2\le\sqrt m\)。两臂只在墙的接缝速度共用一次，每张纯法向面位于其一。混合面中 \(N_f\) 用 IS3 第二行及切向截断项。对一阶导数，纯法向面价的导数至多 \(C N_f H_f\)，由展开的一阶项纯虚。故纯法向面的一阶总贡献乘 \(\rho\) 后至多 \(C_p\sqrt{b_0}\)。墙接缝处的混合面也可以单独丢去，因 \(\rho\|\partial_V A\|_2^2\le C\rho E\) 和 IA3。

## 2　把剩余一阶导数写成两端弧积的内积

正法向边 \(l=(p,p')\)，切向正边 \(e=ih\)。记
\[
 Y=Y(p,e),\qquad T=U_{l,i}Y(p',e)U_{l,h}^{-1}.
\]
面价恰为 \(|T-Y|^2/2\)，故一阶导数为
\[
       \eta_l\langle T-Y,\,(\partial_{Y(p)}(\chi U(p)))_e\rangle .   \tag{IS6}
\]
确实 \(T\) 的导数是对应反对称变换作用在 \(T\) 上，与 \(T-Y\) 配对时可将 \(T\) 换为 \(Y\)。这一步不作小面近似。

除去已付的首墙混合面，把 IS6 中 \(\eta_l\) 换成
\[
 \widetilde\eta_l=\int_{u_1}^\infty
            \sigma_{u,l}\zeta(u)\frac{du}{\pi u},
\]
其中 \(\sigma_{u,l}\in\{-1,0,1\}\) 为 \(P_u\) 沿 \(l\) 的有向通过数。对 \(r(p)\asymp s\)，有
\[
 |\widetilde\eta_l-\eta_l|\le C/s^2,\qquad
                  \int|\sigma_{u,l}|\zeta(u)\frac{du}{u}\le C/s .  \tag{IS7}
\]
对非首墙的边，左、右两个相邻面心的半径记为 \(d_L,d_R\)。有向覆盖积分就是从 \(d_L\) 到 \(d_R\) 的有向积分，截去 \(u<u_1\)。在首几个固定档以外，令 \(p_m\) 为边中点，\(n_L\) 为左法向单位格向量，则
\(d_R-d_L=-p_m\cdot n_L/|p_m|+O(1/s)\)，而沿边的辐角导数为 \(-p_m\cdot n_L/|p_m|^2\)。半径变化至多一，\(\zeta\) 的变化至多 \(C/D\)，故得第一式。第二式由覆盖区间长度。边长固定的首档直接放大常数即可。IS3 第三行和 IA3 的 Cauchy 给替换后一阶误差乘 \(\rho\) 至多 \(C_p\sqrt{b_*}\)。

**把平均角换成同一条弧上的角。** 给 \(u,l\)，令 \(P_{r,p}\) 为沿该弧从 \((0,-r)\) 到正边尾点 \(p\) 的前缀，逆行边也取正边的尾点。置 \(Z(p)=\mathcal T_{P_{r,p}}X_r\)。有
\[
 \rho\int \frac{\zeta(u)\,du}{u}
       \sum_{l\in P_u}\frac1{s(l)}
       \|\partial_{Y(p)}(\chi U(p)-\chi Z(p))\|_2^2
                                      \le C_p b_* ,                \tag{IS8}
\]
其中 \(s(l)\asymp r(p)\) 是其二幂档。确实，固定帽档 \(s\)，IS2 的 \(a,b\) 按原分布平均，再在左边用 Jensen。覆盖的 \(r\asymp s\)，每个 \(r\) 按弧长 \(O(s)\) 及 \(du/(s u)\) 的权至多 \(C/s\)。每个 \(a\) 同样。路组为 IS2 加上逆向弧前缀。IA13 的第一项由 IS7 第二式和 IS4 支付。另一项中，每个前缀的误差平方以 \(C s\) 倍整弧的混合面平方和为界，弧上至多 \(C s\) 个前缀，乘 \(du/(su)\) 后对各条法向边只需用总覆盖长度一。IA10 的 \(J\) 项由 IA6 末段的填充，故用 IA12–13 即得。插入 \(\chi\) 的新增项在 \(A_a=A_r=0\) 的区域，用 IA11 同前。IS8 和
\[
   \rho\int \frac{\zeta(u)\,du}{u}\sum_{l\in P_u}
                          s(l)\|T-Y\|_2^2\le C\mathcal S
\]
的 Cauchy 表明，IS6 中可在每弧换成 \(\chi Z(p)\)，乘 \(\rho\) 后的误差至多 \(C_p\sqrt{b_*}\)。

**弧和望远镜。** 把弧上各切向键经弧前缀搬回起点，得到键表列 \(Y_0,\ldots,Y_h\)，首项 \(Y_r\)、末项 \(Z_u^\tau\)，这里 \(h\le C r\)。沿正向步，IS6 的有向配对就是 \(\langle Y_{i+1}-Y_i,\partial_{Y_i}(\chi X_r)\rangle\)。逆向步的符号把差换成同一顺序，第二个键表为 \(Y_{i+1}\)，用反对称性换成 \(Y_i\) 后相同。把每项第二个键表都换成 \(Y_r\) 的总误差至多
\[
 C\gamma\left(\sum_i\|Y_{i+1}-Y_i\|_2\right)^2
                \le C\gamma r\sum_i\|Y_{i+1}-Y_i\|_2^2 .
\]
覆盖长度一使加权总误差 \(\le C\gamma\mathcal S\)。于是
\[
 \boxed{\quad
 \rho S_\tau'(0)=
 \sum_{\mathrm{两臂}}\rho\int_{u_1}^\infty\!
       \frac{\zeta(u)\,du}{\pi u}
       \langle Z_u^\tau-Y_r,\partial_{Y_r}(\chi X_r)\rangle
                           +O_p(\sqrt{b_0}).
 \quad}                                                            \tag{IS9}
\]
本页 \(O_p\) 的 \(p\) 表示事先固定的尾幂，界是逐场确定上端。弧所用的 \(r\) 随 \(u\) 取值。

## 3　两端相减

以下记 \(\int_*\) 为一侧的 \(\int_{u_1}^\infty\zeta(u)\,du/(\pi u)\)，\(Y=Y_r,\ X=X_r,\ B=B_u,\ Z^\tau=Z_u^\tau\)。由 IA4
\[
 Z^1(e)-Z^0(e)=(\partial_Y B)_e B_h^{-1}
     +B_i(Z^0(e)-Y_e)B_h^{-1}-(Z^0(e)-Y_e),\qquad e=ih .          \tag{IS10}
\]
若 \(B\) 逐点接近一，线性读数会直接给 IA8 的主项。实际 \(B\) 只受 IA5 的带权约束，须有以下额外一步。

**角场的局部能量界。** 对任意非负标量 \(w_i\)，有
\[
 \sum_{e=ih}(w_i^2+w_h^2)|(\partial_Y X)_e|^2
 \le C\gamma^2
       \left(\sum_e |w_i-w_h|^2+r^{-2}\sum_i w_i^2\right).          \tag{IS11}
\]
在 IA8 取 \(P=w^2X\)，用
\[
 \partial_Y(w^2 X)_e=\tfrac12(w_i^2+w_h^2)(\partial_Y X)_e
                +\tfrac12(w_i^2-w_h^2)(X_iY_e+Y_e X_h).
\]
将第二项用 Cauchy 吸收一半，余项至多 \(C\gamma^2\sum|\nabla w|^2\)。IA8 右边用 \(|A_r|,|X|\le\gamma\) 即得。取 \(w_i=(|B_i-1|-2\gamma)_+\)，则 \(|w_i-w_h|\le|(\partial_Y B)_e|\)，且 \(w_i\le|B_i-G_r(i)|+h_i\)，大角时仍成立。故
\[
 \rho\int_*\sum_{e=ih}(|B_i-1|^2+|B_h-1|^2)
                 |(\partial_Y(\chi X))_e|^2 \le C_p b_* .           \tag{IS12}
\]
确实 \(|B-1|\le2\gamma+w\)，常数部分用 IA9，\(w\) 部分用 IS11、IA5。切向 \(\nabla\chi\) 乘 \(X\) 的部分仍可按 \(|B-1|\le2\) 和外圈 \(A_r=0\) 用 IA11。由 IS10、IS12、IA5 及 Cauchy，在 IS9 两端相减时，可将 \(Z^1-Z^0\) 换为 \(\partial_Y B\)，误差 \(\le C_p\sqrt{b_*}\)。再把 \(B\) 换成 \(\operatorname{Im} B\)，因为两个梯度同时右乘 \(Y_e^{-1}\) 后，第二个梯度为纯虚。

**切向边界。** 把 \(\chi\) 从第二个梯度移到第一个，主项精确相消，误差至多
\[
 \rho\int_*\sum_{\nabla\chi\ne0}\frac Cn
      \big(|X_h|\,|(\partial_Y B)_e|
               +|\operatorname{Im}B_h|\,|(\partial_Y X)_e|\big)
                   \le C_p\lambda .
\]
首项用 IA5 和 IA11。在 \(\nabla\chi\ne0\) 的端点 \(G_r=1\)，次项用 IA5 的 \(\rho\|B-G_r\|^2/r^2\) 与 IA9，且 \(r/n\le D/n\le\lambda\)。取 \(P=\chi\operatorname{Im}B\)，有
\(\rho\int_*r^{-2}\|P-A_r\|_2^2\le C_p\)，因为 \(\chi A_r=A_r\)。由 IA8 在 \(P\) 与 \(A_r\) 上取差，及 IA11，
\[
 \begin{aligned}
 \rho\int_*\langle\partial_Y P,\partial_Y X\rangle
 &=\rho\int_*\langle\partial_Y A_r,\partial_Y X\rangle
                         +O_p(\sqrt{b_*})\\
 &=\int_* K_r+O_p(\sqrt{b_*}) .
 \end{aligned}
\]
第二式是极小值恒等式
\(\rho r^{-2}\langle A_r,A_r-X_r\rangle=K_r\)。两侧都用同一份过去墙，得到
\[
 \boxed{\quad
 \rho(S_1'(0)-S_0'(0))=2\int_* K_r+O_p(\sqrt{b_0}+\lambda).
 \quad}                                                             \tag{IS13}
\]
右边的 2 来自两个法向半平面。左边的首墙实际只计一份。

**接 WA1。** 对任意切向直段 \(i\to h\)，长 \(q\)，积为 \(T\)。单位球上实部为正、角至多 \(\gamma\) 时，虚部的逆映射有统一 Lipschitz 常数。大角端点按 \(h_i\) 支付。于是
\[
 |G_r(i)-T G_r(h)T^{-1}|
 \le C\big(|X_r(i)-T X_r(h)T^{-1}|+
        |X_r(i)-A_r(i)|+|X_r(h)-A_r(h)|+h_i+h_h\big).
\]
对固定 \(q\) 的段首求和，第一项的平方和沿边望远镜后至多 \(q^2\|\partial_{Y_r}X_r\|_2^2\)。两端在 \(Q\) 时段全在 \(Q\)，只取过缝的局部提升。其余项的平方和乘 \(\rho/s^2\) 至多 \(C(M_r+\mu/s^2)\)，因 \(r\asymp s\)。WA1 的 \(q\asymp s\)，\(8s\le r\le9s\)，这些半径档互不相交。对 \(s\le D/32\)，终点 \(u_{r+1}\) 在 \(D/3\) 内，故
\[
          \mathcal A^{Q,D}/L\le C\left(\int_*K_r+\mu\right).     \tag{IS14}
\]
使用 \(D\) 充分大即可，\(D<4096\) 时检验空。至此未在给定控制后对墙上长条使用任何尾部估计。

## 4　自由原键的导数尾

这里 \(D_l\) 可以读本臂原键。不能直接声称换元保 Haar。固定见证、\(c,g\) 及所有未动键，剩余活动键不在控制内。按 \(a\in I_s\) 作平均的角场 \(X_a\) 已经固定。见证由 \(c,g\) 选定而且可同时包括门槛筛选，因只使用未改键。若 \(c\) 尚未含过去墙需要的键，可以先补入。令 \(N_{\rm act}\) 为可能动的原键数，\(N_{\rm act}\le C D^2 n^2\le C_{C_0}L\)。式 IS2 的每条路径长 \(O(s)\)，速度前因子 \(O(1/s)\)，角模至多 \(\gamma\)。因此对任一原场切向量 \(\dot U\)
\[
       \max_l|\dot D_l|\le C\gamma \max_l|\dot U_l| .              \tag{IS15}
\]
实际接缝速度给定不变。该界在全域成立，对两侧公共变量也成立。对 \(F_z(U)_l=e^{zD_l(U)}U_l\)，以各球左乘坐标识别切空间，微分由逐根等距块加上行最大范算子范至多 \(C |z|\gamma\) 的误差组成，因指数微分范至多一。取 \(\gamma\) 足够小，\(|z|\le1\)，该映射是双射。确实给定像 \(V\) 后，\(U_l\mapsto e^{-zD_l(U)}V_l\) 在球测地距离的最大度量下由 IS15 为严格压缩。其不动点给唯一逆像，微分可逆。积 Haar 的 Jacobian 满足
\[
       \log|\det dF_z|\ge -C |z|\gamma N_{\rm act}
                              \ge-C_{C_0}|z|\gamma L .           \tag{IS16}
\]
可将等距块提出，在各实三维块的最大范下扰动的复谱半径至多 \(C |z|\gamma\)。由行块绝对值和或复化后固定倍数的范界即得。行列式维数是 \(3N_{\rm act}\)。不需要按点独立。

设 \(a>0\) 固定。对每个单端原场，考虑该端
\[
 |\rho S'(0)|\ge a,\qquad \sup_{|z|\le1}|\rho S''(z)|\le C_1,
\]
其中 \(C_1\) 取足以覆盖 IS5、\(b_0\le1\) 的固定值。分正负两种，按该支取常数 \(z\) 与 \(S'\) 反向，\(|z|=\min(1,a/(2C_1))\)。Taylor 给 \(\rho(S(F_zU)-S(U))\le-|z|a/2\)。若 \(C_{C_0}\gamma\le a/4\)，IS16 给条件概率
\[
 \Pr_{P\Lambda}\!\left\{|\rho S'(0)|\ge a,\ 
             \sup_{|z|\le1}|\rho S''(z)|\le C_1\right\}
            \le 2\exp[-|z|aL/4].                                \tag{IS17}
\]
证明在各支和每个给定的控制值上分别用同一 \(F_z\) 换元，条件原权正比于 \(e^{-\beta S}\)，乘 \(L\rho=\beta\) 后密度增益盖住逆体积损失。去掉像集的限制即可。若只给一张次概率表，先补足空值。这个界不付位置总数，也不付 \(g\) 的网数。

给 \(\epsilon>0\)，先按 IS14 选 \(a>0\) 足够小。再按 IS13、17 选 \(\lambda,\gamma,\rho E+\mu+\rho m/D^2\) 所允许的上限。于是在 \(\mathcal A^{Q,D}\ge\epsilon L\) 且 IA3 上，至少一端有 \(|\rho S_\tau'(0)|\ge a\) 且满足 IS5。IA2、IS17 和 IA3 的并界给 WI4 的正幂删失。近处控制允许读到全部其它未改墙键。它们在这个换元下固定。并未让表控制读取端点的补齐场。

## 5　大角尾与原词

实际申请 WI2 时，即使 \(\rho\to0\)，[RB9](../physical-fourpath286/Interpolation.md) 以 \(r=\ell\)、\(E\le c/\ell\) 及 \(c\) 依 \(\gamma\) 足够小给
\[
              \mu\le C_p\beta E e^{-6\ell}=o(1).
\]
首墙失效按原圆和 IA2 支付。IA1 的投影不增下端梯度，实际 \(G_r\) 始终用原 \(g\)。IA5、IS10 的恒等式均不用把 \(g\) 替成其截角指数。角尾仅出现在 IA9、IS12–14 的 \(r^{-2}\) 加权误差中。合 [WI4 到 WI2 的推导](Boxes.md) 即得原门槛。对 \(E\le c_p/\ell\) 选 \(R\asymp\sqrt{\beta/\ell}\) 后，能量分量 \(E(\beta/R^2+\ell)\le C c_p\)。由 WI2 在 WA3 外丢掉两窗质量，再在 WA3 内使用已证明的三角保 Haar 插值、RB21 的中点逆变换及 SKT4–5 的槽平均。这里 IS16 的非保体积换元只为删失，不用于开核。因此同一份非负词的和仍至多一，得到 WI3。没有输出窗时 IA2 的两端支配不可用。
