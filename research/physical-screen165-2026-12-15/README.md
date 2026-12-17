# 第 165 轮　在有序括号的尺度上去掉非平坦区域

2026-12-17，式号 SU。使用 [CF2–3](math_tools/handoffs/2026-12-15/physical-clock160/README.md) 的公共标签、[WF4、21](math_tools/handoffs/2026-12-15/physical-forms162/README.md) 的一形式、[PF13、38、53–54](math_tools/handoffs/2026-12-15/physical-force163/README.md) 的力与曲率及 [SV5–21](math_tools/handoffs/2026-12-15/physical-survival164/README.md) 的盒乘子。本文把热平滑和盒乘子的尺度同时推过 \(\sqrt\beta\) 的空间门槛。所付代价是保留截后的一形式，并把它失去的闭性、水平性和强残差分别计费。

## 1　结论和量词

基本 \(SU(2)\) 原四维各向同性单面 Wilson。保留[原提取](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)、[普通 S1](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md) 无界子列和 [SV1–2](math_tools/handoffs/2026-12-15/physical-survival164/README.md) 的条件。先固定有限个物理层、形状、精度，再取充分晚外盒和各自充分细的相容裸格，最后增长物理层。指定支撑相、共同四体积减法、真实整数传递、全部 Gauss 热迹和原标记均不变。令 \(u=2^nu_0,\ X=K_n(1)^2/K_n(2)\to\infty\) 取自空间 \(u(4,8,32)\)。工作圆四边 \(16u=La\)，用 \(\log(XL)=O(\beta),\ \beta=O(\log L)\) 的细格。热平滑的时间只指辅助扩散。

\(p\) 遍历各基本面一次，\(P_p\) 按一个正向次序读，\(c_p=\operatorname{Re}P_p\) 为半迹，\(k_p=1-c_p\)，\(S=\sum k_p\)，\(d\rho=e^{-\beta S}dU/Z\) 用每条正边的概率 Haar，反向取逆。单位三球度量，右架速度 \(v_e U_e\)。配置空间微分为 \(d\)，\(B=\nabla^2 S,\ F_e=|d_e S|\)。内积总计原律、全部位置、指标及表的分量。令
\[
 H_0=d_\rho^*d/\beta,\quad H_1=(\nabla_\rho^*\nabla+2)/\beta+B,\quad
 \mathfrak h(v)=\langle v,H_1v\rangle=(\|dv\|^2+\|d_\rho^*v\|^2)/\beta.
 \tag{SU1}
\]
记 \(D_U z=(z_x-\operatorname{Ad}_{U_{xy}}z_y)_{(x,y)}\)。距离可用格环上最大距离，给边和面取几何中心。体积、传播与支撑常数允许有界格步的余量。

**必要分岔。** 取
\[
 m=\lfloor(\log_{16}\beta)/24\rfloor,\quad
 \epsilon_m=(1+\log m)/\sqrt m,\quad
 r=\lceil\beta^{1/6}\rceil,\quad R_0=\lfloor\beta^{9/16}\rfloor .
\]
只用充分大的 \(m\)。取 \(0<\eta\le1\)，\(n_0(\eta)\) 为点规及平移不变标量 \(H_0\) 在 \([0,2\eta/(XL^2)]\) 的根数，含常数。存在一个点规等变、整格平移不变的一形式线性空间 \(\mathcal V\)，
\[
 \dim\mathcal V+n_0(\eta)\ \ge\
 X-O(1)-C X\epsilon_m/\eta .                                    \tag{SU2}
\]
其每个单位向量 \(v\) 满足
\[
\boxed{\begin{aligned}
 &v_e(U)\ne0\ \Longrightarrow\
   \max_{p:\,d(p,e)\le R_0}|1-P_p|
                     \le C\beta^{-1/6}\log\beta,\\
 &\beta\mathfrak h(v)+\beta\|D_U^*v\|^2
                 \le C\eta^{-1}\beta^{-1/8}.
\end{aligned}}                                                     \tag{SU3}
\]
每一形式来自同一时刻的原标签梯度乘同一个 \([0,1]\) 值乘子，原梯度平滑后到截后像的范数比有统一下端。取 \(\eta=\sqrt{\epsilon_m}\)，要么有更低的大批标量，要么原费用窗必须容纳这种一形式。更准确地两项的维数和至少 \(X-o(X)\)。若再用中心与点群不变版本，右侧 \(X-O(1)\) 改成 \(cX\)，标量计数也按相应扇区做。

采用每个面上的真实有向搬运，令 \(C_p(v)=\sum_{l=1}^4 v_l'\)，\(J_p(v)=\sum_{l<h}[v_l',v_h']\)，见 WF21。则在 \(\eta=\sqrt{\epsilon_m}\) 的选择中，对整个单位球一致地
\[
 -\beta E_\rho\sum_p\operatorname{Im}P_p\cdot J_p(v)
   =2\|v\|^2+\|\nabla v\|^2
       +\beta E_\rho\sum_p c_p|C_p(v)|^2+o(1).                  \tag{SU4}
\]
右侧活跃面全部半迹趋一，首两项与最后的正项均保留。若最后一项无上端，只能作相对误差替换。由 SU1、SU3 及 WF21 直接得到 SU4。没有将截后的 \(v\) 当成精确梯度。下面的局部引理也给出对 \(\|\nabla v\|^2\) 和 \(\beta E_\rho\sum|C_p(v)|^2\) 的额外约束。

## 2　小作用盒内的逐面上端

自本节起，用 \(a\) 改指小作用阈值，裸格距不再出现在公式中。以下为确定格场不等式，\(r\gg1,\ 20r<L\)。以 \(Q_b\) 表示一只半径 \(b\) 的盒，按中心计，约定所有需要的邻居都在更大盒中。存在绝对 \(a>0\) 使
\[
 \sum_{p\in Q_{3r}} k_p\le 2a,\qquad
 \max_{g\in Q_{3r}}F_g\le2s
 \quad\Longrightarrow\quad
 \max_{p\in Q_r}|1-P_p|\le C(r^{-1}+r^2s).                     \tag{SU5}
\]
证明如下。取 \(Y_{ij}(x)=\operatorname{Im}P_{ij}(x)\)，有向正正面以同一 \(x\) 为首点，反序取负。给格上反对称指标用升序基，记
\(T_i z(x)=\operatorname{Ad}_{U_{x,i}}z(x+\hat i),\
 D_i=T_i-1,\ d_U=\sum_i\varepsilon_iD_i\)，其中 \(\varepsilon_i\) 是左外乘。此节范数均只作空间计数。按 PF53，\(d_U^*Y\) 正是原边力（按方向约定可同时变号），小立方的六张面的 Bianchi 乘积给
\[
 |(d_UY)_{ijk}(x)|\le C\sum_{p\in\partial(ijk,x)} |Y_p|^2 ,
 \qquad
 d_U^*d_U+d_Ud_U^*=\sum_iD_i^*D_i+
                  \sum_{i\ne j}\varepsilon_i\iota_j[D_i,D_j^*].
 \tag{SU6}
\]
第一项只在作用小盒内使用，此时 \(c_p>0,\ |1-P_p|^2\le 2|Y_p|^2\)。可将六条从首点到对角点的三步路按相邻轴互换的顺序环排，对相邻两路之积取虚部，六项和为 \(\pm d_UY\)。六个群元乘积为一，一阶余项由成对弦长支付。

取标量 \(\chi\) 在半径 \(r+2\) 内为一、半径 \(2r\) 之外为零，格差至多 \(C/r\)，逐基点乘 \(Y\) 得 \(W\)。按 SU6、差分积法则与 Hölder，
\[
 \begin{aligned}
 \|d_U W\|_2 &\le C\sqrt a \|W\|_4+C\sqrt a/r,\\
 \|d_U^* W\|_2 &\le C r^2s+C\sqrt a/r,\\
 \sum_i\|D_i W\|_2^2
      &\le\|d_U W\|_2^2+\|d_U^* W\|_2^2+C\sqrt a\|W\|_4^2 .
 \end{aligned}                                                   \tag{SU7}
\]
第一行中 \(\chi(x)|Y_p|^2\) 可用 \(|W_p||Y_p|+C|Y_p|^2/r\)，因为面基点与 \(x\) 至多差一。第三行的交换子等于相邻两路之差，故按 \(2,4,4\) 计。把标量 \(|W|\) 延零至整格，用 PF54 的四维 Sobolev 和等距搬运，
\(\|W\|_4^2\le(9/16)\sum_i\|D_i W\|_2^2\)。选 \(a\) 固定充分小，吸收 \((a+\sqrt a)\|W\|_4^2\)，得到 SU5。这个证明也给出
\[
 \sum_{Q_r}|Y|^4\le C(r^{-1}+r^2s)^4,\qquad
 \sum_{Q_r,i}|D_iY|^2\le C(r^{-1}+r^2s)^2.                     \tag{SU8}
\]
没有小范数选规或紧群的全局对数。

## 3　乘子读两种不同的坏事件

取 \(s=\log\beta/\sqrt\beta\)，\(r\) 如上。固定 \(r\ll R\ll L\)。在每个格点 \(z\) 取权 \(\chi_{zp}\)，面中心距 \(z\) 在 \(3r\) 内为一，超过 \(4r\) 为零，空间 Lipschitz 常数 \(C/r\)。定义
\[
 A_z=\sum_p\chi_{zp} k_p,\qquad
 d_z=\vartheta(A_z/a),\quad d'_g=\vartheta(F_g/s),
 \tag{SU9}
\]
\(\vartheta\) 是光滑平方截断，在 \((-\infty,1]\) 为零，\([2,\infty)\) 为一，在内段值介于零一且 \(|\vartheta'|^2\le C\vartheta\)。零力处按常值处理。

对任一标量 \(A_z\) 在 \(a\le A_z\le2a\) 上，只按 \(A_z\) 本身控制面能，需留意其权在外圈可能很小。取 \(\chi_{zp}=\gamma_{zp}^2\)，\(\gamma\) 亦为 \(C/r\) Lipschitz。对每根边取六个权的最小值 \(\chi_{zg}\)。利用
\[
 d_g A_z=\chi_{zg} d_g S+
    \sum_{p\ni g}(\chi_{zp}-\chi_{zg})d_g k_p,
 \qquad
 0\le\chi_{zp}-\chi_{zg}\le C\sqrt{\chi_{zp}}/r
\]
及 \(|d_g k_p|^2=1-c_p^2\le2 k_p\) 得
\[
 \sum_g |d_g A_z|^2\le C\big(r^4\max_{g\in Q_{4r+2}(z)} F_g^2
                                      +A_z/r^2\big).              \tag{SU10}
\]
在附近力均至多 \(2s\) 时，\(|dd_z|^2\le C d_z\,\beta^{-1/3}\log^2\beta\)。任意场上有多项式粗界，且 \(|dd'_g|^2\le C s^{-2}\) 只在 \(F_g\ge s\) 时可能非零，这是原作用 Hessian 行范数一致有界的后果。

先在每轴按长度 \(r\) 至 \(2r\) 分割，形成小盒，仅取这些小盒的一个中央格点 \(z\) 作锚。所有面距锚至多 \(r+1\)，SU5 可把结论的半径扩至 \(r+1\)。每根边只进入有界多锚的导数。记锚集为 \(\mathcal Z\)。照 SV5 再分尺度 \(R\) 的大盒，在每盒 \(y\) 以
\[
 a_y=1-\prod_{z\in y\cap\mathcal Z}(1-d_z)\prod_{g\in y}(1-d'_g)
 \tag{SU11}
\]
替换原因子，余下的 \(l_y,w_y,W\) 不变。取 \(\mathcal F_e(R)=\{\exists g:\ d(g,e)\le10R,\ F_g\ge s\}\)。逐点给
\[
 |dW(e)|^2+\sum_y |dw_y(e)|^2\le
 C[\beta^{-1/3}\log^2\beta+\beta\,\mathbf1_{\mathcal F_e(R)}].
 \tag{SU12}
\]

这是因为对各 \(v_j=d_z,d'_g\)，有 \(|dv_j|^2\le C v_j\) 乘 SU12 的方括号，各导数在任一根配置边上有界重叠。用
\(\sum_j v_j\prod_{l\ne j}(1-v_l)^2\le1\)，按独立试币恰一命中即可。此处小盒锚的间距不可漏。另一方面，
\[
 \begin{aligned}
 0\le W\le1,\qquad W(e)<1\ &\Longrightarrow\
 \max_{p:\,d(p,e)\le R/2}|1-P_p|\le C\beta^{-1/6}\log\beta,\\
 |W(e)-W(g)|^2+\sum_y |w_y(e)-w_y(g)|^2
 &\le C R^{-2}\mathbf1_{\mathcal A_e(R)}
       \quad (e,g\text{ 共面或共点}).
 \end{aligned}                                                   \tag{SU13}
\]
\(\mathcal A_e(R)\) 要求距 \(e\) 在 \(R/2\) 与 \(5R\) 之间有 \(F_{g'}\ge s\) 的边，或 \(A_z\ge a\) 的锚。第一行因为半径 \(R\) 内不能有任一截断为一，所以 SU5 的全部条件齐备。第二行照 SV6。可将盒的距离统一按几何中心取，正边与反向同一中心。对全格平移、点群取上述构造的平均，记平均为 \(\bar W\)，平移在读数及边编号上同时作用。中心翻转对实部、作用、力的长度平凡。平均后第一行逐字成立，第二行另有无条件上端 \(C/R^2\)，后文需要环带时先按每次布局积分再平均。乘子光滑，\((1-\bar W)b\) 保留原有对称。

## 4　大力与作用累积的费用不同

回到 SV2 的 \(f=\sqrt X Lg,\ b_t=\beta^{-1/2}d e^{-tH_0}f\)。给 \(R\le\beta^{2/3},\ t\ge\beta\)，有
\[
 E_\rho\sum_e|b_{t,e}|^2\mathbf1_{\mathcal F_e(R)}
                  \le C e^{-c\log^2\beta}.                       \tag{SU14}
\]
用 PF13 第一行，谱窗取 \([0,1]\)。对固定相对偏移的有根 \(F\) 事件求和，只需 \(C(1+R)^4\) 个偏移。窗外误差一次用 \(\|(1-\Pi_1)b_t\|\le C e^{-t}\)。这一步不能在全场对力作 \(L^4\) 个位置的并集。

取
\[
 T_i=\beta^{9/8}16^i,\quad m\le i\le2m,\qquad
 l=\lceil\log_4 m\rceil,\quad R_i=\lfloor\sqrt{T_{i-l}}\rfloor .
 \tag{SU15}
\]
\(T_i\ge c\beta^{7/6}\)，\(T_i\le\beta^{29/24}\)，充分大时 \(2R_0\le R_i\le\beta^{2/3}\)。每根 \(e\) 若有 \(k\) 个含大作用锚的环 \(\mathcal A_e(R_i)\)，按指标模四可取至少 \(k/4\) 个，其锚的 \(4r\) 邻域两两不交。于是这些小盒的总面价至少 \(ak/4\)。在全部面朝向按一个包含轴分四组，某一组的总和至少 \(ak/16\)。给出任意固定 \(k\)，按 PF38，该情况在某个位置发生的普通概率至多
\[
 C L^4(C\beta)^{C k}\exp\{-ak\beta/16+C k r^4\log\beta\}.
 \tag{SU16}
\]
锚可取半径 \(5\max_i R_i+1\) 内全部格点枚举，\(r^4\log\beta=o(\beta)\)。这里才在全场作并集。由一步热梯度上端
\(\sup_U\sum_e |b_{t,e}(U)|^2\le C XL^2\)，取充分大的固定 \(k\) 后，异常集对下面的和仅贡献 \(O(e^{-c\beta})\)。用 SV13 的二进制最大值估计和 SU14，得到对每一套布局
\[
 B_i=E_\rho\sum_e |b_{T_i,e}|^2\mathbf1_{\mathcal A_e(R_i)},\qquad
            \sum_{m\le i\le 2m} B_i\le C(1+\log m)^2.             \tag{SU17}
\]
每档锚可不同。只要同一根处相隔至少四档时作用窗不再重合即可。更换成各自独立抽的原场不满足这一步。

## 5　能量与截断损失

对任一档写 \(t=T_i,\ R=R_i,\ b=b_t\)。SV7、SU12–14 给
\[
 \begin{aligned}
 \mathfrak h(Wb)+\sum_y\mathfrak h(w_y b)
    &\le C[t^{-1}+\beta^{-4/3}\log^2\beta+ B_i/R^2],\\
 \mathfrak h((1-\bar W)b)&\le C[t^{-1}
                   +\beta^{-4/3}\log^2\beta+1/R^2],\\
 \|D_U^*((1-\bar W)b)\|^2&\le C/R^2 .
 \end{aligned}                                                   \tag{SU18}
\]
其中 \(\|H_1 b\|\le C/t\)；第二行也可用型平方根的三角不等式与凸性。第三行从每顶点的八项中减去同一纯量乘 \(D_U^* b=0\)，再用 SU13。对任意单位系数向量的线性组合也可用整表的上端。

SV9 的额外条件只是 \(8R\le L/16\)。取 \(s'=T_{i-l}\le4R^2\)，将 SV9 和 SV10 相加，用 \(\sum_{i=m}^{2m}\|b_{T_{i-l}}-b_{T_i}\|^2\le Cl\)，得
\[
 \begin{aligned}
 E_\rho\sum_e W(e)|b_{t,e}|^2
 &\le C[R/\sqrt t+ R\beta^{-2/3}\log\beta+\sqrt{B_i}]
                            +\|b_{s'}-b_t\|^2,\\
 \frac1{m+1}\sum_{i=m}^{2m}\|\bar W_i^{1/2}b_{T_i}\|^2
      &\le C\epsilon_m . 
 \end{aligned}                                                   \tag{SU19}
\]
因为 \(R\le\beta^{29/48}\)，第二种误差也趋零。切掉的是**原梯度的质量**，不把切掉的曲率费用单独乘 \(\beta\) 丢弃。以下选择一个使最后平均界成立的共同档。由 \(R\ge2R_0\)，SU18、19 给
\[
 \boxed{\quad
 \|\bar W^{1/2}b_t\|^2\le C\epsilon_m,\qquad
 \beta\mathfrak h((1-\bar W)b_t)
       +\beta\|D_U^*((1-\bar W)b_t)\|^2\le C\beta^{-1/8}.
 \quad}                                                         \tag{SU20}
\]

**加宽小作用盒。** 以下还可同时在 SU11 加入第二套锚，取
\[
 r_+=\lceil\beta^{3/16}\rceil,\qquad
 A_z^+=\sum_p\chi_{zp}^+k_p,\quad d_z^+=\vartheta(A_z^+/a_+)
 \qquad(0<a_+\le a\text{ 固定}).                             \tag{SU20a}
\]
权、网和小盒按 \(r_+\) 对应地另做。此时在任意活跃根的 \(R_0\) 内，凡中心距该根不超过 \(R_0\) 的格点，其半径 \(r_+\) 内的面价之和至多 \(2a_+\)，允许外圈缩一格。确实最近的第二套锚距该格点至多 \(r_++1\)，距离原根小于 \(R\)。截后只要有一个布局活跃即可。对每个指定的固定小常数可重选 \(a_+\)。

复核变化的幂次。SU10 给新增导数平方界 \(C\beta^{-1/4}\log^2\beta\)，所以 SU12、18、19 中三个含对数的幂分别由 \(-1/3,-4/3,-2/3\) 换为 \(-1/4,-5/4,-5/8\)。SU16 的 \(a,r\) 换成 \(a_+,r_+\)，仍有 \(r_+^4\log\beta=o(\beta)\)。SU19 新增误差至多 \(C\beta^{-1/48}\log\beta\)。因此 SU20、下文 SU21、24 以及所有以它们为输入的估计原样成立，后文默认两套并用。若要在多处引用同一乘子，取这些固定小常数中的最小者。

## 6　同一批标量与截后像的维数

用 WF2 的 \(r'=X-O(1)\) 个 \(q_j=\sqrt{w_j}/\|\sqrt{w_j}\|\)，\(\|\sqrt{w_j}\|^{-2}\le CX\)，\(\|\sqrt{w_j}\|^2\le C/X\)，写
\[
 Hz=\sum_j z_j q_j,\quad U_t=e^{-tH_0}H,\quad
 D_t=\beta^{-1/2}d U_t,\quad V_t=(1-\bar W)D_t.
\]
这里 \(D_t\) 的下标是辅助时间。\(H\) 是等距映射，\(U_t^*U_t\succeq(1-Ct/L^2)I\) 由 WF2。SU20 中表的第 \(j\) 列与 \(D_t\) 的第 \(j\) 列相差 \(\sqrt X L\|\sqrt{w_j}\|\asymp L\)。故
\[
 \begin{aligned}
 \operatorname{tr}D_0^*D_0 &\le C/L^2,\qquad
 \operatorname{tr}D_t^*\bar W D_t\le C\epsilon_m/L^2,\\
 \beta\sum_j\left(\mathfrak h(V_t e_j)+\|D_U^* V_t e_j\|^2\right)
                                      &\le C\beta^{-1/8}/L^2 .
 \end{aligned}                                                   \tag{SU21}
\]
其中 \(e_j\) 为系数基。要让 SU3 的上端一致，可单用迹删根，也可以先把对称形式在系数空间上按 \(\eta\) 计费。具体选择 \(0<\omega\le1\)。删 \(D_t^*D_t\) 在 \([0,\eta/(XL^2))\) 的低根，数目至多 \(n_0(\eta)\)。再与以下三个谱投影的像相交，矩阵按二次型书写，
\[
 D_t^*\bar W D_t\le\eta/(4XL^2),\qquad
 D_0^*D_0\le1/(\omega XL^2),\qquad
 \beta V_t^*(H_1+D_UD_U^*)V_t\le\beta^{-1/8}/(\omega XL^2).
 \tag{SU22}
\]
总共另损失至多 \(C X(\epsilon_m/\eta+\omega)\) 维。对剩余空间的每个 \(z\)，
\[
 \|V_t z\|^2\ge\tfrac12\|D_t z\|^2\ge\frac{\eta}{2XL^2}|z|^2,
 \quad \|D_0z\|^2\le \frac{2}{\omega\eta}\|V_tz\|^2.
 \tag{SU23}
\]
因此 SU3 第二行的直接上端为 \(C(\eta\omega)^{-1}\beta^{-1/8}\)。为保留 SU2–3 原样的余量，在 SU18 第二行实际使用
\[
 R\ge c\beta^{7/12}/m,\quad t\ge c\beta^{7/6},
 \quad
 \beta\mathfrak h((1-\bar W)b_t)+\beta\|D_U^*((1-\bar W)b_t)\|^2
                        \le C m^2\beta^{-1/6}.                  \tag{SU24}
\]
这是 SU15 的下端。于是 SU21、22 最后一行可同时把 \(\beta^{-1/8}\) 换成 \(m^2\beta^{-1/6}\)。取 \(\omega=\epsilon_m\)，\(m^2/(\omega\beta^{1/24})\to0\)，得到 SU2–3，空间取 \(V_t\) 的像。此处不需给 \(\eta\) 加正下端。再加有限对称时，CF3 给 \(r'\ge cX\)，同一证明成立。

还可用不触及盒乘子的原方向作锚。令 \(w=D_t z\)，\(v=V_tz\)，\(\|v\|=1\)。有
\[
 \begin{aligned}
 1\le\|w\|\le\sqrt2,\qquad
 \|H_1 w\|\le C(\eta\omega)^{-1/2}/t,\qquad
 \|(1-\Pi_\tau)w\|\le C(\eta\omega)^{-1/2}e^{-t\tau},\\
 \|v-w\|^2\le\langle w,\bar W w\rangle\le1/2.                  \tag{SU25}
 \end{aligned}
\]
若希望最后一项也趋零，把 SU22 第一项上端再乘 \(\gamma\downarrow0\)，损失由 \(CX\epsilon_m/\eta\) 改成 \(CX\epsilon_m/(\eta\gamma)\)，右侧 \(1/2\) 换成 \(\gamma/2\)。例如 \(\eta=\gamma=\epsilon_m^{1/3}\)，仍只损失 \(o(X)\)。没有对 \(v\) 的 \(H_1v\) 直接套 \(w\) 的强界。

## 7　恢复微分 Gauss 与有向括号的正代价

在 SU3 取 \(\eta=\sqrt{\epsilon_m}\)。令 \(\mathcal H=\nabla v\)，对配置行列的全转置取对称部 \(\mathcal S\) 和反对称部 \(\mathcal A\)。由 SU3，
\(\|\mathcal A\|^2=\|dv\|^2/2=o(1)\)。虽然 \(D_U^*v\) 可能非零，点规等变仍严格成立，故 [WF6–7](math_tools/handoffs/2026-12-15/physical-forms162/README.md) 的第二式和星形行和精确成立，
\[
 (\mathcal H D_U z)_e=\tfrac12[z_x+\operatorname{Ad}_{U_e}z_y,v_e].
 \tag{SU26}
\]
沿轨道微分乘子不变。八边同架后，将每个 \(\mathcal S_{ij}\) 取**颜色转置**的反对称部。其行和为 \(F_i+E_i\)，\(F_i z=[z,v_i]/2\)，误差平方和对所有星积分为 \(o(1)\)，因为每行只用八个 \(\mathcal A\) 块。这里 \(F_i\) 与前文原力的下标分开。这些行和严格相加为零，按 WF8 的最小平方和公式对 \(F_i+E_i\) 作下界。颜色对称部的异边行和为 \(-\mathcal S_{ii}\) 加同类误差，平方下界用
\((1-\delta)|\mathcal S_{ii}|^2-\delta^{-1}|\text{误差}|^2\)。
取 \(\delta\to0\) 足够慢得到，若 \(T,J,R'\) 分别为 \(\mathcal H\) 的共点异边、同边、无共点块的积分平方和，则
\[
 T\ge 1+(2/7-o(1))J-o(1),\quad T\le8 R',\quad
 \|\nabla v\|^2\ge9/8+(37/28-o(1))J-o(1).                        \tag{SU27}
\]
第一步同一类块对全转置封闭，故 \(\mathcal H\) 在其上平方和不小于 \(\mathcal S\)。第二步 WF9 外邻点的行恒等式只用 SU26，故对 \(\mathcal H\) 原样成立。特别地，不需要先知 \(J\) 有限上界。由 SU4 得
\[
 \boxed{\quad-\beta E_\rho\sum_p\operatorname{Im}P_p\cdot J_p(v)
  \ge25/8-o(1)+(37/28-o(1))J+
                 (1-o(1))\beta E_\rho\sum_p |C_p(v)|^2 .\quad}    \tag{SU28}
\]
这里连一张负半迹面都不需要在右侧扣钱。与 PF24 相比，这个断言移到了截后空间，没有排除所有原一形式的负面贡献。若有界，SU28 让 \(\|\nabla v\|^2,\ \beta E\sum|C_p|^2\) 都有界。若发散，仍有 SU4 的精确平衡。

## 8　极慢支也须在真片读数上出现

前面删去的低根可以直接在公共标签上付。这里用只取平移多数版本，见 [KT1、7](math_tools/handoffs/2026-12-15/physical-kinetic162/README.md)。记
\[
 H_A z=\sum_{j=1}^{M} z_j\frac{\mathbf1_{\{A=j\}}}{\sqrt{p_j}},\quad
 C_{s,A}=H_A^* e^{-sH_0}H_A,\quad
 P_s=\Pr_\rho(A(U_0)\ne A(U_s)),\quad Z_*=XL^2 .
\]
\(M=X+O(1)\)，\(3/(4M)\le p_j\le 5/(4M)\)。两个时刻用相同的对片号。\(H_A\) 对应只读时间 \((-2u,2u)\) 的整片，扩散仍在原四维场。粒子标签不随辅助时间重新训练。记 \(H_A'\) 是 \(H_A\) 限到 SU21 的系数。由 CF1、2 和两种平顶失配的并集，
\[
 \|H-H_A'\|_{\rm HS}^2\le C .
 \tag{SU29}
\]
确实未归一列的总平方差至多 \(C/X\)，归一时每列范差由列差上界，最小质量至少 \(c/X\)。对任意一份充分晚的格，令 \(q\) 为 SU22 **以前** \(D_t^*D_t\) 低于 \(\eta/Z_*\) 的根数。对其系数空间 \(\mathcal U\)，
\[
 \dim\mathcal V+q\ge X-O(1)-C X\epsilon_m/\eta,\qquad
 q\le n_0(\eta).
 \tag{SU30}
\]
对每个 \(s\ge0\)，\(z\in\mathcal U,\ |z|=1\)，
\[
 \langle Hz,(1-e^{-sH_0})Hz\rangle
 \le\|Hz\|^2-\|U_tz\|^2+s\|D_tz\|^2
 \le Ct/L^2+s\eta/Z_* .                                        \tag{SU31}
\]
第一式是逐根的 \(1-e^{-s\lambda}\le1-e^{-2t\lambda}+s\lambda e^{-2t\lambda}\)。任取 \(0<d<1\)，在 \(\mathcal U\) 中再去掉至多 \(C/d\) 维，使 \(\|(H-H_A')z\|^2\le d\)。对 \(C_{s,A}\) 得到一个与 \(s\) 无关的共同系数空间，维数至少 \(q-C/d\)，其上
\[
 \langle z,(I-C_{s,A})z\rangle
 \le(\sqrt{Ct/L^2+s\eta/Z_*}+\sqrt d)^2 |z|^2 .                   \tag{SU32}
\]
系数补零嵌入 \(M\) 维即可。以 \(A'\) 替换其中一个时刻也可用两份 SU29 和
\(E|f(U_0)-f'(U_s)|^2\) 的平方根三角不等式。若要在 \(H_0\) 上直接读 \(\mathcal U\)，用 \(1-e^{-x}\ge(1-e^{-1})\mathbf1_{x\ge1}\)，令 \(s=Z_*/\sqrt\eta\)，同一批真片方向在 \(\sqrt\eta/Z_*\) 以上的权重至多 \(C(t/L^2+\sqrt\eta+d)\)。可读方向接近点规与平移不变扇区，因为 \(H\) 在其中。

**按一次首末事件计数。** 无须逐个估计奇异值，也不用丢掉 \(C/d\) 维。直接在 \(\mathcal U\) 的正交基上用 SU29、31 和平方二倍界，补空间付一，有
\[
 \begin{aligned}
 P_s &=\operatorname{tr}[\operatorname{diag}(p)(I-C_{s,A})]\\
 &\le \frac5{4M}\{M-q+2q(Ct/L^2+s\eta/Z_*)+C\},\\
 \boxed{\quad
 \frac{\dim\mathcal V}{X}
        \ge \frac45 P_s-C(\epsilon_m/\eta+s\eta/Z_*+t/L^2+X^{-1}) .
 \quad}                                                         \tag{SU33}
 \end{aligned}
\]
此处 \(\mathcal V\) 由 SU22 一次选定，右侧可对 \(s\) 取上确界。取 \(\eta=\sqrt{\epsilon_m}\)，任意 \(s=o(Z_*/\sqrt{\epsilon_m})\) 下只要真标签有固定正概率改变，便须有 \(\Omega(X)\) 维满足 SU3、4、28。若这样的空间总是 \(o(X)\) 维，**所有这些时刻的失配必须趋零**。从 \(Z_*\) 扩大到 \(o(Z_*/\epsilon_m)\) 的任一预定时长也可以，令 \(\epsilon_m\ll\eta\ll\min(1,Z_*/s)\) 且 \(\eta\ge\epsilon_m\)。SU27–28 只用 SU3 误差趋零，故继续成立。这里 \(t\) 始终指 SU19 选定的短平滑时间。热扩散的 \(\beta^{-1}\) 单位不可遗漏。

若使用 B14 的单片替代，设已对齐的错概率为 \(o(1)\)，则 SU33 两时刻以并集另付 \(o(1)\) 即可。只有高概率对齐时才能这样换。更一般地，对任一保 \(\rho\) 的首末核 \(K\)，只要
\(I-(K+K^*)/2\preceq C_0(I-e^{-s H_0})\)
作为型成立，失配 \(P_K\le C_0 P_s\)，由逐指示应用可见。未假定任一实际扫描满足这个比较。

## 9　回到原标量，同时加速短波与粗糙区

上文从标量走到一形式，这里直接回到**一批**标量和首末片对读数，无须 SU22 的删根。用四维协变格拉普拉斯
\(A_U=\sum_iD_i^*D_i\)
逐出边方向作用，约定与 [BA2](math_tools/handoffs/2026-12-15/physical-balance165/README.md) 相同。取 \(\mathcal P_U\) 为逐边对角投影，在该边 \(R_0\) 内有一面弦长超过 \(C_*\beta^{-1/6}\log\beta\) 时为一，否则为零。常数取 SU13 的上端或更大。可以把事件再缩小，如只看有没有负半迹。由 SU13、15 对每种布局有 \(\mathcal P_U\preceq\bar W\)。

记 \(g=(\sqrt{w_j})\) 为 KT1 的原表，以 \(g(t)=e^{-tH_0}g\) 表示同一时刻的平滑。取固定光滑函数 \(\phi\)，在 \([0,3/4]\) 为零、在 \([7/8,1]\) 为一，中间单增。令 \(\tilde g_j=\phi(g_j(t))\)。这些光滑函数为非负、规不变、平移不变，闭支撑互斥，因为 \(\sum g_j(t)^2\le1\)。又有
\[
 \|g(t)-g\|^2\le Ct/Z_*,\qquad
 1-\sum_j\|\tilde g_j\|^2\le C/X,\qquad
 \Pr(\tilde g_{A(U)}(U)\ne1)\le C/X .                            \tag{SU34}
\]
这里最后一项在缺号时也计入。第一式用 \( (1-e^{-x})^2\le x\)，其余用 KT1 与 \(t=o(L^2)\)。因此不必把截后一形式强行积分成标量。

令 \(R_U=A_U+\mathcal P_U\)。对其在边标号上的二次型有
\[
 \boxed{\quad
 \frac1\beta E_\rho\sum_j |d\tilde g_j|^2\le C/Z_*,
 \qquad
 \frac1\beta E_\rho\sum_j (d\tilde g_j,R_U d\tilde g_j)_x
                 \le C\epsilon_m/Z_* .\quad}                    \tag{SU35}
\]
第一项由 KT1。对第二项先在 \(b_t=\sqrt{Z_*/\beta}\,d g(t)\) 上工作。投影项用 SU20。对协变项直接按 [SV16、17](math_tools/handoffs/2026-12-15/physical-survival164/README.md) 的证明，只需要距各根至多三格的面弦最大值。它在 \(\mathcal P_U=0\) 处为 \(O(\beta^{-1/6}\log\beta)\)，余处至多二，故
\[
 E_\rho (b_t,A_U b_t)_x
 \le C(t^{-1}+\beta^{-1/6}\log\beta+\epsilon_m).
\]
复合 \(\phi\) 时每列只乘一个全格相同的有界实标量，故 SU35 成立。乘子是 \(\phi'(g_j(t))\)，不是依所在边变化的 \(\bar W(e)\)。也允许在 \(A_U\) 处改用谱阈值 \(\zeta>0\) 以上的投影，第二项相应乘 \(1+1/\zeta\)。

### 9.1　无需空隙支下端的真实运动检验

沿用 [KT9](math_tools/handoffs/2026-12-15/physical-kinetic162/README.md) 的平衡、绝对连续路径，预定时长 \(T\)，速度为 \(v_s=\dot U_s U_s^{-1}\)。设在水平梯度上的二阶矩有
\[
 \beta E[v_s v_s^\top\mid U_s=U]\preceq c_s I+d_s R_U,\qquad
 w^2=\left(\int_0^T\sqrt{c_s+\epsilon_m d_s}\,ds\right)^2 .     \tag{SU36}
\]
\(c_s,d_s\) 为非负可积函数。由 SU35、KT9，单步总 Dirichlet 费用至多 \(C w^2/Z_*\)，故单步换号概率至多 \(C(w^2/Z_*+X^{-1})\)。对**同一**可逆整步重复 \(k\ge1\) 次，设 \(w^2\le cZ_*\)，其中 \(c>0\) 充分小，\(P\) 是首末原片对标签相同的概率。KT5、7–8 逐字用于 \(\tilde g_j\)，得
\[
 \begin{split}
 -\log P&\le C k w^2/Z_*+O(h_2(b)+1/X),\\
 1-P&\le C(kw^2/Z_*+b+1/X),\qquad b\le C(1+w/L)/X,\\
 P\le X^{-\tau},\quad\tau>0\ {\rm 固定}
     &\quad\Longrightarrow\quad k w^2\ge c_\tau XL^2\log X .
 \end{split}                                                     \tag{SU37}
\]
\(b\) 为 KT7 的两次读错上端。若 \(k w^2=o(Z_*\log X)\)，则两个时刻的真片对之间按平衡律读出的中心化预测算子也须满足 KT15。允许负谱。若为 KT17–20 带动量耗散的连续过程，只需将
\(B_s D_s^\dagger B_s^\top\)
放在 SU36 二次型左侧，其中 \(D_s\) 为动量摩擦矩阵且须满足 KT18 的像条件。此时总费改为 \(C\int_0^T(c_s+\epsilon_m d_s)\,ds/Z_*\)，无单步小量限制。沿途换核需保持 KT19 的共同参考律。这几条都没有假设 \(\mathcal V\) 的维数非零。

### 9.2　可具体实现的全秩协变速度

对每一根正方向 \(j\) 和 \(i=1,\ldots,4\) 给独立的逐顶点标准三高斯 \(\xi_{ij}\)。取矩阵 \(B(U)\) 定义
\[
 (B(U)\xi)_j=\sum_i D_i^*\xi_{ij},\qquad B(U)B(U)^\top=A_U .
\]
允许再加一组独立动量，逐边乘只在 \(\mathcal P_U(e)=1\) 处活动的光滑因子，模至多一。设 \(Z_a\) 为各单位左乘方向的微分，按右架记分量。用
\[
 v=\beta^{-1/2}B(U)\xi,\qquad
 \dot\xi_b=\beta^{-1/2}\sum_a[Z_aB_{ab}-\beta B_{ab}Z_aS] .       \tag{SU38}
\]
在任一有限格，动量导数有界，解在所有有限时间存在。位置在 \(\rho\) 下的散度与动量在高斯下的散度严格相消，且 \(\xi\mapsto-\xi\) 反转时间。每步从独立高斯动量重发，故 SU36 的 \(c_s=0,\ d_s=1\) 真实可取。由两个不共轴小环，\(A_U\) 在 \(SU(2)\) 的原律下几乎处处正定，见 KT22–23，完全不需要先冻结一条树。平均速度平方和也不小，单独使用第一组即有 \(\operatorname{tr}A_U=8\cdot12 L^4\)。

于是对原片对固定概率失配，需要 \(kT^2\gtrsim XL^2/\epsilon_m\)；即使单步超过小量门槛，该必要式仍成立。若 \(T^2\epsilon_m\le c Z_*\) 且要把相合率压到负幂，则
\[
                     kT^2\gtrsim_\tau XL^2\log X/\epsilon_m .
                                                               \tag{SU39}
\]
单用同样的速度迹和全场规对称并不能把随场旋转的 \(A_U\) 当作标量，SU35 使用了平滑标签附近的真磁权。这里的 \(T\) 为辅助运动时长。这些下端可作反向试验，未给真核的相合率上端。

## 10　将下端送回原标签的未截梯度

本节用 [BA4–7](math_tools/handoffs/2026-12-15/physical-balance165/README.md)，将 \(\|\cdot\|\) 中的格点求和与原场积分同时保留。实列可任意增加。写
\[
 G=D_t^*D_t,\qquad
 \langle z,K_Az\rangle=\beta\|D(D_tz)\|^2,\qquad
 \langle z,K_\nabla z\rangle=\|\nabla D_tz\|^2,\qquad
 \langle z,K_Cz\rangle=\beta\|C(D_tz)\|^2 .
 \tag{SU40}
\]
\(D\) 是 BA2 的协变格差分，\(D_t\) 是 SU21 的随机标量梯度表，\(C\) 是 SU4 中沿面周长的有向和。三者均使用**未经盒乘子截断**的标量梯度。设 \(K_\Sigma\) 的二次型为 \(\|\sum_i(D_tz)_i\|^2\)，\(M_-\) 表示自伴矩阵的负部，取非负值。

**迹误差。** 沿上述提取，同时有
\[
\boxed{\begin{aligned}
 L^2\operatorname{tr}(K_A-40g_4G)_- &=o(1),\\
 L^2\operatorname{tr}(K_\nabla-(24g_4-2)G)_- &=o(1),\\
 L^2\operatorname{tr}(K_C-(8g_4+2)G-K_\Sigma)_- &=o(1).
\end{aligned}}                                                    \tag{SU41}
\]
这给所有系数投影同一个可求和的误差。这里没有对 \(G,K_A,K_\nabla,K_C\) 作同时对角化。

逐式取负谱投影 \(P\)，在其一组正交基上一起读列，置
\(w=LD_tP,\ v=LV_tP\)。由 SU21、24，
\[
 \|v\|\le\|w\|\le C,\qquad
 \|w-v\|^2\le C\epsilon_m,\qquad
 \beta\mathfrak h(v)+\beta\|\delta v\|^2=o(1).
 \tag{SU42}
\]
若某式左侧不趋零，取一条反例子列。三式中扣除的二次型均由 \(CG\) 控制，故 \(\|w\|\) 及 \(\|v\|\) 均有正下端。由 SU3 的支撑结论，\(v/\|v\|\) 满足 BA4。逐列、逐顶点从局部导数中提出一个共同的 \(1-\bar W(e)\)，余项用 SU13 的无条件 Lipschitz 界，得
\[
 \begin{aligned}
 \sqrt\beta\,\|D v\|&\le\sqrt\beta\,\|D w\|+C\sqrt\beta/R,\\
 \sqrt\beta\,\|C(v)\|&\le\sqrt\beta\,\|C(w)\|+C\sqrt\beta/R,\\
 \|\nabla v\|&\le\|\nabla w\|+o(1).
 \end{aligned}                                                    \tag{SU43}
\]
最后一行用 SU12、14、20a 和 Jensen。对乘子微分的余项，投影 \(P\) 可按 Hilbert–Schmidt 范数先去掉，\(L D_t\) 与 SU14 的整表相差有界的列缩放。第二套锚给余项的平方上端 \(C\beta^{-1/4}\log^2\beta+C\beta e^{-c\log^2\beta}\)。第一行比较不同起点，第二行选同一面的任一边，乘子是实标量，均不改动伴随搬运。取反例的那一行时对应的右侧主项有界，故平方误差趋零。

前两式由 BA6 直接矛盾。第三式需说明单独的 \(K_C\) 下端。若 \(\sqrt\beta\|C(v)\|\) 有界，由 SU4 和 BA7 的归一化论证仅在 \(q\) 有界时直接得到所需估计。一般情形可用下文补充论证。

具体地用 SU20a 取 \(2a_+\le a_0\) 保证 BA54，SU42 的 \(\sqrt{\beta\mathfrak h}\) 及 \(\|\delta v\|\) 满足 BA46 的幂次。按 BA55–58 取
\(\|\nabla v\|=O(\beta^{5/16})\)、\(\|D v\|=o(1)\) 与 BA32 的每个固定偏移上绝对误差 \(o(1)\)。只对 \(W=C\) 重作 BA23 的两次分部。第一式中导数打在系数上的误差为
\(O_{U,V}(\beta^{-1/2}(1+\|\nabla v\|))=o(1)\)，第二式中导数打在测试上的误差为
\(O_U(\|C(v)\|(1+\|\nabla v\|))=o(1)\)。导数打在 \(C\) 上只有有限个偏移的 \(\nabla v\)，用 BA32，代入测试时可用 Cauchy。对每个固定测试先取极限，再按 BA24、26 的单项 \(C\) 计算，得到
\[
 \beta\|C(v)\|^2\ge(8g_4+2)\|v\|^2+\|\textstyle\sum_i v_i\|^2-o(1).
 \tag{SU44}
\]
所需的固定路梯度代入可以对正交列同时做。BA55–58 中线性方程按列相加，误差均用总平方，BA23 也仅按列配对。这里无需 \(Y\) 的剩余为零。代 SU42、43 即矛盾。由此证得 SU41。不能用 \(\mathcal J(v)\) 的下端直接反推 \(\mathcal J(w)\)，因后者还带有未截的 \(c_p\) 符号。

**整表的可观测推论。** 任取固定 \(c>0\)，保留 SU29 的平移多数版本。对 \(s=c Z_*\)，有
\[
 \boxed{\begin{aligned}
 L^2\operatorname{tr}G &\ge 4P_s/(5c)-o(1),\\
 L^2\operatorname{tr}K_A&\ge32g_4 P_s/c-o(1),\\
 L^2\operatorname{tr}K_\nabla&\ge4(24g_4-2)P_s/(5c)-o(1),\\
 L^2\operatorname{tr}(K_C-K_\Sigma)&\ge4(8g_4+2)P_s/(5c)-o(1).
 \end{aligned}}                                                   \tag{SU45}
\]
确实，令 \(Y_s=(1-e^{-sH_0})^{1/2}\)。由 SU29 和至多有界个漏号，
\(\|Y_sH_A\|_{\rm HS}\le\|Y_sH\|_{\rm HS}+O(1)\)。右侧首项至多 \(\sqrt M\)。SU31 对所有列给
\[
 \tfrac45 M P_s\le\|Y_sH_A\|_{\rm HS}^2\le
           O(\sqrt M)+2t\operatorname{tr}D_0^*D_0+s\operatorname{tr}G.
\]
除以 \(X\)，用 \(t/L^2\to0\)，再代 SU41。于是若在 \(Z_*\) 时标已有正比例失配，同一列在格导数、配置 Hessian、周长导数三处都须实付正数。反之任何一价消失，就迫使所有这些固定时长的失配率趋零。没有假定首末测量能独立重采。

## 11　单位方向与原梯度根律

取 SU25 的 \(\eta=\gamma=\epsilon_m^{1/3}\)，\(\omega=\epsilon_m\)。对所有留存的单位**实**方向 \(v\) 和各自原像 \(w\) 同时，BA6 给
\[
 \mathcal J(v)\ge32g_4+2+\|\textstyle\sum_i v_i\|^2-o(1).
 \tag{SU46}
\]
在 \(w\) 上按 \(E_\rho\sum_x|w(x)|^2/\|w\|^2\) 取根，读四根正向出边所成的 \(4\times3\) 矩阵 \(B(x)=w(x)/|w(x)|\)。令 \(h_\beta=\sqrt{\log\beta/\beta}/100\)。每个固定 \(s\ge0\) 均有
\[
 \boxed{\quad
 \limsup \max\big\{\Pr(\sigma_3(B)\le s h_\beta),\
                \sup_{|\lambda|=1}\Pr(|\lambda^\top B|\le s h_\beta)\big\}
              \le1-\exp(-8\pi^2s^2).
 \quad}                                                          \tag{SU47}
\]
这条用于未改梯度，不用固定 \(\lambda\) 读以外的随机选轴。第一项允许由场本身选最小**颜色**奇异方向。

证明如下。SU25 给两种归一根律的 TV 为 \(o(1)\)，且在 \(w\) 根下，第一条出边的 \(1-\bar W\le1/2\) 的事件有概率 \(o(1)\)。后一断言先用 SU13 把第一条出边的乘子换成其余每条，再用 \(\langle w,\bar W w\rangle\le\gamma/2\)。在补集上，四条出边乘子相差 \(O(1/R)\)，两份单位矩阵相距 \(O(1/R)=o(h_\beta)\)。BA50、54–58 对 \(v\) 成立，先放宽 \(s\) 一个固定正数，最后由连续性降回。由补事件积分也给
\(\liminf E\sigma_3(B)^2/h_\beta^2\ge1/(8\pi^2)\)。预定轴的加强常数可直接用 BA50 最后一行，因对每个 \(x\) 可先取出同一条出边的乘子，\(L^2\) 余量为 \(O(1/R)\)，主项范数不超过未截范数。故
\[
 \liminf h_\beta^{-2}\inf_{|\lambda|=1}
       \|\textstyle\sum_i\lambda_i w_i\|^2/\|w\|^2\ge1/(4\pi^2).
 \tag{SU48}
\]
本节所取 \(\eta\) 下 SU3 的全部幂次均给 BA46 要求的余量。若 \(\mathcal V\) 为空，这些单位方向断言为空，SU41、45 仍成立。它们与 SU33 合用能区分纯慢标量支和必须付出四维颜色转动的一形式支。

## 12　边界、分工与复算

* 紧 \(U(1)\) 的伴随作用为恒等，三份独立 Maxwell 也没有动力学伴随色转动。SU9–24 的局部化策略可在相应模型另查，BA20 中的李括号乘子却全部消失，SU46、47 不能以形式上的三色代入。自由纵波 \(E=2\pi/x\) 在 \(x=Y\) 有 \(YE=2\pi\)，固定 \(Y\) 后令 \(x\to\infty\) 才有 \(YE\to0\)。这里不把两个极限混用。
* 四维共形窗口可有非平凡色转动。单面 Hessian、点规约束、原热迹条件和无界平台支都单独列出。BA6 的局部费用不排除非阿贝尔共形动力学；本文没有从局部曲率推出刚度下降。固定某个短热周长在三维 Ising 临界点也不提供所有四条轴共同增长的 S1。没有把一个临界点上的色转动当作共同质量下端。
* [BA1–58](math_tools/handoffs/2026-12-15/physical-balance165/README.md) 计算局部常数与小球。[FL](math_tools/handoffs/2026-12-15/physical-flight165/README.md) 和 [ZM](math_tools/handoffs/2026-12-15/physical-zoom165/README.md) 各自从真实普通热圆给出另一路条件检验，不需要先得到 SU3 的大维向量。三项成本同时小于 SU45、仍有固定失配，或 SU33 两支之和缺维，均与本页条件矛盾。反过来，仅有三项局部成本足够大不能排除堆积。原 S1、共同物理后尾费用与指定相严格正隙仍未闭合。

在本目录执行 `OPENBLAS_NUM_THREADS=1 python3 -I -B check.py`。脚本在四维单位格上核查非交换搬运的 Bianchi、原边力、Weitzenböck 恒等式、截断权及幂次、非对易表的删根与首末计数、含负谱的重复步、整表负部和局部单位矩阵归一化。整数幂次逐项比较，其余含浮点代数对照。没有新生产链，没有以有限格测试代替渐近估计或 Lean 核证。
