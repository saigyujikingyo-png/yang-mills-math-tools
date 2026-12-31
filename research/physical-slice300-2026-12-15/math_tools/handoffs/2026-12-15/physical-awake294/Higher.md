# 第 294 轮独核　真余弧、高表示与无记录统计

普通四维各向同性纯 \(SU(2)\) 周期 Wilson 场。正键独立概率 Haar 作底测度，每张原面只计一次，权 \(\exp(\beta(\Re U_p-1))\)，\(\Re=\operatorname{Tr}/2\)。\(g=G_3(0)\) 对应 \(6I-\operatorname{Adj}\)。这是原场推导和有限代数复核，未作整篇形式化。没有连续极限、质量隙或解禁闭临界的结论。

核查对象为 [ThickArc294](Thick.md)、[AnchorCheck294](AnchorRead.md)、[AuditWindow288](AuditWindow.md) 和 [#288 原稿](../physical-tube288/README.md)。在各自写明的几何和限序内，未找到推翻 ThickArc294 的 T1、T2 或 S2 的反例。以下给出可简化的环节、容易误用的量词、加强和反向检验。独立稿采用原稿已经证明的有限圆输入，未从路径积分公理重建全部上游。

## 结论

记 \(h=\lfloor\beta\rfloor\)，\(n\) 为不超过 \(\sqrt\beta\) 的最大奇数，\(R=\lfloor n/32\rfloor\)。设 \(x,y\) 为整数，\(X=x/\beta,Y=y/\beta,\ \min(X,Y)\to\infty\)。对每向周期 \(N_\alpha\) 满足原假设 \(N_{\min}\ge4\max(x,y)\) 时，
\[
 -C\left(\frac{X+Y}n+\frac{XY}{n^2}\right)
 \le\log E\Re H(x,y)+3g(X+Y)\le C\frac{X+Y}n.                    \tag{A1}
\]
下文 §2 给更弱的充分厚度，并说明近绕圈时如何修正上端。正方形 \(\tau=b/\beta\to\infty\) 时，\(\tau=o(n)\) 得相对误差 \(O(\tau/n)\)。\(\tau=o(n^2)\) 得对数首项。后一条件单独不足以推出无记录的临界比较。例如逐轴凸的修正 \(-cXY/n^2\) 在 \(\tau=n\) 时已经是常数，仍满足 A1。

取 \(2\le d\le4\) 维坐标粗网格，每向粗点数 \(m_\alpha\asymp M\to\infty\)，网格轴距 \(\ell_e=b+o(b)\) 对全表一致。\(N\) 是粗边总数。其余周期沿原假设，或用 §2 的弱化。中间各步放开三维半宽 \(R\) 的同向原键，首尾各留 \(3n\) 步。设
\[
 \tau=b/\beta\to\infty,\quad\delta=\tau/n\to0,\quad
 w_e=e^{-3g\ell_e/(2\beta)},\quad
 \rho_c=\prod_{e\in c}w_e,\quad
 I=4\sum_{f\in\mathcal C_4}\rho_f^2,\quad J=4\sum_{c\in\mathcal C_6}\rho_c^2 .
\]
\(\mathcal C_q\) 只计忘掉起点和方向的简单环。横截面始终三维。\(Y_e\) 为真粗边积，\(B_c=\Re Y_c\)，\(P\) 为无记录真粗边律，\(Q\) 为独立 Haar，\(W_4\propto\exp(4\sum_f\rho_f B_f)Q\)。

| 推出量 | 条件与依据 |
|---|---|
| 坏边概率 \(\le Ce^{-c\ell_e}\)，保留所有表示及删去任一步的乘积上端 | [Spectrum H1–3](Spectrum.md) 只需 \(\ell_e\ge h\)，无上限，纵步不能重复 |
| \(\displaystyle E[\chi_j(Y_c)/(j+1)]=\rho_c^{j(j+2)/3}(1+O_c(j^2\delta))\) | [Spectrum H4–10](Spectrum.md) 允许 \(j^2\tau=o(n)\)，\(c\) 固定长度、无重边、可提升 |
| 顶点旋转热核比较的双向条件 KL 总和 \(\le C I\delta+C N(C_1\max w_e)^{2\min m_\alpha}\) | [Spectrum H11](Spectrum.md)，未忽略绕周期项 |
| \(I\to v<\infty\) 时 \(\lVert P-Q\rVert_{\rm TV}\to2\Phi(\sqrt v/2)-1\)，双向熵各趋 \(v/2\)，\(\lVert P-W_4\rVert_{\rm TV}\to0\) | [Information D1–7](Information.md)。\(I\to\infty\) 时单读 \(4\sum_f\rho_f B_f\) 的 TV 趋一 |
| 任意体积 \(D(P\Vert Q)\sim I/2\)，在 \(I\le(2+o(1))\log(1/\delta)\) 时亦有 \(D(Q\Vert P)\sim I/2\) | [Information D5、D7–9](Information.md)，包括 \(I\to0\) 的相对阶 |
| \(I\to\infty,\ I\le(8+o(1))\log(1/\delta)\) 时 \(-\log(1-\lVert P-Q\rVert_{\rm TV})\sim I/8\) | [Information D8](Information.md) 另给更大 \(I\) 的双边界和条件边反例 |
| 上述熵、错误指数和小量结论可改为比较 \(P,W_4\)，尺度换成 \(J\) | 要求 \(I\delta=o(J)\)。若仅 \(J\to\infty\) 则 TV 趋一无需附加条件 |

在 \(I\to0\) 时，一般式为 \(\lVert P-Q\rVert_{\rm TV}=\tfrac12 E_Q|4\sum_f\rho_f B_f|+o(\sqrt I)\)。[Information §4](Information.md) 给二维非等距例子，首系数变为 \(4/(3\pi)\)，所以不能由相对长度统一就直接套用等距的 \(\sqrt{I/(2\pi)}\)。所有面权均使用实际周长。

## 1　小锚、模长和端部计费

1. [#288 T2–3](../physical-tube288/Transport.md) 只在试函数确为片内函数时使用。开弧中间不插点规投影，真余弧必须有投影。一步 Gaussian Gram 用同一份噪声，展开确定项为 \(-2V\)，再以两侧同边际的 Cauchy 保留系数一。有限长度的线性和可有非概率系数，前提是无偏延拓仍存在且可积。不能用统一的 \(c_\beta^{-O(K\beta)}=O(1)\)。
2. [Frame F1–3](Frame.md) 的框架不归一，角权差必须成对，方程中的中心能量由 \(\Theta_0=1\) 给出。留在下片的旋转方向对给外后的积分变量是常量，三方向线性组合仍为共同变分。单管上界辅助变量可读到其它管，所需条件矩阵核只读本管作用面。支撑核而非辅助上界保证移至共同外部时的等式。F4 的外部估计还给 [H4](Spectrum.md) 的四矩。F5 的前缀上确界在场范之外，换成四范时逐壳仍只使用直段数的一阶矩。二分合并单层费用 \(C\sqrt{2^j L/\beta}\)，合计 \(C\sqrt{K L/\beta}\)，无需对所有前缀取场内最大。
3. [Spread P4–9](Spread.md) 的较小半宽在 \(t\le\beta^{3/4}\) 有 \(R_t^4\le C\beta\)，正好可吸收 P4 的二次项。P8 的中段残差须先保留原键端头再投影，另一份路径的全部读取都算入支撑。例外率 \(O(R_t/u)\) 乘的是两残差二范的积 \(O(u/\beta)\)。只要两份抽路独立，档内旧新坐标可相关。P9 先对真片内函数传递，最后才换回 \({\cal B}_t\)。正谱 Bernoulli 的二次余项仅在 \(t\le\beta^{3/4}\) 吸收。B1 的应用实际只需 \(2h,2h\) 一只下锚。
4. [Scales M1–3](Scales.md) 不能把 P4 的二次余项直接带到 \(R\asymp n\)。M2 用同一连接路的跨步平移，归一占用列在行 \((j,e)\) 上正交，即使相邻两步共用一张原片。给整管外 \(P_j,P_{j+1},v_j\) 可读，故条件 Jensen 合法。分母失败用固定高阶控制。亏损 \(a_i=(1-Z_i/z)_+\le1-Z_i\)，好集总和有界，截断后 \(1-\prod(1-a_i)\ge\sum a_i/(1+\sum a_i)\) 可还原一阶总亏损。每步单管核同分布才可除以长 \(L\)。
5. M4 的 \(s\ge\beta^{3/4}\) 重计中，\(m\asymp\sqrt s,\ T\asymp s^{3/4}\) 使 \(d/T^2\asymp 1/\sqrt s\)，此前每档 \(t\le T\le\beta^{3/4}\) 且 \(m\gtrsim\beta^{3/8}\)。小档尾 \(\beta^{1/6}\log\beta\) 由 \(s^{1/4}\ge\beta^{3/16}\) 吸收。最后盒路费用 \(\sqrt{m/\beta}\) 只在最后一次替换使用。P3、M4 给 M5 两档矩形界，再由 M3 换至同一 \(R\) 表。端部每次只合并当前直段与此前轴序段，长度均 \(O(s)\)。两档的二范预算分别以 \(s^{1/3}/\sqrt\beta,s^{1/4}/\sqrt\beta\) 作几何和，至多 \(C/\sqrt n\)。故短锚实部费用 \(O(1/n)\)，不需要把 \(O((\log\beta)^2/n)\) 的粗界当作 \(O(1/n)\)。

## 2　真桥和周期厚度

**可省去第二类端部。** [Bridge J2](Bridge.md) 在同一 \(x\) 圆上，保留两端厚度 \(B+c\)，右半段按左半段生成后镜像反读。左乘矩阵转置即共轭，全段为 \(SS^*\)，接点各只付一次 \(\mu_r\)。未投影的 \(T\) 与点规投影对易，真实余弧给
\[
 q_{DD}(k)=\int\lambda^k b_D^2\,d\nu,\quad
 \lambda=s_j/t_i^{2h},\quad
 d\nu(i,j)=t_i^{N_x-2(B+c)}/\operatorname{Tr}(P T^{N_x}).
\]
\(t_i>0\) 取投影为一的谱，余弧严格正长使 \(t_i=0\) 项不出现。分母和 \(d\nu\) 均在同一个原圆，\(\lambda\) 不必小于一。旧固定半宽版 J4–5 中 \(2K-1\) 对应真正的二次矩，混合项 \(O(\sqrt K(1+\log\beta)/n)\) 可吸收。**采用 M5 后**，对 \(k=1,2\) 的 \(D,D\) 两个短锚分别用 §1 末段。二者中间段均只有有界只数，故
\[
 q_{DD}(1)=1+O(1/n),\qquad q_{DD}(2)=1+O(1/n).
\]
以 \(\lambda b_D^2d\nu/q_{DD}(1)\) 归一，直接 Jensen 给
\[
 q_{DD}(K)\ge q_{DD}(1)
           [q_{DD}(2)/q_{DD}(1)]^{K-1}\ge1-C K/n.
 \tag{A2}
\]
\(K=1\) 直接用锚。这里不再需要 \(2K-1\) 的真余弧，也不需要 \(I\) 型端路。没有 M5 时直接这样做会多付 \(K(1+\log\beta)^2/n\)。

**四矩和导数。** [Pairs K1–6](Pairs.md) 中横移切点要对每份样本同时删去纵步。未碰档不同样本纵管靠接点分离，横管靠切点分离，同样本异轴靠转弯留白分离。跨档横管不越档界，纵管不沿自身方向增厚。端档相碰总费用有界而均值 \(O(1/n)\)，中档按奇偶分组独立，指数矩至多 \(e^{C K/n}\)。固定盒外边的命中只依赖一档的接点和切点，删相邻三项后其余中档指标整体独立。导数平方的两份样本先积分总共只出现一次的噪声键，恢复真积。共同边和求导边均未选，噪声权的上端按删掉的总长 \(D\) 付 \(e^{CD/\beta}\)。这保留了 K6 的 \(p_e^2\)。

[Energy L1–6](Energy.md) 中 \(G_\eta\) 只需固定 \(\eta\) 的四范。盒内二阶导数的平方求和用 \(\sum_f p_{ef}^2\le C n p_e^2\)，一阶噪声方差由此为 \(O(n p_e^2/\beta)\)。树规随原场选择，在噪声微分中固定。\(T'_\gamma\) 给原场后只依赖独立的新接点，与盒内命中和前缀无关。对每路 \(\sum_{D_*}p_e I_e=2g+O(1/n)\) 先求和再控制交叉项，这给 \(2gU\)。三方向各保留 \((|p_e e_i+K_i|^2-p_e^2)|F'|^2\le0\)。含 \(R_i\) 的平方项用二范，交叉项用 \(4/3,4\) 范。于是
\[
 2\beta V\le6g U+C(1/n+K/\beta).
\]
A2、K1 和 I5 以 Cauchy 给 \(U\ge1-CK/n\)，故 \(K\le c_* n\) 时有固定正下端。

**还原和外推。** 只有 \(F\) 沿 \(y\) 传递。正谱 Jensen 取对数的二次余项为 \(O((a/\beta)/\beta)\)。给两根 \(y\) 管外，两份 \(C\) 的相邻面核可读，\(F\) 仅在两片上。\(L=\max(1,|u||v|)\) 随记录变，\(\|L-1\|_2\le C(a/\beta)/n\)。[T4–5](Thick.md) 的非负二次型对 \(C-F\) 需要的是已证的平方差，带 \(L-1\) 的余项付四矩。给四管外才能将四根真边同时换成各自条件均值。于是先在 \(x=d_K\)、再用同圆割线在一般整数 \(x,y\) 上有 T6。取 \(p=\lfloor c_0 n\beta/2\rfloor,\ p'=\lfloor p/2\rfloor\)。一长轴时以 \(p',p\) 外推付 \(CX/n\)，两长轴再外推付 \(CXY/n^2\)。带负号的左锚都用上端。对数中间点的正性来自严格正余弧，而非投影后的新传递。

**厚度的充分条件。** 实际可取充分大的固定 \(C_*\) 使 \(N_{\min}\ge C_*\beta\)，或较简单地取 \(N_{\min}/\beta\to\infty\)。读矩形时设 \(0<x<N_x,\ 0<y<N_y\)，令 \(d_x=N_x-x,\ d_y=N_y-y\)。在
\[
                         d_x,d_y\ge100n                              \tag{A3}
\]
时 A1 不变。理由如下。

* 所有 M1–5、小锚和 \(k=1,2\) 的证明只用有限个固定常数倍的 \(\beta\) 局部提升。长桥内部仅在 \(x\) 轴延长。D 两端最多向外延伸 \(B=(n-1)/2\)，各端相应的活动管另延伸至多 \(R+2\)。\(d_K\le x\)，因而 A3 保证两端不隔缝接触，且 \(N_x-2(B+c)-2Kh>0\)。其它横坐标的最大范围为 \(O(\beta)\)。A2 不使用更长的桥。两张 \(y\) 片和对边的间隙同理由 A3 保证。沿各长边插值时，H1 的跨周期分组仍适用。
* 轴向外推只使用比当前目标短的锚，余弧只增不减。其余周期只需容纳 \(O(\beta)\) 的局部提升和三维横截面。粗网格 \(m_\alpha\to\infty\) 时沿观测轴自动满足 A3。故即使没有观测的周期只满足 \(N_j\ge C_*\beta\)，上面的统计结论仍适用。这里没有给出小常数 \(C_*\) 的数值保证。
* 若矩形距离绕满只差 \(1\le d_i<100n\)，A1 的下端仍成立。先将有问题的轴各缩短 \(100n\)，在满足 A3 的矩形用 A1。再逐轴由缩短点和左锚 \(h\) 外推，附加倍率 \(O(1/(nX))\) 或 \(O(1/(nY))\)，左锚上端仅用 \(\log E\Re H\le0\)，即至多 \(C(1+Y)\) 或 \(C(1+X)\)。额外损失被 \(C(X+Y)/n\) 吸收。正性由缩短点沿各轴传播。
* 短余弧时上端改为
\[
 f(x,y)\le C[(X+Y)/n+X/d_y+Y/d_x].
 \tag{A4}
\]
对 \(x\) 边用半宽 \(r=\min(R,\lfloor d_y/4\rfloor)\)，对 \(y\) 边交换坐标。若 \(r<1\) 或对边分离不足，直接不动该方向的两条边，代价为 \(3gX\) 或 \(3gY\)，仅在相应间隙有界时这样做。其余沿 H1–3 将 \(1/n\) 改成 \(1/r\)，因为 \(r/\beta\le C/r\)，端头仍留 \(3n\)。对足够小的固定 \(r\) 也可直接付确定界。四边分别取四阶 Hölder，坏集的 \(e^{-c\ell}\) 可吸收 \(e^{C\ell/\beta}\)，得 A4。未将近绕圈的同向对边当作远隔独立管。

## 3　条件记录和复算

给全部管外后由 Wilson 作用面分解，活动步之间及粗边之间独立。没有给其它粗环的实际值作条件。顶点 Haar 混合以后，一般对开边不能再用该条件独立性，但环迹逐场不变。全部粗顶点独立旋转后再混合真实记录，边际仍为 \(P\)。若保留对这些粗点原规变不变的短端管外子记录，例如距网格超过 \(10n\) 的原边，联合律也可用未旋转开边。由 D3 及数据处理，在 \(I=O(1)\) 下该联合律对真实子记录与 \(W_4\) 的积律双向熵趋零。全记录配未旋转开边不在本结论内。未沿用长端符号检验。

在本目录运行纯标准库脚本，无需下载或写数据文件。

~~~sh
python3 -IB higher.py
~~~

本次读数如下。

~~~text
Haar degree <= 5: 126 score tests: 36 nonzero skew moment: 1/768
Symmetric-power Casimirs: j=1..24
Two-face frame sum: 191102976 per final edge, old density: 262143/262144 history cross: -1/8 KL/quadratic: 1.0000001 1.0000002
5^4 mixed action differences, two separated then two shared: [0, 0, 408, 374]
mesh dimension 2 active edges 5400 conflicts 0
mesh dimension 3 active edges 40500 conflicts 0
mesh dimension 4 active edges 270000 conflicts 0
too little margin: 1800 conflicts for 9450 active edges
~~~

* 24 个有理单位四元数的平均对次数至多五的单项式逐一与三球 Haar 矩比较。以有三次偏斜的正密度测试得分分部和三次余项恒等式。再在对称幂单项式基上精确核 \(j=1,\ldots,24\) 的 Casimir。
* 两方环共用最后一边，六顶点各自积分，先消去四个二度点。每个顶点次数至多三，故 24 点积分精确。每个新边值等价于求和 \(24^6\) 项。非交换边表上旧配分比不为一，直接验两个基本表示校正及负交叉项。两个条件 KL 比值仅为 24 点离散律的浮点二次近似检查。
* 真实 \(5^4\) 周期图上，固定其余键，枚举两键的 \(24^2\) 组值，直接计算六张相邻 Wilson 面之和的混合差。其后在每向五粗点、轴距 \(200,\ldots,204\)、半宽一、各端留 99 步的周期网格上，逐条访问活动键和关联作用面，查有无不同活动步共面。反向对照用短轴距且仅留一步。脚本检验代数和几何，未用离散场代替 Wilson 原律的概率证明。
