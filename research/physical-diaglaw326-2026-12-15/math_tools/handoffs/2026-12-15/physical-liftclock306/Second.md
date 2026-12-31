# 三条短横周期上的原路时钟

2026-12-30。沿 [Sequence305](../physical-sequence305/Sequence.md) 的几何、原 Wilson 律、固定横距和记号。用 [其分部稿](../physical-sequence305/Projection.md) 的式号 P1–P14。这里的新增输入为 [HolThin349](Torus.md) 的伴随集中 HT1。结论依赖这份解析输入，未在此独立复证 HT1 的高频积分。

**结论。** 四维纯基本表示 \(SU(2)\) Wilson 周期场，作用 \(S=\sum_p(1-\Re U_p)\)，正面计一次，四元数实部为半迹。纵长 \(N\) 偶，最短周期 \(N_*\ge16(\lfloor\beta^{1/12}\rfloor+2)\)。在下文 E2 的伴随集中下，对所有预定两表、\(k\le N,\ k/\beta^2\le C_0\) 及固定 \(i\ge1\) 一致有
\[
 q_i=\frac{E\chi_i(G_\sigma G_\tau^{-1})}{i+1}
   =\exp[-4i(i+2)\mathcal D_k((\sigma-\tau)/2)/\beta^2]+o(1).
 \tag{E1}
\]
特别包括全正对全负。只要 \(\liminf d/\beta^2>0\)，#305 的相对与联合密度结论也成立。其第 6 节的全部预定码本下端、充要条件和固定热时最小值同样去掉加宽横周期的条件。

关键是在通用覆盖上取稍长于 \(\beta^{1/8}\) 的半径。三个横向都绕行时，平滑场单项损失至多为原边最大重数的平方根。两个平滑场相乘后仍是 \(o(\beta^{-1/2})\)。重复的原边只分部一次，插色系数为所有提升贡献的和。最敏感的一次收缩须先对闭路求和，才得到 HT2 所需的五阶空间衰减。

## 1　所需投影与尺度

只处理 \(N/\beta\to\infty\)。本稿实际用到的 HT1 为每个固定 \(p<\infty\)、每条横轴周期 \(M\le 10R\)、任意预定基点，
\[
 \|\operatorname{Ad}H_M-I\|_p\le C_p M/s,\qquad
 n=\lfloor\beta^{1/12}\rfloor,\quad s=\lceil\beta^{17/100}\rceil,\quad
 R=\lfloor\beta^{63/500}\rfloor .
 \tag{E2}
\]
HT1 的陈述写 \(N\ge c_0\beta^2\)。若沿用其证明，只需 \(N\ge\beta\) 即够。具体地，切盒长 \(L=\lceil\beta^2\rceil\) 保持不动，\(N<2L\) 时纵轴作完整周期。每盒体积的多项式上界、跨盒费用和网点数不变。HT3、HT8 用 \(N\ge r\) 及 \(v(u)\ge c u\beta^{1/4}\)（在 \(u\ge c\beta^{1/12}\) 至 \(r\)），纵向零绕的指定终点在 \(N\ge\beta\) 时照取。HT10 用 \(v(r)/v(s)\ge r/s\)，HT11 后用 \(v(D)/v(s)\ge D/s\)，两者由 \(N\ge 4D\) 足够。这里 \(r=\lceil\beta^{7/40}\rceil,D=\lceil\beta^{19/100}\rceil\) 仅指 HT1 的参数。若只取 HT1 原陈述作黑箱，下文直接证明 \(N\ge c_0\beta^2\) 情形，其余 \(N/\beta\to\infty\) 情形使用上述延伸。

设
\[
 \varepsilon=\beta^{-1/2},\quad Q=1+R/n,\quad
 T=R^{-2}Q^{3/2},\quad \mu=n^{-2}+\varepsilon(R^2+n^{3/2}+Qn).
\]
\(Q\) 以固定的 \(n\) 定义，允许真实横周远长于 \(n\)。第 1–4 节的 \(s\) 是 E2 中的尺度，第 5 节恢复 #305 的号序记号。位移取最大坐标范数。记 \(O_p\) 为原 Wilson 概率下的 \(L^p\) 范数上端，省略的常数可依赖矩阶。对任意固定有限阶成立，所以有限个因子的乘积可用 Hölder。将目标步置于原点，保留
\[
 H=\operatorname{Ad}W_{[-4R,0)},\qquad
 \mathcal E=\sigma(\text{时间距原点超过 }3R\text{ 的原边}).
\]
时间距离按 #305 的约定，边界多取一片也不影响支撑。核心为
\[
 \|E[H\,\beta v_0\mid\mathcal E]\|_p
         \le C_p\varepsilon\beta^{-1/750}\log(2\beta)=o(\varepsilon).
 \tag{E3}
\]
不用对各份固定外部记录作小角假设。后文最紧的三个幂次为
\[
 \frac{T^2}{R}=O(\beta^{-1/2-1/500}),\qquad
 \frac1{s n^4}=O(\beta^{-1/2-1/300}),\qquad
 \frac{Q R}{s}=O(\beta^{-1/750}).
 \tag{E4}
\]
最后一项只需乘对数后趋零。半径指数可取 \(1/8<a<(17/100+1/12)/2\)，本稿固定 \(a=63/500\)。

## 2　覆盖上的原场与平滑读数

在 \(\mathbb Z^4\) 读原场的周期提升，坐标路 \(T_z\) 先走时间 \(x\)，再走借道方向 \(y\)，最后走其余两轴。每个标签均保留具体提升。对 \(g=(z,z')\) 置
\[
 V_g=T_zU_{[g]}T_{z'}^{-1},\quad \xi_g=\varepsilon^{-1}\Im V_g,\qquad
 F_p=\varepsilon^{-1}\Im V_{\partial p},
\]
方括号为投回原格。\(T_z\) 的每一段在自身提升中均为树边。在半径 \(r=1+|z|_\infty\le 3R+10\) 内，逐步扫过最多 \(Cr\) 张小面，用 [Joint A4](../physical-tube288/Joint.md) 的**单面**界及三角不等式即有
\[
 \|V_g-1\|_p\le C_p\varepsilon r,\quad
 \|\xi_g\|_p\le C_p r,\quad \|F_p\|_{L^p}\le C_p,\quad
 \|(d\xi)_p-F_p\|_{L^p}\le C_p\varepsilon r^2 .
 \tag{E5}
\]
这里面下标与矩阶由上下文区分。允许重复扫过同一原面。没有对绕路直接使用无重边的 \(\sqrt r\) 界。

按 #305 (4) 在覆盖上取 \(xy\) 面带 \(\rho_0,\rho_B,\rho_1=\rho_B+(h'/h)\rho_0\)，其中 \(\rho_1\) 零和。取
\[
 v^{(j)}=\chi(\cdot/R)(G_4*\rho_j),\quad
 u_j=d^*v^{(j)},\quad \psi_j=\rho_j-\Delta_4 v^{(j)},\quad
 X_j=\xi(d^*\rho_j),\qquad b_j=\xi(d^*\psi_j).
\]
\(X_0=\varepsilon^{-1}\Im A,\ X_1=\varepsilon^{-1}(\Im B+(h'/h)\Im A)\) 均为固定圈。P5 的纯格林核估计逐字成立，
\[
 |u_j(g)|\le C r^{-3-j},\quad |du_j(p)|\le Cr^{-4-j},\quad
 |\nabla^l\psi_j|\le C_l R^{-4-j-l}
 \tag{E6}
\]
且 \(\psi_j\) 仅在 \(R-O(1)\) 至 \(2R+O(1)\) 壳上。所有和按提升标签计。

### 2.1　多份提升的电面均值

若 \(a\) 支撑在 \([-3R,3R]^4\) 中的 \(xy\) 面，\(|a|\le C R^{-4}\)，则
\[
 \left\|\sum_{\pi} a_{\pi} F_{\pi}\right\|_{L^p}\le C_p T,\qquad
                 \|b_j\|_p\le C_p R^{-j} T .
 \tag{E7}
\]
写出 P1–P4 在有重复时的改动。沿 \(x\) 开时间规，固定某个相邻片对 \(X,Y\)。本片各提升标签 \(g\) 的系数为 \(c_g\)，空间路 \(S_g(X)\) 从该片轴点沿指定提升到边首，\(O_g(X)=\operatorname{Ad} S_g(X)\)，\(D_e=\sqrt\beta\Im(Y_eX_e^{-1})\) 按原横边 \(e\) 读。定义
\[
 \bar c_e=\sum_{[g]=e}|c_g|,\qquad
 h_c=\tfrac12\sum_g c_g\,u\cdot(O_g(X)+O_g(Y))D_{[g]}
\]
其中 \(u\) 为单位色。每片 \(\|\bar c\|_1\le C/R\)，每根原边在该片的重数至多 \(C Q^3\)，故
\(\|\bar c\|_2^2\le C Q^3 R^{-5}\)。读数换成各片 \(h_c\) 的和仅付 \(O_p(\varepsilon R)\)，由沿 \(S_g\) 的单面望远镜和 Hölder。

在 P2 的高斯特征中令
\[
 l(X,z)=\sqrt\beta\sum_g c_g\,u\cdot O_g(X)
                     \Im((z_{[g]}-X_{[g]})X_{[g]}^{-1}).
\]
给 \(X,Y\) 后 \(z=X+Y+\xi^{\rm G}/\sqrt\beta\)，每一**原边**只有一份标准高斯。\(l(X,z)-l(Y,z)\) 的均值是 \(2h_c\)，同侧和的噪声方差至多 \(C\|\bar c\|_2^2\)。由 P2 的同一 Jensen 和两平方界，交叉核支配原一步核乘 \(e^{t h_c}\)，同侧核逐点至多原一步核乘
\[
 \exp(Ct^2\|\bar c\|_2^2+g_c),\quad
 g_c=C|t|\varepsilon R\sum_g |c_g|
   \left(\frac{\beta}{R^2}|S_g(X)-S_g(Y)|^2+\beta|X_{[g]}-Y_{[g]}|^2\right).
\]
沿一路长度 \(\le CR\)，括号的首项逐点由
\(C R^{-1}\sum_{f\in S_g}\beta|X_{[f]}-Y_{[f]}|^2\)
控制。对每根单边在整个纵圆用 [Twist S5](../physical-tube288/Twist.md)，各步的测试列正交，再按绝对权 Jensen 即有
\[
 \log E e^{\sum_{j=0}^{N-1}g_c(X_j,Y_j)}
            \le C N |t|\varepsilon R\|\bar c\|_1,\qquad |t|\le e^4/T.
\]
确实 \(|t|\varepsilon R\|\bar c\|_1=o(1)\)。该式对每个固定 \(c\) 在整圆复制使用，括号在同时的空间点规下不变。这里甚至不需要重边路径的无偏延拓。

沿 P4 将内部缝的轴点取 Poisson 参数 1，其余点取 Haar，端部取完整投影。两种同侧核按上式作 \(N\) 次扭转迹比较，代入 \(2N\) 个因子的 Schatten Hölder。全部提升空间路仍从同一轴点出发，故 \(h_c\) 只随该点按伴随表示变换，P4 后的逆乘子仍为 \(e^{4j/N}\)。由 Twist S1–2 的 Jensen 得
\[
   \log E e^{t\sum_j h_{c_j}}\le C+C(t^2 Q^3 R^{-4}+|t|\varepsilon R),
               \qquad |t|\le T^{-1}.
\]
这里只有 \(O(R)\) 个非零片。取 \(t=\pm T^{-1}\) 给第一式。第二式用 \(R^j\psi_j\) 代 \(a\)，再用 E5。两次误差均可吸收，因为 \(\varepsilon R^2/T=O(\beta^{-3/50})\)。

## 3　在原边上分部

对颜色 \(e_\alpha\)，令 \(Z_j^\alpha\) 在原正边 \(e\) 以
\[
          \sum_{[g]=e} u_j(g)\operatorname{Ad}_{T_{z(g)}^{-1}}e_\alpha
 \tag{E8}
\]
左乘微分。只读内部的时间片。相对原积 Haar 的散度为 \(D_j^\alpha\)。有
\[
 |D_j^\alpha|\le C R^{2-j}/n^3,\qquad
 E[(\varepsilon^{-1}Z_j^\alpha S)U\mid\mathcal E]
   =E[\varepsilon(Z_j^\alpha U+D_j^\alpha U)\mid\mathcal E].
 \tag{E9}
\]
确实，散度逐项只在 \(T_z\) 读过 \([g]\) 时可能非零。若 \(r<n\)，一次末步逆读变成右乘，散度为零。在 \(r\asymp t\ge n/2\) 的二幂壳，\(u_j\) 只有 \(x,y\) 两向。两种情形都要求最后两个旁观坐标为相应周期的倍数，所以至多 \(Ct^2(1+t/n)^2\) 个提升标签。每条树路读该原边至多 \(C(1+t/n)\) 次，单次导数有界。乘 \(Ct^{-3-j}\) 并按壳相加即得 E9。此处计入了逆读后还有非空旁观绕路的情形。积分恒等式由乘任意有界外部测试后分部而来。

作用微分的展开按提升标签逐项完成。每个 \(u_j(g)\) 对应相邻的原面各一张，以与 \(g\) 相接的唯一提升读该面。这恰好是覆盖上的面边关联和，故 P8–P9 变为
\[
 \varepsilon^{-1}Z_j^\alpha S
      =X_j^\alpha-b_j^\alpha+\varepsilon Q_j^\alpha
              +O_p(\varepsilon^2 R^{4-j}),\qquad
         \|Q_j^\alpha\|_p\le C_p R^{2-j},
 \tag{E10}
\]
\[
 Q_j^\alpha=\sum_p du_j(p)(q_p)^\alpha
     +2\sum_{p,g\subset\partial p}\eta_{p,g}u_j(g)
                 (d\xi)_p\cdot (L_{p,g}\times e_\alpha).
 \tag{E11}
\]
\(q_p=\sum_{a<b} t_a\times t_b\) 用该提升面沿边读到的四个带符号 \(\xi\)。\(L_{p,g}\) 为正读前或逆读后的带符号前缀和，\(\eta_{p,g}\) 为有向符号。面作用求导时固定当前框架。按 E5，
\(F_p=(d\xi)_p+\varepsilon q_p+O_p(\varepsilon^2 r^3)\)，
插色经前缀共轭后为
\(e_\alpha+2\varepsilon L_{p,g}\times e_\alpha+O_p(\varepsilon^2 r^2)\)。
常数色项按 \(du_j\) 收集。前缀的一次项用 \(d\xi\) 换下 \(F\) 的费用至多 \(C_p\varepsilon^2r^3|u_j|\)。E6 的四维壳和即为 E10。线性恒等式 \(d^*du_j=d^*(\rho_j-\psi_j)\) 在覆盖上成立，未对重边微分作独立性假设。

### 3.1　同一原边的全部插色

令 \(\mathcal L=\{(0,m_1M_1,m_2M_2,m_3M_3):m\in\mathbb Z^3\}\)，\(M_i\) 为横周期。以下各式的标签在所用支撑内，没有纵向重复。定义三阶矩阵
\[
 P_{z,w}=\operatorname{Ad}(T_zT_{z+w}^{-1}),\qquad
 A_{j,g}=\sum_{w\in\mathcal L}u_j(g+w)P_{z(g),w},\qquad
 a_{j,g}=\sum_w u_j(g+w).
\]
把 \(T_z\) 的各个横坐标段逐段增减整周，后续段的原起点保持不变。E2 与正交矩阵的乘积望远镜给
\[
 \|P_{z,w}-I\|_p\le C_p |w|/s .
 \tag{E12}
\]
没有用各方向绕圈可交换或接近正单位元。另有精确式
\[
   T_{z'}T_{z'+w}^{-1}=V_g^{-1}(T_zT_{z+w}^{-1})V_{g+w}
                 \quad (g=(z,z')),
 \tag{E13}
\]
故改变起点一格时 \(P\) 的变化为 \(O_p(\varepsilon(r+|w|))\)。只需 \(|w|\le 5R+O(1)\) 的标签。

记 \(A^\#_{j,g}=\sum_w |u_j(g+w)|\)。有如下三条几何界，
\[
 \sup_g A^\#_{j,g}\le C,\qquad
 \sum_{g\in I} A^\#_{j,g}\le C
   \begin{cases}
    1 & I\text{ 为时间直段},\\
    Q & I\text{ 为横向直段},
   \end{cases}
 \quad
 \sum_{|z(g)|\le 3R} A^\#_{j,g}\le C Q^3\|u_j\|_1 .
 \tag{E14}
\]
直段长至多 \(CR\)，亦允许标签在直线上作固定横向偏移，边方向不必等于直线方向。第一式因分离至少 \(n\) 的三维移格上，最近项外的 \(r^{-3}\) 和至多 \(C n^{-3}\log(2R)\)。沿一条直线求和将 \(r^{-3}\) 换成到原点横距的 \((1+d)^{-2}\)。时间直线还须在三维移格上相加，额外至多 \(C n^{-2}(1+R/n)\)。横向直线沿本轴重复至多 \(CQ\) 次，其余两维给 \(1+C n^{-2}\log(2R)\)。末式只按原格标签重数计。

沿具体提升的树路置
\[
 \Gamma_{j,z}=\sum_{g\in T_z}^{\rm signed} A_{j,g},\quad
 \Lambda_{j,g}=A_{j,g}+\Gamma_{j,z}-\Gamma_{j,z'},\quad
 \lambda_{j,g}=a_{j,g}+\sum_{f\in T_z}^{\rm signed}a_{j,f}
                              -\sum_{f\in T_{z'}}^{\rm signed}a_{j,f}.
\]
树路中的正逆插色因该提升的树边 \(V_f=1\) 均精确回到根框架。于是
\[
 Z_j^\alpha V_g=
   ((A_{j,g}+\Gamma_{j,z})e_\alpha) V_g
               - V_g(\Gamma_{j,z'}e_\alpha)
\]
是四元数等式。用 E5、E12、E14 即得
\[
 \begin{split}
 \varepsilon Z_j^\alpha\xi_g&=\Lambda_{j,g}e_\alpha+O_p(\varepsilon Qr),\\
 |\lambda_{j,g}|+\|\Lambda_{j,g}\|&\le C Q,\quad
 \|\Lambda_{j,g}-\lambda_{j,g}I\|_p\le C_p Q R/s,\qquad
 d\Lambda_j=d A_j.
 \end{split}
 \tag{E15}
\]
固定邻域内还可把首行的余项写成 \(\varepsilon\) 乘 \(\xi_g\) 的确定有界线性式加 \(o_{L^p}(\varepsilon)\)。确实此时每段树路长度有界，E14 给矩阵一致有界，线性项用 \(A_{j,g}+\Gamma_{j,z}+\Gamma_{j,z'}\) 作用于 \(e_\alpha\) 后叉乘 \(\xi_g\)。将矩阵换成对应标量乘恒等仅付 \(O_p(R/s)\) 的系数误差，实部 \(\Re V_g-1=O_p(\varepsilon^2)\)。

对单面，用 \(z_p\) 表其标定起点。E13 给
\[
 (d A_j)_p=\sum_w (du_j)(p+w) P_{z_p,w}+O_p(\varepsilon R).
 \tag{E16}
\]
因为换框误差逐项按 E13 乘 \(|u_j|\) 再用 E14 求和。对固定邻域内 \(j=1\)，中心项无需换框，非零移格上的误差可加强为
\[
 C_p\varepsilon\sum_{0<|w|\le 3R}|w|^{-3}
       \le C_p\varepsilon n^{-3}\log(2R)=o(\varepsilon).
\]
在 E16 主和中以 \(I\) 换下 \(P\) 的额外费用，因 \(\rho_1\) 的零和及 \(d\) 的一次差分，至多
\[
 \frac{C_p}{s}\sum_{w\ne0}|w|^{-5}|w|
           \le \frac{C'_p}{s n^4}=o(\varepsilon).
\]
故对每张固定面
\[
              (d A_1)_p=(da_1)_p I+o_{L^p}(\varepsilon).
 \tag{E17}
\]
若在单根边上先取绝对值，会失去这里所需的一阶衰减。

### 3.2　前缀与一次矩

如 P7 后所述，将 \(H\) 在小分母区光滑延为收缩，改动概率小于任意负幂，最后恢复。E14 的时间直线界与每步的有限个读数给
\[
 |Z_j^\alpha H|\le C,\qquad
 Z_j^\alpha H=H L_{j,\alpha}^{\rm pre}
                       +O_p(R/s+\varepsilon R),\qquad
 |L_{j,\alpha}^{\rm pre}|\le C.
 \tag{E18}
\]
在每步固定当前树框架后，对经过的原边插 \(A_{j,g}e_\alpha\)，逆读带负号。由 E12、E14 将全部矩阵换成 \(a_{j,g}I\) 共付 \(O_p(R/s)\)。前缀各步仅走固定横距，树规中各未微分因子距一 \(O_p(\varepsilon)\)，全部换为一的费用 \(O_p(\varepsilon R)\)。此时微分系数和为确定矩阵 \(L_{j,\alpha}^{\rm pre}\)。回原框架左端的共同旋转与 \(H\) 差 \(O_p(\varepsilon R)\)，这正是 P11 的原换框。

对 \(|z_p|_\infty\le2R+5\) 的任意方向面，逐分量有
\[
 \|E[H_{\ell m}(d\xi)_p^\alpha\mid\mathcal E]\|_q\le C_q\mu,\qquad
 \|E[H_{\ell m}\xi_g^\alpha\mid\mathcal E]\|_q\le C_q r\mu .
 \tag{E19}
\]
先用 E5 换成 \(F_p\)，付 \(O_q(\varepsilon R^2)\)。在该面起点选局部树、令面两轴为首两方向，半径取 \(\lfloor n/8\rfloor\)。这是 #305 的无重复盒，物理时间支撑在 \(3R\) 内。用 P6、P7、P8 的单面版本，测试系数为 \(H_{\ell m}\) 乘 \(\operatorname{Ad}T_{z_p}\) 的矩阵元。各原边在该旧树路中的重数至多 \(CQ\)，故局部向量场求导的费用至多 \(C\varepsilon Q n\)。余项为 \(O_q(n^{-2}+\varepsilon n^{3/2}+\varepsilon^2 n^{5/2})\)。这给第一式。沿当前提升的树圈拆成 \(O(r)\) 张面，树边上的 \(\xi\) 为零，故第二式由线性 Stokes 直接得到。

由 E19，对固定邻域内的一次齐次式 \(P_1(\xi)\) 有 \(E[H_{\ell m}P_1\mid\mathcal E]=o_{L^q}(1)\)。再对 \(X_0,X_1\) 的三次齐次式 \(P_3\) 的任一因子用 E9–E10 分部。边界、二次、余项及散度均为 \(o_{L^q}(1)\)。导数落在前缀时用 E18，落在其它固定因子时 E15 给确定有界系数加 \(o_{L^q}(1)\)，再用一次式即得
\[
       E[H_{\ell m}P_3(X_0,X_1)\mid\mathcal E]=o_{L^q}(1).
 \tag{E20}
\]

## 4　消去一次非中心修正

先证覆盖版本的 P14，
\[
       E[H_{\ell m}X_0^\alpha Q_1^\gamma\mid\mathcal E]
                                      =o_{L^q}(1).
 \tag{E21}
\]
用 E9–E10 对 \(X_0^\alpha\) 分部。除 \(H_{\ell m}\varepsilon Z_0^\alpha Q_1^\gamma\) 外，E7、E9、E10、E18 给出合计
\[
       O_q\!\left(RT+\varepsilon R^3+
            \varepsilon^2 R^5+\varepsilon R+\varepsilon R^3/n^3\right)
                    =o_{L^q}(1).
\]
以下对 E11 的三种导数分别估计，所有投影均保留 \(H_{\ell m}\)。

1. 导数落在 \(q_p\) 上。E15 中用确定 \(\lambda_{0,g} e_\alpha\) 留下的线性式乘邻近的 \(\xi\)，以 E19 估计。矩阵余项及非线性余项以 E5、E15 直接估计。由
\(\sum |du_1|r\le C\log(2R),\ \sum |du_1|r^2\le C R\)，
所得上端
\[
 C_q Q(\mu+R/s)\log(2R)+C_q\varepsilon Q R=o(1).
\]
2. 导数落在 \(L_{p,g}\) 上。余下的 \(d\xi\) 有有界固定阶矩且按 E19 有小的一次投影。用
\(\sum|u_1|\le C\log(2R),\ \sum|u_1| r\le C R\)
得到同一上端。
3. 导数落在 \(d\xi\) 上。由 \(d\Lambda_0=dA_0\) 和 E15–E16，
\[
 \varepsilon Z_0^\alpha(d\xi)_p
       =\sum_w (du_0)(p+w)P_{z_p,w}e_\alpha+O_q(\varepsilon Q R).
\]
余项配 \(u_1L\) 花费 \(O_q(\varepsilon Q R^2)\)。主和中确定部分用 E19，换框误差用 E12，合计至多 \(C_q(\mu+R/s)\) 乘
\[
       \sum_p\sum_{g\subset\partial p}
                |u_1(g)|\,r_p\sum_w |du_0(p+w)| \le C .
 \tag{E22}
\]
这里外和遍历所用支撑及邻近面，\(r_p=1+|z_p|_\infty\)。确实 \(r_p\le n/4\) 时内移格和至多 \(C(r_p^{-4}+n^{-4})\)，逐壳可求和。对 \(r_p\asymp t\ge n/8\) 的二幂壳，用 \(|u_1(g)|r_p\le C t^{-3}\)，其余绝对和按重数及 \(\sum |du_0|\le C\log(2R)\) 估计。远壳总和至多 \(C(Q/n)^3\log(2R)=o(1)\)。

三类合并给 E21。这里 \(Q\mu\log(2R)=o(1)\)，\(Q R\log(2R)/s=o(1)\)，\(\varepsilon Q R^2=o(1)\)。特别，不能仅将全部矩阵系数当作一致有界常数。

### 4.1　第一次分部

在 \(H(X_0\times X_1)\) 中先对 \(X_1^\gamma\) 用 E9–E10。二次项由 E21 仅付 \(o_{L^q}(\varepsilon)\)，余项 \(\varepsilon^2R^3=o(\varepsilon)\)，散度项付 \(O_q(\varepsilon R/n^3)\)。前缀导数由 E18 与 E19 也是 \(o_{L^q}(\varepsilon)\)。

导数落在 \(X_0^\alpha\) 上时，按 E15 固定邻域版本及覆盖的 Stokes 公式，
\[
 \varepsilon Z_1^\gamma X_0
       =\sum_p \rho_0(p)(d A_1)_p e_\gamma
               +\varepsilon P_{1,\gamma}(\xi)+o_{L^q}(\varepsilon).
\]
E17 的主项为确定标量乘 \(e_\gamma\)，在
\(\sum_{\alpha,\gamma}(\varepsilon Z_1^\gamma X_0)^\alpha
                (e_\alpha\times e_\gamma)\)
中精确消失。确定系数的一次式用 E19。于是
\[
 E[H(X_0\times X_1)\mid\mathcal E]
       =E[H(X_0\times b_1)\mid\mathcal E]+o_{L^q}(\varepsilon).
 \tag{E23}
\]

### 4.2　第二次分部

对右侧 \(X_0^\alpha\) 用 E9–E10。除边界 \(b_0\) 和导数落在 \(b_1\) 上之外，误差由 E7、E9、E10、E18 至多
\[
 C_q (T/R)\{\varepsilon R^2+\varepsilon^2 R^4+
                    \varepsilon+\varepsilon R^2/n^3\}=o(\varepsilon).
\]
在 \(\varepsilon Z_0^\alpha b_1\) 中 E15 的逐边余项合计至多
\(C_q\varepsilon Q R\|d^*\psi_1\|_1\le C_q\varepsilon Q/R=o(\varepsilon)\)。
矩阵主项因 \(d^*\psi_1\) 为闭流，\(\Gamma\) 的端点项完全消失，仅剩
\[
                  \sum_g (d^*\psi_1)(g) A_{0,g} e_\alpha .
\]
其中 \(a_{0,g}I\) 部分照旧被叉积消去。由 E6、E12、E14，其余部分的固定阶范数至多
\[
  C_q R^{-6}\,\frac R s\,Q^3 \sum |u_0|
       \le C'_q \frac{Q^3}{sR^4}
       =O(\beta^{-1/2-23/500})=o(\varepsilon).
 \tag{E24}
\]
所以 E23 的右端可换为 \(E[H(b_0\times b_1)\mid\mathcal E]\) 加 \(o_{L^q}(\varepsilon)\)。由 E7 及 E4，此项本身即为 \(o_{L^q}(\varepsilon)\)。

最后用 P14 后的四元数恒等式，
\[
 \beta v_0=(X_0\times X_1)
       \left(\frac{AB+BA}{|AB+BA|}\right)^{-1}.
\]
括号的逆为 \(1-\varepsilon((1-h'/h)X_0+X_1)+O_q(\varepsilon^2)\)。固定圈的坏集由任意高阶原矩控制。乘开后一次修正为齐次三次式，用 E20 即得 E3。前缀和中点都保留了原来的真实归一化。

为核对 E3 所写的速率，E15 在固定邻域的一次式之外，误差为 \(O_q(\varepsilon(R/s+\varepsilon))\)。E20 的三次式投影至多
\[
 C_q\big[\mu+T+\varepsilon R^2+\varepsilon^2R^4+
               \varepsilon R^2/n^3+R/s+\varepsilon\big].
\]
E21 中最慢项为 \(QR\log(2R)/s\)。E17 的换框与矩阵余项除以 \(\varepsilon\) 后分别为 \(O(n^{-3}\log(2R))\) 和 \(O(\beta^{-1/300})\)。第二次分部最终的平滑项除以 \(\varepsilon\) 后为 \(O(\beta^{-1/500})\)，其余各项由以上各式代入幂次均更小。合计即得 E3 的对数乘幂次上端。

## 5　接回所有预定表

以下说明为什么只需在**一个**新半径证明 E3。按 #305 §2，在长度 \(m\le A_0\beta\) 的任一子段首前加 \(10R\) 步临时前缀，记
\[
 F_a=\operatorname{Ad}W_{[-10R,a)}\beta v_a,\qquad
 \mathcal P_t=\sigma(\text{从 }-10R\text{ 起至片 }t\text{ 的原边}).
\]
此处 \(F_a\) 为步向量，区别于前面的面变量。因 \(N/\beta\to\infty\)，没有纵向重复。由 E3 与塔性质，
\[
 \|E[F_a\mid\mathcal P_{a-4R}]\|_p=o(\varepsilon).
\]
在 \(0\le j\le4R\)，用 #305 原来的无重复投影半径
\(\min(\lfloor j/4\rfloor,\lfloor n/8\rfloor)\)
（半径很小时直接用固定步矩），得
\[
 \|E[F_a\mid\mathcal P_{a-j}]\|_p
        \le C_p((1+j)^{-5}+n^{-5}+\varepsilon).
 \tag{E25}
\]
若临时前缀末段超过该小半径的四倍，先投影到更近历史，取出前侧同转，再用塔性质即可。

令 \(D_a=F_a-E[F_a\mid\mathcal P_{a-4R}]\)。相隔 \(4R+1\) 步以上的 \(D\) 正交。近距换回 \(F\) 每对仅付 \(o(\varepsilon)\)。非零滞后 \(\ell\le 4R\) 的 \(F\) 关联绝对值由 E25 取 \(j=\ell-1\) 至多 \(C((1+\ell)^{-5}+n^{-5}+\varepsilon)\)。因 \(R(n^{-5}+\varepsilon)\to0\)，截断滞后后用 #305 (3)，再放开截断得
\[
 E\left|\sum_{a<m}s_a F_a\right|^2=6\mathcal D_m(s)+o(m).
\]
加回各末投影的费用至多 \(m\,o(\varepsilon)=o_{A_0}(\sqrt m)\)。同样按 #305 §2 的二幂投影分列，除可求和的 \(j^{-5}\) 部分外，其余列总费用至多
\(C_p\sqrt{mR}(n^{-5}+\varepsilon)\)，末投影已估。故
\(\|\sum s_a F_a\|_p\le C_{p,A_0}\sqrt m\)。
两式只用 \(|s_a|\le1\) 及预定性。临时前缀对整组只作同转。这给出 #305 (8)、(9)，也给 [Spectral (29)](../physical-sequence305/Spectral.md) 的常号二阶读数。

#305 §§3–5 由 (8)、(9) 经有序积、私键积分、切口和固定盒上端给 E1 及密度结论，不再使用横周期宽度。\(N=O(\beta)\) 的子列直接用其 §5 固定段三角，故子列原理覆盖全部纵长。#305 §6 的码本结论仅用 E1 的一致性和原有尾界。

## 6　边界与复核

* 中心缝翻号允许 \(H_M\) 接近 \(-1\)，E12 只控制伴随搬运。小面界只用于覆盖上可由面填充的树圈。整周没有被规成单位元。
* \(U(1)\) 或三份对易 Maxwell 逐场 \(Y_+=Y_-\)，没有这里的非零时钟。非交换原面作用、固定圈高斯极限与真实私键核均在所用输入中。加物质或换热边界须重新核查。未给任何连续极限、相判别、中心奇扇区或质量隙结论。
* 最敏感的三处可独立检查。E7 中每根原边的高斯噪声只抽一次。E9 中原边向量场保留散度。E17 中必须在求完 \(d A_1\) 后才以标量矩阵替换各镜像。只有 E17 与 E24 的矩阵余项需要直接小于 \(\varepsilon\)。
* 从本目录运行下述有限核算。只用 Python 标准库。验算 34 个幂次、324 次重复边上的实际微分、3 个原作用微分恒等式及 18 个散度例子，其中 6 个提升贡献非零。它不代替连续积分估计及上游解析输入。

~~~sh
python3 -IB second.py
~~~
