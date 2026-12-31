# 横截面的变分和端盒电流的转弯

采用 [Audit](Audit.md) 的记号。以下 \(1\le R\le C\sqrt\beta\)，辅助片盒均在局部提升中。所需单矩形矩估计为 \(\|1-H(u,v)\|_p\le C\sqrt{p\max(u,v)/\beta}\)，任意 \(p\ge2\)，\(\max(u,v)\le C\sqrt\beta\)。由 [Fan P8](../physical-perimeter287/Fan.md) 的确定改路和 [Twist S5](../physical-tube288/Twist.md) 的单检验立得。也可用 [Poisson CP1](../physical-tube288/Poisson.md) 中 \(r\le2\) 的版本。

## 1　只用下片的未归一框架

在每个下片以中心为根，取含横盒的三维二幂网，最粗步长 \(H\asymp R\)，中心为一个粗点。最粗各点的框架是根至该点坐标路。每次二等分各轴，给新点 \(x\) 赋
\(\Theta_x=\sum_i w_i(x)\Theta_i P_{ix}\)，\(i\) 为父胞的角，\(w_i\) 是多重线性权，\(P_{ix}\) 是父角至该点的坐标路。旧点不变。全程 \(|\Theta|\le1,\Theta_0=1\)。此处只取 [G6](../physical-regulator291/Regulator.md) 插值的未归一部分，重新给出范围。

令 \(\delta_h\) 为步长 \(h\) 网上所有相邻点误差 \(\|\Theta_x P_{xy}-\Theta_y\|_p\) 的上确界。最粗时 \(\delta_H\le C\sqrt{pH/\beta}\)。在半步边上将 \(P_{ix}P_{xy}\) 换为 \(P_{iy}\)，只移过常数个长边不超过 \(h\) 的矩形。两个端点权差在所移动坐标为一对 \(\pm1/2\)，其余权和一。对父角配对，比较父边后再用常数个同尺度矩形，得
\[
 \delta_{h/2}\le \tfrac12\delta_h+C\sqrt{ph/\beta},\qquad
             \delta_1\le C\sqrt{p/\beta}.
\]
不把 \(\Theta_x\) 归一化。给单位纯虚 \(v\)，令 \(a_i=\bar\Theta_i v\Theta_i\)，
\(b_i=\phi_i a_i\)，\(\phi=G_{D_R}(\cdot,0)/G_{D_R}(0,0)\) 盒外置零。活动键变为 \(\exp(s b_i)h_i\)。中心 \(b_0=v\)，其它 \(|a_i|\le1\)。记 \(A_{ij}=\operatorname{Ad}_{V_{ij}}\) 为下片横边的转动，则
\[
 \sum_{\{i,j\}} |b_i-A_{ij}b_j|^2
 =G_{D_R}(0,0)^{-1}
   +\sum_{\{i,j\}}\phi_i\phi_j |a_i-A_{ij}a_j|^2.                  \tag{F1}
\]
展开后第一项恰是 \(\sum_i \phi_i(\Lambda\phi)_i |a_i|^2\)。跨壁边已计入。将 \(V_{ij}^{-1}\) 补到二阶导数右侧，实部为 \(-|b_i-A_{ij}b_j|^2\)，纯虚部为 \(-2 b_i\times A_{ij} b_j\)。后者模至多 \(2\phi_i\phi_j |a_i-A_{ij}a_j|\)，与电面配对时还乘 \(|1-U_{ij}|\)。故条件得分协方差上端为
\[
 \beta\{G_{D_R}(0,0)^{-1}+W_s\}I,\quad
 W_s=C\sum_{\{i,j\}}\phi_i\phi_j
    \left(|\Theta_i V_{ij}-\Theta_j|^2+E_o|1-U_{ij}|^2\right),
 \qquad \|W_s\|_p\le CpR/\beta .
\]
最后一步用 \(\sum\phi_i\phi_j\le CR\)、插值界及 Local L1 后的条件 Jensen。若辅助横盒伸入其它方向的活动管，判定本管的得分和 \(W_s\) 一律先在单管外部使用。相关条件矩阵只依赖本管相邻面核，换成共同记录后仍是同一随机变量。可另给角部足量留白，避免这种跨管读取。

取 \(j=1\)，[LQ3](../physical-tube288/Long.md) 的分部不需要所有 \(b_i\) 共线，只需三个方向的线性组合正是 \(b_i(v)\) 且中心速度为 \(v\)。由 \(G_D(0,0)=g+O(1/R)\) 和均值定理，单步
\[
 \big(|E_o h_0|-e^{-3g/(2\beta)}\big)_+
                    \le C\beta^{-1}(R^{-1}+W_s+\beta^{-1}).        \tag{F2}
\]
乘 \(l\) 步时绝对正部可直接求和，均值至多 \(Cl/(\beta R)\)。留白 \(k\) 步另加 \(Ck/\beta\)。对长边用逐步对数上端，令 \(\bar W\) 为活动步的算术平均，则
\[
 \begin{split}
 |E_oY|e^{3gl/(2\beta)}
        &\le \exp[Ck/\beta+C(l/\beta)(R^{-1}+\bar W)],\\
 \|E_o\pi_j(Y)\|_{\rm op}
        &\le \left(1+\frac{j(j+2)}
           {\beta(G_D(0,0)^{-1}+\bar W)}\right)^{-(l-k)/2}.         \tag{F3}
 \end{split}
\]
第二式用 \(\log(1+c/u)\) 的凸性。Minkowski 给 \(\|\bar W\|_p\le CpR/\beta\)，因而 \(\Pr(\bar W>uR/\beta)\le C e^{-cu}\)。此处不主张放大横盒后仍有 A2 的 \(e^{-cl}\) 级例外。

## 2　单步条件均值的模长

设 \(X_l\) 为长度 \(l\) 的真直路，\(C_l^R,M_l^R\) 如 [C2](Audit.md)。对 \(l\le C\beta\) 有
\[
 \|1-|C_l^R|\|_2\le C l/\beta,\qquad
 \|X_l-M_l^R\|_2\le C\sqrt{l/\beta},\qquad
 \|C_l^R-M_l^R\|_2\le C l/\beta.                                   \tag{F4}
\]

给单步中心纵键 \(h\) 构造外部估计。取同向键 \(v\) 在横向点 \(De_1\)，其中 \(D\) 为 \(8(R+1)\) 与 \(16(R+1)\) 间的二幂。在一张横片里，从原点至 \(De_1\) 用 [Fan §4](../physical-perimeter287/Fan.md) 的三维二幂端路，末档取 \(D/4\)。左右端共用三只独立偏移，末端纵向镜像，直段接通。平均路积记 \(F\)，则 \(\sum p_e^2\le C(1+D/(D/4)^2)\le C\)。每端从小档往外归并成固定轴序，换序费至多 \(\sum_{u\le D} C\sqrt{pu/\beta}\le C'\sqrt{pD/\beta}\)。相对于从原点至 \(De_1\) 的直路还须换掉长直段两边的横偏移，只需常数个长边 \(O(D)\) 的矩形。因此 \(\|1-|F|\|_p\le C\sqrt{pD/\beta}\)。同一张图在上下片读得 \(F_0,F_1\)。对其一步差用 [Time §1](../physical-tube288/Time.md) 的同侧 Gram，导数平方和由占用率给出，得
\(\|F_0 v-hF_1\|_4\le C/\sqrt\beta\)。
取 \(p=16\) 可使 \(\Pr(|F_1|<1/2)\le C\beta^{-4}\)。在 \(|F_1|\ge1/2\) 用 \(Z=F_0v F_1^{-1}\)，否则用零。\(Z\) 是单步管外可读，\(\|h-Z\|_4\le C/\sqrt\beta\)。于是
\(0\le1-|E_o h|\le1-|E_o h|^2\le E_o|h-Z|^2\)。
取二范后逐步相加得 F4 第一式。全段条件独立，\(E|X_l-C_l^R|^2=1-E|C_l^R|^2\)。因 \(C_l^R=|C_l^R|M_l^R\)，另两式成立。此估计也适用于无需放开同一方向其它纵步的单段比较。

## 3　平均转弯数与 A9 的放大

三维开盒半宽 \(B\) 从中心到 \(x=B\) 均匀面的电流，沿用 A7 的正向。把每点同一轴同一方向的入、出流先匹配较小者，余流及面上需求任意匹配。起点放源，按该分流依次抽样。势严格递减，故每边命中率仍为电流绝对值。等价地可分解为有限路径及其概率。记 \(\psi\) 为电势。每点转弯的总概率至多
\[
    \sum_{i=1}^3 |2\psi(v)-\psi(v+e_i)-\psi(v-e_i)|,
\]
越界邻点取 \(v\) 本身。同轴跨点的两有向流若同号，其差控制余流，异号时绝对值之和就是差的绝对值。面上终止不计转弯。

点源列各轴的二阶差分在距源 \(s\) 处至多 \(C(1+s)^{-3}\)。详证如下。[T1](../physical-tube288/Transport.md) 的一维 Fourier 乘子再乘 \(2-2\cos p\)，积分和分部六次给
\(C(1+t)^{-3/2}(1+|x|/\sqrt{1+t})^{-6}\)，因为 \(t\ge1\) 时六阶导数积分为 \(O(t^{3/2})\)，\(t\le1\) 有界。乘余两轴热核后，原像积分至 \(B^2\) 至多 \(C(1+s)^{-3}\)。反射像用中心到其它像至少 \(cB\)，同 T1 的可和六次尾，得 \(O(B^{-3})\)。超过 \(B^2\) 的余弦谱多一项 \((k_i/B)^2\)，积分亦为 \(O(B^{-3})\)。在壁点，偶反射恰令外邻值等于壁点值。面源列只依赖 \(x\)，其唯一二阶差分为 \(\mathbf1_{x=B}/(2B+1)^2-(2B+1)^{-3}\)，全盒绝对和至多二。故每个二幂壳 \([u,2u)\) 中的转弯期望至多常数。

由 A7 的坐标单调性，每壳访问至多常数段，每段总长 \(O(u)\)。可把相邻跨壳边归给靠外一侧。含 \(K\) 条直段的长 \(L\) 路归为固定轴序，按**直段数**平衡二分合并，第 \(j\) 层的总误差由 Local L2 和 Cauchy 至多 \(C\sqrt{2^j L/\beta}\)。总费用至多 \(C\sqrt{KL/\beta}\)。故壳内先排序的误差在原场与抽路联合二范至多 \(C\sqrt{u/\beta}\)。再按原次序将每段归入从根出发的已排序积，之前的位移就是当前入壳位置，仍为 \(O(u)\)。逐壳累加，若 \(P_\gamma\) 是同端点的固定轴序路，则
\[
  \mathbb E_\gamma \sup_{j\le|\gamma|}
           \|M_{\gamma[0,j]}-P_{\gamma[0,j]}\|_2^2\le CB/\beta.   \tag{F5}
\]
这里上确界在原场二范之外。每个前缀的数值上端统一取全路各壳的段数。A7 的所有逐路恒等式不变。

令 \(n\) 为 \(\sqrt\beta\) 以下最大奇数，\(d\asymp\beta\)。对距离 \(D\in[1,Cn]\) 的两列用 A7 末段的两电流盒与桥，按上述分流再按出口条件抽路。桥只含常数条直段。F5 给 \(1-U\le Cn/\beta\) 和 \(\|F-S\|_2^2\le Cn/\beta\)，此处 \(S\) 须是长 \(O(n)\)、具有有界只数直段的连接路。A9 的原导数上端无须平坦化，\(n/\beta+\beta^{-1/2}=O(1/n)\)。F2 作两管上端，A10 给
\[
           |Q_S(d)-q_d|\le C(1/n+1/D).                            \tag{F6}
\]
A11 只用有界只数直段的比较。设 \(F_n\) 为在两条横轴平面上独立均匀偏移 \(J_n^2\) 后用坐标直路接回的平均，\(s=\lfloor n/32\rfloor\)，\(C'_x\) 为两端各留 \(2s+4\) 步的真实条件均值。按 A11–12 的投影推导，
\[
                  \|F_n-C'_x\|_2^2\le C/n,\qquad
                       E|C'_x|^2=q_d+O(1/n).                      \tag{F7}
\]
这里未将全体 \(O(n)\) 步任意锯齿路的 A8 误差改为 \(O(n/\beta)\)。

## 4　端盒导数的一般上端

取任意奇 \(m\le C\sqrt\beta\)，\(B=(m-1)/2\) 足够大。沿 [A14](Anchor.md) 的两端独立出盒、独立第一次更新和随后二幂展宽抽样。每端至第一次更新末的长度 \(O(m)\)，第二次及以后各档与初始盒抽路独立，末档尺度 \(T\) 满足 \(m\le T=o(d)\)，允许最后一次更新倍率在 \([1,2]\)。末横偏移独立均匀于任意两只长度 \(\asymp T\)、位置 \(O(T)\) 的整数区间。各档每坐标最大原子 \(O(1/u)\)，两坐标独立。其它几何见 [Spread](Spread.md)。令 \(F\) 为全路积的平均，\(U=E|F|^2\)。则 T3 的一步差 \(V\) 满足
\[
        2\beta V\le6gU+C(m^{-1}+m/\beta+d/T^2).                   \tag{F8}
\]

盒外导数平方费用是 \(C(1/m+d/T^2)\)，因为全路长 \(O(d)=O(\beta)\) 且无重边。先作盒外噪声条件方差，再还原全部盒外因子。对余下 \(f_*\) 的盒内环境导数用均值与方差。切向均值等于真实导数，径向均值 \(O(p_e/\sqrt\beta)\)。对导数再用一次高斯 Poincaré。记 \(p_{ef}\) 为两无向边同时命中率，\(p_{ee}=p_e\)，则
\[
 E_\xi\|\partial_e f_*-E_\xi\partial_e f_*\|_{\rm HS}^2
 \le C\beta^{-1}\sum_{f\in D_*}p_{ef}^2\le C m p_e^2/\beta.
\]
二阶导数范逐路径有界，因为有界的一、二阶导数和 \(c_\beta^{-O(m)}\)。最后用 \(p_{ef}\le p_e,\ \sum_f p_{ef}\le C m p_e\)。这是 A16 余项的改进。

以 \(\varepsilon_\gamma\) 记两端全部前缀与相应固定轴序路的最大原场二范偏差，再加两端第一次更新后换回坐标路的偏差。F5 和常数次矩形交换给 \(\mathbb E_\gamma\varepsilon_\gamma^2\le C m/\beta\)。设
\(b_e=\mathbb E_\gamma I_e\varepsilon_\gamma,\ c_e=\mathbb E_\gamma I_e\varepsilon_\gamma^2\)。
由 A7，
\[
      \sum_e b_e^2\le\sum_e p_e c_e
       =\mathbb E_\gamma \varepsilon_\gamma^2\sum_e p_e I_e
       \le C m/\beta .
\]
各和只计端盒。按 A15，\(\|F_e-p_e F'\|_2\le b_e\)，
\(\sum_e\|F_e-p_eF\|_2^2\le C m/\beta\)。交叉项仍按逐路电势差抵消到 \(O(1/m)\)。于是
\(\sum_e E|F_e|^2\le 2g U+C(m^{-1}+m/\beta)\)。

树规中左端过 \(e\) 的导数为 \(\mathbb E_\gamma I_e\,v_{\gamma i}M_\gamma\)，\(v_{\gamma i}\) 为前缀共轭后的单位轴，共同符号省略。设 \(K_i=\mathbb E_\gamma I_e(v_{\gamma i}-e_i)\)，则
\[
 D_i=e_iF_e+K_i F'+R_i,\qquad \|K_i\|_2\le C b_e,\quad
 E|R_i|\le C c_e .
\]
因为换掉两端至第一次更新后的 \(M'_\gamma\) 后，路径抽样在给原场时独立。逐场所有项模至多 \(C p_e\)。含 \(R_i\) 的平方项费用至多 \(C p_e c_e\)。其余按 A17 的平方展开，主修正 \((|p_e e_i+K_i|^2-p_e^2)|F'|^2\le0\)，配 \(F_e-p_eF'\) 的误差至多 \(C b_e^2\)。右端反读，求和得 F8。若 \(m\asymp t^{1/3}\)，也可只用 A8 和原 A16，把 \(m/\beta\) 改成 \(m^2/\beta\)。

