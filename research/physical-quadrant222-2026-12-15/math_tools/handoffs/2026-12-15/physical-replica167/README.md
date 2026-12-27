# 第 167 轮 P2　一次打乱的损失、相差四步的两圆和逐边置换的回返

2026-12-17，式号 RP，本文的 RP 与 [第 160 轮的 RP](../physical-response160/README.md) 分开。新增部分为待交叉核查的条件论证。

**最短入口见 §12 的 RP66、RP81。** 每层只取一只普通短圆。一张对径片沿长轴作半周平移试验，一条回返路径只报首尾同号或异号。均值 \(c_n\to0\) 且 \(\liminf_N\sum_{n<N}c_n/\log N\le1/2\) 即够。有可和的四次矩上端时，RP75 放宽到 \(1/n\)。更一般的乘积级数判据不用热秩、相对配分、四步差放大或先验 S1。

**相差四步的路线见 §10 的 RP54、RP61–62。** 同盒两只普通圆只差四步，两边各自打乱。在时长四分之一至一之间均匀取短圆。每次只读起片位在一条有限回返路径首尾是否同号，不用搭配位或分母。不先假定普通 S1。

* [PL27、PL30](../physical-plane156/README.md) 只做**一份**时的加性余量可去掉。只给两组各自打乱的对径片，预测哪张起片来自短圆。其均方、互信息和亲和亏量各与已知两圆如何配对时同阶。普通 S1 分支上，抹掉配对只损失 \(O(X_n^{-2})\)，这个阶在一般正转移上可达。见 RP5–14。
* 同一空间盒内只多走四个格步。给配对时，仅在时长一读一次时长标签和一次搭配标签，就有普通 S1 的等价判据。不预设 S1 又不给配对时，可在 \(1/2<t\le1\) 上用同一读法。已有 S1 时连后一读法也只需 \(t=1\) 的一条子列。见 RP15–29。**短窗平均版见 §9 的 RP47–53**，每次只抽一个时长，全程只需一份带号平均上界。
* 这些试验只需普通圆平衡起点。沿逐边置换的有限路径走到下一次端点，允许返回原端。任意有限次回返都给出正确方向的上端，可用**同一批起点的有界带号均值**检验。每步只读局部面权。首返平均步数有精确值，端点标签的弛豫仍可能很慢。见 RP30–39。
* **有限层上界见 RP63–65。** 起层给一次热秩倒数下端，往后用短窗的单个符号和普通圆的半周平移，给热费用和立方首指数的上端。
* RP40–46 将纵向非零标记改成普通圆上辨认一次平移，给单尺度 \(32\) 的两盒版本。目标盒只辨认一次固定有理平移，用相邻周期的差消去零标记重数。所有判断留在同表的指定限序。没有验证原四维运行的全尾上端、有限盒门槛或共同正隙。

## 1　约定和物理回传

沿用 [原史](../../2026-12-12/physical-rg83/INPUT.md) 和 [BRIDGE](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。同一次 Selected、Poetry、核参数、各向同性基本表示 \(SU(2)\) 单面 Wilson、概率 Haar。用含全 Gauss 投影和两端各半磁权的真实正转移，保留所有中心扇区、整数平移标记与重数。先定有限正物理前缀、盒、轴、整步对齐和精度。在各充分晚的参考外盒沿原轨道加细，再扩参考外盒作共同第二层提取，合记 \({\rm orig}\)。各辅助盒共用格距、裸值和嵌入。换轴用同一全无限四体积减法。最后才伸物理边或令 \(n\) 增长。下文的非谱读数若只有原上下极限，则不要求再选出新表。涉及一列辅助时长时，对任意固定有限组先这样作，实表上再取上确界。

标准截面为 \(u_n(4,8,32),\ u_n=2^nu_0\)，\(4\mid k\) 个时间步逼近 \(u_n\)，有限格截面 \((4k,8k,32k)\)。§8 另用两组固定物理盒。转移 \(T\) 在谱计算时除首根。记 \(K_j=T^j,\ Z_j=\operatorname{Tr}K_j\)，\(K_j(x,y)\) 为实际整步核。以 \(w_i=-k\log\lambda_i(T)\) 在正根上记
\[
 \begin{gathered}
 K(t)=\sum_i e^{-t w_i},\quad z(t)=\log K(t),\quad
 \kappa(t)=z''(t),\quad X(t)=K(t)^2/K(2t),\\
 J_{s,t}=\tfrac12[z(s)+z(t)]-z((s+t)/2),\quad
 X=X(1),\quad J=J_{1,32},\quad b_n=u_n^4 P(\infty,u_n,u_n,u_n).
 \tag{RP1}
 \end{gathered}
\]
同样记号用于实表，必要时加 \(n\)。谱导数只在正时间取。由短一截的迹控制各阶导数尾，固定层上紧段收敛连同任意固定阶导数，见 [AC1、AC12–14](../physical-arc156/README.md) 及其上游。没有取分数步的逐点正核。

下列物理推论一律保留相应完整上游。普通 S1 指 \(X_nJ_n=O(1)\)。由 [第 107 轮 (3) 和 §7](../../2026-12-14/physical-mark107/README.md)，在 S1 下，任意固定正紧段上 \(X_n(t)=X_n+O(1),\ \kappa_n(t)=O(1/X_n)\)，且同段 \(K_n(t)\asymp X_n\)。记 \(a_n\) 为该截面共同减法后无量纲首指数。的确 \(e^{ta_n} K_n(t)=h_n+O(1)\)，\(a_n=O(1),\ h_n\asymp X_n\)，一阶和二阶导数均为 \(O(1)\)，故 \(X_n(t)=h_n+O(1)\)。在真实换轴、半缝、移动标记窗和逐相前提下，S1 加 \(\liminf_n X_nJ_n=0\) 给严格有限初值及 \(\inf_\xi\Delta_\xi>0\)。逆用 [ZM14](../physical-zoom165/README.md) 时从**同表严格初值**出发，得正紧段上热表指数趋于有限重数及 \(b_n\to0\)。由 [L1](../physical-scaling115/CLOSE.md) 及其上游，S1 加 \(b_n\to0\) 也可给出所需热表极限。没有用某一相有隙反推原表初值。

## 2　只留起片来源的代价

取独立周期 \(2a,2d\) 的两只普通圆，\(a\le d\)，各留一对对径片。两张起片和两张末片各自独立公平打乱，保留打乱后的 \(x_1,x_2,y_1,y_2\)。记
\[
 \begin{gathered}
 A=K_a/\sqrt{Z_{2a}},\qquad B=K_d/\sqrt{Z_{2d}},\qquad
 F=A_{11}B_{22},\quad G=B_{11}A_{22},\quad U=A_{12}B_{21},\quad V=B_{12}A_{21},\\
 S=F^2+G^2+U^2+V^2,\qquad d\mu=(S/4)\,d\omega,\qquad
 r=(F^2-G^2+U^2-V^2)/S,\quad c=(F^2+G^2-U^2-V^2)/S .
 \tag{RP2}
 \end{gathered}
\]
\(A_{ij}=A(x_i,y_j)\)，\(d\omega\) 是四片积 Haar，以下积分省去它。\(r\) 为短圆起片位置的符号后验，\(c\) 为搭配是直是交的符号后验。左右位置的符号依次取 \((++),(--),(+-),(-+)\) 时，后验权依次为 \(F^2,G^2,U^2,V^2\) 除以 \(S\)。定义
\[
 \begin{aligned}
 f(x)&=1-\sqrt{1-x^2},\qquad
 g(x)=\tfrac12[(1+x)\log(1+x)+(1-x)\log(1-x)],\\
 v&=E_\mu r^2,\qquad w=E_\mu f(r),\qquad I=E_\mu g(r),\qquad
 B_* =E_\mu\sqrt{1-c^2},\\
 H&=1-(\operatorname{Tr}AB)^2=1-e^{-2J_{2a/k,2d/k}},\qquad
 \rho=\operatorname{Tr}A^2 B^2=Z_{2a+2d}/(Z_{2a} Z_{2d}).
 \tag{RP3}
 \end{aligned}
\]
\(0\log0=0\)。另给搭配符号后，对短圆起片的三项读数记为 \(M,H,I_*\)。特别第二项恰是 \(H\)，因为 \(\int FG=\int UV=1-H\)。只额外给起片来源时，搭配的平均开根亲和为 \(\rho\)，四项 \(\int FU,\int FV,\int GU,\int GV\) 全等于 \(\rho\)。

由交换两端 \(x\leftrightarrow y\)，\(F,G\) 不变而 \(U,V\) 对换。故
\[
 \begin{aligned}
 v&=\tfrac12\int (F^2-G^2)^2/S,\qquad
 M=\tfrac12\int (F^2-G^2)^2/(F^2+G^2),\\
 H&\le M\le2H,\quad v/2\le w\le v,\quad
 v/2\le I\le(\log2)v,\quad \rho\le B_*\le2\rho .
 \tag{RP4}
 \end{aligned}
\]
最后一项直接夹住 \(\sqrt{(F^2+G^2)(U^2+V^2)}\) 于 \(FU+GV\) 和 \((F+G)(U+V)\) 之间。\(g\) 的偶次幂系数为 \(1/[(2j)(2j-1)]\)，和为 \(\log2\)。

**一次打乱的界。** 当 \(d\ge3a\)，写 \(p=\|A\|_{\rm op}^2,\ q=\|B\|_{\rm op}^2\)，则
\[
 \boxed{\begin{gathered}
 H/841\le v\le2H,\\
 0\le M-v,\quad 0\le H-w,\quad 0\le I_*-I,\quad 0\le B_*-\rho,\\
 \max(M-v,H-w,I_*-I,B_*-\rho)\le 128(6p+\sqrt{pq})H .
 \end{gathered}}\tag{RP5}
\]
这里只用同一逐点正、算子非负的对称转移的两种时长，保留有限格的真实基准。形式上优于仅以 \(\rho\) 付交叉误差，关键是交叉处还带着时长差的平方。

### 2.1　给交叉搭配的额外权

置
\[
 t_*=\frac{U+V}{F+G},\qquad D=\int(F-G)^2t_*,\qquad
 \int(F-G)^2=2H .
\]
由 \(S\le(F+G)^2(1+t_*^2)\)，对 \((1+t_*)^{-2}\) 用 Jensen 得
\[
 v\ge H(1+D/(2H))^{-2},\qquad
 M-v\le\int(F-G)^2\min(1,2t_*^2)\le2D .
 \tag{RP6}
\]
只在 \(H>0\) 时写商。等号退化时各差皆为零。

先证其余三项上界。令 \(n=\|(F,G)\|,\ m=\|(U,V)\|,\ e=(1,1)/\sqrt2\)，取对应单位向量 \(h=(F,G)/n,\ l=(U,V)/m\)。写
\[
 L=(h_1-h_2)^2+(l_1-l_2)^2,\quad
 1-h\cdot l\le \|h-e\|^2+\|l-e\|^2\le L,\qquad
 \int nm L\le2\sqrt2 D .
 \tag{RP7}
\]
第二个不等式对非负单位向量用 \(2(1-h\cdot e)\le2(1-(h\cdot e)^2)\)。末式把 \(m/n\) 换为至多 \(\sqrt2 t_*\)，第二份再交换右端。于是 \(B_*-\rho=\tfrac12\int nm(1-h\cdot l)\)。又
\[
 H-w=\tfrac12\int \big[\sqrt{(F^2+U^2)(G^2+V^2)}-(FG+UV)\big].
\]
括号至多 \(2nmL\)。在 \(L\ge1/2\) 时用 \(|FV-GU|\le nm\)。其余点上 \(FG\ge n^2/4,\ UV\ge m^2/4\)，有理化的分母至少 \(2(FG+UV)\ge nm\)。分子为 \(n^2m^2[1-(h\cdot l)^2]\le 2n^2m^2 L\)。

熵项用以下标量界。令 \(\phi(u)=u\log u,\ s\in[0,1]\)，则对 \(x,y\ge0\)
\[
 s\phi(x^2)+(1-s)\phi(y^2)-\phi(sx^2+(1-s)y^2)
 \le9\sqrt{s(1-s)}(x-y)^2 .
 \tag{RP8}
\]
可设 \(x\ge y\)。若 \(x\le2y\)，用 \(\log u\le u-1\) 得 \(s(1-s)(x^2-y^2)^2/(s x^2+(1-s)y^2)\)。若 \(x>2y\)，舍第二个非正的对数比，余项至多 \(s x^2\log(1/s)\)，用 \(\sqrt s\log(1/s)\le\sqrt{1-s}\)，即 \(u\le2\sinh(u/2)\) 于 \(u=-\log s\)。退化点连续。取 \(s=n^2/S\)，对 \(h_i,l_i\) 求和，乘 \(S/4\) 后正给 \(I_*-I\) 的被积式。由 \(\|h-l\|^2\le2L\)，积分至多 \(9\sqrt2 D\)。三项非负性也可由条件 Jensen 得到。

### 2.2　交叉权的压缩

置 \(N=A+B,\ E=A-B,\ W=E^2_{\rm pt}/N\)，最后的平方和除法逐点作。对 \(u=E_{11}/N_{11},\ v'=E_{22}/N_{22}\) 用
\((u-v')^2\le2(1-uv')(u^2+v'^2)\)。异号时直接成立，同号时用 \(u^2+v'^2\le2\)。从而
\[
 \frac{(F-G)^2}{F+G}\le W_{11}N_{22}+W_{22}N_{11},\qquad
 D\le4\langle W,A N B\rangle_{\rm HS}.
 \tag{RP9}
\]
后一式是先积另外两张片，再用 \(A,B\) 对易。此处以后的算子幂均指复合。由于 \(d\ge3a\)，沿相同截面的对数迹凸性有
\(\|A^3/\|A^3\|_2-A\|_2\le\|B-A\|_2\)，这里二范指 Hilbert–Schmidt 范数。确实固定短时长时 \(J_{s,t}\) 随 \(t\ge s\) 非减。由 \(\|W\|_2\le\|E\|_2,\ \langle W,A\rangle\le\|E\|_2^2,\ \|A^3\|_2\le p\)，得到
\[
 \begin{aligned}
 A N B &=2 A^3+(2A^2+AB)(B-A),\\
 D&\le4(6p+\sqrt{pq})\|E\|_2^2
       \le8(6p+\sqrt{pq})H\le56H .
 \tag{RP10}
 \end{aligned}
\]
代回 RP6–8 即得 RP5。没有在接近零的核上对两时长的比值作一致下界。

对固定 \(1<d/a<3\) 也能用 RP9。令 \(\alpha=(d/a-1)/2,\ p_i\) 为 \(A^2\) 的根，和为一，\(p=\max p_i\)，\(s=\sum_i p_i^2\)。在概率 \(p_i\) 下，
\[
 \|A^3-sA\|_2^2=\operatorname{Var}(p_i)
 \le (p^{1-\alpha}/\alpha)^2 \operatorname{Var}(p_i^\alpha)
 \le (p/\alpha)^2 H .
 \tag{RP11}
\]
首个不等式来自两个独立根的差，最后用 \(B\) 的根正比于 \(p_i^{1/2+\alpha}\)。于是 \(\langle W,A^3\rangle\le p\|E\|_2^2+(p/\alpha)\sqrt H\|E\|_2\)，RP5 只需改成依赖 \(\alpha\) 的常数。时长差趋零时这一推理没有一致性，§4 另证。

## 3　热费用和损失的阶

取 \(2a=k,\ 2d=32k\)。记 \(\mathcal L=H/\rho\)。由 RP4–5
\[
 \boxed{\quad \mathcal L/3364\le w/B_*\le\mathcal L,\qquad
       \mathcal L/1682\le v/B_*\le2\mathcal L .\quad}
 \tag{RP12}
\]
互信息可同样用 RP4。由 [SM11–14](../physical-seam161/README.md)，用该页的 \(U(s)\le1+s+\sqrt s\le2(1+s)\)，有
\[
 \mathcal L\le2XJ\le 2(1+\mathcal L)^2\log(1+\mathcal L).
 \tag{RP13}
\]
故 \(R_n=\liminf_{\rm orig} w/B_*\) 全尾有界等价于 S1。此时 \(\liminf_nR_n=0\) 足以给 §1 的严格结论。无 S1 时，若 \(\liminf_N N^{-1}\sum_{n<N}\log(1+R_n)=0\)，由 [前缀定理 (18)](../../2026-12-14/physical-propagate107/PREFIX.md) 同样足够。两种用途均可换成 RP12 的第二个商或 \(I/B_*\)。两项要在同一格上比较。特别在 S1 下，PL30 可取
\[
             \boxed{\quad\liminf_n X_n\liminf_{\rm orig}v=0.\quad}
 \tag{RP14}
\]
这里一次短长圆对就够。又 \(p=1/K(1)\le X^{-1/2}\)。即使没有 S1，沿 \(X\to\infty\) 也有 \(M-v,H-w,I_*-I=o(H)\)。在 S1 分支，\(p,q=O(1/X)\)，\(\rho=1/X+O(1/X^2)\)，RP5 的四项全为 \(O(X^{-2})\)，\(w/B_*=2XJ+O(1/X)\)。这些含原读数的估计按先取 \({\rm orig}\) 的任意聚点理解。

**阶的反查。** 在两点概率空间取核 \(A_0=(1+\epsilon xy)/\sqrt{1+\epsilon^2}\)，\(x,y=\pm1\)，\(B_0=A_0^3/\|A_0^3\|_2\)。已知搭配时 \(H=\epsilon^2+O(\epsilon^4)\)。未知搭配时 \(r=\epsilon(x_1-x_2)(y_1+y_2)/2+O(\epsilon^2)\)，故 \(w=\epsilon^2/2+O(\epsilon^3)\)。另添 \(N\) 个相同独立块，即与 \(I_N/\sqrt N\) 取张量积，配对在块不同处全知，块相同的概率 \(1/N\)。所以 \(H-w\sim\epsilon^2/(2N)\)。取 \(\epsilon=N^{-1/2}\)，则 \(X\asymp N\)，标准 \(1,32\) 费用有界，亲和损失为 \(X^{-2}\) 阶。同一展开也适用于把三次幂改成三十二次幂。每个 \(N\) 可把块因子换成 \(e^{-\eta_N(I-\Pi)}\) 再归一，\(\Pi\) 是常向量投影，取足够小的 \(\eta_N>0\) 即可。所有读数对固定有限维核连续，零质量点用齐次延拓。两点因子和块因子在所有正时长均逐点正。这只检验单截面，未添加四维换轴前提。

## 4　两只普通圆只差四步

固定 \(t>0\)，\(2a/k=t_k\to t,\ d=a+2,\ \delta=4/k\)。以下 \(o_n(1)\) 按固定物理层和所选固定时长取原限。用短时迹控制谱导数，得
\[
 \frac4{\delta^2} H\ \longrightarrow\ \kappa_n(t),\qquad
 \rho\longrightarrow 1/X_n(t),\qquad
 \boxed{\quad\lim_{\rm orig}\frac{4H}{\delta^2\rho}
                      =X_n(t)\kappa_n(t)=:\mathcal F_n(t).\quad}
 \tag{RP15}
\]
这只涉及有配对的时长后验和有起片来源的搭配后验。四步差在每张真实格上作，不能在实表中先置两时间相等。RP15 的前因子是四，因为 \(J_{t_k,t_k+\delta}=\kappa(t_k)\delta^2/8+O_n(\delta^3)\)。

### 4.1　一个实际的插入和两个搭配

另在两只等长 \(2a\) 圆上解释相同增量。取一只圆第一半弧中的任一整步 \((z,z')\)，定义
\[
 R=K_3(z,z')/K_1(z,z'),\qquad
 Q_0=(k/2)(R/E R-1),\qquad
 h(x,y)=E[Q_0\mid x,y]
      =\frac k2\left[\frac{K_{a+2}(x,y)Z_{2a}}{K_a(x,y)Z_{2a+2}}-1\right] .
 \tag{RP16}
\]
\(x,y\) 为该弧两端，律为 \(A^2_{\rm pt}\)。在整圆上 \(ER=Z_{2a+2}/Z_{2a}\)。可用未除首根的裸核，它只给 \(R\) 乘一个同样的常数。插入可直接在原场上把一步换为三步，对新增的两层空间边和新时间边用积 Haar，把被替掉的时间边留作惰性变量。乘这两份电面和内层磁面权的比，再给 \((z,z')\) 求条件均值，正是裸 \(R\)。两端各半磁权相消。单次裸权波动可能很大，以下用的是条件均值。由核乘法
\[
 E h=0,\qquad E h^2=\frac{k^2}4
   \left[\frac{Z_{2a+4}Z_{2a}}{Z_{2a+2}^2}-1\right]\longrightarrow\kappa_n(t).
\]
现在 \(F_0=A_{11}A_{22},\ U_0=A_{12}A_{21}\)。将两圆的末片公平打乱，起片编号固定。记 \(d\mu_0=(F_0^2+U_0^2)d\omega/2\)，\(s=F_0^2/(F_0^2+U_0^2)\)，
\[
 \begin{aligned}
 D_+&=h_{11}-h_{22},&D_-&=h_{12}-h_{21},\\
 Y&=sD_++(1-s)D_-,& V_0&=E_{\mu_0}Y^2,\qquad
 D_0=\int F_0^2D_+^2=2E h^2 .
 \tag{RP17}
 \end{aligned}
\]
\(Y\) 是按起片次序取两个 \(Q_0\) 的差，再只给当前四片求条件均值。\(D_0\) 为给搭配时的二阶量。

**与短长后验相接。** 对 RP2–3 的实际四步差，
\[
 \boxed{\quad
 4v/\delta^2=8w/\delta^2+o_n(1)
            =8I/\delta^2+o_n(1)=V_0+o_n(1),\qquad
 B_* = 1/X_n(t)+o_n(1).
 \quad} \tag{RP18}
\]
说明误差。先除首根。由 [AC49–51](../physical-arc156/README.md)，在 \(A^2_{\rm pt}\) 下
\[
 \ell=(k/2)\log(K_{a+2}/K_a),\qquad
 \|h-(\ell-z'(t_k))\|_2=o_n(1),\qquad E|\ell|^4=O_n(1).
\]
这里由 AC50 的核二范界先换掉未居中的对数，再用 \(Z_{2a+2}/Z_{2a}=1+(2/k)z'(t_k)+O_n(k^{-2})\)。无需对裸核比求四阶矩。精确地 \(B=A(1+\delta h/2)/(1+\delta^2 E h^2/4)^{1/2}\)，乘法逐点。

将 \({\bf u}=(F,G,U,V)\) 作此展开，零阶为 \({\bf u}_0=(F_0,F_0,U_0,U_0)\)。一阶项 \(\delta{\bf u}_1\) 依次取相应零阶乘 \(\delta(\ell_{ij}-z'(t_k))/2\)，下标为 \(22,11,21,12\)。余项在四片积测度二范下为 \(o_n(\delta)\)，且 \(\int\|{\bf u}_1\|^4/\|{\bf u}_0\|^2=O_n(1)\)。函数
\[
 \Phi({\bf u})=(F^2-G^2+U^2-V^2)/\|{\bf u}\|
\]
在原点补零，全局 Lipschitz，在非零点二阶导数至多 \(C/\|{\bf u}\|\)。因此增量 \({\bf e}\) 的线性余项至多 \(C\|{\bf e}\|^2/\|{\bf u}_0\|\)，超过半径一半时直接用 Lipschitz。得到 \(\Phi({\bf u})/\delta=-\|{\bf u}_0\|Y/2+o_n(1)\) 于二范。换回 \(h\) 用条件收缩。由 \(v=\tfrac14\int\Phi^2\) 即得第一项。对任意固定 \(\epsilon>0\)，\(\{|r|>\epsilon\}\) 上 \(\|{\bf u}-{\bf u}_0\|\ge c_\epsilon\|{\bf u}_0\|\)，该集的 \(\|{\bf u}_0\|^2\) 积分为 \(O_{n,\epsilon}(\delta^2)\)。用上述四阶界和二范余项可在该集舍去 \(\Phi^2/\delta^2\) 的积分。其余点令 \(\epsilon\downarrow0\)，用 \(f(r)/r^2,g(r)/r^2\to1/2\)。最后 \(B_*\) 由两组振幅范数乘积的积分二范连续性给出。

### 4.2　不让坏搭配吞掉热容

由端点互换消交叉项，
\[
 \begin{gathered}
 V_0=\int\frac{F_0^2 D_+^2}{1+(U_0/F_0)^2},\qquad
 L_0=\int F_0U_0 D_+^2,\qquad
 D_0-V_0\le L_0/2,\qquad
 V_0\ge D_0(1+L_0/D_0)^{-2}.
 \tag{RP19}
 \end{gathered}
\]
用 \(x^2/(1+x^2)\le x/2\)，下端的 Jensen 同 RP6。只在 \(D_0>0\) 时取商。为估混合项，**先**在 RP17–19 用 \(\ell-z'(t_k)\) 替 \(h\)。这样定义的量加撇，\(D'_0-D_0,V'_0-V_0=o_n(1)\)，这里仅用配对律的二范和条件收缩。没有声称 \(L_0\) 也能如此替换。

积分掉另两片得
\[
 L'_0\le4\int A(A^3)(\ell-z'(t_k))^2
     =\frac4{X(t_k)}E_{P_{a,3a}}(\ell-z'(t_k))^2 ,
\]
中间括号内 \(A^3\) 是算子幂，\(P_{a,3a}=K_a K_{3a}/Z_{4a}\) 是两片密度。由 AC12、AC50–51，对每个固定 \(0<D<t/2\)，以整步逼近 \(Dk\)，在同一实表上
\[
 \boxed{\quad
 \limsup_{\rm orig} L'_0\le
 \frac4{X(t)}\left[
  \kappa(2t)+(z'(2t)-z'(t))^2+
  \frac{z(t-2D)+z(3t)-2z(2t)+2D z'(2t)}{2D^2}\right].
 \quad}\tag{RP20}
\]
右边省略层号。该界只读同一空间盒。混合搭配把有效时间从 \(t\) 换为 \(2t\)，还留下 \(1/X(t)\) 因子。

## 5　没有 S1 时的短时间窗

取 \(\mathcal D\) 为 \((1/2,1]\) 中的二进有理数。为简明，省去同一固定层号，置
\[
 \begin{aligned}
 \mathcal V(t)&=X(t)\liminf_{\rm orig} V_0
      =\liminf_{\rm orig} 8w/(\delta^2 B_*),\\
 M_*&=\max_{1/2\le t\le1}(t-1/2)^4\mathcal F(t),\qquad
 U_*=\sup_{t\in\mathcal D}(t-1/2)^4\mathcal V(t).
 \end{aligned}
\]
则
\[
 \boxed{\qquad 137^{-2}M_*\min(1,M_*)\le U_*\le2M_* .\qquad}
 \tag{RP21}
\]
上端由 RP17。证明下端时可设 \(M_*>0\)，先在实表上取 \(t\in\mathcal D\) 使 \((t-1/2)^4\mathcal F(t)\ge M_*/2\)，再取 \(D=(t-1/2)/4\)。这只是应用预先给定的逐时长界。\(X(s)\) 随 \(s\) 非增，故 \(s\in[t-2D,t]\) 时 \(\kappa(s)\le32\kappa(t)\)。对 \(t\le s\le2t\)，热概率之比 \(p_i(s)/p_i(t)\le K(t)/K(2t)\le\sqrt{X(t)}\)，其中 \(p_i(s)=e^{-sw_i}/K(s)\)。在 \(t\) 的均值处居中即有
\[
 \begin{aligned}
 \kappa(s)+(z'(s)-z'(t))^2&\le\sqrt{X(t)}\,\kappa(t),\\
 \Delta&=z(t)+z(3t)-2z(2t)
 =\log\!\left(1+\frac{\operatorname{Var}_{p(t)}(e^{-tw_i})}
                         {(K(2t)/K(t))^2}\right)
 \le\log(1+\mathcal F(t)).
 \tag{RP22}
 \end{aligned}
\]
末步用 \(e^{-tw}\) 在 \(w\ge0\) 上的 Lipschitz 常数 \(t\le1\)。RP20 分子等于 \(\Delta\) 加 \(z(t-2D)-z(t)+2Dz'(t)\) 和 \(2D(z'(2t)-z'(t))\)。第二项至多 \(64D^2\kappa(t)\)。对导数差，在 \([t,t+D]\) 付 \(D\sqrt{X(t)}\kappa(t)\)，余段付 \(\Delta/D\)，因为 \(\Delta\) 的三角积分在那里权至少 \(D\)。由此
\[
 \begin{aligned}
 \limsup_{\rm orig} L'_0/D'_0
 &\le 4/\sqrt{X(t)}+64/X(t)
          +3\log(1+\mathcal F(t))/(D^2\mathcal F(t))\\
 &\le 68+68/\sqrt{M_*}.
 \tag{RP23}
 \end{aligned}
\]
用 \(\log(1+y)\le\sqrt y\)，以及 \(D^4\mathcal F(t)\ge M_*/512\)。代回 RP19 给 RP21。窗口左端的权保证不把左边更窄的峰作为隐含常数。

### 5.1　送回长时长费用

这一步只需时长一。置 \(c_0=\log[K(1)/K(2)],\ F_1=\mathcal F(1)\)，\(p_i=p_i(1)\)。Jensen 给 \(-z'(1)\ge c_0\)。在方差中只留一份首根，得
\[
 e^{c_0}c_0^2\le F_1,\qquad
 V=X\operatorname{Var}_{p}(Xp_i)
      \le e^{2c_0}F_1\le(e+F_1)^2F_1 .
 \tag{RP24}
\]
第二项用 \(Xp_i=e^{c_0-w_i}\)。由 [TD10](../physical-thread162/README.md)，
\[
 2XJ\le(31/2)^2(1+\sqrt V)^{29}V,\qquad
 F_1\le16M_*\le16(137^2 U_*+137\sqrt{U_*}).
 \tag{RP25}
\]
因此在 §1 的同一历史上，
\[
 \boxed{\begin{aligned}
 X_nJ_n=O(1)&\ \Longleftrightarrow\ \mathcal F_n(1)=O(1)
                     \ \Longleftrightarrow\ U_{*,n}=O(1),\\
 \liminf_{N\to\infty}N^{-1}\sum_{n<N}\log(1+U_{*,n})=0
    &\ \Longrightarrow\ \text{严格有限初值及 }\inf_\xi\Delta_\xi>0 .
 \end{aligned}}\tag{RP26}
\]
反向有界性用 §1 的 (3)。第二行由 RP25 和前缀定理 (18)，因为 \(\log(1+XJ)\le C[\log(1+U_*)+\sqrt{\log(1+U_*)}]\)，平方根项再用 Cauchy。第二行可直接把 \(U_{*,n}\) 换成 \(\mathcal F_n(1)\)，此时用 RP24–25 第一项。

### 5.2　先有 S1 只取一个时长

取 \(t=1,\ D=1/8\)。S1 下由 RP20 和 §1 的紧段估计（仿射部分在分子中消去），
\[
 0\le2\mathcal F_n(1)-\mathcal V_n(1)\le C/X_n .
 \tag{RP27}
\]
即使 \(X_n\) 有界，若 \(\mathcal F_n(1)\ge\epsilon>0\)，RP19 和 RP20 给
\(\mathcal V_n(1)\ge2\mathcal F_n(1)/(1+C/(\epsilon X_n))^2\)。故
\[
 \boxed{\quad X_nJ_n=O(1),\quad\liminf_n\mathcal V_n(1)=0
    \quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0,\quad b_n\to0 .\quad}
 \tag{RP28}
\]
确实沿同一列 \(F_1\to0\)，由 RP24–25 及 §1 得严格初值，再用 ZM14。逆向若有严格初值，正紧段上指数小的热尾用更早正时间支付两次导数，得到 \(U_{*,n}\to0\)。RP28 的后验只问起片位和搭配位的各自条件均值。没有给出对**单独** \(\mathcal V_n(1)\) 有界反推 S1 的无条件断言。

**有限盒读数。** 再由 RP24，\(A=K(1)\le X,\ D_W=K(1)-K(2)\) 满足
\[
 A^2D_W=A^3(1-e^{-c_0})\le X^3\sqrt{\mathcal F(1)} .
\]
RP15 的 \(\rho\) 有极限 \(1/X\)。由 [W5 第二行](../physical-weak116/README.md) 的联合有理缝、斜频率及原相输入，单个固定物理层有
\[
 \boxed{\quad
  \lim_{\rm orig}\frac{4H}{\delta^2}\le
    2^{-138}(\lim_{\rm orig}\rho)^7
    \quad\Longrightarrow\quad
    u_n\Delta_\xi\ge3/2^{21}\quad\text{对所有指定支撑相} .
 \quad}\tag{RP29}
\]
极限先于数值判定。七次幂可用七次独立试验，§7 给出从有限步计算取得正确方向的两侧。这里虽无显式相除，小搭配率仍要求相应的小误差。

## 6　把后验上端换成有限逐边回返

以下在有限 Wilson 格上作。所需起点为各自周期的普通平衡场，彼此独立。未知的各圆裸分部函数、给墙的配对概率、任意带的条件积分都不用输入。

### 6.1　可见墙和置换位置

把实际观察到的有序墙边记成 \(W\)，其余自由边为 \(z\)。附加位置 \(j\) 在一条路径或一个环上，总共 \(N\) 个位置。位置 \(j\) 以置换 \(\pi_j\) 将 \(W\) 还原为原作用的真实墙边，内场 \(z\) 不换名。令 \(\mathscr E\) 为要读符号的端点集。四种选择如下，\(V_s\) 是空间格点数。

| 试验 | 端点表示 | 相邻位置如何前进 |
|---|---|---|
| 给搭配，问起片 | 两端是同时不换和同时交换左右两组，符号 \(J_0=\pm1\) | 两组共 \(6V_s\) 次同位置跨圆换边 |
| 给起片来源，问搭配 | 两端是末片不换和交换，符号 \(C_0=\pm1\) | \(3V_s\) 次同位置跨圆换边 |
| 两端各自打乱 | 环上四角依次为 \(++,+-,--,-+\) | 每段变一组，\(3V_s\) 次同位置跨圆换边 |
| 一只圆的一张片平移 | 不平移和按给定 \(g\) 平移，符号 \(J_0=\pm1\) | 沿纵轴用相邻换边实现每条边列的循环置换 |

环上 \(J_0\) 取第一位，\(C_0\) 取两位的乘积。第四行只需 \(N\le 1+3V_s L_x\)，\(L_x\) 为纵轴格点数。恒等平移也保留两个位置，可作一次空换。观察中总含另一张对径片。置换仅换同取向的 \(SU(2)\) 链变量，平移的逆由如何定义所见的 \(W\) 决定。每次交换至多两根相邻或两圆同位置的边。部分换完的墙无需满足平移或规协变，积分始终用原边积 Haar。

以完整 Wilson 作用和 \(\mathcal S\) 定义联合律
\[
 d\Pi(j,W,z)=\frac{1}{N\mathcal Z}
            e^{-\mathcal S(\pi_j W,z)}dW\,dz,\qquad
 \mathcal Z=\prod_{\text{所用圆}}\operatorname{Tr}T_{\rm bare}^{\,\text{圆周步数}} .
 \tag{RP30}
\]
每一位置积分恰为 \(1/N\)，因为 \(W\mapsto\pi_j W\) 保持积 Haar。端点律 \(\Pi_{\mathscr E}\) 只需先抽真实普通场，再均匀选端点并反向换名。条件于 \(W\) 后端点概率通常不均匀。前三行取相应的后验时，积分自由边恰给 RP2 或给第一个符号、第二个符号后的两个候选。

固定 \(W\)。一步以 \(1/2\) 保持，以 \(1/4\) 均匀选一根自由边按原单边热浴更新，以 \(1/4\) 在位置上等概率提议前后一步并按作用差作 Metropolis，越界保持。一步位置接受率至少 \(e^{-24\beta}\)，因每根改动边最多涉及六张面。记 \(P\) 为该可逆核。取下一次进入 \(\mathscr E\) 的时刻 \(\tau\ge1\)，允许一次保持立即返回。端点核记为 \(P_e\)。由逐路反读，\(P_e\) 对给定 \(W\) 的端点平衡律可逆。对普通平衡起点，
\[
 \boxed{\qquad E_{\Pi_{\mathscr E}}\tau=N/|\mathscr E|,\qquad
   E_{\Pi_{\mathscr E}}\,[\text{\(m\) 次回返的总步数}]
                  =mN/|\mathscr E| .\qquad}\tag{RP31}
\]
给定 \(W\) 时平均首返为 \(1/\Pi(\mathscr E\mid W)\)。可从端点出发，把首次返回前在内部的每一步占据律相加。内部限制核的幂趋零，因为在固定格上沿至多 \(N\) 步的路以共同正概率抵达端点。用平衡方程求和得内部的平衡质量除以端点质量，再加出发的一步即得。按端点所见的 \(W\) 律积分后，\(\Pi(\mathscr E\mid W)\) 消去，才得到 RP31。该式不保证到达**另一端**所需的时间。

### 6.2　任意有限次的方向

取任一端点符号 \(J_0\)，可为上表的 \(C_0\)。记 \(r_0=E_{\Pi_{\mathscr E}}[J_0\mid W]\)。从**同一个**端点整场出发，独立作 \(T_0\) 条路径，每条取第 \(m\) 次回返处的符号 \(J_i\)。令
\[
 \bar J=T_0^{-1}\sum_i J_i,\qquad
 A_{m,T_0}=f(\bar J),\qquad
 B_{m,T_0}=\frac{T_0\bar J^2-1}{T_0-1}\quad(T_0\ge2).
\]
若合计步数超过预置整数 \(L\)，两项均报一。可取 \(L=\infty\)。则
\[
 \boxed{\begin{aligned}
 E A_{m,T_0}&\ge E f(r_0),&
 1-E A_{m,T_0}&\le E\sqrt{1-r_0^2},\\
 E B_{m,T_0}&\ge E r_0^2,&
 \Pr\{\text{封顶}\}&\le \epsilon_L:=T_0mN/(L|\mathscr E|).
 \end{aligned}}\tag{RP32}
\]
首行用条件 Jensen。无封顶时，条件于出发整场，异路两两乘积均值为 \((P_e^m J_0)^2\)，平均全部异路对即 \(B_{m,T_0}\)。再给 \(W\) 平均并用平稳性即证。该统计量可为负，取值在 \([-1/(T_0-1),1]\)。单独把负项裁为零会损失下节的无偏异路公式。封顶只抬高两项，上端由 RP31 和 Markov 给出。第一行也可以对 \(g\) 或其他凸损失使用相同的 Jensen。

### 6.3　为何有限回返能逼近所需的方向

给一组很慢的显式次数。记自由边数为 \(d_f\)，在下式对每一试验单取其数值，
\[
 B_{\rm osc}=144\beta V_s,\qquad
 \gamma=\frac{e^{-4 B_{\rm osc}}}{64}
          \min\{N^{-2},\,d_f^{-2}e^{-1024\beta V_s}\}.
 \tag{RP33}
\]
则对任意给定的 \(W\)，\(P_e\) 的谱隙至少 \(\gamma\)，且 \(P_e\) 懒惰。证明如下。

* 与位置均匀、自由场按零位置条件律的乘积参考比较。四张墙合计至多 \(12V_s\) 根边，受动面的作用振幅合计至多 \(B_{\rm osc}\)，故密度比介于 \(e^{\pm2B_{\rm osc}}\)。自由边更新的 Dirichlet 型可写成对去掉一根边后的所有预测函数求最小平方误差，位置更新的相邻边流由两点密度的较小者给出。两项都至少是乘积参考相应项的 \(e^{-2B_{\rm osc}}\) 倍，方差至多多付 \(e^{2B_{\rm osc}}\)。
* 参考自由场用 [TD30](../physical-thread162/README.md) 取无筛选的逐时间层比较。对一只圆或两只不同时长圆，可逐圆排，再在各圆内逐层排。任一前缀的受动面只在当前圆的分界和回绕层内，固定墙当作常量，单边条件密度介于 \(e^{\pm12\beta}\)。故隙至少 \(d_f^{-2}e^{-1000\beta V_s-24\beta}\)。参考位置的路径或环由任意两点差沿路径求和并用 Cauchy 给隙至少 \(1/(4N^2)\)。乘积方差分解并留两项更新概率即足以给 RP33。
* 对端点函数作内部首次命中值的条件平均延拓。内部 \(I-P\) 项为零，端点为 \(I-P_e\)，故延拓的 Dirichlet 型恰为端点型乘 \(\Pi(\mathscr E\mid W)\)。延拓方差至少是端点方差乘该质量。所以端点隙不减。一步保持保证端点核也至少一半保持。

于是 \(\|P_e^m J_0-r_0\|_2\le e^{-m\gamma}\)，并有
\[
 \begin{aligned}
 0\le E A_{m,T_0}-E f(r_0)
       &\le \sqrt2 e^{-m\gamma/2}+2\sqrt{2/T_0}+\epsilon_L,\\
 0\le E B_{m,T_0}-E r_0^2
       &\le e^{-2m\gamma}+2\epsilon_L .
 \tag{RP34}
 \end{aligned}
\]
用 \(|f(x)-f(y)|\le\sqrt{2|x-y|}\)。对独立符号的经验正率 \(\hat p\) 和真正率 \(p\)，有 \(E(\sqrt{\hat p}-\sqrt p)^2\le(1-p)/T_0\)，补事件同理，故乘积 \(2\sqrt{\hat p(1-\hat p)}\) 的平均误差至多 \(2\sqrt{2/T_0}\)。端点退化时直接成立。以上从未假设每条路径已经混合。指数因子和 [TD35–49b](../physical-thread162/README.md) 的近邻辨认阻碍相容。快到达某端和快失去原端符号是不同问题。

## 7　四步差的费用和带号检验

### 7.1　先用给定起点的独立回返

以下讨论固定 \(n,t\) 上格距趋零时的二阶误差。短长差四步时，下述两种起片后验 \(r_0\) 分别对应有搭配和无搭配，统一有
\[
 E r_0^4=O_n(\delta^4),\qquad
 2M/\delta^2=\kappa_n(t)+o_n(1),\qquad
 4v/\delta^2=V_0+o_n(1).
 \tag{RP35}
\]
证明首式只需有搭配情形，另一项用条件 Jensen。令 \({\bf u}=(F,G)\)，\({\bf u}_0=(F_0,F_0)\)。RP18 的展开在此给
\({\bf u}-{\bf u}_0=\delta{\bf u}_1+{\bf e}\)，其中 \(\int\|{\bf u}_1\|^4/\|{\bf u}_0\|^2=O_n(1)\)，这次保留 \(\|{\bf e}\|_2=O_n(\delta^2)\)。后者直接用 AC50 的 \(O_n(k^{-1})\) 和**格上** \(z'(t_k)\)，不用估计到实表的收敛率。逐点设 \(R=\|{\bf u}-{\bf u}_0\|\)，则
\[
 \|{\bf u}\|^2 r_0^4\le C\min(R^2,R^4/\|{\bf u}_0\|^2).
\]
在 \(R<\|{\bf u}_0\|/2\) 用分子平方差，余点用 \(|r_0|\le1\)。若 \(\|{\bf e}\|\ge R/2\) 则取第一上端，否则取第二上端，积分即得首式。由 \(0\le f(s)-s^2/2\le s^4/2\) 及 RP15 得第二式，末式同 RP18。

取 \(T_0\ge\delta^{-2}\)，\(e^{-m\gamma}\le\delta^2\)，\(\epsilon_L\le\delta^4\)。则
\[
  E B_{m,T_0}=E r_0^2+O(\delta^4),\qquad
  E(B_{m,T_0}/\delta^2)^2=O_n(1).
 \tag{RP36}
\]
确实 \(|P_e^m J_0-r_0|\le2\)，二范上端给四阶矩 \(O(\delta^4)\)，再用 RP35。给出发整场后，\(\bar J\) 减其均值的四阶矩至多 \(C/T_0^2\)，展开独立和即得。结合 \(1/(T_0-1)=O(\delta^2)\) 与封顶概率即可。故在上述慢混合保障下，常数阶外部独立平衡起点数已足以在固定物理层给固定加性精度及固定成功率，常数可依赖该层、精度和时长。RP33中的指数代价仍在。

仅把同一个给定输入上的后验当作未知硬币，其均值为零或 \(\delta\)。要以固定小错误率区分这两种情形已需 \(\Omega(\delta^{-2})\) 次独立调用。相对公平硬币，\(m\) 次样本的似然比二阶矩为 \((1+\delta^2)^m\)，总变差至多 \(\tfrac12\sqrt{(1+\delta^2)^m-1}\)。这只说明独立条件符号模型的限制。

### 7.2　不先算商

对上表第一、二行分别用 \(B^{\rm time}\) 和 \(A^{\rm pair}\)，同一对普通场可复用，随机位置及各自回返另抽。令 \(C\ge0\) 为要验证的常数。由 RP32 和 RP35，
\[
 \boxed{\quad
 \limsup_{\rm orig}
   E[2 B^{\rm time}/\delta^2+C A^{\rm pair}-C]\le0
       \quad\Longrightarrow\quad \mathcal F_n(t)\le C .
 \quad}\tag{RP37}
\]
因为左边至少是 \(\kappa_n(t)-C/X_n(t)\)。对上表第三行，令 \(B^{\rm time},A^{\rm pair}\) 分别读该行的两种符号，两者连路径都可共用。则
\[
 \boxed{\quad
 \liminf_{\rm orig}
   E[4 B^{\rm time}/\delta^2+C A^{\rm pair}-C]\le0
      \quad\Longrightarrow\quad \mathcal V_n(t)\le C .
 \quad}\tag{RP38}
\]
此处 \(B_*\to1/X_n(t)\) 用 RP18。用 RP34–36 取有限步数、份数和封顶使误差趋零，就有两式的反向。任意有限预算均保留充分方向。若要每格在 \([0,1]\) 量级上作有界比较，可同乘 \(\delta^2\)。若保留原尺度，RP36 给二阶控制。把 RP37 用于 RP29 时，改为把 \(C(1-A^{\rm pair})\) 换成 \(2^{-138}\prod_{j=1}^7(1-A^{\rm pair}_j)\)，七项要独立。只需在固定层检验一次左侧上极限非正。

在 \(1,32\) 两只固定比例圆上也有更简单的版本，只用第三行。把 RP32 中的 \(A\) 分别应用于两个符号，直接检验
\[
 \liminf_{\rm orig}
 E[A^{\rm time}+C A^{\rm pair}-C]\le0
       \quad\Longrightarrow\quad R_n\le C .
 \tag{RP39}
\]
同样可取渐趋精确的有限预算使反向成立。RP37–39 没有未知配分常数或样本均值之商。其余量随 \(1/X\) 缩小时，验证符号仍须相应的精度。一个训练出的分类器猜不中、一次运行的符号或在有限格上得到的上端，均不自动控制 \({\rm orig}\)。

## 8　纵标记只辨认一次固定平移

本节严格沿 [FI34–35](../physical-field129/README.md)、[TW32–33](../physical-twist151/README.md)、[TD20–21](../physical-thread162/README.md) 的同表标记分支、参考热和及有限纵长比较。保留 [K42](../physical-cone110/EUCLIDEAN.md) 的欧氏锥。每个同表前缀取自原物理层 \(n\)，外层记 \(\lim_{\rm 同表}\) 或相应上、下极限。先固定形状、各个整倍和有限平移群，再取 \({\rm orig}\)，继而沿同表。只有最后才放大辅助整数 \(r\)。不先在一个有限格上送 \(r\) 趋于无穷。

固定 \(Z>0,\ Y\ge7Z,\ \rho_0=100/121,\ a_*=2^{-256}(1-\rho_0)^{32}\)，令 \(t_0=Y\log2/32<\rho_0Y/6\)，\(4\mid k,\ k a_{\rm tab}\to t_0\)。本节临时以 \(t_0\) 作热时间单位，\(p_i=\lambda_i(T)^k,\ K_r=\sum_i p_i^r\)，首根已除。此处 \(K_r\) 仅在本节指普通热迹。\(X_r=K_r^2/K_{2r}\)。

### 8.1　参考热和

在一只 \(rk\) 步普通圆上，留相距 \(rk/2\) 的两张片，公平地在第一张片上作或不作已知平移 \(g\)。只问这个符号，记后验 \(r_g\)。若 \(V_g\) 是相应酉算子，
\[
 \boxed{\quad h_r(g)=E f(r_g)=1-\frac{\operatorname{Tr}V_g T^{rk}}{K_r}
       =\frac{\sum_i(1-\cos\theta_i(g))p_i^r}{K_r} .\quad}
 \tag{RP40}
\]
因为两密度开根后恰为 \(T^{rk/2}(x,y)/\sqrt{K_r}\) 及它的一端平移。内积即平移迹比，实核给出实数。以 RP32 第四种置换试验的 \(A_{m,T_0}\) 记为 \(A^{g}_r\)，有 \(E A^{g}_r\ge h_r(g)\)。参考盒的平移可逐轴作，路径长度相加即可。

在 \((Y/6,Y/6,Z)\) 上取全有限三维平移均匀平均，\(r=1\)，平移同时告诉观察者，记得到的量为 \(A^{\rm av}_1\)。平移谱平均准确选出三维标记非零。另用同盒两只 \(k\) 步圆给起片来源，测搭配，记 RP32 的统计量为 \(A^{\rm pair}_1\)。因此
\[
 E A^{\rm av}_1\ge \sum_{\mathbf m\ne0}p_i/K_1,\qquad
 1-E A^{\rm pair}_1\le 1/X_1\le1/K_1 .
\]
同表的 S1 紧盒输入给 \(K_1=O(n+1)\)，因为 \(h_n\asymp X_n,\ |h_{n+1}-h_n|\le C\)。任一有限 \(F>0\) 满足
\[
 \boxed{\quad
 \liminf_{\rm 同表}\liminf_{\rm orig}(n+1)
      E[A^{\rm av}_1+F A^{\rm pair}_1-F]\le0
 \quad} \tag{RP41}
\]
即可给 TD20 所需参考热和上端。只须沿实现下极限的子列把正误差乘 \(K_1\)，固定有限份真非零标记在充分细格上仍非零，再穷尽。首指数在所引同表分支趋于零，归零热和随时间不增，故已支付 \(\rho_0Y/6\)。也可沿用任何已证的参考上端。这里的系数 \(n+1\) 取原物理层号，不能径换成任意稀疏子列中的次序。

### 8.2　目标盒的相邻两周期

选整数 \(j\ge0,\ j+1>31\log(F/a_*)\)，固定有限 \(x\ge4\cdot6^jY\)。在 \((x,Y,Z)\) 上选一次**固定平移** \(g\)，沿纵轴移 \(x/d\)，\(d\) 取大于 \(16x/(\pi Y)\) 的固定二次幂，真实纵长格数取 \(d\) 的整倍。记
\[
 \begin{gathered}
 \omega_i=1-\cos(2\pi m_{xi}/d),\qquad
 \omega_*=1-\cos(2\pi/d),\qquad
 Q=\max_{\omega_i>0}p_i,\qquad
 \mathfrak q=\limsup_{\rm 同表}\limsup_{\rm orig}Q,\\
 a_r=\sum_i\omega_i p_i^r,\qquad h_r=h_r(g)=a_r/K_r .
 \end{gathered}
\]
空集的最大值取零。所有 \(m_x\not\equiv0\bmod d\) 的权都至少 \(\omega_*>0\)。保留全部其余标记、电扇区和重数。只用固定分母的真实缝，故 \({\rm orig}\) 后 \(a_1\) 受同盒 [第 107 轮 (3)](../../2026-12-14/physical-mark107/README.md) 的两倍非零标记热和上控。特别存在 \(C_0\ge2\) 独立于 \(r,n\)，使 \(a_1\le C_0\) 按充分晚的两层限序成立。

对 \(r\ge2,\ Q>0\)，正矩对数凸给
\[
 \boxed{\quad
 \left(\frac{\omega_*}{a_1}\right)^{1/(r-1)} Q^{r/(r-1)}
 \ \le\ \frac{a_{r+1}}{a_r}\ \le\ \frac{h_{r+1}}{h_r}\
 \le\ Q\,\frac{K_r}{K_{r+1}} .
 \quad}\tag{RP42}
\]
首项用 \(a_{r+1}/a_r\ge(a_r/a_1)^{1/(r-1)},\ a_r\ge\omega_*Q^r\)。给阈值作充分检验，只需要左边。右边用来核查必要精度。

对最后的热迹比，存在与 \(r\) 无关的 \(C_1\)，使
\[
 \limsup_{\rm 同表}\limsup_{\rm orig} K_r/K_{r+1}
       \le \exp((C_1+\log r)/r).
 \tag{RP43}
\]
这里用 §1 的紧盒一阶导数界及该分支的首指数趋零。确实在每一 \({\rm orig}\) 后，若表的未归零首指数为 \(b'_n\)（已乘 \(t_0\)），则 \(-(\log K)'(1)\le b'_n+C_1/K_1\)，\(b'_n\to0\)。若 \(K_1>r\)，由对数凸性直接付此价。若 \(K_1\le r\)，则
\(\log(K_r/K_{r+1})\le r^{-1}\log(K_1/K_{r+1})\le(\log r)/r\)。
没有用 \(K_1=O(1)\) 或先删去大批零标记根。

**不用估计小商。** 对短周期 \(r\) 取任何下端 \(L_r\) 使 \(E L_r\le h_r\)。可直接从该周期的 \(A^g_r\) 扣去 RP34 第一行的确定误差。另一读法是用任意只看两片及额外独立随机数的有界函数 \(l\)，取 \(L_r=J_0 l+1-\sqrt{1+l^2}\)。给两片平均后由 \(sl+1-\sqrt{1+l^2}\le f(s)\) 即证。此读法可以只用一个已知平移判别器，它不能看隐藏的真实排列。上端 \(A^g_{r+1}\) 在较长周期另取一只普通圆。令
\[
 \sigma_r=\inf\left\{c\ge0:\ 
 \limsup_{\rm 同表}\limsup_{\rm orig}
     (n+1) E[A^g_{r+1}-c L_r]\le0\right\}.
\]
空集取 \(+\infty\)。定义中固定一组试验预算。对任何合格的 \(c\) 都有
\[
 \boxed{\qquad
 \mathfrak q\le (C_0/\omega_*)^{1/r}c^{\,1-1/r}.
 \qquad}\tag{RP44}
\]
若 \(\mathfrak q>0\)，沿实现它的列，固定 \(r\) 有
\((n+1)h_r\ge(n+1)\omega_*Q^r/K_r\ge c_r>0\)。
故此列的 \(h_{r+1}/h_r\) 上极限至多为 \(c\)，由 RP42 即得。若 \(\mathfrak q=0\) 直接成立。这一步取极限时只须沿该列有余量，不要求每个大层上都有可见的标记概率。允许两只试验都用有限步数。取预算随有限格增长使 RP34 误差在每个固定物理层趋零，则还得到
\[
 \boxed{\quad
 (\omega_*/C_0)^{1/(r-1)}\mathfrak q^{\,r/(r-1)}
 \le\sigma_r\le e^{(C_1+\log r)/r}\mathfrak q,\qquad
 |\sigma_r-\mathfrak q|=O((1+\log r)/r).
 \quad}\tag{RP45}
\]
右侧由 RP42–43 对每个严格更大的 \(c\) 应用，\(Q=0\) 时两热亏量都为零。左侧改写 RP44。加性误差用 \(q|\log q|\le1/e\) 于 \(0<q\le1\)。因此**一个固定平移、相邻两周期的带号比较**可以替代在高秩处估算平移亏量和搭配率的商。代价是比较小量时仍须控制 \(o(1/(n+1))\) 误差，或直接证明带号不等式。若只求充分性，RP44、下式第一项和第二项均不用 RP43 的逆向估计。

### 8.3　两个充分入口和次序反查

在 RP41 或所引其它参考上端下，以下任一条件足够。第一条用一个固定整数 \(r\ge2\) 的合格 \(c\)，第二条允许沿一列 \(r\) 检验，
\[
 \boxed{\begin{gathered}
 (C_0/\omega_*)c^{r-1}\le 2^{-r}
 \qquad\text{或}\qquad
       \liminf_{r\to\infty}\sigma_r\le1/2,\\
 \Longrightarrow\quad
 Ye_*(x,Y,Z)\ge32,\qquad
 m_G(Z)\ge\frac{\min(c_*,32\log2)}{6^jY}>0 .
 \end{gathered}}\tag{RP46}
\]
由 RP44，两者都给 \(\mathfrak q\le1/2\)。固定一份纵整数不被 \(d\) 整除的极限副本，保留其余标记再过限，因首指数趋零，\(-\log(1/2)/t_0=32/Y\)。对被 \(d\) 整除且非零的纵整数，K42 已给 \(2\pi d/x>32/Y\)。随即用 FI35。这一分支的 \(m_G\) 只约束三维标记向量非零的根。没有对三维全零动量支给出下端。若不调用 K42，可对每个固定 \(d=2^l,\ l\ge1\) 分别验证 \(\mathfrak q_d\le1/2\)，任一固定非零纵整数终会被检测到。

漏掉 \(n+1\) 的精度会怎样？以 \(n\) 份不动的单位根和一份有标记的根 \(q\in(1/2,1)\) 为例，\(h_r=\omega q^r/(n+q^r)\)。对每个固定 \(r\)，两项均趋零，未放大的带号上极限对 \(c=0\) 都通过。实际相邻比趋 \(q\)。可用 \(n-1\) 个单点和一个二点块，平移在二点上互换，取 \(d\) 为偶数，二点块两根为 \(1,q\)。加趋零的全局常投影混合即可给严格正核。此为单截面的重数反查。若把 \(r\to\infty\) 放在固定格的前面，或让 \(r\) 与原格距无控制地同走，就不再是 RP44 的检验。

## 9　可以只抽一个时长，只验一份平均

RP21 不要求预先知道热容峰的位置。还能消掉该式对时长的上确界。以下**先把各时长放在同一个期望里**，不需要每个时长的带号比较分别成立，也无需逐时长除以搭配率。

在固定标准截面的每一张原格上，均匀选 \(1/2<t\le1\) 内的真实时长 \(t=2a/k\)，其中 \(a\) 取偶整数。只抽该周期和多四步的普通圆，各一只。两端独立打乱，按 RP2 读两个符号。写 \(E_t\) 为这次选时长的平均，\(u=t-1/2\)，在实表上记 \(d\nu=2dt\) 于 \((1/2,1]\)。置
\[
 \begin{aligned}
 \bar v_n&=\liminf_{\rm orig} E_t[4u^4 v/\delta^2]
          =\liminf_{\rm orig} E_t[8u^4 w/\delta^2],\\
 \bar B_n&=\lim_{\rm orig} E_t B_*=\int\frac{d\nu(t)}{X_n(t)},\qquad
 \mathcal R_n=\bar v_n/\bar B_n,\\
 P(t)&=X_n(1)u^4\kappa_n(t),\qquad N_*=\int P(t)\,d\nu(t).
 \tag{RP47}
 \end{aligned}
\]
第一行用 RP35 在正紧段上的同一估计，第二行用 RP18 或振幅的二范连续性。此处只用固定层上紧段的迹及 AC50 一致上端。下文省略层号，写 \(X_1=X(1)\)。

**平均下端。** 有
\[
 \boxed{\qquad
 \frac{N_*\min(1,N_*)}{11000}\le X_1\bar v_n\le2N_*,
 \qquad X_1\bar v_n\le\mathcal R_n .
 \qquad}\tag{RP48}
\]
右边因 \(X(t)\ge X_1\)，中间上端来自 RP17–18。证明第一项可设 \(N_*>0\)，故热谱不平凡，整个正紧段 \(\kappa(t)>0\)。取 \(D=u/4\)。在 RP20 中保留较早时刻的积分，改用
\[
 z(t-2D)-z(t)+2Dz'(t)\le 2D\int_{t-2D}^t\kappa(s)\,ds .
\]
其余各项仍按 RP22 和 RP23 之前的导数差估计。用 \(F=\mathcal F(t)=X(t)\kappa(t)\)，可取下式右边作 \(\limsup_{\rm orig}L'_0/D'_0\) 的上端，
\[
 \begin{aligned}
 &4/\sqrt{X(t)}+\frac{3\log(1+F)}{D^2F}
             +\frac{2}{D F}\int_{t-2D}^t\kappa(s)\,ds\\
 &\hspace{14mm}\le R(t):=4+\frac{48}{\sqrt{P(t)}}+
                  \frac{128}{P(t)}\mathcal H P(t),\qquad
 \mathcal H P(t)=\frac1u\int_{u/2}^u P(1/2+s)\,ds .
 \tag{RP49}
 \end{aligned}
\]
这里 \(u^4F\ge P(t)\)，较早半段的四次权至多损失十六。交换积分给
\(\int\mathcal H P\,d\nu\le(\log2)N_*\)，因为给定 \(s\) 后 \(u\) 介于 \(s\) 和 \(2s\) 之间。由 RP19 和 Jensen，
\[
 X_1\bar v_n
   \ge 2\int \frac{P(t)}{(1+R(t))^2}\,d\nu(t)
   \ge \frac{2N_*}{(5+128\log2+48/\sqrt{N_*})^2}.
 \tag{RP50}
\]
第二步以 \(P\,d\nu/N_*\) 作概率，\(\int\sqrt P\,d\nu\le\sqrt{N_*}\)。第一步可先限制 \(u\ge\eta>0\)，此时 RP18–20 的近似在所用参数上都在固定正紧段，\(D\) 取最近的相容整步。连续下端作格上求和再取原限，最后按非负性令 \(\eta\downarrow0\)。故不需要不可数多个后验的共同点态极限。RP50 蕴含 RP48。

**从平均恢复时长一。** 记 \(F_1=\mathcal F(1)\)，\(m_s=-z'(s)\)。由首根方差项，
\(F_1\ge X_1 m_1^2/K(1)\ge m_1^2\)。又
\[
 m_s\le m_1+128N_*/X_1\qquad(3/4\le s\le1).
\]
令 \(\ell_*=(4+m_1+128 N_*/X_1)^{-1}\)。对 \(1-\ell_*\le s\le1\)，有 \(z(s)-z(1)\le1\)，故 \(p_i(1)\le e p_i(s)\)，在 \(m_s\) 处居中给 \(\kappa(1)\le e\kappa(s)\)。在这段积分，得到
\[
 \boxed{\quad
 F_1\le128 e N_* (4+\sqrt{F_1}+128N_*)
 \ \Longrightarrow\
 F_1\le 256 e N_*(4+128N_*)+(128 e)^2N_*^2 .
 \quad}\tag{RP51}
\]
这样允许 \(t=1\) 附近出现非常窄的峰。宽度只由本层的积分和首根决定。

结合 RP24–26，有
\[
 \boxed{\begin{aligned}
 \mathcal R_n=O(1)&\ \Longleftrightarrow\ X_n J_n=O(1),\\
 \liminf_N N^{-1}\sum_{n<N}\log(1+\mathcal R_n)=0
    &\ \Longrightarrow\ \text{严格有限初值},\quad b_n\to0,\quad
                 \inf_\xi\Delta_\xi>0 .
 \end{aligned}}\tag{RP52}
\]
反向有界性用 §1 给 \(X_n(t)\asymp X_n\) 和 \(\kappa_n(t)=O(1/X_n)\)。第二行用 \(N_*\le 11000\mathcal R_n+\sqrt{11000\mathcal R_n}\) 及 RP51 的多项式界，故与 RP26 相同的对数平均论证可用。也可用 \(\mathcal R_n=O(1),\ \liminf_n\mathcal R_n=0\) 代替第二行前件。

**一份平均的操作。** 在 §6 第三行的环上，起片位置读 \(B^{\rm time}\)，直交搭配读 \(A^{\rm pair}\)。给定同一随机时长和同一端点整场，连 \(T_0\) 条回返路径也可共用。任意有限预算均有
\[
 \boxed{\quad
  \liminf_{\rm orig} E\!\left[
     \frac{4(t-1/2)^4}{\delta^2}B^{\rm time}
           +C A^{\rm pair}-C\right]\le0
           \quad\Longrightarrow\quad \mathcal R_n\le C .
 \quad}\tag{RP53}
\]
这里的 \(E\) 包括时长、普通场、打乱、回返和封顶。RP32、RP47 即证。按 RP34–36 取有限预算，按各时长自己的 \(N,\gamma\) 付费，误差在固定物理层上一致趋零，反向亦成立。特别可以在每层只验同一个数的上端，再用 RP52。其系数显式，不含热秩、未知配分或任何原边的导数。这个充分检验仍要求两只普通平衡起点和小尺度的带号平均上界。

## 10　只问起片位，不除热秩，最长只多四步

在标准截面固定一层。均匀取 \(1/4<t\le1\) 中 \(t=2a/k\) 的实际格点，\(a\) 为偶整数。两只普通圆分别有 \(2a,2a+4\) 步。保留各自独立打乱的起片和末片，**只问哪张起片来自短圆**，记其后验均方为 \(v\)，如 RP2–3。每次只抽一个时长。记
\[
 W_n=\liminf_{\rm orig}E_t[4v/\delta^2],\qquad \delta=4/k .
\]
没有给搭配位，没有 \(X_n\) 或未知配分作分母。在 §1 和下列三角比较、换轴及前缀输入下，
\[
 \boxed{\quad
 \left[W_n\to0,\quad
 \liminf_{N\to\infty}\frac1{\log N}\sum_{n<N}W_n=0\right]
 \ \Longleftrightarrow\ \text{同表严格有限初值}
 \ \Longrightarrow\ b_n\to0,\quad\inf_\xi\Delta_\xi>0 .
 \quad}\tag{RP54}
\]
前件例如可用 \(\sum_{2^j\le n<2^{j+1}} W_n\to0\)，也允许个别层上 \(nW_n\) 无界。必要性从**严格初值**出发。不预设 S1、热秩增长、真空重数或非零标记热和上端。RP61–62 将上式的后验换成一条普通起步的有限回返路径。

### 10.1　将早时刻的误差吸收，得到线性估计

这一段对两个窗口一起证明。令 \(A=1\) 或 \(32\)，在 \(1/4<t\le A\) 均匀抽时长，定义相应的 \(W_n^{(A)}\)，故 \(W_n=W_n^{(1)}\)。实表上 \(u=t-1/4,\ D=u/4,\ d\nu_A=dt/(A-1/4)\)。与 §9 的左端不同。置
\[
 H\kappa(t)=\frac1u\int_{u/2}^u\kappa(1/4+s)\,ds .
\]
则
\[
 \boxed{\qquad
 \int u^4\kappa(t)\,d\nu_A(t)\le C_A W_n^{(A)},\qquad
 C_A=\left[261(A-1/4)^2+48 A^2\right]^2 .
 \qquad}\tag{RP55}
\]
特别 \(C_1<2^{16},\ C_{32}<2^{37}\)。仍写 \(F=X(t)\kappa(t)\)。将 RP49 的 \(\log(1+F)\) 改为 RP22 证明中实际得到的 \(\log(1+t^2 F)\le A^2 F\)。RP20 给
\[
 \limsup_{\rm orig} L'_0/D'_0
 \le 4+\frac{48 A^2}{u^2}+
                 \frac{8H\kappa(t)}{\kappa(t)} .
\]
这里用 \(X(t)\ge1\)。谱退化使 \(\kappa\equiv0\) 时 RP55 直接成立。其余情形，RP19 给出 \(4v/\delta^2\) 的连续下端
\[
 B(t)=\frac{2\kappa(t)}
   {(5+48 A^2/u^2+8H\kappa(t)/\kappa(t))^2},\qquad
 W_n^{(A)}\ge\int B(t)\,d\nu_A(t).
\]
求和方向同 RP50，先在 \(u\ge\eta>0\) 上取紧段，再令 \(\eta\downarrow0\)。若 \(8H\kappa(t)/\kappa(t)\le256\)，则 \(u^4\kappa(t)\le C_A B(t)/2\)。若超过 \(256\)，则 \(\kappa(t)\le H\kappa(t)/32\)。将两项上端相加后积分，由
\[
 \int u^4 H\kappa(t)\,d\nu_A(t)
       \le16\log2\int u^4\kappa(t)\,d\nu_A(t)
\]
可把第二项移回左边，因 \(16\log2/32<1/2\)。这就证明了 RP55。这里抹去搭配引起的损失受同一窗口的曲率积分支付。即使峰集中在很早的一小段，也没有把它的高度当作先验常数。

### 10.2　只用普通时长一及其前面的标记上端

以下取 \(A=1\)。令 \(P_n=X_n W_n\)。由 RP55，在每一层
\[
 \boxed{\quad
 J_{1/2,1}\le2^{21}W_n,\qquad
 \mathcal F_n(1)\le 2^{29}P_n+2^{52}P_n^2,\qquad
 \log(1+X_nJ_n)\le C\log(1+P_n).
 \quad}\tag{RP56}
\]
首项用 \(J_{1/2,1}\) 的三角积分权至多 \(1/8\)，在 \([1/2,1]\) 上 \(u^4\ge1/256\)。RP47 的 \(N_*\) 仍用那里的 \(t-1/2\)，故 \(N_*\le(3/2)2^{16}P_n\le2^{17}P_n\)。由 RP51 及 \(e<3\) 得第二项。末项由 RP24–25，右边的小量只付一次幂。因而 \(P_n=O(1)\) 与普通 S1 等价，逆用 §1 及 RP17–18。

再核 [T2 的端点证明](../../2026-12-14/physical-winaudit107/TWO.md)。令 \(C_T\) 为 [三角比较 T10](../../2026-12-14/physical-flataudit103/TRIANGLE.md) 对全部三维标记非零的常数，有
\[
 \boxed{\quad (X_n-X_{n-1})_+\le G X_n W_n,\qquad
                       G=2^{24}(1+\sqrt{C_T})^2 .
 \quad}\tag{RP57}
\]
先在第 \(n\) 层时长 \(1/2\) 用 T10。非零标记概率至多 \(C_T(1-e^{-2J_{1/2,1}})\)。时长 \(1/2,1\) 的两个热概率的平方根向量之差，二范平方是 \(2(1-e^{-J_{1/2,1}})\)。在非零标记上取三角不等式，故时长一的非零标记概率至多 \(2(1+\sqrt{C_T})^2J_{1/2,1}\)。保留了全部重数。这样不必再向时长二取样。

在第 \(n-1\) 层单位中，第 \(n\) 层 \(Z_n(1)\) 的盒为 \((2,8,16,64)\)，\(Z_{n-1}(16)\) 的盒重排为 \((4,8,16,32)\)。半移把 \(64\) 减半、\(2\) 加倍，逆向缝亏量非负。沿 [真实半移和 (6)](../../2026-12-14/physical-mark107/README.md)，
\[
 Z_{n-1}(16)\ge Z_n(1)-H_{64}(2;64,8,16)
       \ge Z_n(1)[1-4(1+\sqrt{C_T})^2J_{1/2,1}].
\]
另一方面 \(Z_{n-1}(32)\le Z_n(2)\) 是在共同旁观边 \(4,8\) 下比较 \((32,32)\) 和 \((16,64)\) 的方形上端，见 [T1 的端点几何](../../2026-12-14/physical-winaudit107/TWO.md)。各式均为保留共同四体积减法的 \(Z\)。从 \(X_{n-1}\ge Z_{n-1}(16)^2/Z_{n-1}(32)\) 和 \((1-y)_+^2\ge1-2y\) 即得 RP57。比较用到实表时长二的正谱和换轴，试验本身只在短窗。

### 10.3　把热秩因子从前件消掉

其实下列判据已够。存在某个 \(n_0\)，使
\[
 G W_n<1\quad(n\ge n_0),\qquad
 \liminf_N\left[\sum_{n_0\le n<N}-\log(1-GW_n)-\log N\right]=-\infty .
 \tag{RP58}
\]
定义 \(Y_{n_0-1}=X_{n_0-1},\ Y_n=Y_{n-1}/(1-GW_n)\)。RP57 给 \(X_n\le Y_n\)，且
\[
 \sum_{n_0\le n<N}P_n
    \le\sum_{n_0\le n<N}Y_n W_n
    =\frac{Y_{N-1}-Y_{n_0-1}}G .
 \tag{RP59}
\]
RP58 使右边沿一列为 \(o(N)\)。由 RP56 和 [前缀定理 (18)](../../2026-12-14/physical-propagate107/PREFIX.md)，得严格有限初值和原指定支撑相的共同正隙。特别 \(W_n\to0\) 时只要 \(\liminf_N(\log N)^{-1}\sum_{n<N}W_n<1/G\)，便可在充分晚的层用 \(-\log(1-GW_n)\le(1+\epsilon)GW_n\)。RP54 无需知道 \(G\)。逆向由 ZM14 在 \([1/4,1]\) 的紧段上用更短正时间控制导数，\(\kappa_n(t)\le C e^{-c u_n}\)，再用 RP17–18 得同阶 \(W_n\) 上端。严格初值再给 \(b_n\to0\) 和普通 S1。

**两个独立变体。** 长窗允许有任意单点尖峰。取 \(A=32\)，在 \([1,32]\) 上 \(u^4\ge(3/4)^4\)，三角权至多 \(31/4\)。于是 \(J_n\le2^{47}W_n^{(32)}\)。另在一个短窗层上，以 \(B_n^\circ=\lim_{\rm orig}E_t B_*\) 表示搭配率，\(B_n^\circ\le1/X_n\)。有
\[
 \boxed{\begin{aligned}
 \liminf_N(\log N)^{-1}\sum_{n<N}W_n^{(32)}<45/2^{55}
     &\quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0 ,\\
 W_n\le2^{-168}(B_n^\circ)^7
     &\quad\Longrightarrow\quad u_n\Delta_\xi\ge3/2^{21}
           \quad\text{对所有指定支撑相} .
 \end{aligned}}\tag{RP60}
\]
首项由 [第 102 轮 (2)](../../2026-12-14/physical-affine102/README.md) 得到。第二项由 RP56 给 \(\mathcal F_n(1)\le2^{-138}(B_n^\circ)^6\)，再用 RP29 的 W5 前提。只在第二项用搭配位。它可在原格用 \(4B^{\rm time}/\delta^2-2^{-168}\prod_{j=1}^7(1-A^{\rm pair}_j)\) 的期望下极限非正作充分检验，七个搭配试验连时长也独立抽取。

### 10.4　回到一条有限路径

RP54 的 \(W_n\) 可以换成
\[
 \widehat W_n=\limsup_{\rm orig}
    E_{\,t,\,{\rm 圆与回返}}\!\left[\frac{4}{\delta^2}\,Z\right],
 \qquad Z\in\{-1,1\}.
 \tag{RP61}
\]
只做一次普通平衡起步，在 §6 的四角环上从起片位 \(J_0\) 开始，作 \(2m\) 次回返，报首尾位的乘积 \(Z=J_0 J_{2m}\)。若总步数超过 \(L\)，改报 \(+1\)。给定每一个 \(t\)，由端点可逆性和 RP31–34，
\[
 \boxed{\quad
    v\le E Z\le v+e^{-2m\gamma}
                   +\frac{4m N}{L|\mathscr E|}.
 \quad}\tag{RP62}
\]
无封顶时 \(E[J_0J_{2m}]=\|P_e^mJ_0\|_2^2\)，正是 RP32 的异路二次矩。故任意正整数预算均有 \(W_n\le\widehat W_n\)，保留充分性。例如取 \(m=\lceil2\gamma^{-1}\log(1/\delta)\rceil\)，\(L=\lceil4mN/(\delta^4|\mathscr E|)\rceil\)，充分细格上 RP62 余项为 \(O(\delta^4)\)。严格初值也给 \(\widehat W_n\le C e^{-c u_n}\)，保留等价性。该预算不需要估计条件配对概率或重新生成独立的平衡对。单条路径的缩放读数方差可达 \(\delta^{-4}\) 阶，RP36 的多路版本对此更稳。RP31 的平均工作量没有给出 RP61 的小量，特别尚未解决原 Wilson 上该符号的实际弛豫。

## 11　从一次秩校准开始的有限层冷端上界

这一节可以独立于严格初值及前缀定理使用。在任一初始层 \(m\) 给一次下端 \(0<\lambda_m\le1/X_m\)。例如两只等长的 \(k\) 步普通圆仅打乱末片，RP32 的 \(1-E A^{\rm pair}\) 取原下极限即给下端。对每个后继层 \(i\)，在该层普通时长一的单只圆上用 RP40 的一次平移，\(g\) 只沿长为 \(32\) 的空间轴移半周。以
\[
 s_i=\liminf_{\rm orig}(1-E A^g_1),\qquad
 \lambda_i=\lambda_{i-1}s_i^2,\qquad
 D_i=\widehat W_i/\lambda_i
\]
记读数。所列层上先取 \(s_i>0\)。无正下端时可在该层重新校准，或保留无信息的上界。后继层也可用本层等长两圆读数抬高 \(\lambda_i\)，两项取大。若已有 \(G\widehat W_i<1\)，还可由 RP57 将 \(s_i^2\) 抬高至至少 \(1-G\widehat W_i\)。

**每段有限前缀**上，不要求 S1 或 \(b_i\) 的先验估计，有
\[
 \boxed{\quad
  \lambda_i\le1/X_i,\qquad
  \mathcal F_i(1)\le 2^{29}D_i+2^{52}D_i^2,\qquad
  \log(1+X_iJ_i)\le C\log(1+D_i).
 \quad}\tag{RP63}
\]
确实 RP57 的半移步直接给 \(Z_{i-1}(16)\ge s_i Z_i(1)\)，所以 \(X_{i-1}\ge s_i^2 X_i\)。后两式用 RP56 和 \(W_i\le\widehat W_i\)。对 \(n>m\)，
\[
 \boxed{\quad
 b_{n+5}\le C\left[
      2^{m-n}\log(1/\lambda_m)+
      \sum_{i=m+1}^n 2^{i-n}\log(1+\sqrt{D_i})\right].
 \quad}\tag{RP64}
\]
这里 \(C\) 与前缀长度无关。由 RP24，\(c_i=\log[K_i(1)/K_i(2)]\) 满足 \(e^{c_i}c_i^2\le\mathcal F_i(1)\)。当 \(D_i\le1\) 时付 \(C\sqrt{D_i}\)，当 \(D_i>1\) 时付 \(C\log(1+D_i)\)。两者均可用 \(C\log(1+\sqrt{D_i})\)。从凸性 \(d_i=\log[K_i(1)/K_i(32)]\le31c_i\)。用 [SLIT (13)](../../2026-12-14/physical-propagate107/SLIT.md) 的 \(a_i\le a_{i-1}/2+C d_i\)，及 [POWER §1 的压强比较](../../2026-12-14/physical-winaudit107/POWER.md) 给 \(a_m\le(81/943)\log K_m(1)\le(81/943)\log(1/\lambda_m)\)。最后按 [FLAT (12) 后的单调性](../../2026-12-14/physical-affinex103/FLAT.md) 用 \(b_{n+5}\le32^4 a_n/1024\)。这直接给 RP64，没有先调用正隙的逆推。

例如若一条历史上 \(\sum_i\widehat W_i<\infty\)，取充分晚的 \(m\) 后单用 RP57 和一次校准即可使 \(\inf_{i\ge m}\lambda_i>0\)。因此 \(\sum_i X_iJ_i<\infty,\ \sum_i b_i^2<\infty\)。后者是几何求和核作用于平方可和列的上端。若只做一次有限物理判定，RP60 第二行也可改为
\[
 \boxed{\quad \widehat W_n\le2^{-168}\lambda_n^7
      \quad\Longrightarrow\quad u_n\Delta_\xi\ge3/2^{21} .
 \quad}\tag{RP65}
\]
只要保留 W5 输入，RP63 给 \(\mathcal F_n(1)\le2^{-138}\lambda_n^6\) 即够。这种替换使目标层不必再做搭配试验。连乘的 \(s_i^2\) 会积累误差，且可能远小于重新校准的结果，未声称它对任意预算更紧。

## 12　只用一只 \(k\) 步普通圆和一条半移回返路径

RP57 的证明中，还有一项同盒降温损失可以保留。它给本页读数最少的判据。全节只需 §1、§6 的有限格路径、RP40 的亲和恒等式、§10.2 的换轴及 [前缀定理 (18)](../../2026-12-14/physical-propagate107/PREFIX.md)。不需要 AC50–51、S1、秩校准、\(W_n\) 或相邻纵长盒的输入。

### 12.1　有限格上只记同号还是异号

1. 按同史取一只标准 \(k\) 步普通平衡圆。取相距 \(k/2\) 的两片。第一张片沿长为 \(32k\) 的轴公平地移 \(16k\) 或不移，记原位 \(J_0=\pm1\)。两张可见片固定。
2. 用 §6 表的最后一行。在两种端点之间，把每一列边沿该轴用相邻对换逐次移到半周位置。用 RP30 的位置和自由边更新，作 \(2m\) 次回返，允许原端重返。超过 \(L\) 步视为同号。
3. 只报首尾同号 \(+1\)、异号 \(-1\)。记此数为 \(Z^{\rm sh}\)，令
\[
 c_n=\limsup_{\rm orig}E Z^{\rm sh},\qquad
 s_n^0=1-c_n=2\liminf_{\rm orig}\Pr\{\text{未封顶且首尾异号}\}.
 \tag{RP66}
\]
每个 \(n\) 可用不同有限预算，按当前格、层和预定精度选取。由 RP62 对这一条路径应用，\(0\le c_n\le1\)。半移的两片符号后验为 \(r_g\)。令
\[
 r_n^{\rm sh}=\frac{Z_n^{\rm long}(1)}{Z_n(1)}
        =1-2\Pr_{n,1}\{m_3\ {\rm 奇}\}.
\]
这是 [PURITY (8)](../../2026-12-14/physical-rigid103/PURITY.md) 中的原半移比。因 \(f(x)\le x^2\)，RP40 给 \(s_n^0\le r_n^{\rm sh}\)。也可用 RP32 的 \(1-E A_1^g\) 作更精细的下端，取两种已证下端中较大的一个。每条路径的单个符号均无需乘 \(k^2\)。

### 12.2　乘积级数

取任意 \(0\le s_i\le r_i^{\rm sh}\)，特别可取 \(s_i=s_i^0\)。从任一固定物理层 \(a\) 开始，置
\[
 q_a=1,\qquad q_n=\prod_{i=a+1}^n s_i^2\quad(n>a).
\]
则
\[
 \boxed{\qquad
      \sum_{n=a}^{\infty}q_n=\infty
       \quad\Longrightarrow\quad
       \text{同表严格有限初值},\qquad
       b_n\to0,\quad\inf_\xi\Delta_\xi>0 .
 \qquad}\tag{RP67}
\]
关键是把 [PURITY (10)](../../2026-12-14/physical-rigid103/PURITY.md) 的第一条真实缝与 [T2 §3](../../2026-12-14/physical-winaudit107/TWO.md) 的第二端方形上端一起用，保留 \(X_n(16)\)。具体地，RP57 已核
\(Z_n(16)\ge r_{n+1}^{\rm sh}Z_{n+1}(1),\
  Z_n(32)\le Z_{n+1}(2)\)。
令 \(d_n^*=X_n(1)-X_n(2)\ge0\)。则
\[
 \begin{aligned}
 s_{n+1}^2 X_{n+1}&\le X_n(16)\le X_n(2)=X_n-d_n^*,\\
 q_N X_N+\sum_{n=a}^{N-1}q_n d_n^*&\le X_a .
 \end{aligned}\tag{RP68}
\]
第一行的中间不等式只用热逆纯度随时间非增。第二行直接乘 \(q_n\) 并相加。即使 \(s_i=0\) 仍成立。

写 \(D_\ell=\sum_{n=a}^{\ell}d_n^*\)。若 \(\liminf_\ell D_\ell/(\ell+1-a)>0\)，取常数 \(c>0,\ C<\infty\) 使 \(D_\ell\ge c(\ell+1-a)-C\)。因 \(q_n\) 非增，部分求和给
\[
 \sum_{n=a}^{N-1}q_n d_n^*
  =q_{N-1}D_{N-1}+\sum_{\ell=a}^{N-2}(q_\ell-q_{\ell+1})D_\ell
  \ge c\sum_{n=a}^{N-1}q_n-C .
 \tag{RP69}
\]
这与 RP67 的前件和 RP68 矛盾。故 \(d_n^*\) 的前缀平均下极限为零，\(\log(1+d_n^*)\) 亦然。该量正是前缀定理 (18) 的第三种读数。得到严格初值和原指定支撑相结论，逆向冷端再用 ZM14。这里没有对每层的热秩或中间未来层的高度另加条件。

一个方便的充分版本为
\[
 \boxed{\quad
 c_n\le\frac1{2n}+\frac1{2n\log n}
           +O\!\left(\frac1{n(\log n)^{1+\epsilon}}\right)
 \quad(n\gg1,\ \epsilon>0)
 \quad\Longrightarrow\quad\text{RP67 的结论} .
 \quad}\tag{RP70}
\]
确实从充分晚处起 \(\sum c_n^2<\infty\)，\(\log(1-c_n)\ge-c_n-O(c_n^2)\)，所以 \(q_n\ge c/(n\log n)\)。这包括单独的 \(c_n\le1/(2n)\)，也可直接要求未封顶异号率的原下极限至少 \(1/2-1/(4n)\)。RP67 允许远离逐点式的情况。例如 \(c_n\) 只在 \(n=2^j\) 取 \(1/5\)，其余取零，仍有 \(\sum q_n=\infty\)。这是数列例，不声称严格初值会使热表读数按这个数列变化。

反过来，若没有严格初值，任意固定 \(a\) 都有 \(\sum q_n<\infty\)，因单调性必有 \(nq_n\to0\)。特别当 \(s_i>0\) 于后尾时，
\[
            \sum_{i=a+1}^n-\log s_i-\tfrac12\log n
                            \longrightarrow+\infty .
 \tag{RP71}
\]
更强的是整个乘积级数可和。只用 RP68 的标量递推无法把发散换为普遍的收敛条件。给任意严格正、非增、可和的 \(q_n\)，\(q_a=1\)，令 \(s_{n+1}^2=q_{n+1}/q_n,\ d_n^*=1,\ X_n=(1+\sum_{j\ge n}q_j)/q_n\)。则 \(s_{n+1}^2 X_{n+1}=X_n-d_n^*\) 且 \(X_n-d_n^*\ge1\)。故标量递推容许可和的 \(q_n\) 与固定耗费共存。未为该数列补造热谱或四维换轴。

### 12.3　选择一组有限预算后也有逆向

对每张有限格以 RP33 的 \(\gamma\) 取
\[
 m=\left\lceil\gamma^{-1}\log(n+2)\right\rceil,\qquad
 L=\left\lceil4mN(n+2)^2/|\mathscr E|\right\rceil .
\]
这里 \(N\) 是该置换路径位置数。由 \(r_g^2\le2 f(r_g)\) 及 RP62，
\[
  1-r_n^{\rm sh}\le c_n\le
             2(1-r_n^{\rm sh})+2/(n+2)^2 .
 \tag{RP72}
\]
严格初值给 \(J_{1,2}=O(e^{-c u_n})\)，故 T10 或 RP57 所用的概率比较给 \(1-r_n^{\rm sh}=O(e^{-c'u_n})\)。可见 \(c_n=O((n+2)^{-2})\)。从充分晚的 \(a\) 起，取 \(s_i=1-c_i\) 时 \(q_n\) 有严格正下端。于是这套有限预算下，
\[
 \boxed{\quad
  \exists a:\ \sum_{n\ge a}\prod_{i=a+1}^n(1-c_i)^2=\infty
       \quad\Longleftrightarrow\quad\text{同表严格有限初值}.
 \quad}\tag{RP73}
\]
更小预算的充分性无需 RP72 的误差上端。无论哪一种预算，均没有证明原史满足 RP67 的发散条件。首返平均步数的上界不能代替异号率下界。若只讨论 RP73 的单个有限物理层，独立起点加独立路径各报一位，估到固定倍数的 \(1/n\) 加性精度和任意固定成功率需 \(O(n^2)\) 份即可，来自方差至多一。固定成功率的多层点估计不能替代严格上下端，且 RP33 的单份最坏时间仍含 \(e^{C\beta V_s}\)。

### 12.4　与四步差合并

只要 \(0\le \eta_{n+1}\le1\) 满足 \(\eta_{n+1}X_{n+1}\le X_n(16)\)，RP68–69 原样允许用 \(\eta_{n+1}\) 代替 \(s_{n+1}^2\)。由 RP57 未舍去 \(X_n(16)\) 的中间式，可逐层取
\[
 \max\{ (s_{n+1}^0)^2,\ (1-G\widehat W_{n+1})_+\}
\]
或再并入 (RP32) 的半移亲和下端的平方。仅用第二项时，RP58 也可放宽为相应乘积级数发散。两种试验的平均依旧在各自有限格上先取，不能把同一路径上几个带噪的因子相乘当作各层平均值的积。

### 12.5　同一个普通起点，何时可以把二阶门槛放宽至 \(1/n\)

在 RP66 的同一端点整场上，另取四条独立路径，每条读第 \(m\) 次回返的端点符号。记乘积为 \(Z_4\)，封顶仍报 \(+1\)。置 \(d_n=\limsup_{\rm orig} E Z_4\)，此处只在本段用 \(d_n\) 表四次矩上端。给起场后，无封顶时乘积均值为 \((P_e^mJ_0)^4\)，故 \(d_n\) 上控后验四次矩。因为
\[
 1-(E\sqrt{1-r_g^2})^2
   = E r_g^2+\operatorname{Var}(\sqrt{1-r_g^2})
   \le E r_g^2+E r_g^4 ,
\]
有
\[
 (r_n^{\rm sh})^2\ge
      \max\big\{(1-c_n)^2,\ 1-c_n-d_n\big\}.
 \tag{RP74}
\]
在 RP68 中逐层选较大下端即可。特别
\[
 \boxed{\quad \sum_{n\gg1}d_n<\infty,\qquad
 c_n\le\frac1n+\frac1{n\log n}
         +O\!\left(\frac1{n(\log n)^{1+\epsilon}}\right)
   \quad\Longrightarrow\quad\text{RP67 的结论} .\quad}
 \tag{RP75}
\]
因 \(\prod(1-c_n-d_n)\) 从充分晚处起有 \(C/(n\log n)\) 下端。二阶、四阶读数可各用两条、四条路径的乘积，共用其中前两条时仍是各自的上端。

四阶附加条件有实际作用。例如只看严格正的两点核 \(A_0\) 和翻号平移，给出的 \(r_g^2=4\epsilon^2/(1+\epsilon^2)^2\) 为常数，故真亲和平方恰为 \(1-E r_g^2\)。另一边取 \(N\) 点的单位核，平移只交换其中两点，则 \(r_g^2\) 在质量 \(2/N\) 上为一，其余为零。真亲和平方为 \((1-2/N)^2\)，\(E r_g^4=E r_g^2\)。由 §3 的常投影混合可任意逼近严格正情形。两例检验后验矩的损失，不要求有四维平移表。

### 12.6　直接抽取亲和亏量，避免小亏量上的固定加性损失

还有一套适用于所有二元符号的读法。RP34 的经验开根误差是加性的。下述改动把由**有限路径份数**造成的误差改成亲和亏量的固定比例，弛豫和封顶误差另计。

置 \(b_j=\binom{2j}{j}/4^j\)，这里只在本段表示数值系数，\(b_0=1\)。取正整数 \(K\) 使 \(\Pr(K\ge j)=b_{j-1}\)。达到 \(j\) 时以 \(1/(2j)\) 的概率停。实际只用 \(K_p=\min(K,p)\)，\(p\ge1\) 预定。由二项式级数和 \(b_j/b_{j-1}=1-1/(2j)\)，
\[
 \begin{aligned}
 f(x)&=\sum_{j\ge1}(b_{j-1}-b_j)x^{2j},&
 f_p(x)&=E x^{2K_p},\\
 0&\le f_p(x)-f(x)\le b_p x^{2p}\le2b_p f(x),&
 E(2K_p)&=4p b_p\le4\sqrt p .
 \end{aligned}\tag{RP76}
\]
用 \(b_p\le1/\sqrt{p+1}\) 归纳即可，期望的恒等式由 \(\sum_{j=0}^{p-1}b_j=2p b_p\)。级数在端点由单调性取值。

仍从同一普通端点整场作 \(2K_p\) 条独立路径，各走 \(m\) 次回返，报各路径末端符号的乘积 \(Z_p^{\rm root}\)，若合计超过 \(L\) 步则报 \(+1\)。对任一被问的后验 \(r_0\) 有
\[
 \boxed{\quad E f(r_0)\le E Z_p^{\rm root}
 \le (1+2b_p)E f(r_0)+4\sqrt p\,e^{-m\gamma}
                       +\frac{8mN\sqrt p}{L|\mathscr E|}.
 \quad}\tag{RP77}
\]
不给封顶时其期望为 \(E f_p(P_e^m J_0)\)。用条件 Jensen 和 RP76 得下端。上端用 \(f_p\) 的 Lipschitz 常数 \(E(2K_p)\) 及 RP33–34 的收敛，封顶最多付二倍超时概率，按 RP31 取期望即得。特别 \(p=1\) 给二阶，\(p=2\) 等权取二阶和四阶。期望调用数与每条路径的时间代价分开。RP77 不给很小的**剩余亲和度**相对精度，也不把单个有号乘积当成非负估计。

在完全独立的条件符号模型上，若 \(0<\epsilon<1/2\)，取 \(p=\lceil4/\epsilon^2\rceil\) 即能使亲和亏量的倍率至多 \(1+\epsilon\)，平均只用 \(O(1/\epsilon)\) 个符号。这个阶对下面一类任意自适应算法也是必要的。算法只给均值为未知 \(x\in[-1,1]\) 的独立符号和私币。若输出 \(U\in[-1,1]\) 对所有 \(x\) 满足
\[
 f(x)\le E_x U\le(1+\epsilon) f(x),
 \qquad\text{则}\qquad
 E_1[\text{符号数}]\ge1/(4\epsilon).
 \tag{RP78}
\]
确实在 \(x=1\) 时输出必为一。与 \(x=\sqrt{1-4\epsilon^2}\) 的运行共用私币，直到后者读到首个负号。若全正运行读 \(T\) 个符号，则两份输出不同的概率至多 \((1-x)E_1T/2\)。故 \(1-E_x U\le(1-x)E_1 T\le4\epsilon^2 E_1 T\)，而精度条件给 \(1-E_x U\ge1-(1+\epsilon)(1-2\epsilon)\ge\epsilon\)。这项下端限于未知均值的符号调用，未给访问原场的算法设下端。

### 12.7　对数前缀的等号也可取，均值不必逐点达到 \(1/(2n)\)

仅从 RP68 的标量式不能在 \(\log N\) 的首项上取等号。真实转移还多给一个下端。由 T10 及 [前缀定理 §3](../../2026-12-14/physical-propagate107/PREFIX.md) 的 \(u_n^\circ\le v_n\)，
\[
 d_n^*\ge X_n(1-e^{-2J_{1,2}})
        \ge \alpha (1-r_n^{\rm sh}) X_n,\qquad
 \alpha=\frac1{2\max(1,C_T)}>0.
 \tag{RP79}
\]
因为半移亏量只由第三分量奇的根贡献，至多两倍的全非零标记概率。这里 \(d_n^*=X_n-X_n(2)\)，与 RP74 的四阶读数分开。

固定 \(0<\theta<\alpha\)，令 \(B(s)=1-\theta+\theta s,\ T_\theta(s)=s^2/B(s)\)。在 \([0,1]\) 上 \(T_\theta\) 非减且不超过一。置 \(Y_n=B(r_n^{\rm sh})X_n\)。把 RP79 用在 RP68 的一部分降温损失上，
\[
 \boxed{\quad
 T_\theta(s_{n+1})Y_{n+1}
     \le (r_{n+1}^{\rm sh})^2 X_{n+1}
     \le Y_n-(1-\theta/\alpha)d_n^* .
 \quad}\tag{RP80}
\]
注意 \(1-r_n^{\rm sh}\) 的真值只在定义 \(Y_n\) 时使用，不能在 RP79 直接以较大的 \(1-s_n\) 替换。由 RP68–69 相同的乘法和部分求和，只要 \(\sum_{n\ge a}\prod_{i=a+1}^n T_\theta(s_i)=\infty\) 即有严格结论。

特别，RP66 的单条路径满足
\[
 \boxed{\quad
 c_n\to0,\qquad
 \liminf_N\frac1{\log N}\sum_{n<N}c_n\le\frac12
 \quad\Longrightarrow\quad
 \text{同表严格有限初值},\quad b_n\to0,\quad
                         \inf_\xi\Delta_\xi>0 .
 \quad}\tag{RP81}
\]
确实取 \(s_n=1-c_n\)。有 \(-\log T_\theta(1-c)=(2-\theta)c+O_\theta(c^2)\)。从充分晚处开始系数至多 \(2-\theta/2\)。沿实现下极限的列，乘积因而至少为 \(N^{-1+\epsilon}\)，其中某个 \(\epsilon>0\)。乘积非增，至该层的和至少为该值乘以前缀长度，故发散。实际只要上式的下极限严格小于 \(1/(2-\alpha)\)，选 \(\theta\) 充分靠近 \(\alpha\) 即可。RP81 免去了 \(C_T\) 的数值。取 RP72 的预算时，严格初值也推出 RP81 左侧。

同理，若有 RP74 的两份矩上端，则取 \(s_n=\sqrt{(1-c_n-d_n)_+}\) 得
\[
 c_n+d_n\longrightarrow0,\quad
 \liminf_N\frac1{\log N}\sum_{n<N}(c_n+d_n)\le1
 \quad\Longrightarrow\quad\text{RP81 的严格结论}.
 \tag{RP82}
\]
用 \(1-\sqrt{1-y}=y/2+O(y^2)\)。RP81–82 允许非负费用在少数层上比 \(1/n\) 大得多。与 RP67 相比，这里多用了 RP79 的三角比较。

## 13　限序反查和复算

下列检验用 [真紧圆](../../2026-12-14/physical-neutral106/CONTROLS.md)、[C36–39](../physical-cross118/README.md) 和 [ZM §9](../physical-zoom165/README.md) 的已列输入。只在有对应正转移时才作后验推论。

* **紧 \(U(1)\) Wilson。** 单色或三份独立积，系数 \(B_0\log(1/a_{\rm lat}),\ B_0>8\)。每个固定正物理盒先加细，保留平坦角、绕数、通量。平坦角使 \(X\) 发散，标准形状非零磁模还使 \(K(2)/\sqrt{K(1)K(3)}\) 的上极限严格小于一。由 RP5 在 \(1,3\) 两圆上，起片预测均方有正下端，不能付出趋零的搭配率。先固定 \(x=Y\) 或固定 \(x,Y\) 做此原限，再令 \(x=Y\to\infty\) 或固定 \(Y,Z\) 单伸 \(x\)，两路均已失去固定盒有限热表。平坦角本身不随空间平移改变，不能用平坦角的发散单独判定 RP66 的符号。没有将标准形状的常数推广为纵长一致常数。
* **三色紧 Maxwell，固定 \(g>0\)。** 计入六份横极化和全部电磁通量。热时 \(t=\rho x\)，固定 \(Z\)。在 \(x=Y\to\infty\) 时 \(X\asymp x^3\)，三迹比 \(K(1)K(3)/K(2)^2\) 的通量因子趋 \(64/27\)，再乘严格大于一的二维振子比。短边六个通量整数能产生零总动量堆积。固定 \(Y,Z\) 后只伸 \(x\)，余下一维振子和两组横边通量，\(X\) 有界。两路纵向单光子均为 \(E=2\pi/x\)，\(YE\) 依次为 \(2\pi\) 和趋零。该标记一已使 \(e^{-t_0 E}>1/2\)，RP46 的根门槛失败。若改固定热时再伸长，\(\log X\) 两路分别按 \(x^2,x\) 增长。四边固定形状同比时普通热表不随尺度改变，曲率为正。长轴上有纵标记一的正热权，故真半移比为严格小于一的常数，RP67 的乘积级数收敛。
* **四维共形窗口。** 假定固定形状收敛到含真空和正能的有限非平凡热表，且更短正时长也有热迹控制。则 \(X\) 有界，\(\kappa(1)>0\)，RP15 的极限不能趋零，RP48 的平均下端也为正。只凭普通 S1 的有界性容许这一情形。物质表示、热自旋结构、正转移和四轴输入须逐项另查。
* **有限盒与三维 Ising 热临界。** 若固定物理 \(Z_c=1/T_c\)，则 \(Z_c/u_n\to0\)，不在 §1 的正紧放大内。有限周期盒的转移读数随正耦合解析，单个有限盒没有热力学奇点。在三维最近邻铁磁 Ising 的 \(2s\times x\times Y\) 盒固定 \(s\ge6,\ x,Y\ge3\)，C39 和 ZM21 前的估计给 \(\log X\ge c_{\beta,s}^2 xY/108\)，包含临界耦合，远离临界的正耦合也适用。故方盒与固定横宽的搭配率分别受到面积和线性指数压低。该上端不能识别临界点，常数也未对热宽一致。若相应临界表另具 FI 所列全部比较输入且 \(m_G(Z_c)=0\)，则参考和目标两项不能一起通过。

在本目录执行

~~~sh
python3 -I -B check.py
~~~

只用标准库。分数部分核对正转移四片求和、端点路径和环的回返律、逐步详细平衡及异路统计量。浮点部分检查四步差收敛、尖峰、带标记周期、随机时长界和两种 Maxwell 限序。自旋直链只核对给定外场的行列式符号。另以二维 Ising 矩形的精确整权检查 RP57 的半移方向，以合成数列核对 RP58–59 和 RP63–65 的代数。RP66–82 另以精确分数核对中心二项式乘积、部分求和、可和边界、随机份数及保留部分降温损失的递推。程序未调用生产 Wilson 格，没有用有限求和替代同史物理极限。
