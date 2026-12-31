# 完整两带的同场判别与单片的次线性名单

沿用[主稿 AC1–19](README.md) 的原 Wilson 历史、相容格、普通长圆和限序。设 \(h=h_n\to\infty,\ c_n\to c>0\)，取 AC10 的 \(T\asymp(1+\log h)^2\)。全文**不加 AC2 第二式**，只在最后列出加上它的推论。

* 两条原带沿一根空间轴分离，时间厚度满足 AC18。给任意两带联合判别，包括先看一带再按结果选另一带的测试，在独立边缘下成功率趋零，则同一冷圆下的成功率也趋零。相对时移可遍历整圈。可保留各自端部的原边，再按所保留信息比较条件律。
* 单片的一条空间带能与自己的平移分离。若它给普通号 \(J\) 报一个 \(o(h)\) 的名单，则在普通单片 \(\pi\) 和冷单片 \(q\) 的共同质量上，命中率趋零。特别地，普通场若能靠这条带以 \(1-o(1)\) 的概率报中，冷、普通单片必渐近分离。
* §9 直接比较各普通号给出的整条空间带条件律，得到按总变差距离的覆盖。若加 AC2 第二式，§10 将所需组数压到近首根数的上端，允许取整带的全部原边。

证明用两种不同的短时控制。复时间估计用普通迹的短时二差。名单证明还用 [#118 C5–6](../physical-label118/CIRCLE.md) 的投影和原片分割，取约 \(\log h\) 张真实片，直接估计有依赖的观测频率。

## 1　读数、结论和限序

取主稿 §3 的 \(x\) 轴，长 \(a_x\)。两个固定位置的支架沿该轴分属两条弧，两处空隙均至少为固定 \(d>0\)，另两轴可绕满。时间上各装进长 \(w=w_n\) 的闭带，原位时两带时间起点相同。可把较短一带加宽，或把相对起点差计入时移。要求
\[
                w\log(2+\log h)\longrightarrow0 .
\]
所有链接连同端点计入支架。令 \(U,V\) 是两带的任意可测读数，可直接保留各自所有原边。写 \(P_t=\mathcal L_T(U,\tau_t V)\)，按原位置给两套变量编号，\(Q_U,Q_V\) 为冷圆的两个边缘，\(R=Q_U\otimes Q_V\)。移动时整套支架及读法一同平移，边缘不变。任意格变联合函数 \(|H|\le1\) 满足
\[
 \boxed{\displaystyle
   \limsup\ \sup_{t\in a\mathbb Z/T\mathbb Z}
           \left|\int H\,dP_t\right|
       \le C_d\left(\limsup\int |H|^2\,dR\right)^{1/24}.}
                                                               \tag{A}
\]
常数可依固定几何窗、\(c\) 及上游界。指数只为给出明确余量。给定 \(t\) 后再选测试也允许，只须按同一个测试计算右侧。依第一带结果选择第二带内读法时，所有可能读到的边须在预定支架内。§5 给保留原位置两端信息和取子律的版本。

另取主稿 §1 的 \(\pi,q=f^2\) 和 [CL21](../physical-cold130/README.md) 的普通单片号 \(J\)。在零时片上读 \(Y\)，沿 \(x\) 占宽至多 \(a_x/2-2d\)。可保留该空间带内整张原片的所有边。对任意固定 \(B>0\) 及 \(b=b_n=o(h)\)，
\[
 \boxed{\displaystyle
  \sup_{|\mathcal L(Y)|\le b}
     \int \min(q,B\pi)\,1_{\{J\in\mathcal L(Y)\}}\,dx=o(1).}
                                                               \tag{C}
\]
可用条件入选概率 \(G_j(Y)\in[0,1]\) 代替名单指示，只需逐点有 \(\sum_j G_j(Y)\le b\)。这里的 \(dx\) 是整片积 Haar。星号的普通质量趋零，可直接略去。

每个有限物理前缀先固定所用长度、形状、带宽、分点和复制数。取 \(T=j a_x\)，保留 AC9 对 \(l_0=a_x/2^p\) 的原格整除条件。斜向按偶层切，普通时间移可取任意实际整步。辅助时距可向相容偶步逼近，等距网格先取一次步长再作整数倍。每个固定 \(n\) 的数目有限，逼近误差在该层加细时先消去。若输入宽度只有上界，先取稍宽的确定包带，仍满足 AC18。先沿原历史细化、扩外盒，再沿物理层取上端。读数、事件及谱基均可依原格变动。本文的 \(\limsup\) 包含这个次序。同一层内可过子列保留有限组实数的聚点，并用正规族保留解析包络。实格上成立的算子等式不会移到未经验证的分数步上。

## 2　短时迹和两轴解析补充

置 \(L=1+\log h,\ s_*=L^{-1/6}\)。对 \(s_*\le s\le s_0\)，其中 \(s_0\) 是固定正常数，有
\[
  |Z_s-h|+\sum_i\lambda_i^2e^{2s\lambda_i}
                       \le C\exp(C s^{-3}).                     \tag{B}
\]
第一项可直接用 [#118 C2 的原指数版](../physical-label118/CIRCLE.md)，该页的 \(h\) 与本页相差 \(O(1)\)。由 \(h=O(n+1)\) 知这里的下端大于 \(2^{-n}\)。第二项用
\[
 s^2\lambda^2e^{2s\lambda}
     \le e^{s\lambda}-2e^{2s\lambda}+e^{3s\lambda}.
\]
三个时长用同一截面、同一减法。每层可先在有限个倍长点用上端。在相邻两点之间，\(\sum_i\lambda_i^2e^{2s\lambda_i}\) 按正谱凸性受这两端控制。稍微外扩时长窗不影响常数。

也可从 [G3、G5 后的压力单调性](../physical-group120/README.md) 复算第一项。\(s\) 较小时取 \(u_m\asymp s u_n\)，使新单位下各边至少为一，时间长在 \([1,2]\)，四体积为 \(O(s^{-3})\)。在任一边长为 \(2x\ge4\) 的方向，余下截面记为 \(S\)，首指数正部 \(c_+\le C\operatorname{vol}S\)。对该截面指数取 \(r=e^{x\lambda/4}\)，有
\[
 0\le r^8-5r^4+4r^3
   =r^3(r-1)^2(r^3+2r^2+3r+4)
   \le 10 e^{xc_+}r^2(r-1)^2 .
\]
故 \(|Z_{2x}-h_m|\) 由 \(x,3x/4,x/2\) 三个短迹偏差的最大值乘 \(C e^{C x\operatorname{vol}S}\) 控制。每次四体积至少减半，直到各边在 \([1,4]\) 用 G3。沿任一路径所付对数上端之和为 \(O(s^{-3})\)，最后 \(|h_n-h_m|=O(1+|\log s|)\)。这里只需每层有限个形状。

### 2.1　把两带作为一个测试

先证明固定心盘上的正规性。写 \(C(t)=\int H\,dP_t\)，仿主稿 §3 对
\[
   {\mathbb E}_T H\big(U,\tau_{(u+v)e_x+v e_t} V\big)
\]
逐行、逐列作延拓。时间厚度 \(w=o(1)\)，斜法向两处空隙仍有固定正下端。切口上的实高斯及旁向边采用 [#87 §1](../../2026-12-13/physical-shift87/DIAGONAL.md) 和 [#119 §3.1](../physical-slope119/README.md)。每张穿口面满足
\[
 e^{-\beta(1-A\cdot B')}
  =\int e^{\sqrt\beta\,\xi\cdot A-\beta}
          e^{\sqrt\beta\,\xi\cdot B'-\beta}\,d\gamma(\xi).
\]
两半路径积的归一范数为一。反射互换两半，真实 \(2a\) 步核逐点非负且为一层核乘其伴随。斜坐标 \((x+t,(t-x)/2)\) 上的闭缝把整个层连同高斯指标平移 \(-a_x/2\) 模 \(T\)。其阶为 \(2j\)。每个法向层有 \((T/a)(a_y/a)(a_z/a)\) 个顶点，法向长 \(b'\) 付 \(b'Ta_ya_z\) 的四体积减法。去扭后生成元为 \((b'/2,b'/2),(-T,T)\)。当 \(2T/b'\) 为整数，第二根加上该整数倍第一根得 \((0,2T)\)。取 \(b'=2l_0\) 正是 AC9。同一原迹中各段法向长的和为 \(a_x\)。

记本方向的无插入转移为 \(D_s\)，两条包带实际长度为 \(\ell_1,\ell_2\)，余隙复长为 \(g_1,g_2\)，\(\Re g_i\) 有固定正下端。带内保留原路径，先对两个余隙核逐元取模，去掉模至多一的联合测试，再积掉各带路径。因此归一绝对值至多
\[
 Z_T^{-1}\|D_{\ell_1}\|_{\rm op}\|D_{\ell_2}\|_{\rm op}
                    \|D_{g_1}\|_{\rm HS}\|D_{g_2}\|_{\rm HS}.
                                                               \tag{R1}
\]
确实，取模后的两个余隙核保持 HS 范数，闭缝是保测置换。先对实带内做正积分的估计，也说明测试给出两个余隙 HS 核的连续双线性型，因而可对余隙作解析代入。没有要求 \(H\) 分解成乘积。取 \(l_0\) 小于实余隙，\(\|D_{g}\|_{\rm HS}^2=\operatorname{Tr}D_{2\Re g}\le(\operatorname{Tr}D_{2l_0})^{\Re g/l_0}\)，算子范数同样用短迹。普通方向和斜方向的短迹分别由普通 \(Z(T,2l_0)\)、\(Z(2T,l_0)\) 控制，另两轴省略。由固定短时迹及同截面谱顶，两者至多 \(C h e^{C T}\)。分母 \(Z_T\ge e^{c_nT}\)。

每层先按主稿 §3 在真实网格相合处取限，再作双 Chebyshev 展开并置 \(u=-z,v=z\)。所得心盘半径 \(\rho_0>0\) 只依固定几何。含级数常数的粗上端 \(M_n\ge e\) 可取
\[
                     \log M_n\le C_d(1+T+\log h).               \tag{R2}
\]
普通时间轴对一般联合测试需要再估一次。

### 2.2　从普通时间轴跨过交叠区

在 \(w<\sigma=\Re z<\rho_0\) 令 \(a_1=\sigma-w,\ b_1=T-\sigma-w,\ y=\Im z\)。时间上的两条空弧核为 \(W_{a_1+iy},W_{b_1-iy}\)。把第一条拆成 \(W_{a_1}\) 及差。第一项在实带内删去测试，再把三个正段合成 \(W_{\sigma+w}\)。对另一弧逐根取模。第二项用 R1 的两个 HS 范数。于是
\[
 |C(z)|\le
 \frac{e^{c_n(\sigma+w)}Z_{b_1}}{Z_T}
 +\frac{e^{2c_nw}Z_{b_1}}{Z_T}
          |y|\left(\sum_i\lambda_i^2 e^{2a_1\lambda_i}\right)^{1/2}.
                                                               \tag{R3}
\]
第一项逐根使用 \(\langle|\psi_i|,W_{\sigma+w}|\psi_i|\rangle\le e^{c_n(\sigma+w)}\)。严格地说，拆出的实核先取趋于 \(a_1\) 的正整数步，实长偏差在固定层、固定正下端上由 HS 连续性消去。上式在层内细格极限使用。该时间轴函数在实格上与两方向的读数一致，故在重叠开域由唯一性相接。负侧交换次序。同一上端也适用于反向读数。

由 AC10 和 (B)，对 \(2(w+s_*)\le|\Re z|<\rho_0\) 有
\[
              \log^+|C(z)|\le C_d|\Re z|^{-3}.
\]
这里可缩小 \(\rho_0\)。在整个心盘上用 R2。以下给出足以跨缝的次调和估计。若 \(u=\log^+|C|\) 在某点取值 \(M\ge1\)，以该点为心取半径
\[
                   A_d(w+s_*+M^{-1/3})
\]
的盘。在盘落于定义域时，\(u>M/2\) 的点只在宽度至多 \(C_d(w+s_*+M^{-1/3})\) 的竖带内。取 \(A_d\) 充分大，其面积比例至多 \(1/8\)。次平均强制盘中有 \(u\ge2M\) 的点。反复加倍直到超过 R2，所需总路程至多
\[
      C_d M^{-1/3}+C_d(w+s_*)\log(2+\log M_n).
\]
第二项由 AC18 和 R2 趋零。在半径 \(\rho_0/2\) 的内盘若 \(M\) 足够大，所有盘仍在定义域内，给出矛盾。故存在固定 \(\rho>0\)，在 \(|z|\le\rho\) 有与层及测试无关的统一上端。这个论证对每层的任何相容聚点成立，且没有在交叠区将时间带插入直接相乘。

## 3　整圈时移的有限差分

这里回到有限原格。记 \(\mathcal N=\operatorname{Tr}K_T,\ \beta_j=e^{-T E_j}/\mathcal N\)。取实正交谱基，略去零热根。由 AC1，集合
\[
           \mathcal J=\{j:E_j\le c/4\}
\]
的个数在充分晚的层及格上介于 1 与固定整数 \(D\) 之间。确实在其中 \(\lambda_j=c_n-E_j\ge c/2\)。还用到
\[
  1\le\mathcal N\le D+o(1),\qquad
       \sum_i e^{-r E_i}\le C_r h,\qquad
       \sum_i\lambda_i^2 e^{-r E_i}\le C_r \quad(r>0\text{ 固定}).
                                                               \tag{R4}
\]
首式在集合外用 \(C_1 h e^{-(T-1)c/4}\)。整个论证保留 \(\mathcal J\) 内实际多重度。

### 3.1　有号的两带系数

对有向距离 \(w<t\le T/2\)，在两道空弧插入谱基，得到
\[
 C(t)=\frac{1}{\mathcal N}\sum_{i,j}
  e^{-(t-w)E_i-(T-t-w)E_j}a_{ij},\qquad
 a_{ij}=\int H\,dm_{ji}^U\otimes dm_{ij}^V .                   \tag{R5}
\]
这里 \(m_{ji}^U\) 是
\(\psi_j(x)K_w(d\omega)\psi_i(y)\)
推到 \(U\) 的有号测度，\(x,y\) 是带起点、末点的整片。\(V\) 上同理。零宽时两端是同一点，用恒等核。每个有号测度的一范至多一，由 \(K_w\) 的正性、收缩性和 Cauchy 即得。R5 在整个 \(w<t<T-w\) 上有效，故可稍越过对径点作差分。负侧反向绕行，交换两带次序即可，系数可以不同。

令 \(g=K_w f\)，以 \(f(x)K_w(d\omega)g(y)\) 推到 \(U\) 为正基准 \(m_U\)，以 \(g(x)K_w(d\omega)f(y)\) 推到 \(V\) 为 \(m_V\)。两者距相应冷圆边缘一范 \(o(1)\)。这是 AC10–11 对有界可变宽度的应用，指数矩由固定较大时间控制，另有 \(\|g-f\|_2=o(1)\)。在反向绕行时两套基准对调端点，误差相同。由 \(|\psi_j|\le f/\sqrt{\beta_j}\)，
\[
 \int\left|\frac{dm_{ji}^U}{dm_U}\right|^2 dm_U\le\beta_j^{-1},
 \qquad
 \int\left|\frac{dm_{ij}^V}{dm_V}\right|^2 dm_V\le\beta_j^{-1}.
\]
例如第一式先在路径空间使用基准末端密度 \(g(y)^2\)，推到报告空间时用条件期望的二范收缩。因此存在 \(\eta_{\rm lat}=\int |H|^2dR+o(1)\ge0\)，可同时覆盖两个朝向，使
\[
                |a_{ij}|\le\min(1,\beta_j^{-1}\sqrt{\eta_{\rm lat}}).
                                                               \tag{R6}
\]
可直接取两组基准乘积下 \(|H|^2\) 积分的最大值。此处没有用联合测试的矩阵秩。

### 3.2　同时消去所有长弧上的近首根所对应的堆积项

取 \(A_0=4D+4\)，固定 \(\delta>0\) 使 \(b_0=A_0\delta<\rho/64\)。在原格取趋于 \(\delta\) 的同一整步 \(\delta_a\)，以 \(S\) 记在真实时间圆上前移 \(\delta_a\)。用
\[
 \mathcal D=\prod_{\ell\in\mathcal J}
 \left[S+S^{-1}-2\cosh\big((c_n-E_\ell)\delta_a\big)I\right]^2 .
                                                               \tag{R7}
\]
最大位移 \(2D\delta_a<b_0\) 有固定余量。每个括号在整圈有界函数的上确界范数下有界可逆，逆范数至多
\([2\cosh((c_n-E_\ell)\delta_a)-2]^{-1}\)。这是因 \(S,S^{-1}\) 均为等距，用几何级数即可。故 \(\|\mathcal D^{-1}\|_{\infty\to\infty}\le C_d\)，无须 \(\delta_a\) 生成全部格点。

对 \(b_0\le t\le T/2\)，所有移位仍在 R5 的适用范围。谱项乘子为
\[
 \prod_{\ell\in\mathcal J}
 4\left[\cosh\big((E_i-E_j)\delta_a\big)
           -\cosh\big((c_n-E_\ell)\delta_a\big)\right]^2.
\]
它至多为 \(C_d e^{2D\delta_a(E_i+E_j)}\)。当 \(j\in\mathcal J\)，用 \(\ell=j\) 那一个因子的中值差，还可在该上端乘 \(\lambda_i^2\)，因为两自变量之差为 \(-\delta_a\lambda_i\)。于是

* \(j\notin\mathcal J\) 的总贡献为 \(O_d(h^2 e^{-(T/2-O_d(1))c/4})=o(1)\)，由 R4 分别留出固定正时长控制两和。
* \(j\in\mathcal J\) 时，短弧留有 \(t-w-2D\delta_a\ge b_0/3\)，按 R4 支付 \(\lambda_i^2\) 加权和。长弧的 \(e^{-(T-t-w-2D\delta_a)E_j}/\mathcal N\le C_d\sqrt{\beta_j}\)。与 R6 相乘至多 \(C_d\eta_{\rm lat}^{1/4}\)，用 \(\min(\sqrt{\beta_j},\sqrt{\eta_{\rm lat}/\beta_j})\le\eta_{\rm lat}^{1/4}\)。

负时同理，因差分对两个次序相同。由此在模 \(T\) 的最短距离下有
\[
  \sup_{b_0\le |t|\le T/2}|(\mathcal D C)(t)|
                       \le C_d\eta_{\rm lat}^{1/4}+o(1).          \tag{R8}
\]
长弧根的权在 \(t\) 接近 \(T/2\) 时仍按实际距离保留。若只用一个以 \(c_n\) 为中心的二阶因子，\(E_j\) 的残差会与另一弧的整个热秩相乘。

## 4　恢复重叠时段并证明 (A)

置 \(\eta=\limsup\int |H|^2dR\)。固定层内过相容子列，保留 \(\mathcal J\) 的个数和 R7 的有限系数极限。这里无需跨格识别同一根，遇门槛仅沿选定组取列。§2 的心盘函数在这些移位下给出 \(\mathcal D C\) 的层内解析极限 \(F\)。在 \(|z|\le32b_0\) 上，所有所需移位都落在已恢复统一上端的盘内，故 \(|F|\le C_d\)。实格导数包络与层内收敛也保证，原格 \(|t|\le b_0\) 的任一上确界聚点由这类 \(F\) 控制。

取任意固定整数 \(m\ge1\)，在 \([2b_0,3b_0]\) 上取 \(m+1\) 个等距节点。原格先用整步逼近这些节点。沿所用层列，R8 给每个节点的模的上端 \(C_d\eta^{1/4}\)。在 \(|x|\le b_0\) 上，Lagrange 基绝对值和至多
\[
 (4m)^m\sum_{i=0}^m\frac1{i!(m-i)!}\le (8e)^m .
\]
沿 \(|z|=32b_0\) 用 Cauchy 插值余项，每个零点因子的比至多 \(4/29\)。故
\[
 \limsup\sup_{|t|\le b_0}|(\mathcal D C)(t)|
       \le C_d\left[(8e)^m\eta^{1/4}+4^{-m}\right].
\]
若 \(\eta=0\)，先取上述先后限，再送 \(m\to\infty\)。若 \(0<\eta\ll1\)，取 \(m=\lfloor\log(1/\eta)/24\rfloor\)，得 \(C_d\eta^{1/24}\)，较大 \(\eta\) 由常数吸收。合并 R8，在原格用 R7 的统一逆范数即得 (A)。这一步只对已经加细的一层使用复盘内的节点极限，逆算子估计本身始终是有限循环群上的不等式。

## 5　保留端部原边和按真实子事件作判别

下列写法把 (A) 用到条件试验。两律可在逐格不同的空间上。写 \(P\triangleleft R\) 表示对任意事件列 \(R(E)\to0\Rightarrow P(E)\to0\)。同样适用于 \([0,1]\) 值的随机验收函数。取任意真实时移 \(t=t_n\) 并记 \(P=P_t\)。由 (A)，\(P\triangleleft R\)，并有幂次上端 \(\gamma=1/24\)。

**保留原位。** 令 \(A=A(U),B'=B'(V)\) 取出两带各自指定的端部信息，允许两端局部原边、位置和其它带内记录同时保留。设 \(Z=(A,B')\)。先按真联合律抽 \(Z\)，固定这些信息，再比较真条件律与独立补抽。两种独立补抽均满足
\[
 \boxed{\quad
 P\triangleleft P_Z(dz)\,Q_U(du\mid A)\,Q_V(dv\mid B'),\qquad
 P\triangleleft P_Z(dz)\,P(du\mid Z)\,P(dv\mid Z).
 \quad}                                                        \tag{R9}
\]
条件核在每个有限原格作，先对完整原边或标准 Borel 报告使用。判别可依 \(Z\) 选择。结论按真实端部信息的概率平均，也适用于给出有固定正概率下端的端部事件后作比较。

证明第一式，在 \(dP_Z/dR_Z<\epsilon\) 的地方真质量至多 \(\epsilon\)，其余处旧参考 \(R\) 所付的误报至多新参考的 \(1/\epsilon\) 倍。由 (A) 再送 \(\epsilon\downarrow0\)。第二式在每侧的真条件边缘对第一式相应条件边缘的密度小于 \(\epsilon\) 处各付真质量至多 \(\epsilon\)，其余两因子合付 \(\epsilon^{-2}\)。原格的绝对连续性来自原作用正权和两支架不交，推前与条件化按相应边缘几乎处处使用。对任意联合给定量 \(Z=Z(U,V)\)，第一步仍给 \(P\triangleleft P_Z R(\cdot\mid Z)\)。若该给定量同时混合两带，参考条件律本身可能有依赖。R9 没有声称对零概率端点逐点成立，也没有把横跨空隙的整张外部片当成带内信息。

**真实子律。** 设非负子概率 \(\sigma\) 在一范 \(o(1)\) 内由 \(P\) 的某个子律给出，边缘为 \(\sigma_U,\sigma_V\)。对任意联合事件 \(E\)，
\[
 \boxed{\displaystyle
 \limsup\sigma(E)\le C_d
  \left[\limsup(\sigma_U\otimes\sigma_V)(E)\right]^{1/26}.}
                                                               \tag{R10}
\]
可先用实际子律。去掉两边 \(d\sigma_U/dQ_U<\epsilon,\ d\sigma_V/dQ_V<\epsilon\) 的部分，代价至多 \(2\epsilon\)，再把余下部分在 \(R\) 下的概率用 \(\epsilon^{-2}(\sigma_U\otimes\sigma_V)(E)\) 控制。在 (A) 后优化 \(\epsilon\)，指数为 \(\gamma/(1+2\gamma)\)。一般给定 \(\sigma\) 时再用一范逼近。这个比较允许选子事件时用两带之外的真实原场，实验报告仍只含两带。无需假设给出选择位后各段仍是无条件的桥。

## 6　能承受约 \(\log h\) 次取样的普通号

为证明 (C)，需要在窄时间带里同时估计约 \(h\) 个频率。仅有任意固定片数的同号乘积近似，不能据此让片数增长。这里改用 [#118 C2–7](../physical-label118/CIRCLE.md) 的分割控制同号存活，再在每个保留类内估计指数矩。

### 6.1　定量投影

该页使用的 \(X_n J_n=O(1)\) 由 [CP2](../physical-compression129/README.md) 在参考截面的固定时长直接给出，因 \(X_n=h+O(1)\)，\(J_n\) 是时长 \(1,33/2,32\) 的对数迹中点差，共同线性项抵消后为 \(O(1/h)\)。取该页的实投影 \(P^\circ\)，保留该页校准指数至少 \(-1\) 且实际三动量全零的根。其谱顶 \(\log(\operatorname{Tr}K_1/\operatorname{Tr}K_2)=c_n+\log(Z_1/Z_2)=c_n+O(1/h)\)，只用于选择投影。以下所有带核仍为主稿的 \(K_s\)。写
\[
 m=\operatorname{rank}P^\circ=h+O(1),\qquad
 \ell(x)=P^\circ(x,x),\quad d\ell=\ell(x)dx,\quad
 \pi^\circ=\ell/m,\quad
 \theta(x,y)=P^\circ(x,y)/\sqrt{\ell(x)\ell(y)}.
\]
零行略去。由 C3 和 AC1，
\[
 \|\pi^\circ-\pi\|_1=O(h^{-1/2}),\qquad
        \|W_t-P^\circ\|_{\rm HS}^2=O_t(1)\quad(t>0\text{ 固定}).
                                                               \tag{R11}
\]
确实窗内 \(e^{t\lambda_i}-1\) 的平方和有界，一范和至多 \(O_t(\sqrt h)\)。窗外由 AC1 的二阶矩和非零格动量热权控制。对 \(W_{2r}\) 的归一对角应用迹范数上端得第一式。

用 C5–6 的平移不变分割 \(D_l\)，\(1\le l\le m,\ \ell(D_l)=1\)，记其号为 \(J^\circ\)。每个类给单位向量 \(e_l=1_{D_l}\sqrt\ell\)、概率 \(\mu_l=e_l^2dx\)、乘子 \(M_l=1_{D_l}\)，并置 \(\Pi^\circ=\sum_l|e_l\rangle\langle e_l|\)。本节的 \(e_l,\mu_l\) 都指该新分割。C5–6 给
\[
 \iint \theta^2(1-\theta)\,d\ell\,d\ell
       +\iint_{\{J^\circ(x)\ne J^\circ(y)\}}\theta^2\,d\ell\,d\ell
                  \le C h L^{-4/3}.
\]
由于 \(\iint\theta^2\,d\ell\,d\ell=m=\sum_l\ell(D_l)^2\)，在同号部分积 \(1-\theta^2\) 正好是异号部分积 \(\theta^2\)。用 \(1-\theta\le2(1-\theta^2)+\theta^2(1-\theta)\)，得到
\[
 \boxed{\displaystyle
 \sum_l\|(1-P^\circ)e_l\|_2^2
 =\tfrac12\|P^\circ-\Pi^\circ\|_{\rm HS}^2
 =\sum_l\iint_{D_l^2}(1-\theta)d\ell\,d\ell
                       \le C h L^{-4/3}.}                       \tag{R12}
\]
这一步保留平方误差，后面乘片数时仍趋零。

回到 CL21 的号只需一个方向。普通 \(4r\) 圆上相距 \(2r\) 的两片，按 C7 给 \(J^\circ\) 错配 \(o(1)\)，也可直接在异号集用 R11 和 C6。按 CL21，这对片在一范 \(o(1)\) 内等于先给同一 \(J\)，再按其普通条件律独立抽两次。两次 \(J^\circ\) 同号概率不超过按 \(J\) 猜 \(J^\circ\) 的最大成功率。故有确定映射 \(\sigma_0\) 使
\[
                  \pi\{J^\circ\ne\sigma_0(J)\}=o(1).             \tag{R13}
\]
可直接把 \(J\) 的名单逐项送入 \(\sigma_0\) 再去重。对概率表，把同一像的入选概率相加后截到一。预算不增加，\(\min(q,B\pi)\) 下至多损失 \(o_B(1)\)。

### 6.2　只取两单片的共同部分

令
\[
           v=\min(f,\sqrt{B\pi^\circ}),\qquad
           a_l=\langle e_l,v\rangle,\qquad
           \zeta_l=a_l^2\le\|M_lv\|^2\le B/m .
\]
由 R11，\(v^2\) 距 \(\min(q,B\pi)\) 一范 \(o_B(1)\)。还有
\[
 \|v-\Pi^\circ v\|_2=o_B(1),\qquad
              v^2 dx=\sum_l\zeta_l\mu_l+o_{1,B}(1).             \tag{R14}
\]
这里和下文 \(o_{1,B}(1)\) 表示固定 \(B\) 下一范趋零。给出证明，以免把 AC2 第二式加回原场。令 \(y=v-\Pi^\circ v\)。在各类下对 \(f/\sqrt{\pi^\circ}\) 作截断 \(u\mapsto\min(u,\sqrt B)\)，它单调且 1-Lipschitz。两次独立抽样的截断差平方不超过原差乘截断差，故 \(\|y\|^2\le\langle f,y\rangle\)。又 \(|y|\le 2\sqrt{B\pi^\circ}\)。

固定小的 \(\epsilon>0\)，令 \(B'_\epsilon=\sum_l M_lW_\epsilon M_l\)。由 R11–12，\(\|B'_\epsilon-\Pi^\circ\|_{\rm HS}^2=o_\epsilon(h)\)。对 \(|u|\le C\sqrt{\pi^\circ}\)，逐类二范平方至多 \(C^2/m\)，故
\[
 \left|\langle u,(B'_\epsilon-\Pi^\circ)u\rangle\right|
       \le \frac{C^2}{\sqrt m}\|B'_\epsilon-\Pi^\circ\|_{\rm HS}
       =o_\epsilon(1).
\]
余核 \(W_\epsilon-B'_\epsilon\) 逐元非负，在 \(\sqrt{\pi^\circ}\) 上的二次型至多 \(e^{c_n\epsilon}-1+o_\epsilon(1)\)。利用 \(\Pi^\circ y=0\) 得 \(\langle y,K_\epsilon y\rangle\le 4B(1-e^{-c_n\epsilon})+o_{\epsilon,B}(1)\)。先以 AC11 把 \(\langle f,y\rangle\) 换成 \(\langle f,K_\epsilon y\rangle\)，再用 \(0\preceq K_\epsilon\preceq I\) 和 Cauchy。先取原限序再送 \(\epsilon\downarrow0\) 得 R14。

## 7　同号路径和频率集中

### 7.1　两个不同的谱精度

取
\[
    s=L^{-7/6},\qquad k=\lceil A L\rceil,\qquad
              w=(k-1)s,\qquad t_0=k s,                         \tag{R15}
\]
其中 \(A\) 是稍后按固定误差选取的常数。用趋于 \(s\) 的同一真实正偶步，网格时刻为它的倍数。总长 \((2k-1)s=O_A(L^{-1/6})\) 满足 AC18。这里的 \(s\) 小于 §2 的 \(s_*\)。不对 \(W_s\) 使用 R11 的固定时间 HS 上端。

令 \(A_l=M_lK_s M_l\)，是正半定收缩。首先，
\[
       1-\langle e_l,A_le_l\rangle
           \le C s+\|(1-P^\circ)e_l\|^2.                        \tag{R16}
\]
因为 \(P^\circ\) 上 \(E_i\le C\)。其次，删去 \(o(h)\) 个类后，
\[
       \sup_{l\ \text{留下}}\|A_l-|e_l\rangle\langle e_l|\|_{\rm op}
                              =o(1).                            \tag{R17}
\]
为证后式，取 \(\Delta=\delta_0 L^{4/3}\)，\(\delta_0>0\) 充分小。\(P^\circ\) 之外、原指数 \(\lambda_i\ge-\Delta\) 的投影 \(Q^\circ\) 秩至多 \(O(h^{1/2})\)。具体地，在 \(v_0=B_0 L^{-1/3}\) 用 [#118 C2、C5 的中间窗计数](../physical-label118/CIRCLE.md)。\(\lambda_i\ge-1/2\) 的被删根仅有 \(O(1)\) 个，由非零动量热权。其余根数至多
\[
       C e^{v_0\Delta}v_0^{-2}\exp(C v_0^{-3}).
\]
先取 \(B_0\) 大，后取 \(\delta_0\) 小即可。此处只需 C2 在 \(v_0/2,v_0,3v_0/2\) 的中心差，三者仍大于 \(2^{-n}\)。

在 \(P^\circ\) 上 \(K_s-I\) 的范数为 \(O(s)\)，在 \(I-P^\circ-Q^\circ\) 上 \(K_s\) 的范数至多 \(e^{-\Delta s}\to0\)。余下的两组块 \(M_l(P^\circ-\Pi^\circ)M_l\)、\(M_l K_s Q^\circ M_l\)，HS 平方和分别至多 \(C h L^{-4/3}\)、\(O(h^{1/2})\)。删掉任一块 HS 范数超过 \(L^{-1/3}\) 的类即得 R17。R16 用于支付连续存活，R17 只在固定误差下控制指数矩。不能把 R17 的误差直接乘 \(k\)。

### 7.2　在同一条原带内保留 \(2k\) 张片

在这些连续时刻取子律
\[
 d\Gamma_l=(M_lv)(x_1)
     \prod_{i=1}^{2k-1} A_l(x_i,x_{i+1})\,
                   (M_lv)(x_{2k})\prod_{i=1}^{2k}dx_i .
\]
每条弧可用原条件桥补全。因 \(v\le f\)，\(\sum_l\Gamma_l\) 及其任何子和由 \(fK_{(2k-1)s}(d\omega)f\) 支配，依 AC11 在一范 \(o(1)\) 内是冷圆子律。总质量满足
\[
       \sum_l\left|\Gamma_l(1)-\zeta_l\right|=o_{A,B}(1).
                                                               \tag{R18}
\]
确实，两端将 \(M_lv\) 换成 \(a_l e_l\) 的质量绝对误差之和至多 \(2\|v-\Pi^\circ v\|_2\)，由收缩及 Cauchy。对 \(0\preceq A_l\preceq I\) 有 \(I-A_l^{2k-1}\preceq (2k-1)(I-A_l)\)。由 R16、R12，剩余总损失至多
\[
              C_B k(s+L^{-4/3})=o_{A,B}(1).
\]
被 R17 删去的类合计质量也为 \(o_B(1)\)。以上没有要求整条链在总变差下接近 \(2k\) 次独立重抽。

### 7.3　同时比较 \(m\) 个频率

对 \(J^\circ\) 的入选概率 \(G_j(Y)\) 令
\[
             p_{lj}=\int G_j(Y)\,d\mu_l,\qquad
                      \sum_{j=1}^m p_{lj}\le b .
\]
前 \(k\) 张在原位置读 \(Y\)，后 \(k\) 张在沿 \(x\) 平移半周的另一条带读同一报告。两处分别给出 \(m\) 个经验均值 \(\widehat p_j^U,\widehat p_j^V\)。原片分割和 \(\mu_l\) 平移不变，故两处目标同为 \(p_{lj}\)。这是 (A) 的两带，实际相对时间移为 \(t_0\)。给任意固定 \(\epsilon>0\)，可选固定 \(A=A(\epsilon)\)，使
\[
 \sum_{l\ \text{留下}}
    \Gamma_l\left\{\max_{j,\ W=U,V}|\widehat p_j^W-p_{lj}|>\epsilon\right\}
                                   =o_{\epsilon,B}(1).          \tag{R19}
\]
为证此式，固定一列和一处位置，记 \(F=G_j-p_{lj}\)，平移位置时相应改变 \(G_j\)。有 \(|F|\le1,\ \int Fd\mu_l=0\)。令 \(D_\theta\) 为乘以 \(e^{\theta F/2}\) 的算子。对 \(|\theta|\le1\)，R17 给
\[
 \|D_\theta A_l D_\theta\|_{\rm op}
             \le \int e^{\theta F}\,d\mu_l+e^{|\theta|}o(1)
             \le \exp(C\theta^2+o(1)).
\]
最后一步也可由二阶 Taylor 余项得到，误差对保留类、列及位置一致。在 \(\Gamma_l\) 的前半或后半乘 \(k\) 个 \(e^{\theta F}\)，中间为 \(k-1\) 个上述算子，另半段用收缩，两只外端共付 \(e^{|\theta|}\)。指数矩至多
\[
       \|M_lv\|^2 e^{|\theta|}\exp[(k-1)(C\theta^2+o(1))].
\]
对 \(\pm\theta\) 取固定充分小的 \(|\theta|\asymp\epsilon\)，在充分晚的层尾概率至多 \(C\|M_lv\|^2 e^{-c_1 k\epsilon^2}\)。取 \(A\) 使 \(c_1 A\epsilon^2>2\)，对 \(m=h+O(1)\) 列和两位置求并即得 R19。这里允许 \(k\,o(1)\) 增长，因为它被固定 \(\epsilon\) 下的负指数吸收。

## 8　从两带判别到原片名单

固定 \(0<u<1\)，保留 R17 的类中满足 \(p_{ll}\ge u\) 的集合 \(I\)。取 \(\epsilon=u/10\)，依 R19 预选 \(A\)。令 \(\sigma\) 是 \(\sum_{l\in I}\Gamma_l\) 推到上述两带的子律。由 R18–19，事件
\[
       E=\{\max_j|\widehat p_j^U-\widehat p_j^V|\le2\epsilon\}
\]
满足 \(\sigma(E)=\sum_{l\in I}\zeta_l+o_{u,B}(1)\)。实际验收只读两套频率，无需看到隐号及是否被选中。

在独立边缘子律 \(\sigma_U\otimes\sigma_V\) 下，先分别按两个源类 \(l,l'\in I\) 展开。除 R19 的总误差外，验收要求 \(|p_{lj}-p_{l'j}|\le4\epsilon\) 对全部 \(j\) 成立。取 \(j=l\) 得 \(p_{l'l}\ge u-4\epsilon\ge u/2\)。给定 \(l'\)，这样的 \(l\) 最多 \(2b/u\) 个。每个 \(l\) 的实际质量至多 \(\|M_lv\|^2\le B/m\)，所以
\[
        (\sigma_U\otimes\sigma_V)(E)
                    \le 2Bb/(mu)+o_{u,B}(1).
\]
由 R10，若 \(b=o(h)\)，必有 \(\sum_{l\in I}\zeta_l=o_{u,B}(1)\)。在其余保留类上命中率小于 \(u\)，R17 删除的类只付 \(o_B(1)\)。R13–14 给原号的共同质量命中上端至多 \(u+o_{u,B}(1)\)。最后送 \(u\downarrow0\) 证明 (C)。整个推理允许逐格选取入选表，因而给上确界。在固定 \(B\) 下，保留 R10 的指数再优化 \(u\)，还得到
\[
 \limsup \sup_{\sum_j G_j\le b}
     \int \min(q,B\pi)\,G_{J(x)}(Y(x))\,dx
   \le \min\!\left(1,\ C_d\left[B\limsup(b/h)\right]^{1/27}\right).
                                                               \tag{R20}
\]
这里 \(u\) 和相应的 \(A\) 均在送层之前固定。R10 的常数只用固定几何余量和上游界，对满足 AC18 的这些宽度相同。

**原片后果。** 若普通片上有 \(o(h)\) 名单以 \(1-o(1)\) 概率命中，在它的成功集上用 (C) 取 \(B=1\)，在失败集上用 \(\pi\)，得 \(\int\min(q,\pi)=o(1)\)。因此存在普通概率趋零、冷概率趋一的单片事件，可直接取 \(\{q>\pi\}\)。若加 AC2 第二式，则先固定 \(B\) 用 (C)，再送 \(B\to\infty\)，对 \(q\) 本身也有任意 \(o(h)\) 名单命中率趋零。此时
\[
                  H_q(J\mid Y)=(1-o(1))\log h .
\]
下端可令名单收取所有后验至少 \(h^{-1+\delta}\) 的字母，数目至多 \(h^{1-\delta}\)，再送 \(\delta\downarrow0\)。上端用 CL21 的类数。保留任意完整原边只限于所述空间带。这里尚未证明能在普通片上构造这样的成功名单，也未由普通热迹自动推出 AC2 第二式。

## 9　普通号给出的整带条件律

本节仍不加 AC2 第二式。沿用 R12 的平移不变号 \(J^\circ\)，设 \(\nu_l\) 是 \(\mu_l\) 在单片空间带 \(Y\) 上的边缘。可取所有原边的联合律。写
\[
   d_{ll'}={\rm TV}(\nu_l,\nu_{l'}),\qquad
   N_\tau(l)=\sum_{l':d_{ll'}\le\tau}\zeta_{l'} .
\]
权 \(\zeta_l\) 取 R14 的共同部分，允许总和小于一。对任意固定 \(0<\alpha<1/6\)，取 \(\tau=L^{-\alpha}\)。有
\[
 \boxed{\displaystyle
     \limsup\sum_{l:N_\tau(l)\le\delta}\zeta_l
                         \le C_d\delta^{1/26}\qquad(\delta>0).}
                                                               \tag{R21}
\]
所以至多 \(\lceil1/\delta\rceil\) 个 TV 直径 \(4\tau\) 的组就能收容 \(\int\min(q,B\pi)-C_d\delta^{1/26}-o(1)\) 的质量。确实在 \(N_\tau(l)>\delta\) 中贪取两两距离大于 \(2\tau\) 的极大集合，半径 \(\tau\) 的球不交，半径 \(2\tau\) 的球覆盖余下好行。也可将 \(\mu_l\) 换成普通 \(\pi\) 给 \(J^\circ=l\) 的条件律，略增半径即可。由 R11，条件律 TV 按 \(1/m\) 平均为 \(O(h^{-1/2})\)，删去误差超过 \(\tau\) 的行只损失 \(o_B(1)\) 的共同质量。

**证明。** 对每对 \(l,l'\) 选一个 \([0,1]\) 值的测试 \(G_{ll'}(Y)\) 实现 TV 差，可在各原格分别取 Hahn 分解。把这些至多 \(m^2\) 个测试排成一表。取
\[
 \epsilon=\tau/10,\qquad
 1+2\alpha<p<4/3,\qquad s=L^{-p},\qquad
             k=\lceil A L/\epsilon^2\rceil .
\]
按 R15 的同一格步和位置取两带。此时 \(w\log(2+\log h)\to0\)，R18 的代价 \(C_B k(s+L^{-4/3})\to0\)。R17 删除后，块算子误差至多
\[
        C(s+L^{-1/3}+e^{-\delta_0 L^{4/3-p}})
                              =o(\epsilon^2).
\]
故 R19 的指数矩证明仍可用 \(|\theta|\asymp\epsilon\)，取 \(c_1 A>3\) 同时覆盖全部测试。该证明对单个频率只要求值域在 \([0,1]\)，不使用名单预算。

在 \(I=\{l:N_\tau(l)\le\delta\}\) 中仅取 R17 留下的类，依 §8 形成子律 \(\sigma\)。用两边各测试频率差的最大值至多 \(2\epsilon\) 验收。真实子律的成功质量是 \(\sum_{l\in I}\zeta_l+o(1)\)。在独立边缘下，除去 R19 的误差，两个源类 \(l,l'\) 必有 \(d_{ll'}\le4\epsilon\)，因为表中含针对这一对的测试。用 R18 一次性把两套类权换成 \(\zeta\)，所余独立成功质量至多 \(\delta\)。R10 给 R21。

## 10　加 AC2 时整带只需有限组

本节加 AC2 第二式。写 \(p_l=q(D_l)\)，取 R4 中近首根数的上端 \(D\)。存在由 \(J^\circ\) 确定、至多 \(D\) 个值的分组 \(S\)，使
\[
 \boxed{\displaystyle
 \sum_l p_l\,{\rm TV}\big(\mathcal L_q(Y\mid J^\circ=l),
                           \mathcal L_q(Y\mid S=S(l))\big)=o(1).}
                                                               \tag{R22}
\]
\(S\) 可依格和所给空间带选择。这个结论对整份条件律取 TV，故允许对各号用不同测试。下文不把 AC15 的单个测试上端直接移到这个平均 TV 上。

**有限组的来源。** 由 AC2 和 R11，先在 R14 固定 \(B\)，再送 \(B\to\infty\)，有 \(\|f-\Pi^\circ f\|_2=o(1)\)。因平方密度一范差趋零，
\[
       \sum_l p_l\,{\rm TV}\big(\mathcal L_q(Y\mid J^\circ=l),\nu_l\big)
                   =o(1).
\]
对任意 \([0,1]\) 值的 \(F(Y)\)，令 \(r_F(l)=\int F\,d\nu_l\)。有
\[
      \|(I-K_1)\big[f\,r_F(J^\circ)\big]\|_2=o(1),                 \tag{R23}
\]
其中 \(I-K_1\) 作用于整个乘积。为核对此式，用 R11–12 按 AC3 的整类删除使各固定正时长的同号块算子趋于类投影，只需预定可数表。被删的 \(o(h)\) 类在 \(\pi^\circ\) 和 \(q\) 下质量均趋零。AC3–6 的证明以 \(\pi^\circ,\Pi^\circ\) 为参考逐项适用，删类对 \(Ff\) 的投影误差为 \(o(1)\)。AC14 第一式只涉及 \(Ff\) 和实际能量。和 AC6 合并得任一固定 \(\eta>0\) 下，\(\Pi^\circ(Ff)\) 在 \(E\ge\eta\) 的二范趋零。该投影与 \(f\,r_F(J^\circ)\) 二范相差 \(o(1)\)，再送 \(\eta\downarrow0\) 得 R23。

取任意固定个数的这类测试，可随格改变，把 \(r_F\) 排成向量 \(r\)。在原正测度 \(f(x)K_1(x,y)f(y)\,dxdy\) 下，两个边缘距 \(q\) 一范 \(o(1)\)。展开平方并用 R23，得两端 \(r\) 之差的平方积分趋零。对单位立方上的每个固定 Lipschitz 函数 \(G\)，两端 \(G(r)\) 的差也有同样性质，所以
\[
 \langle fG(r),(I-K_1)fG(r)\rangle=o(1).
\]
在 \(\mathcal J\) 外 \(I-K_1\ge 1-e^{-c/4}\)。于是 \(r\) 在 \(p_l\) 下的任何弱极限至多有 \(D\) 个支撑点。否则在 \(D+1\) 个不同支撑点周围选互不相交的正质量邻域，各取一个 Lipschitz 帽函数。所得 \(D+1\) 个两两正交且范数有正下端的向量同时距秩至多 \(D\) 的空间 \(o(1)\)，矛盾。

**从有限测试到 TV。** 若不能用 \(D\) 个行代表使到最近代表的平均 TV 趋零，则沿子列存在固定 \(\kappa>0\)，任何 \(D\) 个半径 \(\kappa\) 的行中心球外都有至少 \(\kappa\) 的 \(p\) 质量。固定充分大的 \(B\)，使 \(\sum_l(p_l-\zeta_l)<\kappa/4\)，这由 AC2、R11、R14 及 \(p_l\ge\zeta_l\) 成立。再取固定小 \(\delta\) 使 R21 右侧小于 \(\kappa/4\)。可依次选出 \(D+1\) 个两两距离大于 \(\kappa\) 的行，各自半径 \(\tau\) 的邻域有 \(p\) 质量至少 \(\delta\)。用这 \(D+1\) 行两两之间实现 TV 的有限个测试组成上段的 \(r\)。各中心向量两两在某坐标相差大于 \(\kappa\)，每个中心的 \(\tau\) 邻域映到向量上至多偏离 \(\tau\)。令中心向量及分布同时取子列极限，得到 \(D+1\) 个不同的正质量点，矛盾。按最近行代表分组，再用组内平均和三角不等式即得 R22。

**两条分离空间带。** 若 \(Y'\) 是同片上与 \(Y\) 沿 \(x\) 分离的另一组原边读数，保留两道固定空隙，则同一个 \(S\) 给
\[
 {\rm TV}\left(\mathcal L_q(Y,Y'),
    \sum_s q(S=s)\,\mathcal L_q(Y\mid S=s)
                         \otimes\mathcal L_q(Y'\mid S=s)\right)=o(1).
                                                               \tag{R24}
\]
确实，§2 已对任意联合测试给出统一内盘上端，故可用 Cauchy 导数界把第二带移至时间 \(s_*\)，在先后限下只费 \(O(s_*)+o(1)\) 的 TV。由 (B)、AC1，
\[
 \|W_{s_*}-W_{2r}\|_{\rm HS}^2
      =Z_{2s_*}-2Z_{s_*+2r}+Z_{4r}=o(h).
\]
结合 R11–12 和 \(e^{-c_ns_*}\to1\)，有 \(\|K_{s_*}-\Pi^\circ\|_{\rm HS}^2=o(h)\)。删去 \(o(h)\) 个同号块后，留下各块的 HS 误差一致趋零。对每块以 \(f(x)f(y)\) 配对绝对误差，至多花该块 HS 误差乘 \(p_l\)。删去的质量由 AC2 控制。核 \(f(x)\Pi^\circ(x,y)f(y)\) 在留下块上的总质量已趋一，且 \(fK_{s_*}f\) 是正测度、总质量至多一，故异号及余块的质量也趋零。AC11 和 \(\|f-\Pi^\circ f\|_2=o(1)\) 把真实两片律换成 \(\sum_l p_l\mu_l\otimes\mu_l\)，一范误差 \(o(1)\)。投到两个报告，对 \(Y\) 用 R22，把 \(Y'\) 的同组各项相加，得到 R24。R24 是未给出分组时的联合律近似，未断言在每个指定组内两带已经独立。
