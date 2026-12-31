# 第 208 轮　用李括号抵消时间键的端点转动

2026-12-26，诺特路，式号 NH。[本轮输入](../physical-price208/INPUT.md) · [NG](../physical-reverse207/README.md) · [NB](../physical-source206/README.md) · [FL](../physical-flow205/README.md) · [有限复算](check.py) · [实数与有限和引理](Audit.lean)

**原格上的结论。** 给定一张初片 \(u\)，从一头首层电面的力出发。事前任选一段短的正物理长度，把这段内的空间片用真时间键逐片搬至初片标架。现在将首末两张**已搬运**的片都钉住，只在中间的空间边上作分部。用对空间边的普通梯度和各片的点规导数，后者按时间上的 Dirichlet 逆差分配对。所得一侧费用与整条真补弧 FL27 的最优费用逐 \(u\) 双向可比，只有指数小的加法误差，见 NH18、22–26。时间键及末端权的导数都已消去。给定两端后的内部权只有磁面及相邻片逐边的欧氏内积，端点外部权仍留在真实平均里。

有三项可分开使用的估计。

* 在任意给定的空间片和外场下，对 \(D\asymp N\)，要让 \(D\) 步的时间键积沿指定方向 \(t\) 转动，模方费用至少 \(|t|^2/D\)。NH6–13 用真实加权散度构造试场，**精确**实现该端点速度，条件平均模方至多 \((1+o(1))|t|^2/D\)，每单位输入的散度二矩可比任一指定负幂小。输入方向可以读整张初片及已经走过的前段。这个结果不需键后验有统一谱隙。
* NH28–34 还把试场模方中的矩阵求逆换成只读 \(O_{p,\epsilon,T}(\sqrt{\log N})\) 格邻域的运算，乘法误差至多 \(1+\epsilon\)，加法误差任意幂小。这个局部性只指**给定空间试场后**核算它的代价。没有假定试场本身是短程的。
* NH38–53 只用单根空间边热浴，以及同一顶点在一个连续区间上的共同规变热浴。后者的角度权只读两端电面。每个时间切口可预先只选至多 49 个搭档，仍与整弧 FL27 有界等价，可免求逆。

未证纯空间剩余费用乘 \(N\) 后在指定正峰有界。以下先证时间键的上端，再说明它把哪些未知量从检验里拿掉。

## 1　真底、原速和时间键积

四维各向同性基本表示 \(SU(2)\) Wilson，每一正边用单位三球概率 Haar，反行取逆，正面实半迹一次。保留真实时间键、点规、Gauss 正热迹、原相、通量、动量、全部整数重数及共同四体积减法。按 [WN §1](../physical-window202/README.md) 和 [NG §1](../physical-reverse207/README.md) 的普通 S1 全尾，标准盒 \(u_m(4,8,32)\)、单位热长上 \(X_m=1/\sum_i p_{mi}^2\) 有界，\(X_m\sum_i p_{mi}(X_mp_{mi}-1)^2=O(1)\)，普通压力正峰同一提取。用 \(u_m=2^mu_0\) 量长，工作圆 \((4,T,8,32)\) 的第一轴作时间，整圈 \(N\) 步，\(8\mid N\)，各周期至少六且为偶数。固定整数 \(T\) 先定有限物理菜单、宽度、精度和整步余量，按原外盒、各盒充分细的相容格、增层、最后增 \(T\) 的顺序。\(o_*(1)\) 读至固定菜单层限。沿 [原裸史](../physical-drift198/README.md) 用 \(\beta\to\infty,\ \beta=O(\log N)\)。只在接回硬编号及根数时加换轴首分量内 [BU28](../physical-bulk201/README.md) 的单片消失。

记 \(U=X_0=u,\ U\sim\pi,\ Y=X_{N/2}\)，\(n\asymp_T N^3\) 为一片空间正边数，\(E_u\) 是给 \(u\) 的全部真补弧条件积分。令 \(g_j\) 为从 \(j\) 到 \(j+1\) 的一层时间键，随顶点逐点相乘。对 \(e=ab\)，令
\[
 \begin{gathered}
 (k\cdot x)_{ab}=k_a x_{ab} k_b^{-1},\qquad
 (G_x b')_{ab}=b'_a x_{ab}-x_{ab}b'_b,\qquad b'_a\in\operatorname{Im}\mathbb H,\\
 H_0'=1,\quad H_{j+1}'=H_j'g_j,\quad z_j=H_j'\cdot X_j,\quad z_0=u,\\
 X_{+,v}=\sqrt\beta\sum_{e}v_e\cdot z_{1,e},\qquad
 C_v=X_{+,v}-E_u X_{+,v},\quad Q(u)[v]=
   \langle C_v,(1+N^2 H)^{-1}C_v\rangle_u .
 \end{gathered} \tag{NH1}
\]
点间内积为四元数欧氏内积。\(v\in T_u\) 可依赖整张 \(u\)，一律整列处理。写 \(\mathsf D=\beta^{-1/2}d,\ \delta=\mathsf D^*\)，在原补弧所有活动槽上 \(H=\delta\mathsf D\)。各伴随总按正在使用的真密度。辅助下标 \(D\) 只记步数。

### 1.1　切向导数的符号

记 \(L_j(a)\) 为不带缩放的向量场，唯一活动槽是时间键 \(g_j\)，在那里速度为 \((\operatorname{Ad}_{(H_j')^{-1}}a)g_j\)。若 \(a\) 只在某顶点非零，只动该键。它对 \(H_i'\) 的速度为 \(0\)（\(i\le j\)）或 \(aH_i'\)（\(i>j\)）。相同指标中各顶点方向合写，叉积逐顶点取。实际作用于函数的括号为
\[
 [L_i(a),L_j(b)]=-L_{\max(i,j)}([a,b]),\quad [a,b]=2a\times b,\qquad
 \sigma_j\cdot a=\delta_0 L_j(a)=-\beta\sum_e z_{j,e}\cdot (G_{z_{j+1}}a)_e .
 \tag{NH2}
\]
这里 \(a,b\) 先取常向量，\(\delta_0=d^*=\sqrt\beta\,\delta\)。同槽左乘速度是右不变场，括号带负号。\(i<j\) 时微分 \(\operatorname{Ad}_{(H_j')^{-1}} b\) 得 \(-\operatorname{Ad}_{(H_j')^{-1}}[a,b]\)，异顶点给零。各场 Haar 散度为零，在权中只动第 \(j\) 道电面。特别
\[
       \delta L_0(a)=C_{G_u a},\qquad
       Q(u)[G_u a]\le N^{-2}|a|^2,\qquad
       E_u[C_{G_u a}\mid Y]=0 .
 \tag{NH3}
\]
第一式用两端同转保持内积，右边的未居中力已是均值零。末式因 \(Y\) 不读 \(g_0\)。这也独核了 [NB5–6](../physical-source206/README.md) 的符号。

**条件二矩。** 在一段 \(j=s,\ldots,s+D-1\) 上给定所有空间片和这段外的真时间键，以下记此条件为 \(\mathcal O\)。给 \(\mathcal O\) 后各时间层相互独立，每层仍有相邻顶点耦合。用 \(\mathcal O\) 及该层之前本段时间键作过去。对任何过去可读的 \(a\)，
\[
 E[\sigma_j\mid\text{过去}]=0,\qquad
 E[(a\cdot\sigma_j)^2\mid\text{过去}]\le12\beta |a|^2 .
 \tag{NH4}
\]
若 \(a\) 只在一个顶点非零，12 可改为 6。确实一层分部给二矩为负对数权沿该转动的二阶导的均值。每边二阶项模至多 \(\beta(|a_{\rm 始}|+|a_{\rm 末}|)^2\)，每顶点六边。此处同时保留顶点间的交叉，逐顶点上端只在对总模方逐点相加时用。不同时间层得分为鞅差。全段速度 \(Z=\sum L_j(w_j)\) 可读整段，若要 \(H_{s+D}'\) 沿 \(tH_{s+D}'\) 动，则
\[
                 \sum_{j=s}^{s+D-1}w_j=t,\qquad
        |Z|^2=\sum_j|w_j|^2=\frac{|t|^2}{D}
                    +\sum_j|w_j-t/D|^2 .
 \tag{NH5}
\]
下文 \(t\) 准读 \(\mathcal O\)，补偿用的各批次还准读前批。NH5 是逐场的严格下端。

## 2　旋转端点，给出接近下端的真费用

### 2.1　一批有精确零散度的场

先取一批 \(m\) 层，在该批内部从 1 计数。取实对称阵 \(w\)，\(\sum_{ij} w_{ij}=1\)。定义
\[
  q_j=\sum_{\max(i,k)=j}w_{ik},\qquad
  a_j(t)=\tfrac12 t\times\sum_i w_{ij}\sigma_i,\qquad
  Z(t)=\sum_j L_j(q_j t+a_j(t)),\qquad \eta(t)=\sum_j a_j(t).
 \tag{NH6}
\]
此处 \(t\) 给批前已知。则
\[
   \boxed{\quad \delta Z(t)=0,\qquad
     \text{端点速度左系数}=t+\eta(t),\quad t\cdot a_j(t)=0 .\quad}
 \tag{NH7}
\]

证明。对任意两个场 \(A,B\)，
\[
 \delta_0\{(\delta_0 A)B-(\delta_0 B)A-[A,B]\}=0 . \tag{NH8}
\]
将括号内与 \(df\) 配对，前两项的积分分别为 \(E[A(Bf)]\) 和 \(-E[B(Af)]\)。取 \(A=L_i(e_a),\ B=L_j(e_b)\)，其中 \(e_a,e_b,e_c\) 是同一顶点正向循环的三个虚单位。乘 \(w_{ij} t_c/2\) 求和。NH2 的负括号给 \(q_jt\)，前两项由 \(w\) 对称给 \(a_j(t)\)。前批系数不被本批的场微分。逐点再相加给 NH7。这里用的是非阿贝尔的实际括号。把时间键逐层当成交换的外加噪声会丢掉整个 \(q_jt\)。

以下期望均条件于批前。由 NH4 的单点版本和鞅差，
\[
 \begin{split}
 E\sum_j |a_j(t)|^2&\le3\beta\sum_{ij} w_{ij}^2\,|t|^2,\\
 E|\eta(t)|^2&\le3\beta\sum_i(\sum_j w_{ij})^2 |t|^2,\qquad
 E|Z(t)|^2=\sum_j q_j^2 |t|^2+E\sum_j|a_j(t)|^2 .
 \end{split}\tag{NH9}
\]
常数 3 来自每个非零 \(t_a\) 的垂平面维数二，乘 \(6/4\)。两组实用权如下，其中 \(h_m=\sum_{j=1}^m(2j-1)^{-1}\le1+\log m\)。
\[
 \begin{array}{c|c|c|c}
 w_{ij}&q_j&\sum_{ij} w_{ij}^2&\sum_i(\sum_j w_{ij})^2\\ \hline
 1/(m(2\max(i,j)-1)) &1/m& h_m/m^2&\le h_m/m\\
 1/m^2 &(2j-1)/m^2&1/m^2&1/m
 \end{array}
 \qquad
 \frac1{m^4}\sum_{j=1}^m(2j-1)^2=\frac{4m^2-1}{3m^3}.
 \tag{NH10}
\]
首行末列只用了每行 Cauchy。首行使平均速度恰为等分，次行用来迅速缩小余下的速度误差。

### 2.2　在同一批真时间键内补足最后的速度

**定理。** 记 \(B_0=1+\beta,\ \ell_D=\log(2D)\)。任给固定 \(p>0\)，若 \(D\ge C_p B_0\ell_D\)，存在读本段及给定资料、关于 \(t\) 线性的向量场 \(\mathcal Z_D(t)\)，只动这段的时间键。有
\[
 \boxed{\begin{gathered}
   \sum_j w_j'=t\quad\text{逐场成立},\qquad
   E[\,|\mathcal Z_D(t)|^2\mid\mathcal O\,]
       \le (1+\varepsilon_D)\frac{|t|^2}{D},\qquad
         \varepsilon_D=C_p B_0\ell_D^2/D,\\
   E[\,|\delta\mathcal Z_D(t)|^2\mid\mathcal O\,]\le D^{-p}|t|^2,\qquad
   E[\,\delta\mathcal Z_D(t)\mid\mathcal O\,]=0 .
 \end{gathered}}\tag{NH11}
\]
\(w_j'\) 记 NH5 中实际速度。常数无体积因子。\(D\asymp N\) 时 \(\varepsilon_D=O_p((\log N)^3/N)\)。大常数只随指定精度及裸史上端变。

证明。留 \(M=\lceil A_p B_0\ell_D\rceil\) 步作收尾，\(A_p\) 取足够大，假设 \(D\ge2M\)。初始余步 \(R=D\)，尚需实现的端点速度为 \(b=t\)。在 \(R\ge2M\) 时取 \(m=\lfloor R/2\rfloor,\ R'=R-m\)。用 NH10 首行在本批送 \(y=mb/R\)，更新 \(b'=R'b/R-\eta(y)\)。NH7、9 给
\[
 \begin{split}
 E|b'/R'|^2 &\le(1+3\beta h_m m/(R')^2)|b/R|^2,\\
 E\{ |Z(y)|^2+|b'|^2/R'\}
 &\le |b|^2/R+6\beta h_m |b/R|^2 .
 \end{split} \tag{NH12}
\]
因为 \(m\le R'\)，第二行余项来自 \(\sum|a_j(y)|^2\) 和 \(|\eta(y)|^2/R'\)。余步每次最多乘 \(3/4\)，故全部 \(1/R\) 的和至多 \(C/M\)。首行的乘积至多 \(\exp(C\beta\ell_D/M)\)，各批前 \(E|b/R|^2\le C|t/D|^2\)。第二行望远镜，至 \(M\le R<2M\) 时，总模方期望加 \(E|b|^2/R\) 至多 \(|t|^2/D+C\beta\ell_D^2|t/D|^2\)。

取 \(q=\lceil12B_0\rceil\)，在这 \(R\) 步里做 \(k=\lfloor R/q\rfloor-1\) 批，每批 \(q\) 步用 NH10 次行，以尚需实现的速度为输入。下一批输入为 \(-\eta(b)\)。条件二矩至多 \(|b|^2/4\)，场的条件模方至多 \(2|b|^2/q\)。最后 \(q\le m'<2q\) 步直接平分剩余速度 \(b_*\)。这次速度完全补齐。末场散度为 \(\sum_j\sigma_j\cdot b_*/(m'\sqrt\beta)\)，二矩按 NH4 至多 \(12|b_*|^2/m'\)，其余所有批散度为零。于是收尾总模方至多 \(C R^2 |t/D|^2/q\)，散度二矩至多 \(C4^{-k}R^2|t/D|^2/q\)。取足够大的固定 \(A_p\)，即证 NH11。全过程只用真实原条件积分。特别不以时间键积接近 Haar 为由改变微分时的测度。

**对偶核查。** 令 \(\Gamma_j f\) 满足 \(a\cdot\Gamma_j f=\beta^{-1/2}L_j(a)f\)，\(\bar\Gamma f\) 为这段算术均值。给 \(\mathcal O\)，以 \(E_o\) 记条件积分。NH5、11 直接给
\[
 \big|E_o\bar\Gamma f\big|
 \le \sqrt{\varepsilon_D/D}
       \big(E_o\sum_j|\Gamma_j f-\bar\Gamma f|^2\big)^{1/2}
      +D^{-p/2}\big(E_o f^2\big)^{1/2}. \tag{NH13}
\]
确实先对任一给定 \(t\) 分部，再用 \(\sum_j(w_j'-t/D)=0\)，最后取单位球上确界。若 \(f\) 只通过该段时间键积读取该段，则第一项严格为零。NH13 控的是平均导数的条件均值，不能把左端改为导数模方均值的根。

## 3　短段内保留全部原费用

取 \(0<\theta<1/2\) 预定，\(r=\lfloor\theta N\rfloor,\ s=\lfloor r/2\rfloor,\ D=r-s,\ \nu=N^{-2}\)。取足够细格留整步余量。令 \(\mathcal I_s\) 为 \(g_0,\ldots,g_{s-1}\) 以及 \(X_1,\ldots,X_{s-1}\) 的原槽，不含 \(X_s\)。置
\[
 H_s=\mathsf D_{\mathcal I_s}^*\mathsf D_{\mathcal I_s},\qquad
 Q_s[u;v]=\langle C_v,(1+N^2 H_s)^{-1}C_v\rangle_u
  =\inf_{\omega\ {\rm 在}\ \mathcal I_s}
       E_u[(C_v-\delta\omega)^2+\nu|\omega|^2] .
 \tag{NH14}
\]
这时只冻外场，随后的期望仍把外场按真律积回。\(H_s\) 逐固定外场作用，无须全局核只有常数。极小场为 \(N^2\mathsf D_{\mathcal I_s}(1+N^2H_s)^{-1}C_v\)。固定 \(u\) 后，源及活动槽的系数只读前段和原 \(X_s\)，解也如此。理由是所有含活动槽的作用只有这些面。各有限格的紧致性、光滑严格正密度和正质量保证纤维解光滑，随固定参数可用差商与椭圆正则。内部点规不变性及末片连同入键的规变等变性由唯一性给出。

**为何冻结外场只付常数。** 令 \(J=s-2,\ a=J/16\)，
\[
 b_a=\left(\frac{1+e^{-a/N}}{1-e^{-a/N}}\right)^2,\qquad
 P_a(\lambda)=
  \frac{1+e^{-2a/N}-2e^{-a/N}\cos(a\sqrt\lambda)}
       {(1-e^{-a/N})^2(1+N^2\lambda)} .
 \tag{NH15}
\]
将 \([0,a]\) 上正比于 \(e^{-t/N}\) 的概率密度作两独立份之差。所得偶律在 \(\sqrt\lambda\) 的余弦变换就是 \(P_a\)，故
\((1+N^2\lambda)^{-1}\le P_a(\lambda)\le b_a(1+N^2\lambda)^{-1}\)。\(b_a\) 只需一个依赖 \(\theta\) 的常数。

设 \(c=C_v,\ f(t)=\cos(t\sqrt{H_s})c\)。在 \(\mathcal I_s\) 用 [FL4–10](../physical-flow205/README.md) 的一形式波。令 \(\mathcal B\) 是与外部活动槽共面的内部槽。每槽异槽耦合总范数至多 18，且 \(\mathcal B\) 到 \(\mathsf D c\) 的槽距离至少 \(J\)。初片空间槽是固定参数，跨缝没有一张面能把两头的时间键相接。逐根三边路求导，空间槽平方不超过 \(|v|^2\)，两端时间键的平方和不超过 \(12|v|^2\)。因而
\[
 \|\mathbf1_{\mathcal B}\mathsf D_{\mathcal I_s} f(t)\|_2
       \le \frac{18^J |t|^{2J}}{(2J)!}\sqrt{13}|v|
       \le 4^{-J}\sqrt{13}|v| \qquad (|t|\le a).
 \tag{NH16}
\]
这里一形式算子的各对角压缩非负，余弦项范数至多一，正弦核范数至多时间。每次 Duhamel 积分只跨一个共面槽，迭代到 \(J\) 步给首式。记 \(V=-\sum_p\Re U_p\)。对外槽 \(\mathcal E=\mathcal I_s^c\) 的导数 \(d_{\mathcal E}\) 不包括已钉住的初片。与标量波方程交换得
\[
 \begin{split}
  (\partial_t^2+H_s)\mathsf D_{\mathcal E} f(t)
     &=-\operatorname{Hess}_{\mathcal E,\mathcal I_s}V\,
                                      \mathsf D_{\mathcal I_s} f(t),\\
 \|\mathsf D_{\mathcal E} f(t)\|_2
     &\le9 |t|^2\,4^{-J}\sqrt{13}|v| \quad (|t|\le a) .
 \end{split} \tag{NH17}
\]
左端 \(H_s\) 在外槽余切空间上逐分量作用，仍非负。只对内槽漂移 \(\nabla_{\mathcal I_s}V\) 求外导会留下混合 Hessian。初值、初速度的外导均为零，混合块只读 \(\mathcal B\)，故正弦核再积分一次给此界。固定格可逐纤维对光滑初值用波方程，外参数求导也可先取差商，用同一强连续正弦核极限。

将 \(\phi=P_a(H_s)c\) 放入整弧的对偶变分式，测试 \(\phi/b_a\)。由 NH15，
\(\|\phi\|^2+N^2\|\mathsf D_{\mathcal I_s}\phi\|^2\le b_a\langle c,\phi\rangle\)。由 NH17 的概率平均，外槽项至多 \(13\cdot81 N^2a^4 16^{-J}|v|^2\)。得到
\[
 \boxed{\quad Q(u)[v]\le Q_s[u;v]\le
            b_a\,Q(u)[v]+13\cdot81 N^2 a^4 16^{-J}|v|^2/b_a .\quad}
 \tag{NH18}
\]
第一式直接缩小试场集。这一步比较了两个不同的生成元，没有把它们的高次逆幂相乘。只有这里需要该力的首层支撑和缩放导数上端。

## 4　固定两端的纯空间问题

先按 [NB1–2](../physical-source206/README.md) 写出 \(z_1,\ldots,z_r\) 给 \(u\) 的真联合律。记 \(d_e(x,y)=n-\sum_e x_e\cdot y_e,\ d_m(y)=\sum_{p\ {\rm 空间面}}(1-\Re y_p)\)。有
\[
 d\mu_u^r(z)\ \propto\
   \exp[-\beta\sum_{i=1}^{r}(d_e(z_{i-1},z_i)+d_m(z_i))]
          R^u_{N-r-1}(z_r)\prod_{i=1}^r dz_i .
 \tag{NH19}
\]
其中 \(R_0^u(x)=\int e^{-\beta d_e(x,k\cdot u)}dk,\quad
R_{\ell+1}^u(x)=\int e^{-\beta(d_e(x,y)+d_m(y))}R_\ell^u(y)\,dy\)。
换元在每个时间键值下保空间 Haar，后段权点规不变。令 \(\delta_z\) 为对 \(z_1,\ldots,z_{r-1}\) 缩放微分的伴随，条件于 \(u,z_r\)。此散度只用内部磁面和 \(r\) 道电面，不含 \(R\) 的导数。

对纯空间试场 \(W=(W_1,\ldots,W_{r-1})\)，\(W_i\in T_{z_i}\)，容许全段及 \(u\) 可读。令 \(G_i=G_{z_i}\)。取顶点纯虚向量列 \(b_i\)，**两端均为零**。定义逐场代价及其变分值
\[
 \begin{split}
 m_z(W;b)&=\sum_{i=1}^{r-1}|W_i-G_i b_i|^2+
                          \sum_{i=1}^r |b_i-b_{i-1}|^2,\quad b_0=b_r=0,\\
 m_z(W)&=\min_b m_z(W;b),\\
 Q_r^0[u;v]&=\inf_W E_{\mu_u^r}
           \{(C_v-\delta_z W)^2+\nu m_z(W)\}.
 \end{split}\tag{NH20}
\]
\(W\) 在该伴随域，二范有限，\(b\) 无需微分。固定格上可先用光滑场。令 \(\Delta_D\) 表 \(r-1\) 阶 Dirichlet 差分阵，对角 2、邻位 \(-1\)，顶点及色取直和。这里下标 \({\rm D}\) 指边界类型。\(G=\operatorname{diag} G_i\)。严格配方给
\[
 \begin{split}
 A&=\Delta_D+G^*G,\quad b^*=A^{-1}G^*W,\quad
 m_z(W;b)=m_z(W)+\langle b-b^*,A(b-b^*)\rangle,\\
 m_z(W)&=\langle W,(I-GA^{-1}G^*)W\rangle
      =\langle W,(I+G\Delta_D^{-1}G^*)^{-1}W\rangle,\\
 L_r&=\mathsf D_z^*(I+G\Delta_D^{-1}G^*)\mathsf D_z,\qquad
 Q_r^0[u;v]=\langle C_v,(1+N^2 L_r)^{-1}C_v\rangle_{\mu_u^r} .
 \end{split}\tag{NH21}
\]
第二行乘回去即可，未假设 \(G_i\) 满秩。第三行按每一固定末端解正质量方程，最优 \(W=\nu^{-1}(I+G\Delta_D^{-1}G^*)\mathsf D_z f,\ f=(1+N^2 L_r)^{-1}C_v\)。\(L_r\) 的型还可写成内部普通梯度平方加 \(\sum_{j=0}^{r-1}|h_j-\bar h|^2\)，其中 \(h_j=\sum_{i=j+1}^{r-1}G_i^*\mathsf D_i f,\ \bar h=r^{-1}\sum_j h_j\)。这是因 \(h_{i-1}-h_i=G_i^*\mathsf D_i f\)，减均值给该差分的最小范数解。全部规变仍在型里。

**真四维比较。** 固定 \(\theta\)，充分细格上逐 \(u,v\) 有
\[
 \boxed{\quad Q(u)[v]\le Q_r^0[u;v]\le
        \left(1+(1+\varepsilon_D)\frac{s}{D}
                      +N^2 s D^{-p}\right) Q_s[u;v] .\quad}
 \tag{NH22}
\]
可任取固定 \(p>3\)。连同 NH18，乘 \(N\) 后的期望最大根有界与 FL27 最优费用有界等价。两个不等式的关键都是散度按同一底保持。

*从空间场提升。* 令 \(W,b\) 如 NH20，原空间槽 \(X_i\) 的速度为用 \(H_i'\) 换回的 \(W_i-G_i b_i\)，原时间槽 \(g_{i-1}\) 取 \(L_{i-1}(b_i-b_{i-1})\)。于是 \(z_i\) 的速度恰为 \(W_i\)，\(z_r\) 和 \(H_r'\) 不动，原模方恰为 \(m_z(W;b)\)。为查**完整**散度，保留 \(H_1',\ldots,H_r'\) 为附加坐标，每个 \(H_i'\) 的速度为 \(b_i H_i'\)。原 \(X_r=(H_r')^{-1}\cdot z_r\) 及其余外场全不动。该换元保 Haar，原密度分作 NH19 的前段指数和只读 \(u,X_r\) 及外场的因子。\(b_i\) 只读 \(z\)，在附加 Haar 坐标上散度为零。因此全补弧散度**恰为** \(\delta_z W\)，没有剩下只在键上居中的一项。取 \(b=b^*\)，由 FL27 得左式。这个证明也允许 \(b\) 只可测，因在新坐标下根本不取它的空间导数。

*从前段试场返回。* 取 NH14 的极小场 \(\omega\)。将它的空间速度搬入初片标架记为 \(a_i\)，时间速度写为 \(L_j(w_j')\)，令 \(t=\sum_{j<s}w_j'\)。由内部点规和末片的协变性，这些系数只读 \(u,z_1,\ldots,z_s\)。实际上把 \(g_0,\ldots,g_{s-1}\) 逐根变成单位元，原末片也随之搬至 \(z_s\)，便得到这个表示。于是
\[
 |t|^2\le s|\omega|^2,\qquad
 \omega'=\omega+\mathcal Z_D(-t),\qquad
 E_u|\omega'|^2\le(1+(1+\varepsilon_D)s/D)\,E_u|\omega|^2 .
 \tag{NH23}
\]
补偿只动 \(g_s,\ldots,g_{r-1}\)，与先前场的槽互异。NH2、6、12 表明其新速度系数仍只读 \(u,z_1,\ldots,z_r\)。给 \(\mathcal O\)，\(C_v-\delta\omega\) 已知，补偿散度均值为零，故
\[
 E_u(C_v-\delta\omega')^2
 \le E_u(C_v-\delta\omega)^2+sD^{-p}E_u|\omega|^2 .
 \tag{NH24}
\]
将 \(\omega'\) 的全部时间速度从零累加为 \(b_i\)，NH11 使 \(b_r=0\)。以 \(a_i=0\) 补足后段，取 \(W_i=a_i+G_i b_i\)。这正是上一段提升的逆变换。先用 \(m_z(W)\le m_z(W;b)\)，再用 \(\nu E_u|\omega|^2\le Q_s[u;v]\)，即得 NH22。特别地，前段试场即使由整张初片和已见的场共同转向，NH23–24 仍可在同一根上用。结论没有付 \(n\)、\(\beta\) 或后验最小根倒数的乘法费用。

### 4.1　仍须付的两项

对 \(z_r\) 先取真条件均值 \(\hat c(z_r)=E[C_v\mid z_r,u]\)。令
\[
 \begin{split}
 M_r(u)[v]&=E_u|E[C_v\mid X_r,u]|^2,\quad
 B_r(u)[v]=E_{\mu_u^r}|\hat c(z_r)|^2,\\
 J_r(u)[v]&=E_{z_r\mid u}\,
     \langle C_v-\hat c,(1+N^2 L_r)^{-1}(C_v-\hat c)
                                      \rangle_{u,z_r},\\
                    Q_r^0&=B_r+J_r,\qquad M\preceq M_r\preceq B_r .
 \end{split}\tag{NH25}
\]
\(M\) 为 [FL3](../physical-flow205/README.md)。第一序用 \(U,X_r\) 给定后前段与之后的条件独立。第二序用原 \(X_r\) 的预测只读其点规轨道，而 \(z_r\) 携带同一轨道。末端常数是 \(L_r\) 的零根，故两项严格正交。

第二个序还可反过来，只损任意幂小量。用 [NCX5–7](../physical-central195/README.md) 的单列估计。给原全部空间片、\(g_0\) 及本段外场，时间键积 \(H_r'\) 的条件密度相对逐顶点积 Haar 在 \(e^{\pm\gamma_r}\) 内，其中充分细格可取
\[
 \gamma_r=C n(1+\beta)^{3/2}
                       e^{-c(r-3)/(1+\beta)},\qquad
 0\preceq B_r-M_r\preceq
          4\beta n(e^{2\gamma_r}-1)^2 I .
 \tag{NH26}
\]
确实在一顶点先给其它列全部键，本列的 \(r-1\) 根余键独立，均为强度至多 \(6\beta\) 的三球倾斜。NCX5 后先退回只给其它列的积，再按链式逐列相乘。用独立 Haar 代该积时，因 \(X_r\) 原预测只读点规轨道，且末点变量的点规可连同入、出键一起换元，新的 \(z_r\) 预测即 \(E[C_v\mid X_r=z_r,u]\)。这函数也是真底的轨道预测。条件密度比至多 \(e^{2\gamma_r}\)，源有界 \(2\sqrt{\beta n}|v|\)，故两个预测之差平方上控 NH26。这里的 Haar 比较只查零根。它不能替代 NH11–24 对梯度代价的控制。

所以逐 \(T\) 需检查的量可改为
\[
       \limsup_* N E_\pi\|M_r+J_r\|_{\rm op}<\infty .
 \tag{NH27}
\]
这是 FL27 最优上端的等价条件。只求 \(M\) 有界时可单用 \(M_r\) 给充分条件，不能由此删掉 NH27 中的 \(J_r\)。由 FL19–22，全重根截列 \(l\) 在每个固定 \(T\) 有上包，\((N/\beta)E_\pi\|dZ\|_{\rm HS}^2\le lN E_\pi\|M_r\|_{\rm op}\)。若某预定口 \(D_\tau(G)\ge\eta>4e^{-T}\)，则 \(N E_\pi\|M_r\|_{\rm op}\ge(\eta-4e^{-T})/(4\tau a_G l)\)，对每一合规 \(\theta\) 成立。若沿无界 \(T\) 列有上端，则事前选正物理宽 \(g(T)\le T/8\) 使能量上包乘口栏占比及 \(m_0(T)^2\tau(T)+1/t(T)\) 趋零。按 [JM6](../physical-joint204/README.md) 的慢对角和 BU28、FL24–26，典型余片的 \([0,t]\) 有 \(\exp((h_*-o(1))T)\) 个方向，同一张硬号表有热熵率 \(h_*=A(4)-4A'_+(4)\)，给余片近均匀，单片单位系数始末失率趋零。没有在此处证明 NH27 的假设。

## 5　核算试场模方只需邻域内的矩阵

NH20 给定空间场后，唯一涉及跨很多时层的运算是 \(A^{-1}\)。下面把它换为有限距离内的线性运算，按原格、原密度核算误差。全节也可**逐给两张已搬运的端片**做。

### 5.1　每一小盒回收点规方向

给定任意 \(P>0\)。取 \(L=C_{P,T}(1+\beta+(\log N)^{2/3})\)，常数可扩大。各内部片用相同的互不重叠顶点盒分割，边长与 \(\sqrt L\) 成固定比例。\(G_{i,B}\) 只将盒内顶点速度送到两端都在盒内的空间边，\(\sigma_{i,B}\) 为其最小奇异值。可取分割及 \(L\)，使
\[
    \sup_{u,z_r}\Pr\{\min_{i,B}\sigma_{i,B}\le2/\sqrt L
                                \mid u,z_r\}\le N^{-P}. \tag{NH28}
\]
这里说明 [NB17–18](../physical-source206/README.md) 在自由盒边上的用法。给其它所有空间边，任意内部单边的真律为三球倾斜，强度至多 \(6\beta\)。单边或含其一次的面环在任意预给二维平面上的投影长度小于 \(a\le1/4\) 的概率至多 \(C(1+\beta)a^2\)，见 NB17 的圆盘积分。在三格微盒取同根、边不交的正正和负负两面环。若二者对某单位虚色的伴随位移都小于 \(a\)，以较长的虚部为轴，另一虚部垂轴分量不超过 \(a\)，因 \(|(\operatorname{Ad}q-I)v|=2|\Im q\times v|\)。两支各给定长环及短环除一根外的边，再用上面的投影界。两环虚部同为零的情形为零测。于是对任意微盒外场这类坏根的概率至多 \(C(1+\beta)a^2\)。

取 \(a\) 为 \(L^{-1/2}\) 的固定倍数，每盒排 \(\gtrsim L^{3/2}\) 个边不交微盒。对任意指定子族逐个条件后有乘积上界，故至少半数微盒坏的概率至多 \(e^{-cL^{3/2}}\)，先调小单盒坏概率。好根 \(v\) 有 \(a^2|b_v|^2\le 4\sum_{\rm 两环}|(G_i b)_e|^2\)。在盒内对标量 \(|b_v|\) 用逐轴区间方差界和 \(\big||b_v|-|b_w|\big|\le|(G_i b)_{vw}|\)，再用占固定正比例的好根值估计盒均值，得到 \(\sum_{v\in B} |b_v|^2\le C L\sum_{e\subset B}|(G_i b)_e|^2\)。把常数收入 \(L\)（盒边长仍与 \(\sqrt L\) 成固定比例），再按至多 \(O_T(N^4)\) 个盒取并，得到 NH28。全部条件概率先于可能依赖场的方向选择。

对每只盒，若 \(\sigma_{i,B}>1/\sqrt L\) 则用 \((G_{i,B})^\dagger W_{i,B}\) 作为 \(b^0_{i,B}\)，否则填零。这里 \(W_{i,B}\) 也只覆内部边。记 \(\mathscr B=\{\min\sigma_{i,B}\le1/\sqrt L\}\)。逐场
\[
     |b^0-b^*|^2\le (L+r^2\mathbf1_{\mathscr B})\,m_z(W) .
 \tag{NH29}
\]
确实行逆的盒只付 \(L\) 倍的 \(|W-Gb^*|^2\)，因整盒能精确回收 \(b^*_{i,B}\)。填零的盒至多付 \(\sum_i|b_i^*|^2\le r^2\sum_i|b_i^*-b_{i-1}^*|^2\)。不用给全部 \(W\) 附加 \(L\) 倍。

### 5.2　把逆阵换成有限步多项式

由 \(\|G_i\|^2\le12\)，有 \(0<A\le16 I\)。令 \(T_j(\cos t)=\cos jt\)，取 \(d\ge1\)。用
\[
 \begin{gathered}
 p_d(x)=\frac{1+2\sum_{j=1}^d T_j(1-x/8)}{2d+1},
 \qquad q_{d-1}(x)=\frac{1-p_d(x)}x,\qquad
       x\,p_d(x)^2\le\frac{16}{(2d+1)^2}\quad(0\le x\le16),\\
 b^{(d)}=b^0-q_{d-1}(A)(A b^0-G^*W),\qquad
             m_z^{(d)}(W)=m_z(W;b^{(d)}) .
 \end{gathered}\tag{NH30}
\]
\(q\) 在零处按多项式延拓。取 \(\sin t=\sqrt{x}/4\)，首行分子为 \(\sin((2d+1)t)/\sin t\)。因 \(b^{(d)}-b^*=p_d(A)(b^0-b^*)\)，NH21、29 给
\[
  m_z(W)\le m_z^{(d)}(W)\le
  \left(1+\frac{16L+16r^2\mathbf1_{\mathscr B}}{(2d+1)^2}\right)m_z(W) .
 \tag{NH31}
\]
对最小根没有另加人为质量。\(A\) 只把输入送到同一顶点、相邻空间顶点或相邻时层。故核算每项代价只读给定 \(z,W\) 的 \(d+O(\sqrt L)\) 步邻域。\(b^0\) 可不连续，NH20 的散度始终在 \(W\) 上算。若把 \(\delta_z\) 错放在 \(W-Gb^{(d)}\) 上，这一步不成立。

### 5.3　最优场依赖小盒时仍能剔除例外

取 \(\chi\) 为 \(\min\sigma_{i,B}\) 从 \(1/\sqrt L\) 到 \(2/\sqrt L\) 时由一线性降至零的截断，两侧延为一、零。它在各张片的点规下分别不变，因为盒的行列仅作等距换架。右平凡化后 \(G_i\) 每边只变一块伴随旋转，故奇异值对积球距离的 Lipschitz 常数至多 2。设 \(K_z=I+G\Delta_D^{-1}G^*\)。有
\[
  G^*\mathsf D_z\chi=0,\qquad
  |\mathsf D_z\chi|_{K_z}^2=|\mathsf D_z\chi|^2
        \le (4L/\beta)\mathbf1_{\min\sigma\le2/\sqrt L} .
 \tag{NH32}
\]
以上按弱导解释。对 NH21 的极小解，\(\|f\|_\infty\le\|C_v\|_\infty\le2\sqrt{\beta n}|v|\)，且 \(m_z(W^*)=\nu^{-2}|\mathsf D_z f|_{K_z}^2\)。用 \(\chi^2 f\) 测 \((1+L_r/\nu)f=C_v\)，吸收一半梯度交项，得到
\[
 E[\,\mathbf1_{\mathscr B} m_z(W^*)\mid u,z_r\,]
   \le C\beta n\nu^{-1}(1+\nu^{-1}L/\beta)\,N^{-P}|v|^2 .
 \tag{NH33}
\]
具体地，带权梯度平方积分至多 \(2\nu\|C_v\|_\infty^2 E\chi^2+4\|C_v\|_\infty^2 E|\mathsf D_z\chi|_{K_z}^2\)。没有假定当前方向和坏盒独立。

记 \(Q_r^{(d)}\) 为在 NH20 中用 \(m_z^{(d)}\) 代替 \(m_z\) 所得的极小值。对任给 \(p>0,\ 0<\epsilon<1\)，取 \(P=p+16,\ d=\lceil 2\sqrt{L/\epsilon}\rceil\)。在上端代入同一 \(W^*\)，NH31、33 逐 \(u\) 给
\[
 \boxed{\quad Q_r^0\preceq Q_r^{(d)}
        \preceq (1+\epsilon)Q_r^0+C_{p,\epsilon,T} N^{-p}I,
       \qquad d+O(\sqrt L)=O_{p,\epsilon,T}(\sqrt{\log N}) .\quad}
 \tag{NH34}
\]
余项只多付 \(\nu r^2\) 乘 NH33，给定尾幂已足。所有比较也可在逐末端的费用上做。这里的邻域用的是搬运后空间片坐标。还原成原键时，坐标本身含从起片到该层的真时间键积。

## 6　反查与对 NG 的独立核对

**不能丢规变项。** 令各 \(z_i\) 同为单位边，\(G_i=G_0\)。取 \(G_0^*G_0 b=\lambda b,\ \lambda>0\)，令 \(W_i=\sin(\pi i/r)G_0 b\)。NH21 给
\[
       \frac{m_z(W)}{|W|^2}=\frac{\lambda_1}{\lambda_1+\lambda},
            \qquad \lambda_1=4\sin^2(\pi/(2r)).        \tag{NH35}
\]
固定空间高频使 \(\lambda\) 远离零，则直接付 \(|W|^2\) 会多出 \(r^2\) 阶的倍数。此例只核查度量。也不能对给定未搬运的原片先把 \(g\) 平均，再把小根一律删去。[NG34](../physical-reverse207/README.md) 在负中心初片、\(w=0\) 时仍有巨大键后验响应。NH22 允许改变后续真实时间键，且保留了所有中间搬运后的空间片，与这个反例相容。

**紧致 \(U(1)\) 上的真反例。** 固定所有空间片为单位边，则每层真时间键是三维角变量，权为 \(\exp(\beta\sum_{ab}\cos(\theta_a-\theta_b))\)，各层独立。固定一对相邻点，取 \(t=(e_a-e_b)/\sqrt2\)。若一段长 \(D\) 上的场逐场实现这个端点速度且 \(E|Z|^2\le C/D\)，那么 \(\beta\) 足够大时有
\[
                        E(\delta Z)^2\ \ge\ c/(\beta D) . \tag{NH36}
\]
证明。去掉这条边后，差角 \(\phi=\theta_a-\theta_b\) 的每个整数 Fourier 矩都非负。将其余每条边的权展开为 \(e^{(\beta/2)e^{ix}}e^{(\beta/2)e^{-ix}}\)，所有系数非负，逐点积分只保留平衡项。故加回该边的归一比至少是 \(I_0(\beta)=(2\pi)^{-1}\int_{-\pi}^{\pi} e^{\beta\cos x}dx\ge c e^\beta/\sqrt\beta\)，用 \(|x|\le\beta^{-1/2}\) 即得。原律 \(\Pr(|\phi|>\pi/3)\le C\sqrt\beta e^{-\beta/2}\)。取有界光滑奇周期函数 \(h\)，在 \(|\phi|\le\pi/3\) 等于 \(\phi\)。令 \(f=\sum_j h(\phi_j)\)，则 \(Ef^2\le C_h D\)，各层 \(\Gamma_j f=\sqrt{2/\beta}\, h'(\phi_j)t\)。阿贝尔的端点约束就是逐场速度和为 \(t\)。用 \(E|Z|^2\le C/D\) 和上述尾概率作一次 Cauchy，
\(E[f\,\delta Z]=\sqrt{2/\beta}(1+O_C(\beta^{1/4}e^{-\beta/4}))\)。再作 Cauchy 即证。沿 \(\beta\to\infty,\ \beta=O(\log D)\) 这排除 NH11 的任意幂误差版。只否定统一给定空间片的命题，未排除特定真平均。绕数、平坦角和磁通不能删。

**三色 Maxwell。** 去纵规及谐和零模后，每个非零横振子 \(G_i^*\mathsf D_i f=0\)。同一色内写空间质量 \(\mu,\ \cosh \gamma=1+\mu^2/2,\ h_j=\sinh(j\gamma)/\sinh\gamma\)，零质量取 \(h_j=j\)。全弧固定首片的精度除 \(\beta\) 是对角 \(2+\mu^2\)、邻位 \(-1\) 的差分。首点至第 \(r\) 点的协方差乘 \(\beta\) 是 \(h_{N-r}/h_N\)，第 \(r\) 点方差乘 \(\beta\) 是 \(h_r h_{N-r}/h_N\)。因此对单位横向输入
\[
 \begin{split}
 M&=1/h_N\le 1/N,\qquad
 B_r=M_r=h_{N-r}/(h_r h_N)\le1/r,\\
 J_r&=\frac2r\sum_{k=1}^{r-1}
      \frac{\sin^2(k\pi/r)}{\lambda_k(1+N^2\lambda_k)}
    \le\frac2r\sum_{k\ge1}\frac1{1+4N^2 k^2/r^2},\qquad
         \lambda_k=\mu^2+4\sin^2(k\pi/(2r)).
 \end{split}\tag{NH37}
\]
末式用两端钉住的 \(r-1\) 点正弦基，保留原来的 \(N\)。直接验得 \(NQ_r^0=O_\theta(1)\)，三色及等重直和不增算子范数。沿纵长第一波 \(a_{\rm lat}E=2\operatorname{arsinh}(\sin(\pi a_{\rm lat}/x))\)，在 \(x=Y_{\rm box}\) 的方盒先连续得 \(Y_{\rm box} E\to2\pi\)，固定 \(Y_{\rm box}\) 先连续再拉长 \(x\) 得零。此处纵长为动量轴，和点规纵向分开。

**共形与有限临界。** 有物质的 Banks–Zaks、热边界 \(\mathcal N=4\) 需重核 NH2 的纯电得分、NH4 的层分离和 NH28 的单边倾斜。积掉费米子一般会引入跨层行列式。本文没有从正性排除固定形状共形热谱。三维 Ising 解禁闭临界若在固定物理短边 \(Z_c\)，则 \(Z_c/u_m\to0\)，未将 \(4u_m\) 上的结论移到穿越临界点的盒族。\(N^2\) 是辅助逆算子的参数，没有把它换成物理平方质量。

**独立核 NG。**

* NG3–7。将共面两边经固定球等距化为 \(a\cdot b\)。交叉正方向 \(t,t/6\) 使最小二阶增量 \(1/3-1/12-6/36=1/12\)。展开 \(\int|Zk+\beta(ZF)k|^2\) 后，项 \(\beta^2 E[(ZF)^2 k^2]\) 正好消去。粗网链总费用为 \(\delta^6\delta^{-4}m^3\lesssim\delta^{-16}\)，故十七轮截断足以余一份 \(\beta^{-1}\)。两球正交补至少二维这个条件确有用。
* NG8–13。单槽 Bochner 之和比全体多付异槽势的绝对上端，按每行 18 或 6 即够。完整扫描后继泄漏只来自邻槽，合并时先按整色算 \(\|f-Sf\|^2\le q\,\langle f,(I-S^*S)f\rangle\)。没有按槽数乘。取逆后标量上端的分母交叉相乘，差为 \(\nu(\nu+2\lambda+\nu\lambda+\lambda^2)\ge0\)，这里比较的是 \((\nu+\lambda)^{-1}+1\) 与 \((\nu+\lambda/(1+\lambda))^{-1}\)，共分母用 \((\nu+\lambda)(\nu(1+\lambda)+\lambda)\)。
* NG14–25。\(W+W^*\) 保持第零格，限制为 \(2(2K-I)\)。正交平均模方来自两个衰减端点。\(K\) 无须和扩散生成元对易。按共面槽的严格传播长度，在读到 \(Y\) 前才可在每个整色条件积分后保存 \(P_Y\)。NH16–18 用的是微分波的指数尾，给定 \(X_s\) 时允许任意零谱。
* NG26–37。给两张未搬运原片，两端后验导数都为正号。NG35 的 \(f\) 提升后残差与 \(f\) 正交，故总费用是边缘费用加条件残差的全逆费用。只留键能量给上界，不能反向等同。NH20–24 通过零端速度和真散度避免了这次投影。NG27 的 24 来自六边、两端和每边两顶点。NG32 另需两份横向性。
* NG38–41。条件截断求导有后验得分项，Caccioppoli 粗幂为 \(\beta nN^2(1+\beta nN^3)\lesssim_T N^{13}\)。先把坏集乘入未居中的各步力，再给整片和该步时间键投影，最后居中，才有条件正交。未见改变 NG 主要结论的错误。本文的 NH32 用的是对点规不变的另一种截断，不把 NG41 当作整条真轨道已经可以无代价筛掉的依据。

## 7　用两端电面做纯空间热浴

还能去掉 NH21 的微分算子。下面的上端只需要固定两端后的空间条件积分。其证明也说明，补偿时间积时只控制总散度和模方仍少了一步，要控制各个热浴项的平方和。

### 7.1　热浴的两种更新

在 NH19 上始终固定 \(z_0,z_r\)。\(P_{i,e}\) 是积掉一根内部空间边的真条件期望。再取 \(0\le j<k\le r-1\)，空间一顶点 \(a\)。在 \(j<i\le k\) 的每张 \(z_i\) 上，只在 \(a\) 作**同一**点规转动 \(q\in SU(2)\)，其余片不动。\(P_{jk,a}\) 是沿该轨道真权平均。具体地对转后的 \(z'\)，转角密度正比于
\[
 dq\,\exp\{\beta\sum_{e\ni a}
       (z_{j,e}\cdot z'_{j+1,e}+z'_{k,e}\cdot z_{k+1,e})\},\qquad
 \mathcal L=
    \sum_{i,e}(I-P_{i,e})+
       \frac1r\sum_{j<k,a}(I-P_{jk,a}).
 \tag{NH38}
\]
绕入边按原方向读即可。磁面和区间内部的电面逐场不变。每次只需单个倾斜三球积分，合场至多 \(12\beta\)。Haar 换元表明 \(P_{jk,a}\) 是到该区间点规不变函数的真正交投影。不同区间的这些投影一般不对易。置 \(Q_r^{\rm hb}=\langle C,(1+N^2\mathcal L)^{-1}C\rangle_{\mu_u^r}\)，按 \(u\) 作矩阵。则
\[
 \boxed{\quad c\,Q(u)\preceq c\,Q_r^0(u)\preceq Q_r^{\rm hb}(u)
                   \preceq C_\theta\{Q(u)+N^{-2}I\} .\quad} \tag{NH39}
\]
这里 \(c>0\) 为绝对常数，\(C_\theta\) 对指定正宽固定，沿原裸史充分细格成立。特别，乘 \(N\) 后这是原补弧 NG22 有界检验的一份**纯空间**等价式。一次更新的角度权只读两端，受转动的函数仍可能读整个区间。算子中所有区间的总率依赖格数，没有声称一轮扫描即收敛。

### 7.2　热浴型的上端

写 \(\Gamma_{j,a}\) 为 NH13 的单顶点三维分量。对只读 \(z\) 的 \(f\)，\((\Gamma_{j,a}-\Gamma_{k,a})f\) 恰为 NH38 区间转动的缩放导数。由差平方恒等式和 NH21，
\[
 \langle f,L_r f\rangle=\|\mathsf D_z f\|^2+
     \frac1r\sum_{j<k,a}\|(\Gamma_{j,a}-\Gamma_{k,a})f\|^2,
 \qquad  \mathcal L\preceq C L_r . \tag{NH40}
\]
首式可在全 \(z_r\) 也光滑的函数上算，差分中端点导数消去。也可只按 NH21 的 \(h_j-h_k\) 定义。

为证第二式，单空间边用 [NG3](../physical-reverse207/README.md) 配同一内部空间面上的平行边。对区间转动，在原 Haar 空间加入独立的 \(q\)，把该段转后的场作为真密度的自变量。给转前底时 \(q\) 的真条件平均就是 \(P_{jk,a}\)，再按此增广底积分条件方差即得投影损失。与 \(q\) 合留一根转前的空间边 \(y\)，取该顶点正向第一空间轴的边。

* 若 \(k-j\ge2\)，在 \(j+1\) 层取这根边。只在左边界电面里 \(q,y\) 同时出现。
* 若 \(k-j=1\)，在未转动的 \(j\) 层取，\(j=0\) 时用未转动的 \(k+1\) 层。充分细格 \(r\ge3\)，可保证是内部空间边。

给其它槽，按固定球等距变换，二者作用为 \(q\cdot y+A_0\cdot q+B_0\cdot y\)，其中 \(|A_0|\le11,\ |B_0|\le5\)。NG4–7 的证明仍成立，凹投影和粗网只需 \(|A_0|\) 有固定上界。弱区的正二阶式只用 \(|y+A_0|\le1/12,\ |B_0|\le5\)。因此角方差可由区间导数及该空间边导数的缩放平方和统一控制。回到真 \(z\) 时，后者是等距换架，前者为区间点规方向。每根空间边最多被 \(O(r)\) 个区间选取，\(1/r\) 恰好付清。由 NH40 取带质量的逆得 NH39 左侧。

### 7.3　将前段的散度拆成轨道中心化的项

用 NH14 的极小场 \(\omega\)。以 \(\omega_i\) 记逐原槽分量，\(\delta_i\) 记相应单槽散度，包含空间和时间。按 NG10 的单槽 Bochner 比较，
\[
  \sum_{i\in\mathcal I_s}\|\delta_i\omega_i\|^2
   \le \|\delta\omega\|^2+18\|\omega\|^2
   \le 19N^2 Q_s[u;v]+13|v|^2 . \tag{NH41}
\]
确实 \(\omega\) 是同一标量的梯度，\(\|\delta\omega\|^2\le\|C_v\|^2\)，再用 \(1\le(\nu+\lambda)^{-1}+\lambda\) 于 \(H_s\)，\(\|\mathsf D C_v\|^2\le13|v|^2\)。空间单槽散度已在 \(\ker P_{i,e}\) 中，因固定时间键后搬运空间边为固定等距，单槽密度正是 NH19 的相应条件律。

此处只求常数倍。把后 \(D\) 层分成五批，长度尽量相等。头四批按 NH10 次行，以尚需实现的速度为输入，首次输入为 \(-t\)，\(t\) 为 NH23 的早段总速度。第五批平分最后剩余的速度。记后段实际速度为 \(u_k'\)，总和 \(-t\)。由 NH4、7、9，
\[
 E_o\left|\delta\sum_{k=s}^{r-1} L_k(u_k')\right|^2
     \le \frac{C}{D}\left(\frac{C\beta}{D}\right)^4 |t|^2 .
 \tag{NH42}
\]
仍逐场无端点速度。记早段各时间速度为 \(v_j'\)。以下直接按顶点 \(a\) 构造两类区间速度 \(p_{jk,a}\)，在 \(j\) 层加它、\(k\) 层减它，都按 \(L\) 标架。
\[
 p_{jk,a}=
 \begin{cases}
     v_{j,a}'/D,&0\le j<s\le k<r,\\
     (u_{j,a}'-u_{k,a}')/D,&s\le j<k<r .
 \end{cases}
 \qquad
 d_{jk,a}=\delta\{L_{j,a}(p_{jk,a})-L_{k,a}(p_{jk,a})\}.
 \tag{NH43}
\]
跨段项在每个晚层先给 \(-t_a/D\)，后段内的项恰好补 \(u_{k,a}'+t_a/D\)。这些系数只读搬运后的 \(z\)。各个 \(d_{jk,a}\) 也只读 \(z\)，且属于 \(\ker P_{jk,a}\)。可用 NH22 提升证明逐项查看，端点速度为零。对区间转动不变的函数作原散度分部，配对即为零。区间内给每张片一起转动很重要。逐片独立转动通常会改动所有内部电面。

跨段的早项只付 NH41，晚项因 \(v'_j\) 已知，减去的是 \(\sigma_{k,a}\cdot v'_{j,a}/\sqrt\beta\)。所以
\[
 r\sum_{j<s\le k,a}\|d_{jk,a}\|^2
     \le \frac{2r}{D}\left(\sum_{i\in\mathcal I_s}\|\delta_i\omega_i\|^2
                                      +6\|\omega\|^2\right) .
 \tag{NH44}
\]
不需要微分早段场对另一个早段时间键的依赖。

**后段内的代价。** 给 \(\mathcal O\) 并固定一顶点 \(a\)。以下 \(L^p_o\) 范数只积晚段键。沿 \(L_{j,a}(\xi)\) 的真对数权二阶导模至多 \(6\beta|\xi|^2\)。沿流走 \(-\tau\) 并用 Haar 不变性，得到条件于过去的 \(E e^{\tau\sigma_{j,a}\cdot\xi}\le e^{3\beta\tau^2|\xi|^2}\)。逐步乘条件上端可知，对每个固定 \(p\ge2\)、每个晚批 \(I\)，记 \(\bar\sigma_{I,a}=|I|^{-1}\sum_{i\in I}\sigma_{i,a}\)，有
\[
 \begin{split}
 \|\sigma_{j,a}\|_{L^p_o}&\le C_p\sqrt\beta,\qquad
 \|\bar\sigma_{I,a}\|_{L^p_o}\le C_p\sqrt{\beta/|I|},\\
 \|\Gamma_{j,a}\bar\sigma_{I,a}\|_{L^p_o}
   &\le C_p(1+\sqrt\beta/|I|),\\
 \|u_{k,a}'\|_{L^p_o}+\|\Gamma_{j,a}u_{k,a}'\|_{L^p_o}
   &\le C_p |t_a|/D\qquad(j,k\ge s).
 \end{split}\tag{NH45}
\]
第二行逐项看。\(i<j\) 时得分的导数为零。\(i>j\) 时两片同作点规，得分只按伴随转动，未缩放导数模至多 \(2|\sigma_{i,a}|\) 每单位方向。\(i=j\) 时沿单个角变量微分 NH2，未缩放导数模至多 \(C\beta\)。第三行因为首批以后的输入是前批输入与前批 \(\bar\sigma_{I,a}\) 的叉积乘 \(-1/2\)，共至多四次。速度由它及当批均值线性给出，外乘至多 \(2/|I|\)，末批直接平分。乘积求导和有限次 Hölder 即够，\(\Gamma_{j,a}t_a=0\)。这里从头到尾不需不同顶点独立。

将 NH43 按每个方向展开为得分乘系数除 \(\sqrt\beta\) 减去系数的缩放导数，NH45 给 \(\|d_{jk,a}\|_{L^2_o}\le C |t_a|/D^2\)。故
\[
 \begin{split}
 r\sum_{s\le j<k,a}\|d_{jk,a}\|^2
    &\le C(r/D^2)E_u|t|^2\le C(rs/D^2)\|\omega\|^2,\\
 Q_r^{\rm hb}[u;v]
    &\le E_u(C_v-\delta\omega)^2+
     \frac{C}{D}(C\beta/D)^4 E_u|t|^2+
      C\nu\{N^2 Q_s[u;v]+|v|^2\}.
 \end{split}\tag{NH46}
\]
第二行把真空间单槽散度及所有 \(d_{jk,a}\) 作试列。对一个 \(I-P\) 投影，中心化列 \(d\) 的配对只读 \((I-P)f\)，在带权平方和中其费用为投影系数的倒数乘 \(\nu\|d\|^2\)。精确式也由把各投影按系数平方根叠成列算子后用 FL27 配方得到。总残差按 NH24 的同一条件正交及 NH42 计算。最后用 \(E_u|t|^2\le sN^2Q_s\)，\(N^2(\beta/D)^4=o(1)\)，再用 NH18，即证 NH39。原时间键只在证明中用到，NH38–39 的核算无需逐步重建后验键律。

### 7.4　每个时间切口只需固定数目的搭档

还可将 NH38 的区间从每顶点 \(O(r^2)\) 个缩到 \(O(r)\) 个。把 \(s\) 个早切口单射匹配到 \(D\) 个晚切口。晚切口之间放一张度数至多 48、无权差分平方在零均值空间上至少为 \(3/32\) 倍模方的多重图。每条边由小号指向大号。早晚匹配边与晚图边合称 \(\mathcal A\)。图预先固定，所有顶点可用同一张。令
\[
 \mathcal L_{\mathcal A}=
   \sum_{i,e}(I-P_{i,e})+\sum_{(j,k)\in\mathcal A,\ a}(I-P_{jk,a}),\qquad
 \boxed{\quad c' Q_r^0\preceq
      C^*(1+N^2\mathcal L_{\mathcal A})^{-1}C
         \preceq C'_\theta(Q+N^{-2}I) .\quad} \tag{NH47}
\]
没有 \(1/r\) 权。所选每个切口至多 49 个搭档。可用任何已有该差分下界的图，直接验第二根即可。

**存在性。** 在 \(D\) 个点上选 24 个独立均匀排列，取每个点到像的无向边，去自环，重复边计重数。固定 \(k\le D/2\) 个点，若指向外部的有向边少于 \(3k\)，就能指定 \(21k\) 个源位置，使它们的像也在这组点内。对指定位置，单排列内不放回抽取，概率至多 \((k/D)^{21k}\)。对所有位置及点集取并，
\[
 \sum_{1\le k\le D/2}\binom Dk\binom{24k}{3k}
                                     (k/D)^{21k}
      \le\sum_{k\ge1}\big[e(8e)^3/2^{20}\big]^k<1 .
 \tag{NH48}
\]
故可固定图使每个此类集的无向边界至少 \(3k\)。对非负且支撑至多半数的 \(x\)，逐层求和给 \(\sum_{ij}|x_i^2-x_j^2|\ge3\sum x_i^2\)（边只按重数算一次）。Cauchy 的另一因子 \(\sum_{ij}(x_i+x_j)^2\le96\sum x_i^2\)。故差分平方和至少 \(9/96\) 倍模方。一般向量减中位数，分别看正负部，二者能量和不超过原能量，减中位数后的模方不小于减均值后的模方。

**比较的两向。** 在 NH40 的证明中，角导数现在只需按
\(\sum_{\mathcal A}|h_j-h_k|^2\le98\sum_j|h_j-\bar h|^2\) 上控。配对空间边的重用也只按度数。反向用 NH42 的五批场。跨段项只在匹配边上取 \(v_j'\)，不除 \(D\)，故 NH44 的右边换成 \(2(\sum\|\delta_i\omega_i\|^2+6\|\omega\|^2)\)。把各个 \(v_j'\) 放到对应晚点，其余补零，记为 \(V'\)。在晚点要补 \(u'+V'\)，它的和为零。设晚图的边到点带号关联阵为 \(B\)，小号端取正，置
\[
        R=B^*(BB^*)^\dagger,\quad
        \|R\|^2\le32/3,\qquad p_{\rm 晚}=R V'+R u' .
 \tag{NH49}
\]
逐点逐色作用，\(B p_{\rm 晚}=u'+V'\)。第一项不读晚键，区间散度只含两端得分。用 NH4 及 \(\|R\|\) 即付 \(C\|\omega\|^2\)。

第二项的估计须处理 \(R\) 混合所有晚时层。固定一顶点 \(a\)。NH42 中实际 \(u_{k,a}'\) 只有九个确定的时间系数列。前四批各有 \(q_k b_a\) 与 \(m^{-1}\eta_a(b)\) 两列，末批只有 \(m^{-1}b_a\)。各系数列 \(l\) 在其批外补零，\(\|l\|^2\le C/D\)。各随机三维系数 \(Y_a\) 及任意晚层 \(\Gamma_{j,a}Y_a\) 的条件四范至多 \(C|t_a|\)，证明同 NH45。每一列 \(lY_a\) 经 \(R\) 后，对晚边 \(\alpha=(j,k)\) 取区间散度，条件二范至多 \(C |(Rl)_\alpha|\, |t_a|\)。九列相加再平方得
\[
  \sum_{\alpha\ {\rm 晚},a}
    \|\delta[(L_{j,a}-L_{k,a})((R u')_{\alpha,a})]\|^2
     \le (C/D) E_u|t|^2\le C(s/D)\|\omega\|^2 .
 \tag{NH50}
\]
这一处不能仅凭 \(R\) 的二范就把每个混合后的随机系数的四范也逐行相加。九列表示避开了这个交换。于是 NH46 仍给第二向。NH47 的积分种类数与空间边总数同阶。每个角更新本身可跨很多时层。没有将其解释成原时间演化。

### 7.5　只读真热浴相关量，或在函数空间中做较短的计算

令 \(J_0\) 为 NH47 的投影总数，重边重复计，\(J_0\le (r-1)n+(s+24D)n/3=O(nr)\)。记 \(P=J_0^{-1}\sum_\alpha P_\alpha\)，每次从表中等概率选一项按真条件积分。\(P\) 为正自伴 Markov 收缩。令 \(L=N\sqrt{J_0},\ d_0=L^2/(1+L^2)\)，则
\[
 \begin{split}
 C^*(1+N^2\mathcal L_{\mathcal A})^{-1}C
      &=(1-d_0)\sum_{k\ge0} d_0^k\, C^*P^k C,\\
 (1-e^{-1/2})\,C^*(1+N^2\mathcal L_{\mathcal A})^{-1}C
      &\preceq(1-d_0)\sum_{0\le k<L^2}d_0^k C^*P^k C
       \preceq C^*(1+N^2\mathcal L_{\mathcal A})^{-1}C .
 \end{split}\tag{NH51}
\]
因为 \(L^2\) 为整数，\(d_0^{L^2}\le e^{-1/2}\)。每项用固定两端下同一根的始末真相关即可，仍须计入末端预测。\(C\) 按初片居中，不能再把末端条件均值一并扣掉。

也可取 \(J_0\) 份函数的均权直和，\(\iota\) 将输入复制到各格，\(\Pi=\iota\iota^*\)。令
\[
 W=(2\Pi-I)\operatorname{diag}_\alpha(2P_\alpha-I),\qquad
 a=1-1/L,\quad m=\lceil L\rceil,\qquad
 V=\frac{1-a}{1-a^m}\sum_{j=0}^{m-1}a^j W^j . \tag{NH52}
\]
两个反射均正交，\(W+W^*\) 保持常列子空间，压缩为 \(2(2P-I)\)。按 NG15–18 的两端计算，
\[
 \begin{gathered}
 (V\iota C)^*(V\iota C)=C^*\rho(P)C,\qquad
 \rho(x)=\frac{1+a^{2m}-2a^m T_m(2x-1)}
                    {(1-a^m)^2(1+4aL^2(1-x))},\\
 \frac1{4(1+L^2(1-x))}\le\rho(x)
      \le\frac{(1+e^{-1})^2}{(1-e^{-1})^2(1+L^2(1-x))},
                   \qquad 0\le x\le1,\quad L\ge2 .
 \end{gathered}\tag{NH53}
\]
NH51 需计算 \(O(N^2J_0)\) 次随机单项更新的相关量。NH52 需计算 \(O(N\sqrt{J_0})\) 层整表函数积分，精确递推后续为等距，累积绝对二范误差至多各步误差之和。后一做法每层须读整表，反射含负号。没有把两者的运算单位混为一谈，也没有声称优于保留原时间键的 NG16 层数。两者都不需求逆或比较不同生成元的高次逆幂。


## 8　复算与结论边界

本目录执行 `python3 -IB check.py`，或用 `python3 -IB check.py --lean` 同时核对 Lean。也可从根目录给脚本的完整相对路径。只用 Python 3、NumPy 和本机已有的 Lean 4.32.0、Mathlib 缓存，输入确定，不开生产。脚本核对 NH1–53 式号及全部本地链接，按声明顺序核 54 条 Lean 实数及有限和引理，只准命题外延、经典选择和商公理。以下是本次运行的检查范围。

| 位置 | 实际检查 |
|---|---|
| NH1–10、19–24 | 六格三维环面上取固定四元数场，直接沿原时间键做 117 次得分、171 次括号、24 次加权散度差分，最大误差分别小于 \(6.1\cdot10^{-10},3.3\cdot10^{-9},1.2\cdot10^{-9}\)。反转括号符号时最大偏差超过 24。另用九组空间边和时间键联合微分核 Wilson 作用及端点不动，作用微分最大绝对误差小于 \(2.4\cdot10^{-7}\)。 |
| NH4–13 | 156 组有理权与二矩预算，16 组单键倾斜三球求积。27 组按 NH12 递推至最后平分的费用上端，极小散度尾在对数域比较。 |
| NH14–18、NG | 36 组含冻结零模的高斯矩阵，72 次内部和外部波，96 个阻尼余弦变换，961 组 NG3、13、17 标量有理数核对。 |
| NH19、25–27 | 72 组 \(Q_8\) 单空间环核，逐键求和与点规轨道比较，搬运后多出的端点预测平方最大约 \(0.0769\)。另核每个固定末端的逆费用拆分。有限群只用于这一部分条件代数。 |
| NH20–21、28–35 | 90 对空间盒点规奇异谱，100 次三对角极小值与多项式近似，含四组弱盒。30 个带截断图算子和 20 个纯规正弦速度。没有把有限图当作 NH28 的概率证明。 |
| NH36–37 | 七次圆上 Fourier 求积，另对 75 个固定端自由振子分别按矩阵逆和正弦和计算，最大 \(NQ_r^0\) 约 \(3.080\)。两种限序的末个归一动量能量约为 \(6.28318529,\ 0.00019175\)。 |
| NH38–50 | 41 对不同区间和配边，246 次四维双线性重建，最大误差小于 \(2.7\cdot10^{-15}\)。三种长短段上验五批速度、九列表示、稠密及稀疏关联阵、图谱和区间散度。共 1,964 个区间项，散度求和差分误差小于 \(1.8\cdot10^{-10}\)。 |
| NH51–53 | 27 组非对易真条件投影，比较预解式、截断正相关和、直和反射及谱公式，反射与谱公式最大误差小于 \(3.1\cdot10^{-12}\)。 |

连续群分部、型域、物理提取及极限论证均在正文，未作 Lean 形式化。NH11 是真条件底上的代价上端，NH22、34、39、47 是对原问题逐 \(u\) 的比较。还需要在选定正峰上给 NH27 或 NH47 的纯空间响应以 \(N^{-1}\) 量级的真平均算子上端。本文没有由这些比较推出质量隙。

