# 第 209 轮　首层电面力只需短区间点规转动

2026-12-26，诺特路，式号 NJ。[本轮分工](../physical-balance209/INPUT.md) · [NH](../physical-ward208/README.md) · [NG](../physical-reverse207/README.md) · [NB](../physical-source206/README.md) · [FL](../physical-flow205/README.md) · [有限复算](check.py) · [有限引理](Audit.lean)

给定初片 \(u\)，从一头首层电面力出发，终点照真补弧积分。以下结论在四维纯 Wilson 原格上成立。

* **消去长区间。** [NH47](../physical-ward208/README.md) 的热浴原来可跨 \(O(N)\) 层。每个切口现在至多用 96 个搭档，最远只到 \(C(1+\beta)\) 层。每次仍只做一根空间边或两端电面给出的一个三球条件积分。乘 \(N\) 后有界与整条补弧最优费用有界等价。分表合并后只需 \(O(N\sqrt{1+\beta})\) 层整表反射积分，整组法另有固定份数的真条件更新，见 NJ43–48。这里没有假设任一层时间键的后验有统一谱隙。
* **对最优费用可加一笔实罚。** 在 [NH20](../physical-ward208/README.md) 的纵向速度费用中可加 \((1+\beta)^{-2}\sum_i|b_i|^2\)，乘法只损固定常数，加法误差指数小。因此若原上端成立，总有证书让逐层的点规速度平方和至多付 \(O_T(N(1+\beta)^2)\)。直接对任意给定试场这样加罚，可多付无界倍数。
* **横向有严格障碍。** 若只把首层空间边逐根作左右转动，转轴可读初片、第二层除对应边以外的边和第三层起的全部片，后续试场可读第二层起的全部片，则任何单位横向输入的均方残差至少 \(c\beta/(1+\beta)^3\)。这个下端比目标大，且可以不计试场模方。相同尺度的纵向输入按真初片平均可以很便宜。这里的禁止仅限上述读数和转动类。未证无限制的横向最优费用有界或发散。

## 1　对象、限序和结论

沿 [WN §1](../physical-window202/README.md) 和 NH §1，四维各向同性基本表示 \(SU(2)\) Wilson，正边单位三球概率 Haar，反向读逆，正面实半迹一次。留真时间键、点规、Gauss 正热迹、全部整数重数、动量、通量、原相与共同四体积减法。沿普通 S1 全尾，标准空间 \(u_m(4,8,32)\) 单位热长上 \(X_m=1/\sum p_{mi}^2\) 有界，\(X_m\sum_i p_{mi}(X_mp_{mi}-1)^2=O(1)\)，取普通压力正峰同一提取。以 \(u_m=2^mu_0\) 量长，工作圆 \((4,T,8,32)\) 的第一轴作时间，整圈 \(N\) 格，\(8\mid N\)，各轴至少六格且为偶数。每个整数 \(T\) 先定有限物理菜单、正宽、精度及整步余量，按原外盒、各盒充分细相容格的原二重限，再增层，最后增 \(T\)。星号读到固定菜单的层限。[原裸史](../physical-drift198/README.md) 给 \(\beta\to\infty,\ \beta=O(\log N)\)。只在接回单片编号及根数时加换轴各首分量内 [BU28](../physical-bulk201/README.md) 的单片消失。

固定 \(0<\theta<1/2,\ r=\lfloor\theta N\rfloor,\ \nu=N^{-2}\)，一片空间正边数 \(n\asymp_T N^3\)。给初片 \(U=X_0=u\)，真补弧条件平均记 \(E_u\)，初片律记 \(\pi\)。时间键第 \(j\) 层记 \(g_j\)，逐顶点相乘 \(H_0'=1,\ H_{j+1}'=H_j'g_j,\ z_i=H_i'\cdot X_i\)，其中 \((k\cdot x)_{ab}=k_a x_{ab}k_b^{-1}\)，\((G_x b')_{ac}=b'_a x_{ac}-x_{ac} b'_c\)。\(b'\) 取逐点纯虚四元数列。写 \(D=\beta^{-1/2}d,\ \delta=D^*\)，伴随取相应用底。方向 \(v\in T_u\) 可读整张初片，先给 \(u\)，保留整个二次型。置
\[
 \begin{split}
 C_v&=\sqrt\beta\sum_e v_e\cdot(z_{1,e}-E_u z_{1,e}),\\
 Q[u;v]&=\langle C_v,(1+N^2 H)^{-1}C_v\rangle_u,\qquad H=D^*D,\\
 q[u;v]&=\langle C_v,(1+N^2 H_{[r]})^{-1}C_v\rangle_u .
 \end{split}\tag{NJ1}
\]
\(H\) 取全部活动原槽，\(H_{[r]}\) 只动 \(X_1,\ldots,X_{r-1},g_0,\ldots,g_{r-1}\)。暂冻的原外场按真律积回。用 [NH18](../physical-ward208/README.md) 的证明把其 \(s\) 换成 \(r\)，得到 \(Q\le q\le C_\theta Q+C_\theta e^{-c_\theta N}|v|^2\)。

用 \(E\) 记 \(z_1,\ldots,z_r\) 的 [NH19](../physical-ward208/README.md) 真边缘。固定 \(z_r\) 时内部密度为
\[
 d\mu(z_{1:r-1}\mid u,z_r)\ \propto\
 \exp\Big\{\beta\sum_{i=1}^{r}\sum_e z_{i-1,e}\cdot z_{i,e}
            +\beta\sum_{i=1}^{r-1}\sum_{p\ {\rm 空间面}}\Re z_{i,p}\Big\}
             \prod_{i=1}^{r-1}dz_i .
 \tag{NJ2}
\]
\(z_r\) 的边缘权不改。记 \(D_i\) 为这张片的空间微分，\(G_i=G_{z_i}\)，\(D_z=(D_i)_{i=1}^{r-1},\ \delta_z=D_z^*\)。切口指标为 \(0,\ldots,r-1\)。对光滑 \(f(z)\)，取
\[
 \begin{split}
 h_j&=\sum_{i=j+1}^{r-1}G_i^*D_i f,\qquad
 \mathcal E_{\mathcal A}(f)=E\Big[ |D_z f|^2+
                   \sum_{(p,q')\in\mathcal A}|h_p-h_{q'}|^2\Big],\\
 \mathcal P_{\mathcal A}(f)
 &=\sum_{i,e}\|(I-P_{i,e})f\|^2+
             \sum_{(p,q')\in\mathcal A,a}\|(I-P_{p q',a})f\|^2.
 \end{split}\tag{NJ3}
\]
图 \(\mathcal A\) 按重数，每条边取 \(p<q'\)。差 \(h_p-h_{q'}\) 在顶点 \(a\) 的三分量是对 \(p<i\le q'\) 的所有片在 \(a\) 同作点规转动的缩放导数。\(P_{i,e}\) 为单边条件期望。\(P_{p q',a}\) 按 NJ2 在该区间点规轨道作条件期望，只改两端电面，见 [NH38](../physical-ward208/README.md)。首末两片都钉住。对型 \(\mathcal F\) 记
\[
 \begin{split}
 Q(\mathcal F)[u;v]&=\sup_{f\ne0}
          \frac{|E[C_v f]|^2}{E f^2+N^2\mathcal F(f)},\\
 m_\lambda(W)&=\min_{b_0=b_r=0}
    \left\{\sum_{i=1}^{r-1}(|W_i-G_i b_i|^2+\lambda |b_i|^2)
                       +\sum_{i=1}^r|b_i-b_{i-1}|^2\right\},\\
 Q^\lambda[u;v]&=\inf_W E[(C_v-\delta_z W)^2+\nu m_\lambda(W)] .
 \end{split}\tag{NJ4}
\]
\(f\) 可读末片，\(W\) 在散度域，均可先取光滑。\(Q^0\) 是 NH20。所用有限格紧致、密度严格正而光滑，纤维上正质量微分解及参数微分可用差商与椭圆正则。热浴有界，可按二范稠密延拓。以下常数 \(c,C>0\) 可变，除下标外与格数、裸参数、初片和方向无关。

**定理。** 取足够大的绝对常数 \(A\)，令 \(m=\lceil A(1+\beta)\rceil,\ \lambda_*=(1+\beta)^{-2}\)。充分细格可以事前给 \(\mathcal A\)，度至多 96，边长至多 \(4m\)。有
\[
 \boxed{\begin{split}
 Q&\preceq Q^0\preceq Q^{\lambda_*}
        \ \asymp\ Q(\mathcal E_{\mathcal A})
        \preceq C_\theta\{Q+e^{-c_\theta N/(1+\beta)} I\},\\
 c\, Q(\mathcal E_{\mathcal A})&\preceq Q(\mathcal P_{\mathcal A})
                       \preceq C_\theta\{Q+N^{-2} I\}.
 \end{split}}\tag{NJ5}
\]
首行 \(\asymp\) 逐 \(u\) 为双向常数比较。式中指数可吸收依赖 \(T\) 的格数多项式，先固定 \(T\)。\(Q(\mathcal P_{\mathcal A})\) 的算式完全在 NJ2 上。每项的区间短，试函数仍可读全段。以下证明同一真底上的这两行。

## 2　加罚与图的比较

把切口分成 \(B=\lfloor r/m\rfloor\) 个连续块，大小尽量均匀，均在 \([m,2m]\)。每相邻两块的并上预放一张无权多重图，度至多 48，零均值差分隙至少 \(3/32\)，用 [NH48](../physical-ward208/README.md) 即可。并起来得 \(\mathcal A\)。对任一并上关联阵 \(J\)，每列在一端取正一、另一端取负一。令
\[
           R=J^*(JJ^*)^\dagger,\qquad JR=I-P_{\rm 常数},
                             \qquad\|R\|^2\le32/3 .
 \tag{NJ6}
\]
对各顶点和各色用同一张图。置 \((\partial h)_i=h_{i-1}-h_i,\ \Delta_D=\partial\partial^*\)。有
\[
 \begin{split}
 \sum_{(p,q')\in\mathcal A}|h_p-h_{q'}|^2
 &\asymp\min_x\{|h-x|^2+m^2|\partial x|^2\}\\
 &=\langle\partial h,(\Delta_D+m^{-2}I)^{-1}\partial h\rangle .
 \end{split}\tag{NJ7}
\]
上界对 \(h-x\) 用度数，对 \(x\) 沿时间逐格差分，各边长度至多 \(4m\)，各步被至多 \(8m\cdot96\) 条边经过。反向，图能量控制各块内离均差平方之和，加 \(m\) 乘相邻块均值差平方和。确实合块的均差含两块大小的积除以大小之和乘均值差平方。各块首点令 \(x\) 等于块均值，在首点间线性插值，末块填常值，即得所需上端。等式由配方或乘回得出。因 \(\partial h=G^*D_z f,\ G=\operatorname{diag}G_i\)，而
\[
 m_\lambda(W)=
 \langle W,(I+G(\Delta_D+\lambda I)^{-1}G^*)^{-1}W\rangle ,
 \tag{NJ8}
\]
由散度配方得 NJ5 的 \(\asymp\)。这里 \(m^{-2}\asymp\lambda_*\)，逆阵比较只需一次。\(Q\preceq Q^0\) 用 NH22 提升，\(Q^0\preceq Q^{\lambda_*}\) 由加罚。又有 \(\mathcal P_{\mathcal A}\le C\mathcal E_{\mathcal A}\)，证明同 NH40。区间转动时加一根边作 [NG3](../physical-reverse207/README.md) 的配边。区间至少两层取左内层，单层取相邻未转动的内部层。联合权等距后为 \(q\cdot y+A_0\cdot q+B_0\cdot y\)，两外场长度至多 11 和 5。每根配边只重用有界次，因端点度有界。于是 NJ5 只剩两个右端。

## 3　让每层时间键出现一份可微的条件副本

**为什么要再取一次条件积分。** 原极小场可以读未来。直接拿它的第 \(j\) 层速度去用 NH7 补偿，未来层的分部会微分这个速度。这里先保留原极小场，给原场再作一次保持真律的更新。随后用于补偿的是各层独立更新时新用的变量。方向可以依赖所有原变量。

给初片，设 \(f_0=(\nu+H_{[r]})^{-1}C_v,\ e_0=\nu f_0,\ \omega=D_{[r]} f_0\)。用 \(\nabla\) 记未缩放协变微分，范数含真平均。有
\[
 \begin{split}
 C_v=e_0+\delta\omega,\quad
 &\|e_0\|^2+\nu\|\omega\|^2=q[u;v],\\
 \mathfrak b:=\|\omega\|^2+\beta^{-1}\|\nabla\omega\|^2+
             \sum_i\|\delta_i\omega_i\|^2
 &\le C\{N^2 q[u;v]+|v|^2\}.
 \end{split}\tag{NJ9}
\]
\(i\) 在这里枚举活动原槽。Bochner 分部 [FL4](../physical-flow205/README.md) 给第二项至多 \(\|\delta\omega\|^2+24\|\omega\|^2\)，势 Hessian 每槽对角至多六、异槽行和至多十八。逐槽分部给末项至多 \(\|\delta\omega\|^2+18\|\omega\|^2\)。用 \(\|\delta\omega\|^2\le\|C_v\|^2\)，再用 \(1\le(\nu+x)^{-1}+x\) 和 \(\|D_{[r]} C_v\|^2\le13|v|^2\)。下文分量若改用三球乘法标架，标架导数有绝对上端，\(\beta\ge1\) 时不影响此预算。

### 3.1　保持原条件律的更新

保留所有原空间片和 \(g_0\)，置 \(y_0=g_0\)。在 \(1\le j<r\) 各层分开更新。给原场 \(x\)，先在每顶点独立取辅助 \(l_{j,a}\)，在 \(g_{j,a}\) 方向作强度 \(12\beta\) 的三球倾斜。给这些 \(l\)，按空间偶、奇两色各扫一次。每次把当前键换成 \(y_{j,a}\)，密度为
\[
 \rho_s(dy)=\frac{e^{s\cdot y}\,dy}{\int e^{s\cdot y'}dy'},
 \qquad s=12\beta l_{j,a}+\beta d_{j,a},\qquad
                 |d_{j,a}|\le6,\quad 6\beta\le|s|\le18\beta .
 \tag{NJ10}
\]
\(d_{j,a}\) 是当前六张电面的合场，读前后空间片、对色当前的键。第一色读原键，第二色读已更新键。给 \(l\) 的原键条件密度正多出该倾斜，故两次都是同一个增广律下的真条件更新。积分掉 \(l\) 和旧键后，原空间片及 \(y\) 恰有原联合律，无需更新收敛。给定 \(x,l\) 后各正号时间层的输出 \(y_j\) 相互独立。记增广平均为 \(\mathbb E\)，给 \(x\) 的新增变量核记为 \(K\)。以下 \(f\) 读用 \(y\) 搬运的 \(z\)。若 \(S f=E_K f\)，因 \(C_v\) 所读槽全保留，
\[
          E[C_v f]=E_u[C_v S f]
            =\mathbb E[e_0 f]+E_u\langle\omega,D_{[r]} S f\rangle .
 \tag{NJ11}
\]

### 3.2　微分更新只用本层输出

对一只 NJ10 或辅助球，令参数未缩放速度为 \(\beta d\)。写 \(D_s\) 为球上缩放微分。取
\[
 \begin{split}
 c_s&=\sqrt\beta\,d\cdot(y-E_s y),\quad
 W_s=D_s(D_s^*D_s)^\dagger c_s,\quad D_s^*W_s=c_s,\\
 E_s\{|W_s|^2+\beta^{-1}|\nabla_y W_s|^2\}&\le C|d|^2.
 \end{split}\tag{NJ12}
\]
由 [WF17](../physical-forms162/README.md) 的倾斜三球隙，未缩放隙至少 \(2+|s|/2\)。这里缩放隙至少三，\(|D_s c_s|\le|d|\)，再用单球 Bochner，势 Hessian 范数至多十八，即得。取零均值解，紧参数下光滑，对 \(d\) 线性。对随参数变动的函数求期望的缩放导数，除了显式导数，另加 \(E_s[W_s\cdot D_s f]\)。这由微分归一分母后一次分部给出。

对方向 \(\omega(x)\) 按辅助球、第一色、第二色依次算 NJ12 的速度，已取到的速度计入下一处参数导数。输出时间速度记作 \(\Theta_{j,a}\)，在 \(j=0\) 取原 \(\omega_{0,a}\)。有
\[
 \begin{split}
 E_u\langle\omega,D_{[r]} S f\rangle
  &=\mathbb E\left[\sum_{i,e}\omega_{X_i,e}\cdot D_{X_i,e} f+
             \sum_{j,a}\Theta_{j,a}\cdot D_{y_{j,a}} f\right],\\
 \mathbb E\sum_{j,a}|\Theta_{j,a}|^2&\le C\|\omega\|^2,\\
 \mathbb E\sum_{j,a}\left(\beta^{-1}|\nabla_{y_{j,a}}\Theta_{j,a}|^2+
                       |D_{g_0}\Theta_{j,a}|^2\right)&\le C\mathfrak b .
 \end{split}\tag{NJ13}
\]
首行的 \(X\) 导数按固定输出键取。以下 \(g_0\) 项也可用协变导数。逐层给 \(x\) 后，\(\Theta_j\) 只读该层 \(l_j,y_j\)。每个参数的导数除以 \(\beta\) 后只涉及固定数目相邻槽，每个输入只被用固定次。故反复用 NJ12 给第二行。自身球上的微分不动此前取到的速度。正号层对 \(g_0\) 的依赖只经原 \(\omega\)，故可将同一线性估计用在 \(D_{g_0}\omega\) 上。这给第三行，包含 \(j=0\) 处的原导数。

**两种散度预算。** 在 \(\mathbb E\) 的底上取散度。给 \(x,l\)，对任一 \(y_{j,a}\) 沿单位左乘或右乘大圆场 \(L\)，有
\[
 |L^2\log K|\le C\beta,\qquad
 E_K[(D_{X_i,e}\log K\cdot t)^2]\le C|t|^2\quad(t\text{ 给 }x\text{ 已知}) .
 \tag{NJ14}
\]
首项适用于 \(j\ge1\)，混合两个色方向的二阶导也有同一界。对第一色输出求导时必须计入第二色的分母。确实 \(s\) 的一、二导均为 \(O(\beta)\)，\(\nabla_s^2\log\int e^{s\cdot y}dy=\operatorname{Cov}_s y\preceq C\beta^{-1}I\) 由 NJ12 所用隙得到。每球只影响固定数目项。第二式逐项是同样的协方差估计，只需对包含该根空间边的两道电面求导。\(j=0\) 时按增广底取时间键对数权二导，因 \(K\) 不读它，至多 \(6\beta\)。

记 \(\widetilde\delta\) 为增广底的缩放散度。对单根直接空间速度，分部增出的项是 \(-D_{X_i,e}\log K\cdot\omega_{X_i,e}\)。故
\[
 \begin{split}
 \sum_{i,e}\|\widetilde\delta_{X_i,e}\omega_{X_i,e}\|^2&\le C\mathfrak b,\\
 \left|\mathbb E\sum_{i,e}\omega_{X_i,e}\cdot D_{X_i,e} f\right|
  &\le C\sqrt{\mathfrak b}
             \left(\sum_{i,e}\|(I-P_{i,e}) f\|^2\right)^{1/2}.
 \end{split}\tag{NJ15}
\]
第二行在每次分部中减掉 \(P_{i,e}f\)，它在固定输出键下不读该根空间边。投影始终取 NJ2 的真投影。另一份直接上端为 \(\|\omega\|\,(E|D_z f|^2)^{1/2}\)，因固定输出键后换架等距。

## 4　沿相邻块补偿，不微分未来的输入

### 4.1　用一侧的独立新键

按源块 \(I_0\) 和顶点 \(a\) 分开处理 NJ13 的时间项。源块在前半时，按正时间顺序取其后全部块 \(I_1,\ldots,I_k\)。源块在后半时，按反时间顺序取其前各块，**不取含 0 的首块**。后者把每根键取逆，从反向起点读，速度由球等距推过去。两种情况下 \(k\ge B/2-2\)，补偿块全是正号层。给原变量、全部辅助球和源块输出后，补偿块的新键在时间上独立，密度为 NJ10 的层内两色乘积。反向时相应密度也作换元。

只在所取顺序中重编号。令 \(Y_i\) 表顶点 \(a\) 处该向的键，\(H_i\) 为从源块起点到它之前的有序积，\(L_i(t)\) 为只在 \(Y_i\) 上给速度 \((\operatorname{Ad}_{H_i^{-1}}t)Y_i\) 的场。令 \(\Gamma_i=\beta^{-1/2}L_i\) 按三色分量读，\(\sigma_i\cdot t=\sqrt\beta\,\widetilde\delta L_i(t)\) 对常 \(t\) 定义。源块速度 \(\Theta_i\) 在此架中记为 \(a_i\)。有
\[
 \begin{split}
 \sum_{i\in I_0}\Theta_i\cdot D_{Y_i} f
      &=\sum_{i\in I_0}a_i\cdot\Gamma_i f,\qquad
 [L_i(t),L_j(w)]=-L_{\max(i,j)}([t,w]),\\
 \mathbb E_{\rm 前}\sigma_i&=0,\qquad
                 \mathbb E_{\rm 前}|\sigma_i|^2\le C_0\beta
                               \quad(i\text{ 在补偿块}).
 \end{split}\tag{NJ16}
\]
\(\mathbb E_{\rm 前}\) 表给上述资料及已过补偿层后的条件平均。括号按 NH2，二矩沿球分部后用 NJ14。原场即使已固定，正号新键的二矩仍按新核计算。同点的 \(\Gamma_p-\Gamma_{q'}\) 作用于 \(f(z)\)，在正向恰为 NJ3 区间导数的等距换架。在反向，反转的整段积速度为零，故正向的整段积也不动，两个切口间的各片仍作同一点规转动，方向只差一次换架和符号。这个结论逐场成立，以下只用导数模方及轨道不变性。

写 \(m_l=|I_l|\)，在块内按 \(i'=1,\ldots,m_l\) 计数。置 \(b_1=-\sum_{i\in I_0}a_i\)。在 \(1\le l<k\) 依次取
\[
 \begin{split}
 \bar\sigma_l=m_l^{-1}\sum_{i\in I_l}\sigma_i,\qquad
 b_{l+1}&=-\tfrac12 b_l\times\bar\sigma_l,\qquad
 q_i'=(2i'-1)/m_l^2,\\
 w_i&=q_i' b_l-b_{l+1}/m_l,\quad i\in I_l,\qquad
 w_i=b_k/m_k,\quad i\in I_k .
 \end{split}\tag{NJ17}
\]
于是非末块速度和为 \(b_l-b_{l+1}\)，全体补偿恰好送 \(b_1\)。非末块还满足
\[
 \widetilde\delta\sum_{i\in I_l} L_i(w_i)=0,\qquad
 \mathbb E_{\rm 块前}|b_{l+1}|^2
     \le\frac{C_0\beta}{4m_l}|b_l|^2\le\tfrac14|b_l|^2 .
 \tag{NJ18}
\]
第一式将 [NH8](../physical-ward208/README.md) 用于增广底。即对 \(A',B'\) 写出未缩放散度 \(\delta_0\)，将 \((\delta_0 A')B'-(\delta_0 B')A'-[A',B']\) 配 \(df\)，两次分部后为零。代入 NJ16 的两个基方向，按对称权 \(m_l^{-2}\) 和循环色乘 \(b_l/2\) 求和，负括号给 \(q_i'b_l\)，两项得分给 \(-b_{l+1}/m_l\)。系数 \(b_l\) 不读该块新键，增广底上没有漏项。第二式由不同层得分为鞅差，取 \(A\ge C_0\)。以下记
\[
 \begin{split}
 U_0&=\mathbb E\sum_{i\in I_0}|a_i|^2,\qquad
 U_1=\mathbb E\sum_{p,i\in I_0}|\Gamma_p a_i|^2,\\
 \mathbb E|b_l|^2&\le 2m\,4^{1-l} U_0,\qquad
 \left\|\widetilde\delta\sum_{i\in I_k}L_i(w_i)\right\|^2
                        \le C\,4^{1-k}U_0 .
 \end{split}\tag{NJ19}
\]
末式给块前后，散度是 \(\sum_{i\in I_k}\sigma_i\cdot b_k/(m_k\sqrt\beta)\)。对源块和顶点求和，\(\sum U_0\le C\|\omega\|^2,\ \sum U_1\le C\mathfrak b\)。后一处除 NJ13 的导数外，还有标架 \(H_i\) 的导数。对每个较早的 \(p\) 多一项模至多 \(2|a_i|/\sqrt\beta\)，相加只付 \(O(m/\beta)=O(1)\)。同源块别层的新键不进入 \(\Theta_i\)，含 0 的块另计 NJ13 的 \(D_{g_0}\Theta_i\)。反向取逆的球标架也只有有界的一阶导数。

### 4.2　逐边计费

把零和速度列 \((a,w)\) 拆到每相邻两块的并上。下列 \(v^{(l)}\) 只在 \(I_l,I_{l+1}\) 取值，每列总和为零。对该并用 NJ6 取边速度 \(p^{(l)}=R v^{(l)}\)，给两端一正一负。
\[
 \begin{split}
 v^{(0)}&=\big((a_i)_{I_0},(b_1/m_1)_{I_1}\big),\\
 v^{(l)}&=\big(((q_i'-1/m_l)b_l-b_{l+1}/m_l)_{I_l},
                        (b_{l+1}/m_{l+1})_{I_{l+1}}\big),
                       \qquad 1\le l<k .
 \end{split}\tag{NJ20}
\]
逐块相加，补偿块先收 \(b_l/m_l\)，再收余项，恰为 NJ17。因所有 \(L_i\) 沿同一源块起的顺序取架，关联阵算术逐场适用。写 \(J_l=I_l\cup I_{l+1}\)，则
\[
 \begin{split}
 \mathbb E|v^{(l)}|^2&\le C\,4^{-l}U_0,\qquad
 \mathbb E\sum_{p\in J_l}|\Gamma_p v^{(l)}|^2
 \le C\,4^{-l}(U_0+\mathbf1_{l=0}U_1).
 \end{split}\tag{NJ21}
\]
首并对 \(b_1\) 用和平方不超过 \(m_0\) 倍平方和，除以 \(m_1\) 足够。后续各并，两个时间系数列的平方和都至多 \(C/m\)，且 \(b_l\) 不读该并。须核 \(\bar\sigma_l\) 的导数，具体为
\[
 \mathbb E_{\rm 块前}|\Gamma_p\bar\sigma_l|^2
             \le C\left(\frac{\beta}{m_l^2}+\frac1{m_l}\right)
                \quad (p\in I_l).
 \tag{NJ22}
\]
较早层导数为零，同层用 NJ14 的二导及乘法标架，未缩放导数至多 \(C\beta\)。较晚层随前缀积改变只作伴随转动，故较晚项之和的导数为一个固定色同较晚得分之和的括号除以 \(m_l\sqrt\beta\)。按鞅差算平方，得到第二项。对该块求和有常数上端。\(I_{l+1}\) 不微分 \(b_{l+1}\)。这证明 NJ21，没有逐行把随机四范同矩阵二范互换。

记边 \(\alpha\) 上的区间场为 \(Z_\alpha^{(l)}=(L_p-L_{q'})(p_\alpha^{(l)})\)，正负随关联阵取。由 NJ6、21，
\[
 \begin{split}
 \sum_\alpha\mathbb E|p_\alpha^{(l)}|^2
             &\le C4^{-l}U_0,\\
 \sum_\alpha\|\widetilde\delta Z_\alpha^{(l)}\|^2
             &\le C4^{-l}(U_0+\mathbf1_{l=0}U_1).
 \end{split}\tag{NJ23}
\]
确实 \(L_p\) 每个基方向在其自身球不读该球的标架，保持 Haar。对标量 \(d\) 与该基方向 \(L\)，按增广密度 \(\rho\) 分部有
\[
 \|\widetilde\delta(d L)\|^2
  =\beta^{-1}\mathbb E\{(Ld)^2-(L^2\log\rho)d^2\}
       \le\|\beta^{-1/2}Ld\|^2+C\|d\|^2 .
 \tag{NJ24}
\]
这是将 \(-(Ld+d L\log\rho)/\sqrt\beta\) 平方后积掉交项。\(p=0\) 的原键用原二导，其余用 NJ14。每边两端各三色。把所用导数平方和上控为对并中**全部** \(p\) 的导数平方和，逐 \(p\) 用 \(\Gamma_p(R v^{(l)})=R\Gamma_p v^{(l)}\)，即证。若把一列的导数先按端点截断再乘 \(R\)，此等式一般失效。

### 4.3　回到真度量和真热浴

在 NJ13 的时间项加上本节构造的补偿，按 NJ20 写成区间作用，再扣除末块散度。给定步号 \(l\)，每个相邻并至多被两个源块用到，分别来自正、反两个顺序。并内图即使与相邻图有重边也按重数各付一次。故 NJ23 的第一行同区间导数配对，用 Cauchy 后按 \(\sum_{l\ge0}2^{-l}=2\) 相加即可。对第二行，则先在每条边分部，配 \(f-P_{p q',a}f\)，因被减项沿该轨道导数为零。以上都以新键下的 \(z\) 作自变量，边缘正是真 NJ2。末块散度由 NJ19 先按至多 \(nB\) 项作粗 Cauchy。固定 \(T,\theta\)，其配对绝对值至多
\[
 C\sqrt{nB}\,2^{-B/2+3}\|\omega\|\,\|f\|
       \le \epsilon_N\|\omega\|\,\|f\|,\qquad
       \epsilon_N=\exp[-c_\theta N/(1+\beta)] .
 \tag{NJ25}
\]
这里才用原裸史和固定 \(T\) 的充分细格。合并 NJ11、13、15，有两份上端
\[
 \begin{split}
 |E[C_v f]|
 &\le(\|e_0\|+\epsilon_N\|\omega\|)\|f\|
                             +C\|\omega\|\mathcal E_{\mathcal A}(f)^{1/2},\\
 |E[C_v f]|
 &\le(\|e_0\|+\epsilon_N\|\omega\|)\|f\|
                             +C\sqrt{\mathfrak b}\,\mathcal P_{\mathcal A}(f)^{1/2}.
 \end{split}\tag{NJ26}
\]
代 NJ9 和 \(N\epsilon_N\le1\) 到 NJ4，得 \(Q(\mathcal E_{\mathcal A})\le C q,\ Q(\mathcal P_{\mathcal A})\le C(q+\nu |v|^2)\)。再用 NJ1 后的冻结比较即证 NJ5。这里用新键是为了转移试函数的导数，最后一项也按实际增广散度收费。没有用独立键取代电面的真积分。

## 5　怎样验原上端

由 NJ5，固定 \(T\) 时下列三项的有界性等价，
\[
 \limsup_* N E_\pi\|Q\|_{\rm op},\qquad
 \limsup_* N E_\pi\|Q^{\lambda_*}\|_{\rm op},\qquad
 \limsup_* N E_\pi\|Q(\mathcal P_{\mathcal A})\|_{\rm op}.
 \tag{NJ27}
\]
取 NJ4 的正质量极小解，\(W,b\) 对 \(v\) 线性。若第一项有界，则对任何可读 \(u\) 的单位方向，\(E_\pi E\sum|b_i|^2=O_T(N(1+\beta)^2)\)，\(E_\pi E\sum|W_i-G_i b_i|^2=O_T(N)\)。另一方面同样的罚项不能逐场套给旧证书。在所有空间边为一时取 \(G=G_1\) 表一张片，令 \(G^*G a=\mu a,\ \mu>0\)，\(W_i=\sin(\pi i/r)G a\)。设 \(d_1=4\sin^2(\pi/(2r))\)。则
\[
        \frac{m_\lambda(W)}{|W|^2}=\frac{d_1+\lambda}{d_1+\lambda+\mu},
        \qquad
        \frac{m_{\lambda_*}(W)}{m_0(W)}
                      \asymp_\mu 1+\frac{r^2}{(1+\beta)^2}.
 \tag{NJ28}
\]
取固定空间高频即可。NJ5 使用当前力、原场极小化和保持真律的更新。单看两种度量看不到这个结论。

在热浴表上记投影项数为 \(J_0\le (r-1)n+48rn/3\)。设 \(P\) 为均匀随机选一项的条件积分，\(a=N^2 J_0/(1+N^2 J_0)\)。只用真固定两端的相关量即可检验
\[
 Q(\mathcal P_{\mathcal A})
       =(1-a)\sum_{k\ge0}a^k C^*P^k C
       \ \asymp\ (1-a)\sum_{0\le k<N^2J_0}a^k C^*P^k C .
 \tag{NJ29}
\]
按真末端边缘积回，\(C\) 只给初片居中。\(P\) 是正自伴收缩，截断下端系数 \(1-e^{-1/2}\)。还可用 NH52–53 的整表反射做 \(O(N\sqrt{J_0})\) 层。现在每次区间更新只涉及 \(O(1+\beta)\) 层，按 \(z\) 坐标计，整表直接列出也只含 \(O(nr)\) 次三球积分。把 \(z\) 还原到 \(X\) 仍须原时间键积。

只在算子上端时可以先限初片横向。令 \(V_u\) 投到 \(\ker G_u^*\)，\(L_u=I-V_u\)。[NH3](../physical-ward208/README.md) 给 \(Q[G_u a]\le\nu |a|^2\)，[NB17](../physical-source206/README.md) 给原初片 \(\lambda_{\min}(G_u^* G_u)^{-1}\) 的平均至多 \(C_T(1+\beta+\log^{2/3}N)\)。故对 NJ27 的三种 \(D'\) 都有
\[
   N E_\pi\|L_u D' L_u\|_{\rm op}
              \le C_{\theta,T}(1+\beta+\log^{2/3}N)/N=o(1),\qquad
   D'\preceq 2 V_u D' V_u+2L_u D' L_u .
 \tag{NJ30}
\]
反向压缩不增算子范数。检验任意一种的横向上端即足够。若沿无界 \(T\) 子列逐个固定 \(T\) 有此上端，按 [NH25–27](../physical-ward208/README.md) 和 [FL19–26](../physical-flow205/README.md) 传给全重根截列的单片能量，口宽在该 \(T\) 的内部各限之前取正，最后按 [JM6](../physical-joint204/README.md) 的慢对角并加 BU28 接回硬编号与根数。这里没有给出所缺的横向上端。

## 6　首层左右转动的横向下界

现在直接看 NJ4 的试场。记 \(x=z_1,\ y=z_2\)。本节 \(x,y\) 不再表示增广底的原场和新键。凡下式均可再给定 \(u,z_r\) 使用，\(r\ge4\)。允许逐边任取纯虚左右转轴 \(A_e,B_e\)，对 \(e=ac\) 写
\[
 \begin{split}
  \Omega_e t=A_e t-t B_e,\quad W_{1,e}=\Omega_e x_e,\qquad
  &A_e,B_e\ \text{可读 }u,z_3,\ldots,z_r,\ (y_f)_{f\ne e},\\
  &W_{i},\ i\ge2\ \text{可读 }u,y,z_3,\ldots,z_r .
 \end{split}\tag{NJ31}
\]
即首层转轴甚至可依赖第二层全部其它空间边。后续试场不限为转动，准许任意相应散度域的切向场。第一层系数先取有界可测，或取二范有限。由于密度正光滑，有限格时按积 Haar 定义散度域再加密度项等价，后续场对首层的依赖仅由密度项引入。以下有
\[
 \boxed{\quad E(C_v-\delta_z W)^2
           \ \ge\ c\frac{\beta}{(1+\beta)^3}\,|V_u v|^2 .\quad}
 \tag{NJ32}
\]
由 \(\beta=O(\log N)\)，横向单位输入乘 \(N\) 后发散。下证不使用该类的模方预算。

### 6.1　低次球函数的反向梯度估计

任给其它槽，任一内部空间边 \(q\) 为倾斜三球，参数 \(s,\ |s|\le6\beta\)。记 \(P_q\) 为环境欧氏空间投到球切向。任一固定四向 \(w\)、实数 \(c_0\) 和 \(h=c_0+w\cdot q\) 满足
\[
 \begin{split}
 E(w\cdot q)^2&\ge |w|^2/(4+|s|),\qquad
          E|P_q w|^2\ge3|w|^2/(4+|s|),\\
 E|dh|^2&\le(6+2|s|)\operatorname{Var} h .
 \end{split}\tag{NJ33}
\]
为证第一式，单位 \(w\) 时对 \((w\cdot q)\nabla(w\cdot q)\) 分部，\(4E(w\cdot q)^2=1+(s\cdot w)E(w\cdot q)-E[(s\cdot q)(w\cdot q)^2]\)。中项非负，因 \(Eq\) 与 \(s\) 同向或为零。第二式取三条正交补方向相加。未缩放 Bochner 公式和 \(\nabla^2 h=-(w\cdot q)g_{\rm 球}\) 给 \(\|d^*dh\|^2\le3E(w\cdot q)^2+(2+|s|)E|dh|^2\le(6+2|s|)E|dh|^2\)。用 \(E|dh|^2=\langle h-Eh,d^*dh\rangle\) 即得末式。

写 \(F=(C_v-\delta_z W)/\sqrt\beta\)，\(p\) 沿空间面有向绕行，\(\partial_\Omega\) 为沿全部首层转动的导数。NJ2 分部精确给
\[
 F=F_0+\sum_e l_e\cdot x_e+M(x),\quad
 l_e=v_e-\Omega_e u_e-\Omega_e y_e+W_{2,e},\qquad
 M(x)=\sum_p\partial_\Omega\Re x_p .
 \tag{NJ34}
\]
\(F_0\) 与 \(x\) 无关，含原居中、后续 Haar 散度及其它密度导数。\(W_1\) 保首层 Haar，\(\Omega_e\) 是斜对称实矩阵，故两个端点均给负号，接收端 \(W_2\) 给正号。给定 \(y,z_{\ge3}\) 后 \(F\) 对每根 \(x_e\) 都仿射。\(d_e\) 下面只表首层未缩放球导数。对同面不同边写 \(e\sim f\)，则
\[
 \sum_e E|d_e F|^2\le C(1+\beta)E F^2,\qquad
 \sum_{e\sim f}E|d_e d_f F|^2\le C(1+\beta)^2 E F^2 .
 \tag{NJ35}
\]
首层按空间轴及起点奇偶分六色。给其余槽后一色条件独立，\(F\) 是各槽仿射词之和再加常数，方差相加，应用 NJ33 得第一式。第二式固定 \(e\)，对 \(d_e F\) 的每个分量在槽 \(f\) 用 NJ33，每根至多十二个同面邻居。没有乘 \(n\)。

### 6.2　混合导数逐个检出不一致的顶点转轴

给顶点 \(a\) 的每条入射边贴该端的色 \(t_{a,e}\)，出边取 \(A_e\)，入边取 \(B_e\)。若反向绕面，\(x_e^{-1}\) 的两端色自动互换。每角的缺额 \(d_i'\) 为绕面下一边出发色减上一边到达色，依次插在四个有向因子之前。置
\[
 \mathcal D=\sum_{p}\sum_{i=1}^4|d_i'|^2,\qquad
 b_a=\tfrac16\sum_{e\ni a} t_{a,e},\qquad
 \sum_{a,e\ni a}|t_{a,e}-b_a|^2\le \mathcal D/4 .
 \tag{NJ36}
\]
同顶点的任意两条非共轴边对应一个角。完整六点图差平方和为六倍离均差平方和，扣掉三对共轴的差平方和至多扣两倍。故得上式。

**逐场检出。** 固定一面和该处四条边的值。可按四顶点作固定等距换架使四因子为 \(1,1,1,P\)，四个 \(d_i'\) 各作相应伴随转动，仍记其原名。求导时保持换架固定。只取前三根的左乘切向 \(X,Y\in\operatorname{Im}\mathbb H\)。记 \(T_{ij}\) 为此面磁力对第 \(i,j\) 根的混合微分。各插入项逐项相减，
\[
 T_{13}(X,Y)-T_{12}(X,Y)=\Re\{X[d_3',Y]P\},\qquad
 \|T_{13}-T_{12}\|_{\rm HS}^2\ge4|d_3'|^2 .
 \tag{NJ37}
\]
确实只有第三角的插入位置相对于 \(Y\) 改变。若 \(d_3'\ne0\)，在其垂平面上 \(Y\mapsto[d_3',Y]\) 是二倍长度 \(|d_3'|\) 的等距旋转。再右乘 \(P\) 后取虚部，至多丢一维。对全部 \(X,Y\) 正交基求平方和，至少留一维。反向读边只改变切向标架。每对异边至多共一面，故这些 \(T_{ij}\) 正是 \(F\) 的相应混合微分。循环换起点四次并用 NJ35，得到
\[
                E\mathcal D\le C(1+\beta)^2 E F^2 .
 \tag{NJ38}
\]
这个检出用的是四元数的非交换性。在平坦背景也无须认为某个指定角上的曲率非零。

### 6.3　第二层对应边的径向约束

记 \(m_e'\) 为 \(M\) 在第 \(e\) 根的环境线性系数。它不读 \(x_e\)，且 \(\sum_e |m_e'|^2\le C\mathcal D\)，因为每个面至多四个插入，每边四面，其余因子为单位四元数。给其它槽，\(d_e F=P_{x_e}(l_e+m_e')\)。由 NJ33、35、38，
\[
 \begin{split}
 E\sum_e |l_e+m_e'|^2&\le C(1+\beta)\sum_e E|d_e F|^2,\\
 E\sum_e |l_e|^2&\le C(1+\beta)^2 E F^2,\qquad
        l_e\cdot y_e=(v_e-\Omega_e u_e)\cdot y_e .
 \end{split}\tag{NJ39}
\]
最后一式因 \(W_{2,e}\) 和 \(\Omega_e y_e\) 都在 \(y_e\) 的球切面。至此可以允许首层转轴读全部 \(y\)，这给更一般试场的必要条件，包含 NJ38 的角差要求。接下来才用 NJ31 的对应边限制。给除 \(y_e\) 外所有槽，\(v_e-\Omega_e u_e\) 已知。再用 NJ33 第一式和 NJ36，
\[
 \begin{split}
 E|v-\Omega u|^2
   &\le (4+6\beta) E\sum_e |l_e|^2,\qquad
          |\Omega u-G_u b|^2\le \mathcal D/2,\\
 |V_u v|^2&\le E|v-G_u b|^2
          \le 2E|v-\Omega u|^2+E\mathcal D
          \le C(1+\beta)^3 E F^2 .
 \end{split}\tag{NJ40}
\]
即证 NJ32。全程可逐给两端，\(C_v\) 仍按给 \(u\) 居中。这项下界没有约束随 \(x\) 反馈的试场，也不阻止按 NJ20 用原极小场转移导数。对一般 \(W\) 和 NJ31 中任一 \(\widetilde W\) 只有
\[
  \|\delta_z(W-\widetilde W)\|_2
      \ge c\,\frac{\sqrt\beta}{(1+\beta)^{3/2}}|V_u v|
                        -\|C_v-\delta_z W\|_2 .
 \tag{NJ41}
\]
若目标残差已到 \(O_T(N^{-1/2})\)，单位横向输入在该散度二范下仍与上述类相隔至少 \(c'/\beta\)。纵向时右侧没有正障碍，与 NJ30 一致。

## 7　交叉审计和反查

**NH11。** 以 \(R\) 记余步，\(m'=\lfloor R/2\rfloor,\ R'=R-m'\)。首种权的各行平方和再按行长放大给末列上端。批前输入 \(b\)，本批送 \(m'b/R\)，其叉积误差与 \(b\) 正交。模方溢价为 \(3\beta h_{m'}(1+m'/R')|b/R|^2\) 以内。\(R'/R\le3/4\)，逆余步和至多常数除以收尾步数。收尾再取 \(q'=\lceil12(1+\beta)\rceil\) 时，二矩比至多 \(1/4\)，每批模方至多 \(2|b|^2/q'\)。末批等分才有非零散度。其余量按 \(4^{-k}\) 衰减，足付任意预定幂。条件二矩在原片及段外键给定后才用，不能拿任意读未来的方向直接套。

**NH18、22。** 槽距离从第一层到内部最后一层至少 \(r-2\)。取 \(a=(r-2)/16\)，用 \(e\sqrt{18}/32<1/2\)，波泄漏上控 \(4^{-(r-2)}\)。外槽导数的源只含混合势 Hessian，正弦核再给 \(9a^2\)，故变分误差的平方有 \(13\cdot81 N^2 a^4 16^{-(r-2)}\)。NH22 中 \(b_r=0\) 保持 \(X_r,H_r'\) 不动，附加 \(H_i'\) 坐标上的速度不读这些坐标，故散度严格等于 \(\delta_z W\)。反向的前段速度由末片协变性只读搬运后的前段。补偿后原残差与补偿散度条件正交，项 \(N^2 sD^{-p}\) 来自 \(|t|^2\le s|\omega|^2\)。NJ5 用的是同一冻结比较和另一份补偿，未要求全段最优场适应前缀。

**NH47–50。** 24 排列的坏集并界常数 \(e(8e)^3/2^{20}<1/20\)。跨界有向边只是计重无向边界的一部分。把中位数两侧截断，差平方下界为 \(9/96\)，度上端 48。匹配再加一，角差总能量上端为 98 倍离均差平方和。晚图对零和列的 \(R\) 范数平方至多 \(32/3\)，五批恰给九个确定的时间系数列，须用各列的条件四范控制随机散度，不能随意把逐行四范移过 \(R\)。本稿 NJ24 改为二导与端点导数平方和。

**NH51–53。** \(P\) 为均匀投影和，谱在 \([0,1]\)，常数根保留。令 \(L=N\sqrt{J_0}\)，\(a'=1-1/L,\ m'=\lceil L\rceil\)。几何截断损失至多 \(e^{-1/2}\)。两个反射之和式限制到常列给 \(2(2P-I)\)，故反射加权和的模方分母含 \(1+4a'L^2(1-x)\)。分子在 \((1\pm(a')^{m'})^2\) 间，\((a')^{m'}\le e^{-1}\)，得其两侧常数。未发现改变上述结论的符号或限序错误。

**阿贝尔。** 紧致 \(U(1)\) 的 NH8 中括号不给角速度，NJ37 的混合差也恒为零。[NH36](../physical-ward208/README.md) 给固定空间单位片、逐场实现指定端速且模方 \(O(1/D)\) 的散度二矩下端 \(c/(\beta D)\)，排除照搬 NH11 的任意幂误差。在 NJ18 对消前不能直接把角速度平方当作散度平方。绕数、平坦角和通量均保留。

**三色 Maxwell。** 去掉纵规、另留谐和与通量扇区。对非零横振子 \(G_i^*D_i f=0\)，NJ7 的两种角费均为零。空间质量 \(\mu\)，\(\cosh\gamma=1+\mu^2/2\)，\(h_j'=\sinh(j\gamma)/\sinh\gamma\)，零质量按极限取 \(j\)。全弧钉端精度除以 \(\beta\) 是对角 \(2+\mu^2\)、邻位 \(-1\) 的三对角阵。解差分方程得对径预测 \(1/h_N'\)，第 \(r\) 层预测 \(h_{N-r}'/(h_r' h_N')\le1/r\)。钉 \(r\) 后，第一层在第 \(k\) 个正弦根的平方系数是 \(2\sin^2(k\pi/r)/r\)，故一侧剩余
\[
 J_r=\frac2r\sum_{k=1}^{r-1}
   \frac{\sin^2(k\pi/r)}
        {d_k(1+N^2d_k)}
 \le\frac2r\sum_{k\ge1}\frac1{1+4N^2 k^2/r^2},\qquad
 d_k=\mu^2+4\sin^2(k\pi/(2r)).
 \tag{NJ42}
\]
由此 \(N Q^0=O_\theta(1)\)，三色、偏振、正余弦等重直和不改变算子界。对纵长第一波 \(a_{\rm lat}E=2\operatorname{arsinh}(\sin(\pi a_{\rm lat}/x))\)，方盒 \(x=Y_{\rm box}\) 先连续得 \(Y_{\rm box}E\to2\pi\)，固定 \(Y_{\rm box}\) 先连续再拉长 \(x\) 得零。此处纵长与点规纵向速度是两件事。

**共形与物理临界。** 固定形状的共形正热表可有非平凡热谱。含物质的 Banks–Zaks、热边界 \(\mathcal N=4\) 需重新验证 NJ2、10、14 的纯电分层和单球条件结构。若三维 Ising 解禁闭临界在固定物理短边 \(Z_c\)，则 \(Z_c/u_m\to0\)，不能把 \(4u_m\) 原盒上的判断搬至穿越该点的盒族。NJ5 中的 \(\lambda_*\) 和 \(N^2\) 都是辅助参数，未据此推物理质量隙。

## 8　按时间块和空间顶点合并热浴

NJ29 还多计了每根空间边和每个区间。可以把 \(J_0\) 换成 \(O(1+\beta)\) 份能同时积分的表，或者用固定份数的表、各表内再作 \(O(1+\beta)\) 步。证明需要合并后的散度二矩。只用 NJ23 逐边求和不足以直接合并。

### 8.1　两种表

空间边按轴和**时空**起点奇偶分六份。每份单边热浴互相对易，取积投影。区间按所在相邻两块的并分开，偶号并和奇号并各自互不交。空间顶点再按距离二以内不同色分成至多 37 色，平方图度至多 36，可贪心。给定并号奇偶和空间色称一份粗表。在同一粗表中，固定一个并和一个顶点称一组。这些组作用的片或顶点互不干扰，故异组的热浴互相对易。确实转动的支撑相离，读的两端电面不受另一组的转动影响。

* **分表法。** 每组把图边依次编号，每个并最多有 \(48\cdot4m/2=96m\) 条。对同一粗表、同一编号，取全体这样的热浴之积，记 \(P_c^{(1)}\)。漏号填恒等。连空间共至多 \(J_1=6+74\cdot96m\) 份积投影。
* **整组法。** 组 \(b\) 有 \(M_b\) 条图边，记 \(P_b\) 为本组单项投影的均值。在每份粗表中取 \(P_c^{(2)}=\prod_b P_b^{M_b}\)。每组做 \(M_b\) 步有放回随机单项条件积分。组内不需对易，异组可以同时做。连空间至多 \(J_2=6+74\) 份正自伴收缩。两法的空间表相同。

空表补恒等。令 \(\mathcal B_i(f)=\sum_c\langle f,(I-P_c^{(i)})f\rangle\)，则
\[
 \boxed{\quad Q(\mathcal P_{\mathcal A})\preceq Q(\mathcal B_i)
      \preceq C_\theta (Q+\nu I),\qquad i=1,2 .\quad}
 \tag{NJ43}
\]
左端因 \(I-\prod P\preceq\sum(I-P)\) 对可交换正收缩成立，且 \(I-P_b^{M_b}\preceq M_b(I-P_b)\)。

### 8.2　合并后的散度上端

对任一批活动球变量，其余变量钉住。若未缩放负对数密度 Hessian 上端不超过 \(C\beta I\)，则对该批切向场 \(V\)，
\[
          \|\widetilde\delta V\|^2\le
                C'\|V\|^2+\beta^{-1}\|\nabla V\|^2 .
 \tag{NJ44}
\]
在该批用 [FL4](../physical-flow205/README.md) 的一形式分部，丢掉左侧的外微分平方即可。\(V\) 不必是梯度。只求本批导数。对空间表先用原场和 NJ9、44。增广密度另付的 \(D_X\log K\) 配整表速度的平方也至多 \(C\|\omega\|^2\)。确实在每一颜色更新时，给更新前资料，各球得分独立中心化，按 NJ14 的证明只付所用参数导数的平方和，逐槽重用有界。故把 NJ15 的第一行改为按六份表加总散度后再平方仍成立。

对区间表先定 NJ20 的步号 \(l\) 和时间顺序。每个并至多由一个源块贡献。对一个并和顶点，把组内图边分成任意不交的若干份，记边坐标正交截断为 \(D_d'\)。每份区间场相加后的端点系数为 \(v_d=J D_d' R v^{(l)}\)。因 \(\|J\|^2\le96\)，有
\[
  \sum_d |v_d|^2\le1024|v^{(l)}|^2,\qquad
  \sum_d |\Gamma_p v_d|^2\le1024|\Gamma_p v^{(l)}|^2 .
 \tag{NJ45}
\]
取每条边一份或全组一份都适用。沿源块起点的乘法标架换回实际球切向，在该并各时间球求导时，另付 \(C|J_l|/\beta\) 乘模方，因为每个更早的时间槽使标架的缩放导数模至多 \(2/\sqrt\beta\)。此处 \(|J_l|\le4m\)。

同一并内，先合并同一空间色的全部顶点，对所用全部时间球同时用 NJ44。正号输出的对数密度二导满足所需上端。每个单层的各项至多读固定数目相邻球，NJ14 的分母二导估计也适用于这些混合块，异层无交叉。原 \(g_0\) 不进入 \(K\)，本身的交叉块同样有界。不同入选顶点之间，对正号输出的系数导数为零，因为 \(\Theta_{j,a}\) 只读自己和相邻的新键，\(\sigma_{j,a}\) 最多读距离二内的新键。原极小场对各处 \(g_0\) 的依赖不能这样删。含 0 的并只在正向 \(l=0\) 时出现，那里 NJ13 已计入**全部** \(D_{g_0}\Theta\)。将 NJ45 也用于每个这样的导数，\(b_1/m_1\) 仍只按 \(m_0/m_1\) 付费。由 NJ21、44–45，合并以上各顶点后的散度平方，按并及份求和至多 \(C4^{-l}\mathfrak b\)。

还须把同一表上时间不交的并相加。按所选正向或反向的先后顺序，较早一并的场和散度均不读较晚的**新键**。尽管它们可以读所有原键，较晚一并的增广散度和它们的配对仍严格为零，对较晚一并的槽分部一次即可。反向不取含 0 的并正用于此处。故并间可以合计后再平方。最后在二范直和里对两个顺序、各 \(l\) 作三角不等式，\(\sum_l 2^{-l}=2\)。若 \(d_e'\) 在下式专记一条图边在一顶点上的全部增广散度，\(c\) 取分表或粗表，便有
\[
       \sum_c\Big\|\sum_{e\in c} d_e'\Big\|^2\le C\mathfrak b,\qquad
       \sum_e\|d_e'\|^2\le C\mathfrak b .
 \tag{NJ46}
\]
第二式也由 NJ23 得到。这里 \(e\) 表带顶点的区间项，重边按其所在并分别计算。

### 8.3　分表和整组的逆费用

分表可将每个 \(f\) 换成 \(f-P_c^{(1)} f\) 后再配合计散度，因为积投影落在本份每个区间的不变空间。由 NJ46 得到 NJ26 第二行以 \(\mathcal B_1\) 换 \(\mathcal P_{\mathcal A}\) 的版本。

整组时，设 \(L_c=\sum_b M_b(I-P_b)\)。利用不同组对易，在联合谱上有
\[
 I-P_c^{(2)}\succeq I-e^{-L_c}\succeq L_c(I+L_c)^{-1},\qquad
 \langle f,L_c(I+L_c)^{-1}f\rangle
    =\min_g\{\|f-g\|^2+\sum_{e\in c}\|(I-P_e)g\|^2\}.
 \tag{NJ47}
\]
\(P_e\) 在此记该项的单个区间热浴。确实 \(0\le x^{M}\le e^{-M(1-x)}\) 对 \(0\le x\le1\) 成立，极小解为 \((I+L_c)^{-1}f\)。对合计散度配 \(f-g\)，对每项散度配 \(g-P_e g\)，和恰为原配对。用 NJ46 两式和 Cauchy 再取此极小值得到 \(\mathcal B_2\) 的 NJ26。两种空间表同理直接取积投影。NJ25 的末块余项没有改变。以上证 NJ43。

因而 NJ29 中可以取 \(P=J_i^{-1}\sum_c P_c^{(i)}\)，同时把 \(J_0\) 换成 \(J_i\)。分表的整表反射只需
\[
           \lceil N\sqrt{J_1}\rceil=O(N\sqrt{1+\beta})
                         \quad\text{层整表条件积分} .
 \tag{NJ48}
\]
一次整表包含全部 \(O(nr)\) 个区间或单边项，各份内积分可并行作用为条件积。整组法用 NJ29 的正相关和只需 \(O(N^2)\) 次随机粗表更新。也可直接在 \(2P-I\) 上递推 NH53 的 Chebyshev 多项式，按加权和的模方展开至多 \(2\lceil N\sqrt{J_2}\rceil\) 阶，需 \(O(N)\) 层整表，每层每组有 \(O(1+\beta)\) 次顺序积分。这里 \(P_c^{(2)}\) 一般不是投影，不能原封不动套用两个反射。层数按函数积分算，不等于样本数、标量算法运行时间或物理演化时间。

## 9　复算范围

本目录运行 `python3 -IB check.py` 或 `python3 -IB check.py --lean`。脚本按自身路径定位文件，只用 Python 3、NumPy、本机已有 Lean 4.32.0 和 Mathlib 缓存。确定性输入，不开生产。式号 NJ1–48 和本地链接逐个核对，Lean 的 48 条声明逐条打印公理，只允许命题外延、经典选择和商公理。以下为本次有限复算值。

| 部分 | 复算 |
|---|---|
| NJ6–10、17、20、28 | 12 组有理正表的两色后验更新、153 组有理批权、672 组质量恒等式及不等式。27 组相邻块图直接验度数和谱隙，验加罚度量、逆阵配方和旧场正弦费用。图与 NJ7 右端的非常数广义 Rayleigh 商约在 7.35 至 49.43。 |
| NJ12、33 | 倾斜三球径向与一次角谐波共 24 组有限维投影，92 和 164 点第二类 Chebyshev 求积所得投影费用相差小于 \(5.3\cdot10^{-17}\)。这只核有限维球矩与费用，不用截断解作真谱下界。 |
| NJ14–24 | 每组保留第一色一顶点与第二色六邻的电面矩阵及后者的归一分母。正逆两种键序共 366 个得分差分，最大误差小于 \(1.8\cdot10^{-9}\)。故意删去分母导数后最大偏差超过 4.26。1,320 个区间项按关联阵展开再逐端差分，合计未缩放散度误差小于 \(2.3\cdot10^{-8}\)。小块用来核恒等式，不用于断言二矩收缩。 |
| NJ34–40 | 360 组四元数绕面和六边星形，含平坦、纯虚及负中心末积。左右转动的作用微分差分误差小于 \(2.4\cdot10^{-10}\)，混合差矩阵误差小于 \(1.8\cdot10^{-15}\)。 |
| NJ29、42–48 | 18 组非对易真条件投影核 NH51–53，另用 18 组张量积表核两种合并、散度配对预算、强制截取边列和模方多项式，后者与谱式误差小于 \(7.7\cdot10^{-13}\)。直接将整组更新当成投影时，所谓反射的平方偏离单位阵的 Frobenius 范数每组都大于 0.38。48 个固定端横振子核差分逆与正弦和，两种限序末次读数约 \(6.28318530,0.00009587\)。 |

群上分部、正质量解的型域、条件更新的微分、真平均与限序由正文给出。Lean 只核实数和有限和引理。NJ32 检出一类首层试场的障碍，NJ5、43 处理不受这类限制的最优费用。仍缺指定正峰上的 NJ27 横向上端。
