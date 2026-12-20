# 一步真实转移如何只损失常数

## 1　原格、图和概率密度

沿 [GAP](../physical-irfork105/GAP.md) 和 [ALL](../physical-irfork105/ALL.md)。令 \(h\to\infty,\ \ell=\log h,\ n=\ell^{A_0+o(1)},\ \epsilon=(\beta_m')^{-1/2}\sim h^{-1/2}\)，每个 \(h\) 后令原顶层 \(N\) 充分大。设 \(dx\) 为原空间片的乘积概率 Haar，\(K(x,y)\) 为原半圆的首值归一转移核，\(A=\operatorname{Tr}K,\ B=\operatorname{Tr}K^2\)。保留所有 Gauss 约束。以下在整个空间片的 \(L^2(dx)\) 上计算。设
\[
      d\Pi(x,y)=B^{-1}K(x,y)^2dxdy,\qquad
      F(x)=K(x,x)/A,\qquad d\xi(x)=F(x)dx .
\]
核的平方在第一式中按条目取。记第一边缘为 \(\pi\)。由 \(0\preceq K^2\preceq K\) 及核连续，
\[
       B\,d\pi\le A\,d\xi,\qquad 1\le B\le A\le h^{d_0}.
       \tag{1}
\]

在 [SLICE](../../2026-12-13/physical-renorm91/SLICE.md) 的每个固定图中，\(g=(g_1,\ldots,g_4)\) 为交换四元组，\(\mathfrak k\) 是共同中心化子的李代数，\(k=\dim\mathfrak k\)。写
\[
        z=(g,Y),\quad Y=(Y_s,Y_4)\in\mathfrak k^3\times\mathfrak k,
      \quad C(Y)^2=\sum_{i<j}|[Y_i,Y_j]|^2 .
\]
保留的有限个图均在坐标半径加倍时先核对 SLICE 的小量条件。后面路径上的点只需用内半径，轨道管使用外半径。上端覆盖可以另用更多图。令
\[
 \nu(dz)=\frac{\epsilon^{-3k}}{\mathcal M(\epsilon)}
   e^{-U_0(Y)/(2\epsilon^2)}\,1_{\{|Y|\le\delta_g,\ C(Y)\le\epsilon\ell^8\}}dY ,
\]
对图号求和，\(U_0\asymp C(Y)^2\)，\(\mathcal M\) 见 (L8)。固定增加有限个图或略增半径只改变比较常数。例如每幅新增图的 (L9) 下端与原覆盖的 (L9) 上端比较即可。下文需要
\[
                        B\ \ge\ c\,\mathcal M(\epsilon).           \tag{2}
\]
这是 [ORBIT (O7)](../../2026-12-13/physical-renorm91/ORBIT.md) 和 (L8) 的固定倍数稳定性给出的真空归一热迹下端。也可将 (L9) 与 [SHAPE (A3)](../../2026-12-13/physical-renorm91/SHAPE.md) 的同一方格配分主项比较，再用 [MOMENTS (A10)](../../2026-12-13/physical-renorm91/MOMENTS.md)。仅有 \(B\ge1\) 不够。

用 [TRANSVERSE (43)](../physical-irfork105/TRANSVERSE.md) 的非谐高斯、独立点 Haar 和各端各自的单团条件核。中间带按 ALL §2 加宽，始终离时间接缝有固定比例距离。给定 \(z\)，以 \(\Pi_z\) 表示参考高斯在两带上的联合边缘经上述两端各自的核产生的原片对律，以 \(\mu_z\) 表示单端边缘。两端边缘相同。这正是 GAP 的 \(p_D(z)=\mu_z(D)\)。每端核由原有限格真实联合密度除以粗带边缘密度再逐层复合，故可取有 \(dx\) 密度的版本。若某一步在边缘零集上未定义，则在该集取独立 Haar 输出并将平移后的核同样定义。记
\[
               r_z=\sqrt{d\mu_z/dx},\qquad \|r_z\|_2=1 .
\]

对任意 Borel 集 \(E\) 在原片对空间上都有
\[
       \Pi(E)\ \ge\ c\int \Pi_z(E)\nu(dz)-O_\infty(h),             \tag{3}
\]
其中 \(O_\infty(h)\) 小于 \(h\) 的每个固定负幂。此处必须允许 \(E\) 联合依赖两端。证明直接取 [WINDOW §2](../physical-irfork105/WINDOW.md) 的两团全变差比较，精度由 TRANSVERSE §1 和 ALL §2 给出。给定两带后把两单团核使这一联合事件成立的条件概率当作 (43) 的检验，值落在 \([0,1]\)。这样就得到 (3)，不需从矩形事件的小误差推全变差。对径两带各宽 \(o(n)\)，带外能补足所有谐平均。

## 2　一个关于真实正核的引理

给两份单端概率 \(\mu,\mu'\)，令 \(r,r'\) 为其 \(dx\) 密度的非负平方根。若对所有可测 \(E\) 都有
\[
             (\mu\otimes\mu')(E)\ge 1/16
             \quad\Longrightarrow\quad
             B\Pi(E)\ge b>0,                                     \tag{4}
\]
令 \(0<\alpha<\min(1,\sqrt b)\)。则对任意 \(f\ge0,\ a>0\)，
\[
  \mu\{f\ge a r\}\ge3/4
   \quad\Longrightarrow\quad
  \mu'\{K f\ge a\alpha r'/2\}\ge3/4 .                             \tag{5}
\]
事实上取
\[
        E_-=\{(x,y):K(x,y)<\alpha r(x)r'(y)\}.
\]
由 (1) 之前的定义，\(B\Pi(E_-)\le\alpha^2<b\)，故积律下该集质量小于 \(1/16\)。除去 \(\mu'\) 质量至多 \(1/4\) 的 \(y\)，其切片的 \(\mu\) 质量至多 \(1/4\)。在余下的 \(y\)，同时保留 \(f\ge ar\) 和 \(E_-^c\)，积分中至少保有 \(1/2\) 的 \(\mu\) 质量，得 (5)。以后可改用 \(Q=(I+K)/2\)，每步乘子取 \(\alpha/4\)。

若 \(\mu=\mu_z\) 且对 \((\mu_z,\mu_z)\) 已有 (4)，则对常数 \(M_0>b^{-1/2}\)
\[
           \mu_z\{r_z>M_0\sqrt{A F}\}<1/16.                        \tag{6}
\]
取此集合 \(D\)，由 (1) 有 \(B\Pi(D\times\mathsf X)\le A\xi(D)\le M_0^{-2}\)。代入 (4) 即可。这使初末原片的试函数可与 \(r_z\) 对接，不需逐点估计原片与中间带的密度比。

## 3　同图内的常数权

**主断言。** 设 \(z=(g,Y),z'=(g,Y')\) 均在图内半径，满足
\[
         C(Y)=C(Y')=0,\qquad |Y_s-Y'_s|\le\epsilon .              \tag{7}
\]
不要求时间分量相近。对任意固定 \(p>0\)，存在 \(b_p>0\) 使
\[
   (\mu_z\otimes\mu_{z'})(E)\ge p
       \quad\Longrightarrow\quad B\Pi(E)\ge b_p .                 \tag{8}
\]
常数对全部所选图及其内半径上的点一致。特别可用 (5)。断言并不要求在固定背景下两端高斯独立。

### 3.1　有足够质量的一族真实背景

令 \(s=Y_s\)，\(\mathscr K=\bigcap_i C_G(g_i)\)。取空间三元组 \(s_1\) 在 \(\mathscr K\) 轨道 \(\operatorname{Ad}\mathscr K\,s\) 的 \(\epsilon\) 管中，挑一个可测的 \(v\in\mathscr K\) 使 \(|\operatorname{Ad}v^{-1}s_1-s|\le2\epsilon\)。第四分量取 \(\operatorname{Ad}v\,w\)，其中
\[
         w\in\mathfrak k,\quad |w|\le\delta_g/4,\quad
         |[w,s]|\le\epsilon .
\]
按 [ORBIT (O1)](../../2026-12-13/physical-renorm91/ORBIT.md)，管体积至少 \(c\epsilon^{3k}/p_s(\epsilon)\)，容许第四元体积至少 \(c p_s(\epsilon)\)，其中 \(p_s(\epsilon)\) 是随机 \(\mathscr K\) 共轭把 \(s\) 移动不超过 \(\epsilon\) 的概率。两者相乘得这一族的四元组体积至少 \(c\epsilon^{3k}\)。零维图按点计。记该族为 \(\mathcal T_s\)。它在图内，且由于 \([s_i,s_j]=0\)，全族有 \(C(Y_1)\le C\epsilon\)。故
\[
              B\nu(\mathcal T_s)\ge c B/\mathcal M(\epsilon)
                                      \ge c'>0 .                  \tag{9}
\]
这里用精确的 \(U_0\) 下的密度，估其指数下端只要 \(U_0\le C C(Y_1)^2\)。绕坐标的轨道对齐可并入独立点 Haar，固定图和各实底扭转均不变。即便沿路径稳定子维数跳动，(9) 也一致。

### 3.2　比较任意可测事件

以下统一对齐到空间三元组 \(s\) 和时间参数零。取两条带上独立的、以 \((s,0)\) 为参数的参考高斯边缘，各自按 \(\exp X\,B(s,0)\)、点 Haar 和单端条件核映到原片。记此前的高斯积律为 \(Q_s\)，此后的积律为 \(\overline Q_s\)。图中心 \(g_4\) 未改。

对任意 \((g,W)\in\mathcal T_s\)，在 \(\mathscr K\) 中对齐后满足
\[
        |W_s-s|\le 2\epsilon,\qquad C(W)\le C\epsilon .
\]
给参考高斯施时间规变 \(v_t=\exp(tW_4/n)\)，读带不跨缝。设 \(V_4=\operatorname{Ad}v_t\)。改用 \(B(s,0)\) 作基准后，空间对数的常值位移为
\[
   m_i(t)=\log\big(\exp(\operatorname{Ad}v_t W_i/n)\exp(-s_i/n)\big),
     \qquad m_4(t)=0 .
\]
其 \(j=0,1,2\) 阶差分为 \(O(\epsilon n^{-1-j})\)。新增的指数乘法余项在高斯多项式球上满足
\[
  \log\!\left(\exp(V_4 X_e)\exp m_e\right)
       =V_4 X_e +m_e +R_e(X),\qquad
    \|R\|\le\epsilon^2 n^C,\quad \|dR\|\le\epsilon n^C .
\]
这里可直接在两带边缘上换元。由 [GAUSS (G6)](../../2026-12-13/physical-renorm91/GAUSS.md) 带外补平均，以及 SLICE 的精度阵和逆阵界，剥去 \(\epsilon^2\) 后边缘协方差及其逆有固定多项式上端。在二倍球上换元微分与恒等之差为 \(o(1)\)，故单射，密度和 Jacobian 的对数改变量均为 \(O(\epsilon n^{C'})=o(1)\)。像包含缩半球，由压缩映射求逆即可。球外概率趋零，所以 \(\Pi_{g,W}\) 与下列高斯经过同一指数、Haar、条件核后的律相差 \(o(1)\) 的总变差，
\[
       P_W=\mathcal N\!\left(m,\epsilon^2
           (V_4 A_W^{-1}V_4^\dagger)\big|_{\text{两带}}\right).
\]
这一步的 \(o(1)\) 仅用于判别固定正概率事件，尚未乘上小管质量。对 \(\mu_z\otimes\mu_{z'}\) 逐带同作换元，得到一个高斯积律 \(P_*\) 的推前，仍只差 \(o(1)\)。全部 \(o(1)\) 在 (7) 及上述管上一致。

[GAUSS (G3)–(G10)](../../2026-12-13/physical-renorm91/GAUSS.md) 给
\[
              D(P_*\Vert Q_s)\le C,\qquad D(Q_s\Vert P_W)\le C .
                                                                   \tag{10}
\]
核对这两种次序所需的几点如下。

* 该页的协方差计算本来就上估了去掉均值后的双向散度之和。带间只用扩大带仍互相分离且远离时间缝，距离 \(n/2\) 与原 \(n/4\) 同样适用。比较 \(P_*\) 的每个单带可取对应的边缘。参考点 \(s\) 与被比较的空间参数相差 \(O(\epsilon)\)，更换参考协方差只使对数行列式及迹差 \(O(\epsilon n^C)\)。
* 对均值，按 (G3)、(G6)、(G7) 将 \(m\) 延拓为带外补谐平均的常空间光滑时间场，得 \(m^\dagger(\operatorname{Cov} Q_s)^{-1}m\le C\)。若 \(\lambda_j\) 为 \(P_W\) 相对 \(Q_s\) 的协方差特征值，中心双向散度界给 \(\sum_j(\lambda_j+\lambda_j^{-1}-2)\le C\)。故每个 \(\lambda_j\) 均离零有固定下端，均值按 \(P_W\) 的精度阵计价也有常数上端。
* 在同一图中，底扭角及删模子空间固定。时间规变后的符号可按 GAUSS §2–3 的近交换分块估计。即使 \(W_i\) 不精确交换，生成元扰动为 \(O(\epsilon^{1/8})\)，逆阵、迹和对数行列式仅损失 \(n^{O(1)}\)。没有把全部 \(O(n^4)\) 个坐标各收取一次固定费用。

若 \(D(P\Vert Q)\le d\) 且 \(P(E)\ge p>0\)，则 \(Q(E)\ge \exp[-(d+\log2)/p]\)，由二值散度或对 \(E,E^c\) 作 Jensen。共同条件核可附在高斯之后，散度不增。现从 \((\mu_z\otimes\mu_{z'})(E)\ge p\) 出发，(10) 第一式给 \(\overline Q_s(E)\ge c_p>0\)，第二式给所有 \((g,W)\in\mathcal T_s\) 上的 \(\Pi_{g,W}(E)\ge c'_p>0\)。再用 (3)、(9) 及 \(B\le h^{d_0}\)，得到 (8)。

## 4　换图与改变时间元

以下两种连接都只用固定有限次，且连接处的严格平坦四元组预先固定。这里给出常数比较，避免在连接处再用逆幂阈值。

### 4.1　两个图指同一个平坦四元组

在各自内半径中取两个固定点 \(z,z'\)，对应四元组模同时共轭相同。两个平坦格背景相差顶点规变。沿一棵树递推，非树边的条件只看环面四根绕圈，故这一变换存在。按点 Haar 把两者移到同一背景，也将各自边场按起点伴随作正交变换。在共同背景上写
\[
       \mathscr A=d^\dagger M d+D D^\dagger,\qquad
       C_{\rm full}=(\mathscr A^+)|_{\mathcal B},
\]
其中 \(+\) 是 Moore–Penrose 逆，\(\mathcal B\) 是单条带，竖线表示取边缘。完整精度阵只由实际边平移和路径字给出，故在顶点规变下正交等价。单图协方差 \(C_z\) 已剥去 \(\epsilon^2\)。该图删去的谐子空间 \(\mathfrak h_z\) 是其原图坐标中的常值 \(\mathfrak k^4\)，为 \(\mathscr A\) 不变子空间，包含全部真正零模。因而
\[
      0\preceq C_{\rm full}-C_z,\qquad
      \operatorname{rank}(C_{\rm full}-C_z)\le4\dim G .
\]

还要估计这个差在 \(C_z\) 白化后是否有常数界。回到本图坐标，在 \(\mathfrak h_z\) 上，\(n^2\mathscr A\) 收敛到四个交换生成元 \(\operatorname{ad}Y_i\) 的外积、梯度组成的 Hodge Laplace 阵，即 \(-\sum_i(\operatorname{ad}Y_i)^2\) 张量方向恒等。理由是 \(M_Y=I+O(y^C/n)\) 在常值块上，且 \(n(e^{\operatorname{ad}Y_i/n}-I)\to\operatorname{ad}Y_i\)。该极限的核在每个 \(n\) 上已经精确为核，因为所对应的颜色与四个 \(Y_i\) 都交换。因此固定点处 \(\|\mathscr A^+|_{\mathfrak h_z}\|\le C_z' n^2\)。此处常数可依赖这些**固定**连接点。

对任一 \(\mathfrak h_z\) 的单位向量 \(v\)，将它乘一个光滑时间函数。令该函数在带内为一，在带外调成全时间平均为零，前两阶差分分别为 \(O(n^{-1}),O(n^{-2})\)。所得延拓在保留子空间上，与 \(v\) 在带内相同。其一阶扭转差分范数为 \(O(n^{-1})\)，二阶为 \(O(n^{-2})\)。用 GAUSS (G7) 再用 (G6)，得
\[
            \| C_z^{-1/2}(v|_{\mathcal B})\|^2\le C n^{-2}.
\]
故 \(C_z\preceq C_{\rm full}\preceq C C_z\)，另一图同理。两个单带协方差互有固定倍数上端，差的秩至多 \(8\dim G\)。于是两方向的高斯散度都为 \(O(1)\)。实际单端律 \(\mu_z,\mu_{z'}\) 是同一指数、点 Haar、单团条件核的推前，散度同样有界。这个论证也独立复核了 GAP §3 里只需多项式界的有限秩换图。

### 4.2　空间在伴随核、时间元变为一

取图中心 \((f_1,f_2,f_3,v)\) 和 \((f_1,f_2,f_3,1)\)，其中 \(f_i\in\ker\operatorname{Ad}\)，前一四元组严格交换。读带中无时间接缝，空间背景相同，所有时间边为一。所有空间底扭角均为零，时间颜色一份转角 \(\theta\)，另一份转角零。只需比较单条带上的高斯协方差。

在空间零频，\(\theta\ne0\) 时前者保留 \(j=0\)，后者删掉。先在 \(|p_4|\le C/n\) 对逆符号作光滑截断，再分别补上各自的保留低模。其数目有界，每项的 \(a,b\) 阶差分上端是 \(C_v n^{1-a-b}\)，因为所用时间元固定，非零角离零有固定下端。较高模的零绕行项在同带相减时精确抵消。于是 GAUSS (G9) 仍成立。其 (G10) 的延拓只在需删模的一侧补平均，另一侧直接用光滑延拓。其余空间频率没有删模变化，按 (G9) 的任意固定高次衰减求和即可。故单带双向散度之和仍有常数上端。点 Haar 和条件核后结论不变，不要求时间元在单位分支。

两种情形均给 \(D(\mu_{z'}\Vert\mu_z)\le C\)。若 \((\mu_z\otimes\mu_{z'})(E)\ge p\)，二值散度给 \((\mu_z\otimes\mu_z)(E)\ge c_p\)。用同图 (8) 即得到跨图版的 (8)。逆向同理。
