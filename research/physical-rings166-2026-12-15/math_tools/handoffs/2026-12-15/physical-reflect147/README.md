# 第 147 轮　同一普通圆的镜像副本与四室补墙费用

2026-12-16。编号 MR。沿用 [AC1–8 的四室](../physical-advice142/COVER.md)。本页把给墙的真条件核分成可在同一普通小圆比较的三项。只在证明中改周期、用长圆和隐号。

* 同一对时间镜面同时给四只室各一份真实的反射副本。已给镜面时，从内端和整壁的相对熵中减去内端和已给墙的相对熵，余量正好是所求的开盒条件费用。两项的参照测度都从原样本换到反侧读取内端，见 MR4。给反侧墙的匹配事件加权，还可用单笔正的 KL 从上逼近，见 MR6a–c。直接按实测墙重加权又可得到精确的单笔 KL，交换内区后只需切口面上的作用差，见 MR6d–i。不给镜面时，另有一项可以用两只小立方的三维边界与原墙测量，见 MR6。
* **主试验 MR6j–r 可直接用未加权的原圆。** 让切口经过已给的墙，按两侧原位置交换。四种条件记录的对数矩作加减，得到精确的条件信息和有符号方差积分。若两只小立方没有读到固定比例的信息，有一室在正概率下，沿内外端之间除去负幂比例以外的每一层互不交切口都要付出 \(c\log X\) 的原作用差。
* 把每室内、外端按坐标拆开，共至多 22 项。给定镜面或一只真实反侧立方的边界后，在每项的条件记录上挖掉宽 \(d\) 的横条，在下述多数尺度上，**剩下的条件信息密度有与 \(d\) 无关的一致指数尾**。可取 \(B(\log X)^{-1/3}\le d\le d_0\)。这里付的是原物理长度，对条内的裸边数没有上限。不筛尺度时，给镜面的上端为 \(C d^{-3}\) 加指数尾。相应的换轴估计 MR14 在一根轴上排 \(\asymp\log X\) 份真记录，在另一根轴上用同一长圆的短时迹。
* 在任意固定次线性幂的多数尺度上，取最便宜的补条位置，四室费用仍须补足两只小立方没有读到的部分，见 MR25–27。若这部分占 \(\log X\) 的固定比例，则有固定一项以正概率在 \(\asymp(\log X)^{1/3}\) 个**互不交的条**上逐个付出同阶的补条费用。每次只拿走这一条，其余条件边仍然全给。这里没有把各条当成独立信息。若只用反侧小盒边界，MR26a 将原墙分数还原到平均绝对误差 \(O(X^{-\delta})\)，允许按实得场任意择窗。
* MR29–33 还给逐项预测的自适应读边检验。若两只小立方漏掉固定比例的信息，每次只读径向跨度 \(O(L^{-1/3})\) 的局部有限字母，所有逐项真分子都能以平均 TV 趋零的误差预测，则公开字母数的对数总和平均至少 \(c L^{4/3}\)。

这给出原墙比较的上端分解，未得到补回一条的无条件小上端。各节的输入可以分开使用。

| 要检验的量 | 主要等式 | 所需条件 |
|---|---|---|
| 保留墙的镜像相对熵 | MR4、MR6a、MR6c–f | 相容有限格，普通原权 |
| 切口穿过墙时的四项抵消 | MR6j–k、MR6n、MR6r | 相容有限格，普通原权 |
| 未筛尺度的两带上尾 | MR7–16 | 普通 S1 高秩列 |
| 反侧小盒和两带的平均误差 | MR20、MR22a、MR24a | AR22–23 可用尺度，横向有固定余量 |
| 反侧小盒替代全镜面 | MR17–22、MR22c | 同一可用尺度，另用多份跨层比较 |
| 挖条和补条、逐项预测 | MR25–33 | MR1 四室，同一可用尺度 |

其中 MR22a 只需 MR9 的 \(m=1\)、CP5、L26 和 MR20，独立于 MR17 的长圆插值。

## 1　原格、时间镜面和两种实际分母

### 1.1　先后限

保持四维各向同性基本表示 \(SU(2)\) 原 Wilson 单面作用、积 Haar、完整 Gauss 热迹、整数重数、真实格基与换轴、同一四体积减法、共同普通实表、指定相接口和[普通 S1 全尾](../physical-spectra116/RECORDS.md)。采用 [#107 (3)–(4)](../../2026-12-14/physical-mark107/README.md)、[CP2–5](../physical-compression129/README.md)、[CU1](../physical-cuts130/README.md) 的层列及其前提。令 \(u_n=2^n u_0\)，标准空间 \(u_n(4,8,32)\) 上的首根归零迹记作 \(K_n\)，研究
\[
 X=X_n=K_n(1)^2/K_n(2)\longrightarrow\infty,\qquad L=\log X .
\]
每个有限物理前缀先定所有层、实际边长、位置、复制数、共同分母与精度，按原历史取充分晚原外盒和充分细相容裸格，再沿物理层取列。相容逼近只在有余量的间隔使用。条件律、标签、分组和检验可依原格取。正谱插值只给数值界，逐点正性和条件积分只用实际整步。下文的估计一律按该先后限读。未先假设连续场有同时定义的全部条件律。

取
\[
 0<\alpha<1,\qquad K_*=\lfloor X^\alpha\rfloor,\qquad
 K_*\le k<2K_*,\qquad r=n-k,\qquad s=u_r .
\]
由 \(X_n=O(n+1)\)、\(|h_{j+1}-h_j|\le C\)、\(h_j=X_j+O(1)\)，从 \(r\) 到 \(n\) 各层 \(X_j=X+O(k+1)\sim X\)。用 [AR22–23](../physical-array144/README.md) 第 7 节，固定 \(0<\zeta<\min(\alpha,1-\alpha)\)，对四个坐标方向分别使用该结果，把四个例外集取并，只去掉 \(o(K_*)\) 个 \(k\)，具体输入见 §4。称所余 \(k\) 为可用尺度。第 2、3 节只用当地高秩，MR4 在任何相容有限格上都成立。

**所有未注下标的实际分数均在四边长 \(16s\) 的同一普通圆 \(P\)**。以 \(s\) 为单位，正向原边两端都在闭集内才归入，墙只取各面切向边，交差在边集上作。记实际格距为 \(\tau\)，\(b_{\rm lat}=s/\tau\)。取
\[
\begin{gathered}
 r_0=a=1/16,\quad r_i=3i/8,\quad s_i=4(i-1),\qquad
 d_j(x)=\min_{\ell=1,2,3}|x_\ell-s_j|_{16},\\
 C_i=\{|t|_{16}\le r_i,\ d_j(x)\le r_i\ (1\le j\le i)\},\qquad
 D_i=\{|t|_{16}\le r_i,\ d_i(x)\ge r_i\},\\
 W_i=C_i\cap D_i,\qquad E_i=\partial D_i\setminus W_i,\qquad
 M_i=C_{i-1}\setminus C_i\quad(1\le i\le4).
\end{gathered}                                                       \tag{MR1}
\]
\(C_0\) 只限时间。每根空间轴至多照顾一个断口，\(C_4=W_4=\varnothing\)。按 [AC2–4](../physical-advice142/COVER.md)，\(M_i\) 是内部边，\(W_i\) 在侧墙，**未给的侧墙都计入 \(E_i\)**。给定 \(W_i,E_i\) 后，\(M_i\) 对室外条件独立，真核记为 \(K_i\)。这是因为每个接触内部边的原面都在 \(D_i\) 内。

令 \(\theta(t,x)=(8-t,x)\pmod {16}\)，反向边读逆群元。两张固定平面 \(t=\pm4\) 的全部切向边合记 \(F\)。正半圆 \(-4<t<4\) 含所有 \(D_i\)。前三只室另取边长 \(1/8\) 的闭立方 \(T_i\)，中心 \(t=0,\ x_j=s_j\) 对 \(j\le i\)，其余坐标取零。它们在 \(C_i\) 中、\(D_i\) 外。令
\[
 Y_i=D_i\cup T_i\ (i\le3),\quad Y_4=D_4,\qquad
 T^+=T_3\subset M_4,\quad T^-=\theta T^+,\quad
 B^+=\partial T^+,\quad B^-=\partial T^- .
                                                                    \tag{MR2}
\]
每个 \(Y_i\) 分别在四根轴都有固定宽度的空弧。对空间轴可在第 \(i\) 个断口内避开 \(T_i\) 取空弧。无须四只 \(Y_i\) 一起有这种空弧。每个 \(M_i\) 含一只边长 \(1/8\) 的闭立方 \(P_i\)，取 \(t=0,\ x_j=s_j\) 对 \(j<i\)，其余空间坐标取 \(s_i+8\)（按圆取值）。取 \(P_4=T^+\)。

用 \(i(A:B\mid H)=\log[p(A\mid B,H)/p(A\mid H)]\) 记在实得值上取的条件信息密度，\(I=E\,i\)。对连续原边用积 Haar 条件密度，或等价的测度导数。记
\[
 \begin{split}
 D_i^0&=i(M_i:E_i\mid W_i)=
       \log\frac{dK_i(\cdot\mid E_i,W_i)}{dP(M_i\mid W_i)}(M_i),\\
 R_i^J&=i(M_i:E_i\mid W_i,J),\quad J=F\ \text{或}\ B^-,\\
 \mathcal V&=i(B^+:B^-)=i(T^+:T^-).
 \end{split}                                                       \tag{MR3}
\]
两种 \(R_i^J\) 的分子仍是 \(K_i\)。MR3 最后一式由给定各自边界后两个内部各自独立于外部。凡同 \(T^-\) 的信息只涉及其外部时，换成 \(B^-\) 也精确成立。

### 1.2　同一对镜面的副本

给定 \(F\) 后，两半的面权除只读 \(F\) 的因子外分离。Wilson 实迹与 Haar 在 \(\theta\) 加反向取逆下不变，故把负半圆翻回后两份条件独立同律。令 \(M_i^\theta\) 在翻回位置读同一内端。为简写省略 \(i\)，定义 \(\mathbb P_{A,\ldots}\) 为列出记录的联合律。则
\[
 \boxed{\quad
 R_i^F=
 \log\frac{d\mathbb P_{M,E,W,F}}{d\mathbb P_{M^\theta,E,W,F}}(M,E,W,F)
 -
 \log\frac{d\mathbb P_{M,W,F}}{d\mathbb P_{M^\theta,W,F}}(M,W,F).
 \quad}                                                           \tag{MR4}
\]
第一项分母给 \(E,W,F\) 的内端律是 \(P(M\mid F)\)，第二项分母给 \(W,F\) 的内端律也是它。前一分子给 \(K_i\)，后一分子给 \(P(M\mid W,F)\)。因此期望正好是两笔真实相对熵之差。两笔分别在有限格计算，不能各自先过极限再作差。四室有重叠，同一次反射给的是整份正半圆的副本。没有把四只反侧内端当成四份独立抽样。

不计任何误差还有
\[
 \begin{split}
 D_i^0 &=R_i^{B^-}+i(M_i:B^-\mid W_i),\\
 R_i^{B^-}&=R_i^F+i(M_i:F\mid W_i,B^-).
 \end{split}                                                       \tag{MR5}
\]
第一式用室内的条件核消去分子，第二式再用 \((M_i,W_i)\perp B^-\mid F\)。尤其两道差在期望上都非负。镜面给出的是去掉反侧可见部分之后的费用。

### 1.3　主要比较

下文写 \(Z=O_{\exp}(1)\) 指有不依赖所用裸格、层和可用 \(k\) 的 \(C,c>0\)，使 \(P(|Z|>z)\le C e^{-cz}\ (z\ge0)\)。记 \(Z\le A+O_{\exp}(1)\) 只约束 \((Z-A)_+\)。固定项数的和仍满足同类界，无需独立性。常数可依赖已固定的几何、\(\alpha,\zeta\) 和上游界。

在可用尺度上，两种 \(J\) 同时有
\[
 \boxed{\begin{split}
 R_i^{B^-}-R_i^F&=O_{\exp}(1),\\
 D_i^0&=\mathcal V-i(W_i:B^-)+R_i^J+O_{\exp}(1),\\
 E\mathcal V&=F_k+O(1),\\
 P\!\left\{\mathcal V+\sum_{i=1}^4 R_i^J<L-z\right\}
       &\le C e^{-cz}\qquad(z\ge0).
 \end{split}}                                                      \tag{MR6}
\]
\(F_k\) 是 [AR §1](../physical-array144/README.md) 大圆上实际短带号与边长 \(32s\) 闭盒的信息。分数本身不读它。第二行保留了每堵原墙对反侧的实际信息，没有假定一张局部三维平片就能读回共同号。第四行还允许每室分别在两种 \(J\) 中择小。§5 把 \(R_i^J\) 再换成补回窄条的费用，给出真正的上端余项。

### 1.4　让反侧墙落在同一格，得到单笔正的 KL 上端

[WL8–9](../physical-walls141/README.md) 在同一对镜面上用两份读数的积。这里保留两侧完整条件记录。与 [CH13–15](../physical-channel146/README.md) 给原墙的最优平均预测费用相接，可以不分别计算 MR4 中的两笔大相对熵。

仍省略室号。把 \(W\) 的每根边按基本表示矩阵算子范数分成直径至多 \(\rho\le1\) 的有限格，整墙字母 \(H=H_\rho(W)\)，反侧按镜回坐标取 \(H^\theta\)。用空间齐次的普通原律，记 \(p_h(F)=P(H=h\mid F)\)。构造两律
\[
 \mathbb P_*=\mathcal L_P(M,E,W,F),\qquad
 \mathbb Q_\rho=\mathcal L_{\omega_\rho P}(M^\theta,E,W,F),
 \qquad \omega_\rho=\frac{\mathbf1_{\{H^\theta=H\}}}{p_H(F)} .
\]
给整份正半圆及 \(F\)，权重期望为一。于是 \(\mathbb Q_\rho\) 保留 \(E,W,F\) 真边缘，条件内端律正好为 \(P(M\mid H,F)\)。两侧都来自**同一个原圆**，只在反侧取内端，精确的正侧墙仍在观测中。实得分数
\[
 \begin{split}
 L_\rho&=\log\frac{d\mathbb P_*}{d\mathbb Q_\rho}(M,E,W,F)
        = R_i^F+i(M:W\mid H,F),\\
 0&\le D_{\rm KL}(\mathbb P_*\Vert\mathbb Q_\rho)-E R_i^F
             =I(M:W\mid H,F)\le12\beta_{\rm W}|W|\rho,\\
 |L_\rho-R_i^F|&\le12\beta_{\rm W}|W|\rho,\qquad
 E\omega_\rho^2=E_F\#\{h:p_h(F)>0\}\le (C/\rho)^{4|W|}.
 \end{split}                                                       \tag{MR6a}
\]
\(\beta_{\rm W}\ge0\) 为裸 Wilson 单面系数，面用归一实迹，\(|W|\) 计原边数。末尾的分箱数取单位四元数在四维坐标网格中的非空箱。证明取同箱两份墙，固定其余原边，依次改变墙边。每根边至多遇六只面，归一实迹变化不超过该边的算子范数改变量。权的对数绝对变化至多 \(6\beta_{\rm W}|W|\rho\)。对固定 \(M,F\) 的积分和固定 \(F\) 的积分分别应用，再相除，对 \(P(M\mid W,F)\) 得两倍界。在箱内按真后验平均即给第三行的逐点界。二阶矩只需给 \(F\) 后两墙字母独立同律。沿嵌套细分，单笔 KL 单调降到 \(E R_i^F\)。在 \(W_4=\varnothing\) 时权重恒一，任一分辨率都精确。

特别，对任意相容有限格和任意分箱，
\[
 I(M:E\mid W)\le D_{\rm KL}(\mathbb P_*\Vert\mathbb Q_\rho)+I(M:F\mid W).
\]
上端误差就是 MR6a 的 \(I(M:W\mid H,F)\)。在可用尺度上进一步令
\(\Xi_\rho=D_{\rm KL}(\mathbb P_*\Vert\mathbb Q_\rho)+E\mathcal V-I(W:B^-)\)。
由下文 MR22b–c 和 MR5，
\[
 -12\beta_{\rm W}|W|\rho-X^{-\delta}
      \le I(M:E\mid W)-\Xi_\rho\le\eta_k+X^{-\delta},\qquad
 \eta_k=\frac{(L-F_k)_+}{\lfloor bL\rfloor}+X^{-\delta}.
                                                                    \tag{MR6b}
\]
这给出可逐室直接比较的上端。\(b>0\) 在 §2–3 固定。有限格上随时可取 \(\rho\) 使分箱误差任意小，但匹配概率可能极小。若想把四笔 KL 用一次检验表示，可先均匀抽一只室保留室号，再分别用该室权重和反侧内端，两律的 KL 正好为四笔的平均。不能把四室权重直接相乘。

还可以少付一个墙面积因子。记 \(N=|W|\)，\(u=6\beta_{\rm W}\rho,\ v=Nu^2/8\)。在墙上按边分别分箱，保留整份箱号向量，有
\[
 \boxed{\begin{split}
 0\le E(L_\rho-R_i^F)&\le v,\\
 P\{|L_\rho-R_i^F|>v+z\}
        &\le 4\exp[-z^2/(2Nu^2)]\qquad(z>0).
 \end{split}}                                                      \tag{MR6c}
\]
\(Nu^2=0\) 时差恒为零。因而 MR6b 左端可把 \(12\beta_{\rm W}|W|\rho\) 改为它与 \(v\) 的最小值。只求均值和高概率误差趋零时，\(\beta_{\rm W}\rho\sqrt{|W|}\to0\) 已够。

证明令 \(U_H\) 为各根墙边在自己箱内的归一 Haar 的积。在 \(F,H\) 下，分别另给 \(M\) 与不给 \(M\)，记两种墙律为 \(P_1,P_0\)。由 Bayes，
\[
 L_\rho-R_i^F=Z_1-Z_0,\qquad Z_j=\log(dP_j/dU_H)(W).
\]
沿同一固定边序展开 \(Z_j\)。固定先前边和相应条件，单步对数密度的振幅至多 \(u\)。因为只改这一边至多改六只面，积分掉其余原边及未读墙边时，积分域与该边在自己箱中的具体取值无关，故密度比的上端仍成立。对这样的单步对数密度 \(f\)，记 \(\psi(t)=\log\int e^{tf}dU\)，\(U\) 为该箱的归一 Haar。则 \(\psi(0)=\psi(1)=0\)，\(\psi''(t)\le u^2/4\) 由区间方差界。实际条件均值
\(\psi'(1)=\int_0^1 t\psi''(t)\,dt\) 在 \([0,u^2/8]\)。此外任意实 \(t\) 下，减去这份条件均值的条件对数矩母函数至多 \(t^2u^2/8\)，在 1 处作 Taylor 即得。故两份 \(Z_j\) 各自减去其逐步条件均值之和后，按原律的双尾至多 \(2\exp(-2z^2/(Nu^2))\)。两份条件均值之和各在 \([0,v]\)，差的绝对值至多 \(v\)。各取 \(z/2\) 并用 MR6a 的非负期望，证 MR6c。没有要求箱内不同边独立。

### 1.5　直接代入实测墙，得到一笔精确的相对熵

有限格还可以免去同箱匹配。把反侧整体翻回，除去镜面后写两半为 \((W,Z)\)、\((W',Z')\)，其中 \(Z\) 包含 \(M,E\)，\(Z'\) 包含 \(M^\theta,E^\theta\)。两半给 \(F\) 的真密度均记作 \(p(w,z\mid F)\)。用下列非负权重
\[
       \Omega=\frac{p(W\mid Z',F)}{p(W\mid F)},\qquad
       \widetilde{\mathbb Q}
          =\mathcal L_{\Omega P}(M^\theta,E,W,F).
\]
分子是在反侧其它边固定后，把正侧墙值代入反侧的条件密度。给整份正侧及 \(F\)，对 \(Z'\) 先按其真边缘平均，权重期望为一。而且
\[
 \boxed{\begin{split}
 (\Omega P)(dF,dW,dZ,dZ')
    &=P(dF,dW)\,P(dZ\mid W,F)\,P(dZ'\mid W,F),\\
 R_i^F&=\log\frac{d\mathbb P_*}{d\widetilde{\mathbb Q}}(M,E,W,F),
 \qquad
 E R_i^F=D_{\rm KL}(\mathbb P_*\Vert\widetilde{\mathbb Q}).
 \end{split}}                                                      \tag{MR6d}
\]
第一行已积掉反侧旧墙 \(W'\)，由 \(p(Z'\mid F)p(W\mid Z',F)=p(W,Z'\mid F)\) 即得。第二行分母保留正侧 \(E,W,F\)，内端接给 \(W,F\) 的真核。也可把权重写成
\[
  \Omega'=\frac{\exp(S_F(W,Z')-S_F(W',Z'))}{p(W\mid F)},
\]
其中 \(S_F\) 是一半的对数面权和。分子的作用差只遇贴墙的面。这里 \(p(W\mid F)\) 是相对于墙上**概率 Haar** 的密度。例如单根二态边的均匀底测度下，该密度是单点质量的两倍。将 \(W'\) 按给 \(Z',F\) 的真核积分就是 \(\Omega\)。这两个版本都不必让两份连续墙发生概率零的精确碰撞。归一密度 \(p(W\mid F)\) 仍需掌握，权重也没有给出一致的小方差。MR6b 中若换用 \(\widetilde{\mathbb Q}\)，左端只剩 \(-X^{-\delta}\)。

### 1.6　交换内区后的物理上端，只涉及切口面

把 MR6d 第一行的概率记为 \(\Pi\)。在正半圆除去 \(F,W\) 的自由边中，任取事前的边集 \(O\supset M\)，要求 \(O\cap E=\varnothing\)。交换两份的 \(O\) 内原边，记对合为 \(\mathcal S\)。允许先按下文的同一森林选规，在那个坐标系中交换，再各自退回。共用的 \(F,W\) 始终不变。令 \(\Sigma\) 是正半圆中既遇 \(O\) 又遇其余自由边的原面，\(e_{p,a}=1-\operatorname{ReTr}(U_{p,a})/2\) 为两份面缺陷，撇号为交换后。取
\[
     B=\beta_{\rm W}\sum_{p\in\Sigma}
                       (e'_{p,1}+e'_{p,2}-e_{p,1}-e_{p,2}),\qquad
     \Pi_\lambda=\frac{e^{-\lambda B}\Pi}{E_\Pi e^{-\lambda B}} .
\]
对 \(w,f\) 固定，记 \(P_{ME}=P(M,E\mid w,f)\)，\(P_MP_E\) 为其边缘积。则
\[
 \boxed{\begin{split}
 E R_i^F+E_{W,F}D_{\rm KL}(P_MP_E\Vert P_{ME})
     &\le\tfrac12 D_{\rm KL}(\Pi\Vert\mathcal S_\#\Pi)\\
     &=\tfrac12 E_\Pi B
       =\tfrac12\int_0^{1/2}{\rm Var}_{\Pi_\lambda}(B)\,d\lambda .
 \end{split}}                                                     \tag{MR6e}
\]
确实，投到两份 \(M,E\) 及 \(W,F\)，原条件律为
\(p(m_1,e_1)p(m_2,e_2)\)，交换后为 \(p(m_2,e_1)p(m_1,e_2)\)。两律相对熵为正反向两笔 KL 之和的两倍，再用数据处理。交换保持 Haar，故
\(\log(d\Pi/d\mathcal S_\#\Pi)=B\)。只碰一方自由边的面在两份和中精确抵消。由 \(B\circ\mathcal S=-B\)，\(\Pi_{1/2}\) 在交换下不变，故此处 \(B\) 均值为零。沿 \(\lambda\) 求均值导数得负方差。固定格上 \(B\) 有界，积分即为末式。中间的倾斜律只用原圆的再加权，未给另一种热谱赋予 S1。

允许的选规如下。钉住 \(M,E,W,F\) 所有端点，在其余顶点选一片固定森林，每棵树至多遇一个钉点，遇到时以该点为根，否则任取一根。未用顶点也取作根。根处规变恒一，沿树确定其余规变，使树边恒一。保留非根规变和选规后的全部非树自由边，构成原 Haar 的保测坐标。先沿树逐边取相对群元，再对非树边分别左右乘固定群元，便证明积 Haar 保持。交换时各自留下规变坐标，只换 \(O\) 内的非树自由边。两份的树边在这个坐标系都为一，\(M,E\) 的原值全都未被选规改变，故上述证明不变。可以在切口附近取树，不能把两份未钉死的规变当成事先相等。

在选定坐标中写 \(d_e=\|U_{e,1}-U_{e,2}\|_{\rm op}\)，共用边和树边均取零。令
\[
 d_p=\min\left\{\sum_{e\in p\cap O}d_e,\ \sum_{e\in p\setminus O}d_e\right\}.
\]
交换后的两只面元分别与原配对或整对互换后的面元比较，取上式较小的一边，逐边望远镜给每只的算子范数差至多 \(d_p\)。因 \(SU(2)\) 有 \(\|1-U\|_{\rm op}=\sqrt{2e}\)，所以
\[
 \tfrac12E_\Pi B\le\frac{\beta_{\rm W}}2
   \sum_{p\in\Sigma} E_\Pi\min\{4,\
      d_p^2+d_p(\sqrt{2e_{p,1}}+\sqrt{2e_{p,2}})\}.              \tag{MR6f}
\]
因此 \(I(M:E\mid W)\) 有显式上端 \(E\mathcal V-I(W:B^-)+\eta_k+O(X^{-\delta})\) 加 MR6e 或 MR6f 的右端。可对内区与森林取下确界。只用单面最坏值将付 \(2\beta_{\rm W}|\Sigma|\)，可能远大于 \(L\)。没有把这一裸面积上端当成物理极限的小量。

还有一条不需试分母的反查。在 MR6e 中给四室分别任选内区及森林，各自用自己的 \(\Pi_i,B_i\)。MR23 的 \(J=F\) 给
\[
 \sum_{i=1}^4\int_0^{1/2}{\rm Var}_{\Pi_{i,\lambda}}(B_i)\,d\lambda
             \ \ge\ 2(L-F_k)-O(1).                               \tag{MR6g}
\]
每项都从小圆的两半构造，未把四个不同的再加权律当成同一概率的独立分量。

### 1.7　同一对校正副本上，大多数互不交切口同时付费

令 \(\mathcal H_i=(M_i,E_i,W_i,F)\)，恢复室号 \(i\)。对一只室可在**同一份** MR6d 的 \(\Pi_i\) 上预先给出任意有限族交换 \(j\)，作用差记为 \(B_{ij}\)。把交换后的一份 \(M_i\) 和原来的 \(E_i\) 留在正侧，得到的正侧边缘正好是 \(\widetilde{\mathbb Q}\)。因此测度导数按 \(\mathcal H_i\) 投影给
\[
 \boxed{\qquad
       E_{\Pi_i}\!\left[e^{-B_{ij}}\mid\mathcal H_i\right]
                  =e^{-R_i^F}.
 \qquad}                                                         \tag{MR6h}
\]
这条式子无需积分其它三只室的权重。对任何只由 \(\mathcal H_i\) 选择的概率向量 \(a_{ij}\)，有
\[
 \Pi_i\left\{\sum_j a_{ij}(R_i^F-B_{ij})_+>z
                                  \ \middle|\ \mathcal H_i\right\}
          \le 2e^{-z}.
\]
逐项用 \(e^{x_+}\le1+e^x\)，再用指数凸性即可。允许的切口数可以和裸格步数一起增长。更一般，若能直接控制 \(E_{\Pi_i}[B_{ij}\mid\mathcal H_i]\)，则对每个 \(j\) 这就是 \(R_i^F\) 的逐点上端，可按实测 \(\mathcal H_i\) 择小。

给一族有实际分隔的切口。以自由边为顶点，两根同处一个原面的边相邻。令 \(O_j\) 包含到 \(M_i\) 图距至多 \(j\) 的所有自由边。取
\[
          j=0,\ldots,q_0-1,\qquad q_0=\lfloor b_{\rm lat}/8\rfloor .
\]
[AC3](../physical-advice142/COVER.md) 给到 \(E_i\) 的原面图距至少 \((5/16)b_{\rm lat}-2\)，删去固定边不缩短距离。故每个 \(O_j\) 都允许。单个原面上的自由边距离至多相差一，若全都不可达就不穿任何切口。所以 \(\Sigma_{ij}\) **两两不交**。这里说的是原面集合，未声称它们的边变量互不重叠。

若 \(F_k\le(1-\epsilon)L\)，用 MR6 及 §5.3 中对 \(\mathcal V\) 的 Markov 估计，有一室 \(i\) 满足
\[
 P\{R_i^F\ge\epsilon L/16\}\ge c_\epsilon>0 .
\]
确实 \(\mathcal V\le(1-\epsilon/2)L\) 有正概率下端，取 MR6 的 \(z=\epsilon L/4\) 并对四室取并。这个单室事件只看正侧，按 \(\Pi_i\) 同样成立。取均匀 \(a_{ij}\)，在上述事件上再要求平均正亏不超过固定 \(z=\log 4\)，所得 \(\Pi_i\) 概率至少 \(c_\epsilon/2\)。于是同一对副本上
\[
 \boxed{\begin{split}
 \#\{j:B_{ij}<\epsilon L/32\}&\le\frac{32\log4}{\epsilon L}\,q_0,\\
 \sum_{j=0}^{q_0-1} B_{ij}
       &\ge q_0(\epsilon L/16-\log4).
 \end{split}}                                                      \tag{MR6i}
\]
允许每个切口预选自己的森林。这次的第二行相加的是落在互不交原面集上的作用差，和 MR28 中同一信息被反复拿走有明确区别。若量的是未校正的普通单圆，左侧事件的概率要用 \(E_P[\Omega_i\mathbf1_{\rm 事件}]\) 读取，不能删掉这个权重。该下端还比裸格总面数小得多。

### 1.8　不加权的原圆也能交换，允许切口穿过墙

这给出另一种直接比较。**不代入墙，不作任何墙的匹配或再加权。** 回到原来的普通 \(P\)。给 \(F\) 后两半独立同律。正半圆除去 \(F\) 的边任选一个区域 \(O\)，包含 \(M\)、避开 \(E\)，允许把 \(W\) 任意分成 \(W_l=W\cap O,\ W_r=W\setminus O\)。在两半镜回后的相同坐标交换 \(O\)，保留 \(F\)，对合记为 \(\mathcal S_0\)。令
\[
       A=\log(dP/d(\mathcal S_0)_\#P).
\]
它就是 MR6e 中 \(B\) 的面缺陷差求和，改用两份原来的墙，切口也按包含墙的全部非镜面边计算。可用同一森林选规，钉点仍须包括 \(M,E,W,F\) 各自全部端点。两份墙若不同，计算 MR6f 的 \(d_e\) 必须保留实际墙边差。森林的坐标仍可分别取，不能跨两半先把墙调成相等。

令 \(\mathcal C_{ab}=(F,W,M^{[a]},E^{[b]})\)，\(a,b\in\{0,1\}\)，上标零表示不读该记录，一表示读。定义同一原律的四个条件对数矩
\[
      f_{ab}(\lambda)=\log E_P(e^{-\lambda A}\mid \mathcal C_{ab}),
      \qquad V_{ab}(\lambda)= f_{ab}''(\lambda).
\]
\(V_{ab}\) 即在给定该记录后，用 \(e^{-\lambda A}\) 归一倾斜的 \(A\) 条件方差。则逐点和平均分别有
\[
 \boxed{\begin{split}
 R_i^F&=f_{10}(1)+f_{01}(1)-f_{11}(1)-f_{00}(1),\\
 E R_i^F&=\int_0^1 (1-\lambda)
         E_P[V_{10}(\lambda)+V_{01}(\lambda)
                           -V_{11}(\lambda)-V_{00}(\lambda)]\,d\lambda .
 \end{split}}                                                      \tag{MR6j}
\]
确实，给 \(F\) 后，交换得到的正侧联合边缘把 \(O\) 内、外两部分独立接起，各自边缘不变。将完整似然比 \(e^{-A}\) 投到所列记录，得到
\[
 -f_{ab}(1)=i(M^{[a]}W_l:E^{[b]}W_r\mid F).
\]
四项相减正好剩 \(i(M:E\mid W,F)\)。若全墙都留在外侧，只需 \(f_{10}(1)-f_{11}(1)\)。第二行按零点作带积分余项的 Taylor 展开。四个 \(f_{ab}(0)=0\)，四个一阶项平均都为 \(-E_P A\)，故全部抵消。最外层期望保持**原律**。有限格上 \(A\) 有界，交换积分和求导均成立。未假设方差的四项差在每个 \(\lambda\) 都非负。

因此 MR6b 的单笔 KL 可以精确改成 MR6j 的有符号积分，左端只剩 \(-X^{-\delta}\)。例如固定每一室的一个切口，若可用尺度上 \(L-F_k\to\infty\)，四笔积分之和至少 \(L-F_k-O(1)\)。在积分中要看多给一个端点后切口涨落改变了多少。把四项分开按裸面积上取通常会丢掉这次抵消。

还有一条不需要任何条件积分的原场必要条件。写
\[
 \begin{split}
 -f_{11}(1)
 &=R_i^F+i(W_l:W_r\mid F)
       +i(M:W_r\mid W_l,F)+i(W_l:E\mid W_r,F).
 \end{split}                                                       \tag{MR6k}
\]
右边三项各有通用负尾，且
\(E_P[\exp(-A-f_{11}(1))\mid\mathcal C_{11}]=1\)。对每一切口，故有
\[
 E_P\exp\!\left(\tfrac14(R_i^F-A)_+\right)\le2 .
\]
这是对四个负尾因子直接用 Hölder，再用 \(e^{x_+}\le1+e^x\)。无论多少预定切口 \(j\)，给每室确定概率权 \(a_{ij}\)，指数凸性给
\[
 \boxed{\quad
 P\left\{\mathcal V+\sum_{i,j}a_{ij} A_{ij}<L-z\right\}
           \le C e^{-cz} .
 \quad}                                                           \tag{MR6l}
\]
只用 MR6 和 \(R_i^F-\sum_j a_{ij}A_{ij}\) 的上尾。**四室、全部切口的每一笔 \(A_{ij}\) 都是同一份未加权原格的面作用差。** 各自从原根单独交换，不在前一切口已交换的构形上继续操作。普通迹以外没有新的相假设。

特别，取 §1.7 的图距区域，这次把 \(W\) 的边也放入图，仍有 \(q_0\) 组互不交的切口面。若 \(F_k\le(1-\epsilon)L\)，仍按 §1.7 选一室使 \(P\{R_i^F\ge\epsilon L/16\}\ge c_\epsilon\)。令 \(z_\epsilon=4\log(4/c_\epsilon)\)，平均正亏的例外概率至多 \(2e^{-z_\epsilon/4}\)。就得到 MR6i 的原律版本
\[
 \boxed{\quad
 P\left\{
 \begin{array}{l}
 \#\{j:A_{ij}<\epsilon L/32\}\le(32z_\epsilon/(\epsilon L))q_0,\\
 \sum_j A_{ij}\ge q_0(\epsilon L/16-z_\epsilon)
 \end{array}\right\}\ge c_\epsilon/2 .
 \quad}                                                           \tag{MR6m}
\]
这里没有 \(\Omega_i\)。MR6m 控制原面差的绝对规模，MR6j 特别检验把两套墙资料的贡献抵消后还剩多少。前者单独可能由短程的自由度满足。

### 1.9　先消掉墙项，再允许看过场以后选切口

MR6l–m 还可加强。先对每个室、每个切口固定三种可用分数，省去下标 \(i,j\)，把 \(f_{ab}(1)\) 缩写成 \(f_{ab}\)。

* 原面分数 \(G=A\)，取 \(s_*=1/2\)，允许先验依赖 \(F\)。
* 扣去一笔墙项的 \(G=A+f_{10}\) 或 \(G=A+f_{01}\)，取 \(s_*=1\)，允许先验依赖 \(F,W\)。
* 扣去全部三笔的 \(G=A+f_{10}+f_{01}-f_{00}\)，取 \(s_*=1\)，允许先验依赖 \(\mathcal H_i\)。

给定所列的先验资料 \(\mathcal D\)，分别满足
\[
        E[\exp\{s_*(R_i^F-G)\}\mid\mathcal D]\le1 .                \tag{MR6n}
\]
后两种是等号。证明对原面分数，先给 \(\mathcal H_i\)，用条件 Jensen 和 \(E(e^{-A}\mid\mathcal H_i)=e^{f_{11}}\)。再给 \(F,W\)，按 MR6k 剩下三项的负半次幂。后两项的负一次幂分别在给 \(F,W\) 后均值为一，对它们用 Cauchy。于是
\[
 E[e^{(R_i^F-A)/2}\mid F,W]
        \le \exp[-i(W_l:W_r\mid F)/2].
\]
右边给 \(F\) 后的均值正好为两份墙联合律与给 \(F\) 的边缘积之间的亲和度，至多一。对 \(A+f_{10}\)，先给 \(\mathcal H_i\) 得
\[
  E[e^{R_i^F-A-f_{10}}\mid\mathcal H_i]
       =e^{f_{01}-f_{00}}=e^{-i(W_l:E\mid W_r,F)}.
\]
再给 \(W,F\) 均值为一。另一种同理。全扣的等号直接由 MR6j 得到。若 \(A\) 仍用最初的原面分数而愿另减 \(i(W_l:W_r\mid F)\)，上式也允许先验依赖 \(F,W\)。

每室取任何有限候选族和一份允许的先验 \(a_j\)，在室内统一使用同一行的 \(s_*\)。在实得场上计算
\[
 \begin{split}
 T_i&=-s_*^{-1}\log\sum_j a_j e^{-s_*G_j}\\
    &=\inf_{\nu\ll a}
       \left\{\sum_j\nu_j G_j+s_*^{-1}D_{\rm KL}(\nu\Vert a)\right\}.
 \end{split}                                                       \tag{MR6o}
\]
第二行从归一权 \(a_j e^{-s_*G_j}\) 的 KL 非负性直接得到，允许 \(\nu\) 在看过全部原场后取。由 MR6n，
\[
 \boxed{\quad
      E R_i^F\le E T_i,\qquad
      P\{\mathcal V+\textstyle\sum_i T_i<L-z\}\le C e^{-cz}.
 \quad}                                                           \tag{MR6p}
\]
第一式用 Jensen，第二式用 \(E\exp\{s_*(R_i^F-T_i)\}\le1\) 和 MR6。因而任意这些 \(E T_i\) 都可替代 MR6b 上端中的单笔 KL。取单个切口的最坏值时，要按先验支付 \(s_*^{-1}\log(1/a_j)\)。原面分数的 MR6p 已蕴含 MR6l。

还可把 MR6m 的坏比例改到负幂。按那里选室，用均匀先验及原面分数，除去至多 \(c_\epsilon/2\) 的概率，
\(q_0^{-1}\sum_j\exp((R_i^F-A_{ij})/2)\le 2/c_\epsilon\)。故在同一个未加权原圆上
\[
 \boxed{\quad P\left\{
       \frac{\#\{j:A_{ij}<\epsilon L/32\}}{q_0}
             \le (2/c_\epsilon)X^{-\epsilon/64},\qquad
       \frac{\sum_j A_{ij}}{q_0}
             \ge\epsilon L/16-2\log(2/c_\epsilon)
       \right\}\ge c_\epsilon/2 .\quad}                           \tag{MR6q}
\]
切口数没有上限。同法按 MR6h，MR6i 的坏比例可改为 \(2X^{-\epsilon/32}\)，第二行的 \(\log4\) 可改为 \(\log2\)。这些都是**有正概率出现的一批样本**上的结论，未说每只室在典型样本上都要付同样的费用。

### 1.10　把切口附近的交换同时求和

上述原场测试可以先对大量不同的内部交换取精确的归一比。以下先在原边坐标中作。对正半圆除去 \(F\) 的任意边集 \(S\)，记 \(A_S\) 为其交换作用差。取一个有限的交换子群 \(\Gamma\)，即按对称差封闭，所有成员均不碰 \(M,E,W,F\)。可取一整个区域逐边独立换与不换。用
\[
        A_O^\Gamma=-\log
          \frac{\sum_{S\in\Gamma}\exp(-A_{O\triangle S})}
               {\sum_{S\in\Gamma}\exp(-A_S)} .                   \tag{MR6r}
\]
分母与分子使用**同一对**原半圆和同一组允许的内部交换。则 MR6j–p 对 \(A_O^\Gamma\) 及其自己的条件矩原样成立，MR6m、MR6q 中各切口的分数也可这样替换。求和后的分数一般不再是互不交面集的作用差，不对它们重复作面积解释。

证明记 \(\bar P=|\Gamma|^{-1}\sum_{S\in\Gamma}(\mathcal S_S)_\#P\)。则
\(e^{-A_O^\Gamma}=d(\mathcal S_O)_\#\bar P/d\bar P\)，它在 \(\Gamma\) 下不变。任意 \(\mathcal H_i\) 可测函数也在 \(\Gamma\) 下不变。对二者的乘积，先将 \(P\) 换成 \(\bar P\)，再换到 \((\mathcal S_O)_\#\bar P\)。内部交换与 \(\mathcal S_O\) 可交换，故投到 \(\mathcal H_i\) 后最后一律等于 \((\mathcal S_O)_\#P\)。这样
\[
 E_P[e^{-A_O^\Gamma}\mid\mathcal H_i]
      =E_P[e^{-A_O}\mid\mathcal H_i] .
\]
四份 \(f_{ab}(1)\) 全不变。对更小的交换子群作相同的条件平均可见，扩大 \(\Gamma\) 时 \(E A_O^\Gamma\) 不增。具体说，若 \(\Gamma_1\subset\Gamma_2\)，在 \(\Gamma_2\) 不变资料上取条件期望，就把 \(e^{-A_O^{\Gamma_1}}\) 变成 \(e^{-A_O^{\Gamma_2}}\)，再用 \(-\log\) 的凸性。允许的最大群下，所有对 \(M,E,W\) 动作相同的内部切法给完全相同的 MR6r。对 MR6d 的同墙律也可作这一计算，把 \(P\) 换为 \(\Pi\)，只换自由边，MR6h 不变。若先作 §1.6 的森林选规，整组必须共用那一份坐标。

与 [CH §7](../physical-channel146/README.md) 对照，MR6r 仍可在无序原边对上用符号表计算。给每根可换边一位 \(\sigma_e=\pm1\)，原取向为正，面上逆向读取时先按原方向取逆。令 \(U_e,V_e\) 是两份定向值，\(C_e=(U_e+V_e)/2,\ D_e=(U_e-V_e)/2\)。一只面的两份对数权之和是
\[
  2\beta_{\rm W}\!
  \sum_{\substack{J\subset\partial p\\ |J|\ {\rm 偶}}}
   \left(\prod_{e\in J}\sigma_e\right)
   \frac{\operatorname{ReTr}}2
         \left(\prod_{e\in\partial p}^{\rm 有序}
                [\mathbf1_{e\in J}D_e+\mathbf1_{e\notin J}C_e]\right).
\]
逐因子展开，奇数项在两份之间相消。共用边的 \(D_e=0\)。两个和里的常数项也相消。偶次系数可以有两种符号，不能直接套用铁磁单调性。两份和是完整正权在不同端位下的和，故可比的是两组端位的相对代价。没有要求抽中某一种指定的内部切法。分子与分母仍可能都需指数规模计算。

## 2　沿一根轴延长普通圆，另一根轴仍能切热迹

本节在任一当地高秩层作，长度用该层自己的单位，短圆四边 16。当地 \(X_j\asymp X\)，\(h_j=X_j+O(1)\)。先说明反复用到的概率事实。

* 任一信息密度 \(D\) 满足 \(E e^{-D}\le1\)。链式展开后删去固定数目的其它项，只损失指数上尾。若 \(E D\le X^{-\epsilon}\)，由 Pinsker 和 \(\{dP/dQ>e\}\) 上 \(dP-dQ\ge(1-e^{-1})dP\)，有 \(P(D>1)\le C X^{-\epsilon/2}\)。若又有 \(P(D>C_0 L+z)\le C e^{-cz}\)，分 \(z\le 2C_0 L\) 与更大两段，即得 \(D=O_{\exp}(1)\)。
* 对至多 \(C X\) 个字母的号 \(U\)，写 \(j(U\mid A)=-\log p(U\mid A)\)。则 \(P(j(U\mid A)>L+z)\le C e^{-z}\)。若从 \(A\) 能猜 \(U\)，错率至多 \(X^{-\epsilon}\)，由 \(E(1-p(U\mid A))\le2X^{-\epsilon}\) 和上条分段，\(j(U\mid A)=O_{\exp}(1)\)。有限字母误判界还给 \(H(U\mid A)=o(1)\)。
* 两律 TV 至多 \(\eta\)，则按其中任一律，密度比的对数绝对值超过 1 的概率至多 \(C\eta\)，包括奇异部分。对联合律和两个边缘分别使用，分数的变化至多 3，例外概率 \(O(\eta)\)。这只能转移尾事件，不能直接把未截断 KL 按 TV 传递。

### 2.1　长圆和多份条件积

指定轴 \(x\)，固定一条宽度至多 \(16-\epsilon_0\) 的 \(x\) 带，另外三轴允许绕满。带中记录 \(Y\) 任意，可以是全部原边。按需固定加宽，留出同阶正余量，置入一枚足够窄的 [L15](../physical-long120/README.md) 号 \(U\)。取任意固定位置的同一读法，移动费用由 CU1 吸收。记 \(p_u=P(U=u)\)，\(\nu_u=P(Y\in\cdot\mid U=u)\)，\(p_u\ge c/X\)。只改 \(x\) 周期为 \(16m\)，在间距 16 的 \(m\) 个位置各保留同一记录。记真实联合律 \(P_m^Y\)。存在固定 \(b,\delta>0\)，使
\[
 \boxed{\quad
 {\rm TV}\left(P_m^Y,Q_m^Y\right)\le X^{-\delta},\qquad
 Q_m^Y=\sum_u p_u\nu_u^{\otimes m},\qquad 1\le m\le bL .
 \quad}                                                            \tag{MR7}
\]
\(b\) 可取更小，所有下文的幂次误差都允许减小正指数。保留的子记录可依层和 \(m\) 选择。

证明用共同减法下的 \(W_g\) 和 \(Z(g)=\operatorname{Tr}W_g\)。沿 \(x\) 在任意固定正紧窗由 CP2 有
\[
 |Z(g)-h_j|+|Z'(g)|+\sum_\lambda\lambda^2 e^{g\lambda}
     +e^{g\lambda_{\max}}\le C .
\]
导数可用两端割线控制。故对固定 \(g_0>0\)、\(g_0\le g\le C_0m\)，
\[
 |Z(g)-h_j|\le C e^{Cm},\qquad
 \sum_\lambda\lambda^2 e^{g\lambda}\le C e^{Cm},\qquad
 \|W_g-W_{g_0}\|_{\rm HS}\le C e^{Cm}.                            \tag{MR8}
\]
先用谱顶控制二阶导，再作 Taylor。最后一式可用
\(|e^{(g-g_0)\lambda}-1|\le(g-g_0)|\lambda|e^{(g-g_0)\lambda_+}\)。
给一段宽 \(a\) 的完整带，宽及原补弧均有固定正下端。补弧从 \(16-a\) 改为 \(16m-a\) 后，未归一的带律一范差至多
\(\|W_a\|_{\rm HS}\|W_{16m-a}-W_{16-a}\|_{\rm HS}\)。用 MR8 归一，得 \(C e^{Cm}/\sqrt X\) 的 TV 上端。选择 \(b\) 充分小，\(Z(16m)\asymp X\)。

先让 \(Y\) 包含带内的 \(U\)。在它外侧各隔固定正距取一整张保护片，二片记 \(G_0\)，并保证夹住的带仍短于 16 且有固定余量。短圆上
\[
 I(Y:G_0\mid U)\le X^{-1+o(1)}
\]
由 [L26](../physical-long120/README.md) 或 [W23–24](../physical-wide119/README.md) 的两条带估计。保护片同放在补带中。换窄号时用 CU1 的双向预测和有限字母误判界。上述 TV 比较连 \(Y,U,G_0\) 一起传到长圆。因此按长圆平均，
\[
 E_{\rm long}\,{\rm TV}\big(P_{\rm long}(Y\mid G_0,U),\nu_U\big)
 \le C e^{Cm}/\sqrt X+X^{-1/2+o(1)} .
\]
确实左侧就是联合律到保留 \(G_0,U\) 边缘后接短圆核的 TV，换两次边缘并在短圆用 Pinsker 即得。在每个位置，给两片后内带与此前记录条件独立，另给内带函数 \(U\) 仍成立。由条件平均，同一上端适用于给此前记录及本地号后的内带。

相邻两号用步幅至多 1 的固定次中间平移连接。每对中间读数放在一段严格短于 16 的带内，用短圆 CU1 和上述长短比较，单对错率至多 \(C e^{Cm}/\sqrt X+X^{-1+o(1)}\)。因此第 \(j'\) 处真号改为第一处号，平均核差至多另加 \(C m\) 倍该值。第一处的联合边缘也用长短比较。逐次按此前记录换条件核，一共至多 \(C m^2\) 倍上述误差，得到 MR7。若 \(Y\) 本来不含号，最后投影掉。若用带外的另一固定参考位置，先将短圆混合中的各号平移，按 CU1 逐份付 \(O(m(1+L)^C/X)\)。

### 2.2　换轴的短时迹和一般上尾

取 \(\beta\ne x\)。同一 \(x\) 长圆上，在 \(\beta\) 轴切出两条完整带，宽 \(a,a'\)，两道空弧 \(g,g'\ge d\)，其中
\[
     B L^{-1/3}\le d\le1 .
\]
常数 \(B\) 可放大。\(m=1\) 时也允许 \(\beta=x\)。先证该长圆上任意两条带内报告 \(A_*,B_*\) 满足
\[
 P_{\rm long}\{i(A_*:B_*)>C_0 L+C_1m d^{-3}+z\}\le C e^{-cz}.
                                                                    \tag{MR9}
\]
沿 \(\beta\) 的迹记 \(Z_\beta\)，仍用同一减法。\(Z_\beta(16)=Z_x(16m)\asymp X\)。在 \(\beta\) 长 \(d\)、\(x\) 长 \(16,17,18\) 的三个格上，#107 (4) 前的短时界给
\(|Z-h_j|\le C e^{C/d^3}\)，因为另三边是固定紧形状且 \(d\gg 2^{-j}\)。交换热轴后这三个值在同一个截面上。二差给
\[
 \sum_{\lambda_x} e^{16\lambda_x}(e^{\lambda_x}-1)^2
       \le C e^{C/d^3},\qquad
 (\lambda_{\max,x})_+\le C d^{-3}.
\]
这里的 \(x\) 截面含短边 \(d\)。伸长 \(x\) 即得
\[
       Z_\beta(d)\le C X e^{C m d^{-3}} .                        \tag{MR10}
\]
\(m=1\) 时直接用原短时界。相容整步逼近可把 \(d\) 向下改到至少 \(d/2\)，另放大常数。没有对无界长宽比假设 #107 的紧形状常数。

对两条完整带，端点依次为 \(v,w,v',w'\)。把内部原路径权约去，似然比为
\[
  \frac{Z_\beta(16)\,W_g(w,v')W_{g'}(w',v)}
       {W_{16-a}(w,v)W_{16-a'}(w',v')}.
\]
此处 \(W\) 沿 \(\beta\) 切。令
\(D(v)=e^{16(\lambda_{\max,\beta})_+}W_d(v,v)\)。谱 Cauchy 给
\(W_g(w,v')\le\sqrt{D(w)D(v')}\)，另一道同样。若需半步分解可令 \(d\) 是偶数步。谱顶因子至多 \(1+Z_\beta(16)\)。在第一条带的真边缘下
\[
 E_{\rm long}\frac{\sqrt{D(v)D(w)}}{W_{16-a}(w,v)}
    =\frac{\langle\sqrt D,W_a\sqrt D\rangle}{Z_\beta(16)}
    \le C X^2 e^{C m d^{-3}} .                                    \tag{MR11}
\]
用 \(\|W_a\|_{\rm op}\le1+Z_\beta(16)\) 和 MR10。第二条带同理。对两因子各用 Markov 即证整带的 MR9。子报告版本由链式分解和其余项的通用负尾。单片可先加宽。

### 2.3　用条件积消去 \(L\) 项

在短圆上，\(A,B\) 同在一条有固定余量的 \(x\) 带中，沿 \(\beta\ne x\) 分属两条空弧都至少 \(d\) 的带。取 \(Y=(A,B)\)，在长圆的两条 \(\beta\) 带上同时读 \(m\) 处。MR7 和 MR9 给 \(Q_m^Y\) 上
\[
 \Pr_{Q_m}\{\ell_Q>C_0 L+C_1m d^{-3}\}\le X^{-\delta},\qquad
 \ell_Q=\log\frac{dQ_m^Y}{d(Q_m^A\otimes Q_m^B)} .
\]
这里用 §2 开头的三份密度比较，取 \(z=L\)，增大 \(C_0\)。把 \(Q_m^Y\) 的混合号 \(U\) 也附上，置 \(D_u=\log[d\nu_u/d(\nu_u^A\otimes\nu_u^B)]\)。逐点有
\[
 \ell_Q\ge \sum_{\ell=1}^m D_U(A_\ell,B_\ell)+\log p_U
 -\log\frac{q_m^A}{(\nu_U^A)^{\otimes m}}
 -\log\frac{q_m^B}{(\nu_U^B)^{\otimes m}} .                       \tag{MR12}
\]
最后两项用共同支配测度写密度。给 \(U\) 后，其对数各超过 \(L\) 的概率至多 \(e^{-L}\)，因为所用密度比的期望至多一。由 \(p_U\ge c/X\)，取 \(C_2\) 足够大，得到
\[
 \begin{split}
 &P\{i(A:B\mid U)>C_1 d^{-3}+C_2 L/m\}^{m}\\
 &\quad\le\sum_u p_u\,
     \nu_u\{D_u>C_1 d^{-3}+C_2 L/m\}^{m}
       \le X^{-\delta}.                                         \tag{MR13}
 \end{split}
\]
左边用 Jensen，右边只在辅助混合中使用逐号独立。在
\(2C_2/b\le z\le C_2 L\) 取 \(m=\lceil C_2L/z\rceil\)，有 \(L/m\ge z/(2C_2)\)。较小 \(z\) 放大常数。更大 \(z\) 先用单调性到固定大倍数的 \(L\)，再用 \(m=1\) 的 MR9 以及
\[
 i(A:B\mid U)\le i(A:B)+j(U\mid A)+j(U\mid B)
\]
和字母数上端。于是
\[
 \boxed{\quad
 P\{i(A:B\mid U)>C_1 d^{-3}+z\}\le C e^{-cz}.
 \quad}                                                          \tag{MR14}
\]
没有先把 \(\beta\) 号换成 \(x\) 号。若 \(\beta=x\)，取 \(B\) 充分大，将两带加宽到宽及间隙均至少 \(d/4\)，用 [AX4](../physical-test124/README.md) 的固定号版本，\(I(A:B\mid U)\le C X^{-1/3}\)。由 MR9 的 \(m=1\) 版本、\(d^{-3}=O(L)\) 和 §2 开头两条，甚至有 \(i(A:B\mid U)=O_{\exp}(1)\)。

### 2.4　给两张真镜面

从此 \(x=t\)，记录 \(Y\) 放在 \(|t|_{16}\le2\)。两张镜面仍为 MR2 的 \(F\)。用 L26 的固定间隔两带估计和 MR9 的 \(m=1\) 版本，如上得到
\[
 i(Y:F\mid U)=O_{\exp}(1),\qquad j(U\mid F)=O_{\exp}(1).         \tag{MR15}
\]
第二式将 \(U\) 放进正半圆，在负半圆用同向平移读另一份。给 \(F\) 后这两个读数独立，故由 \(F\) 猜第一号的后验众数错率不超过两号错率，后者用 CU1。两份读法不必互为镜像。

若 \(A,B\) 在上述正带内并有 MR14 的分隔，则
\[
 \begin{split}
 i(A:B\mid F)
 &= i(A:B\mid U)+i(AB:F\mid U)-i(A:F\mid U)-i(B:F\mid U)\\
 &\qquad+i(A:U\mid F)-i(A:U\mid B,F)
 \le C d^{-3}+O_{\exp}(1).                                       \tag{MR16}
 \end{split}
\]
这里 \(AB\) 表联合记录。用 MR15、\(i(A:U\mid F)\le j(U\mid F)\) 和负尾界。若分隔轴是 \(t\)，首项甚至可去掉 \(C d^{-3}\)。至此没有用可用尺度分组。

## 3　多份同型原盒如何跨层比较

MR16 已经能在 \(J=F\) 下作带间估计。为精确比较原墙和反侧小盒，要把大圆可用尺度的局域分组带回小圆。这里只搬运未给号的原边联合律。

### 3.1　只把一根轴放长的 CP5

仍令 \(x=t\)，证明也适用于其它轴。在第 \(j\) 层考虑 \(x\) 周期在 \([c_0m,C_0m]\)、其余三边在固定正紧段的普通圆。固定同一份原边记录，四向可无绕提升，形状变动时各轴都在保留区之外留有固定长度 \(\eta>0\) 的空段。特别 \(x\) 轴只需留 \(\eta\)，无需留 \(\eta m\)。则在 \(r\le j\le n,\ m\le bL\) 上，
\[
 \sup_{|f|\le1}|Z_\ell E_\ell f-Z_{\ell'}E_{\ell'} f|
       \le C e^{Cm},\qquad
 {\rm TV}(P_\ell|_{\rm 记录},P_{\ell'}|_{\rm 记录})
       \le C e^{Cm}/X .                                          \tag{MR17}
\]
\(b\) 取得充分小。与仅给单条绕满带的 MR7 证明相比，这里需要 \(1/X\) 这一阶。

证明把 \(x\) 长度参数除以 \(m\)，使四个参数 \(\ell\) 都落在固定紧段内。把上端再放大固定倍数。每根轴选两个相差固定正数的节点，使原记录在两个节点及待比较值处都留有 \(\eta/2\) 的空段。可以在待比较两值上方加固定长度来选节点。对后继层 \(j+v\)，把原记录和 \(f\) 保持**实际尺寸和格步不变**，记未归一积分为 \(I_v(\ell)\)。后继层中同一参数留出的余量只会更大。

对任一切轴 \(y\)，其余参数先固定，留有记录的整带宽为 \(a_y\)，补弧为 \(g_y\ge\eta/2\)。有
\[
 I_v=\operatorname{Tr}(G_f W_{g_y}),\qquad |G_f|\le W_{a_y}
       \ \text{逐点}.
\]
沿 \(x\) 切时，MR8 及固定截面的谱顶给
\(\|G_f\|_{\rm op}+\sum_\lambda\lambda^2 e^{g_x\lambda}\le C e^{Cm}\)。
对 \(y\ne x\)，在补弧长 \(g_y\) 及其两侧固定小步长的三个 \(y\) 周期上，先沿 \(x\) 用 MR8，迹均为 \(h_{j+v}+O(e^{Cm})\)。再沿 \(y\) 作二差，常数项抵消。由
\(2\cosh(\epsilon\lambda)-2\ge\epsilon^2\lambda^2\) 得
\(\sum_\lambda\lambda^2 e^{g_y\lambda}\le C e^{Cm}\)，并有
\((\lambda_{\max,y})_+\le C m\)。因 \(a_y\) 有固定上端，\(\|G_f\|_{\rm op}\le\|W_{a_y}\|_{\rm op}\le C e^{Cm}\)。区间内部的谱二阶矩由两端控制，故只需有限个实际周期值。对参数求二阶导在 \(x\) 方向多出 \(m^2\)，仍吸收到 \(C e^{Cm}\) 内。

于是与 [CP4](../physical-compression129/README.md) 一样，逐轴作两点插值，十六个节点上的多仿射插值多项式满足
\[
 I_v(\ell)=\sum_{S\subset\{0,1,2,3\}}c_{v,S}\prod_{i\in S}\ell_i
      +O(e^{Cm}),\qquad |c_{v,S}|\le C(X+v+e^{Cm}) .
\]
插值系数绝对和有固定上端，允许在节点外作固定距离的外推。节点的两倍也在已扩大的窗内。在同一裸格及同一减法下 \(I_{v+1}(\ell)=I_v(2\ell)\)，故
\[
 c_{v+1,S}=2^{|S|}c_{v,S}+O(e^{Cm}).
\]
对 \(S\ne\varnothing\) 回代 \(J_0=\lceil3\log_2 X\rceil\) 步，得 \(|c_{0,S}|\le C e^{Cm}\)。所有后继层均可列入有限前缀。两种形状相减消掉常数项，归一用 \(Z=h_j+O(e^{Cm})\asymp X\)，证 MR17。这里若只用截面上的 Hilbert–Schmidt 一次差，长达 \(X^\alpha\) 层时会有不必要的平方根损失。

### 3.2　保留原盒和逐个间距

令 \(Y\) 在小圆上四向都留固定正宽空段。以 \(m\) 份等距的原盒开始，\(x\) 周期 \(16m s\)，其它周期 \(16s\)。从层 \(j\) 进到 \(j+1\) 时，在每个 \(x\) 向相邻间隙分别开口，逐个加长 \(16u_j\)，另三轴各加一次 \(16u_j\)。盒本身不动，仅按插入的空段调节相对位置。每次开口可把所有记录一起提升到该空段的补带，在其它轴也都留有固定余量。到下一层时，\(m\) 份同型记录的中心间距和所有周期恰好加倍。MR17 给全过程
\[
 {\rm TV}(P_{r,m}^Y,P_{n,m}^Y)
       \le C k(m+3)e^{Cm}/X\le X^{-\delta}.                      \tag{MR18}
\]
这里取 \(b>0\) 使指数中的 \(Cb<1-\alpha\)，再减小 \(\delta>0\)。\(m=1\) 时可直接用 CP5。\(P_{n,m}^Y\) 中每只盒仍是小圆上那只实际尺寸的原盒，按原坐标读回。

在大小两端分别用 MR7。记 \(P_n\) 为四边长 \(16u_n\) 的普通大圆，\(U_n\) 为其时间窄号，\(U\) 为小圆的时间窄号。于是
\[
 {\rm TV}\left(
   \sum_u p_u P(Y\mid U=u)^{\otimes m},
   \sum_v p_v^n P_n(Y\mid U_n=v)^{\otimes m}
          \right)\le X^{-\delta},\qquad 1\le m\le bL.              \tag{MR19}
\]
这里没有为两个周期规定同一编号。中间各层也没有选号。多份原盒沿一个真方向排列，未作跨越不同周期的独立平移假设。

## 4　用一只小立方替代镜面所需的上端

### 4.1　从可用尺度分组回到当地轴号

按 [AR22–23](../physical-array144/README.md) 取大圆的 \(U_n\)，记边长 \(32s\) 的同心盒为 \(Y_k^{\rm big}\)，
\(F_k=I_{P_n}(U_n:Y_k^{\rm big})\)。在可用尺度有确定分组 \(G=\Gamma(U_n)\)，字母数 \(O(X)\)，以及边长 \(s/8\) 的小立方读法 \(\chi\)，满足
\[
 \begin{split}
 H(G)&=F_k+O(H_* X^{-\zeta}),\qquad H_*=C(1+L)^C,\\
 E_{U_n}{\rm TV}\big(P_n(Y_k^{\rm big}\mid U_n),
                     P_n(Y_k^{\rm big}\mid G)\big)&\le X^{-\zeta},\\
 P_n(\chi(T)\ne G)&\le H_* X^{-\zeta}.
 \end{split}                                                       \tag{MR20}
\]
末式用 \(32\cdot 2^{-8}=1/8\)，可在任意预定位置按平移后的坐标读取，代价由 CU1 计入。小立方若在反侧，\(\chi\) 用原方向的平移读法。翻转后的全部原边可逆地给出此读法。

以下 \(Y\) 可以是任一 \(Y_i\)、\(D_i\)、\(T^+\) 或其中包含一只该种小立方 \(T\) 的子记录。沿各自空段打开后整体平移入 \(Y_k^{\rm big}\)。令
\(\nu_u=P(Y\mid U=u)\)，\(\mu_g=P_n(Y\mid G=g)\)，\(C=\chi(T)\)。由 MR19、MR20 和乘积逐份替换，
\[
 {\rm TV}\left(\sum_u p_u\nu_u^{\otimes m},
               \sum_g p_g^n\mu_g^{\otimes m}\right)\le X^{-\delta}.
\]
在小圆定义 \(c(U)\) 为给 \(U\) 后 \(C\) 的众数。用上式 \(m=2\) 的两份，可得
\[
 P(C\ne c(U))\le\sum_u p_u\nu_u^{\otimes2}(C_1\ne C_2)
           \le X^{-\delta}.
\]
第一步用 \(\sum p_i^2\le\max p_i\)，第二步在大圆混合中用 \(C_1,C_2\) 都能猜 \(G\)。于是把两端分别附上 \(c(U)\) 和 \(G\)，误差仍为 \(X^{-\delta}\)，因为可以先都附上第一份实测的 \(C_1\)。

记 \(\bar\nu_c=P(Y\mid c(U)=c)\)，\(\pi_c=P(c(U)=c)\)。由上述带号比较的 \(m=1\) 情形，\(\pi\) 到 \(p^n_G\) 的 TV 及按 \(\pi\) 平均的 \(\bar\nu_c\) 到 \(\mu_c\) 的 TV 都至多 \(C X^{-\delta}\)，缺号处任补概率核。因 \(m=O(L)\)，逐份换核后有
\[
 {\rm TV}\left(
  \sum_u p_u\delta_{c(u)}\otimes\nu_u^{\otimes m},
  \sum_c\pi_c\delta_c\otimes\bar\nu_c^{\otimes m}\right)
      \le X^{-\delta'}                                             \tag{MR21}
\]
对某个固定 \(\delta'>0\)。保留实得组号这一步使变化后的分母正好是小圆自己的组内边缘。

在 MR21 左端附上 \(U\)。两律的密度比至少为
\[
   p(U\mid c(U))\prod_{\ell=1}^m
         \frac{d\nu_U}{d\bar\nu_{c(U)}}(Y_\ell).
\]
前因子至少 \(c_0/X\)。按左端律，该比的对数大于 1 的概率至多 \(C X^{-\delta'}\)。与 MR13 相同，用 Jensen 和逐号乘积，再选 \(m\)，得
\[
 i(Y:U\mid c(U))=O_{\exp}(1).
\]
大于 \(L+O(1)\) 的一端还可直接用
\(\bar\nu_{c(u)}\ge p(u\mid c(u))\nu_u\)。因为 \(c(U)\) 和 \(C\) 相互可猜，且 \(C\) 是 \(Y\) 的函数，
\[
 i(Y:U\mid C)=i(Y:U\mid c(U))
              +i(Y:c(U)\mid C)-i(C:U\mid c(U))
              =O_{\exp}(1).
\]
右边第二项上端用 \(j(c(U)\mid C)\)，第三项用负尾。最后
\[
 \begin{split}
 i(Y:F\mid C)
 &=i(Y:U\mid C)+i(Y:F\mid U,C)-i(Y:U\mid F,C),\\
 i(Y:F\mid U,C)&=i(Y:F\mid U)-i(C:F\mid U).
 \end{split}
\]
由 MR15 得 \(i(Y:F\mid C)=O_{\exp}(1)\)。把 \(C\) 增为给出它的 \(T\)，再按链式删一项，仍有此界。

特别记下一个不需要镜面的位置条件的结论。对任意在四向留固定余量的 \(Y\)，任意一根轴 \(\beta\)，任意包含在 \(Y\) 中的边长 \(s/8\) 的原立方 \(T\)，有
\[
                  i(Y:U_\beta\mid T)=O_{\exp}(1).                 \tag{MR21a}
\]
确实上面的证明到 \(i(Y:U\mid C)\) 为止完全没有用镜面和时间正带。用该轴自己的 MR19、MR20 和 \(C_\beta=\chi_\beta(T)\) 重复即可，最后删去 \(i(T:U_\beta\mid C_\beta)\) 用负尾。这里四向的 \(G_\beta\)、读法和 \(U_\beta\) 都可以不同。MR21a 条件里交出去的是同一只立方的全部原边。

### 4.2　反侧小盒与自己的小盒

记 \(C^-=\chi(T^-)\)。小圆上 \(P(C\ne C^-)\le X^{-\delta}\)。确实，\(T,T^-\) 两只立方的并在每向都留固定余量，按 CP5 一次比较一层即可送到大圆，累计 \(O(k/X)\)，再用 MR20。这里不送包含四只室的整份场。于是 \(j(C\mid T^-),j(C\mid C^-),j(C^-\mid C)\) 都是 \(O_{\exp}(1)\)。由给 \(F\) 后两半独立，
\[
 i(Y:F\mid T^-)
    = i(C:F\mid T^-)+i(Y:F\mid C)-i(Y:T^-\mid C).
\]
第一项至多 \(j(C\mid T^-)\)。综上有
\[
 \boxed{\begin{split}
 i(Y:F\mid T)&=O_{\exp}(1),\qquad
 i(Y:F\mid B^-)=O_{\exp}(1),\\
 i(Y:B^-)&=j(C^-)+O_{\exp}(1).
 \end{split}}                                                      \tag{MR22}
\]
第二行先写 \(i(Y:T^-)=j(C)-j(C\mid T^-)+i(Y:T^-\mid C)\)，最后一项是 \(i(Y:F\mid C)\) 的链式子项。再用
\(j(C)-j(C^-)=j(C\mid C^-)-j(C^-\mid C)\)。从 \(T^-\) 改为 \(B^-\) 用内部条件独立。\(C^-\) 是证明用的随机变量，不要求能从 \(B^-\) 精确解码。

取 \(Y=T^+\)，得 \(\mathcal V=j(C^-)+O_{\exp}(1)\)。比较 \(T^-\) 的单份边缘与大圆同位置的读数，TV 至多 \(Ck/X\)，大圆再用 MR20。由字母数 \(O(X)\) 和有限字母熵的连续性，\(H(C^-)=H(G)+o(1)\)，故 \(E\mathcal V=F_k+O(1)\)。取 \(Y=D_i,T=P_i\)，从 MR22 删去除 \(M_i,W_i\) 外的记录时，第二行也适用，因为 \(M_i\) 自己含 \(P_i\)。于是
\[
 i(M_i:B^-\mid W_i)=\mathcal V-i(W_i:B^-)+O_{\exp}(1).
\]
MR5 的第二行差是 \(i(D_i:F\mid B^-)\) 的链式子项，由 MR22 控制。这证明了 MR6 的前三行。

### 4.3　拉开两份记录，反侧小盒的比较可到负幂

对于可在所有轴留缝的原边，另有一条直接搬运两份联合律的办法，能把部分 \(O_{\exp}(1)\) 改成均值趋零。下面用
\(\mathcal E(Z)=E(e^{c|Z|}-1)\)，其中 \(c>0\) 取得充分小。说误差满足负幂界，指 \(\mathcal E(Z)\le X^{-\delta}\) 对某些固定 \(c,\delta>0\) 成立。因而 \(E|Z|\le C X^{-\delta}\)。固定项数的和仍有负幂界，取 \(O((1+L)^C)\) 项的绝对值最大值也仍有此界，后者由 \(\exp(c\max |Z_i|)-1\le\sum_i(\exp(c|Z_i|)-1)\) 得到。

在小圆取两份记录 \(A_0,B_0'\)，沿某轴 \(\beta\) 各装入一个闭带，两个空段都至少 \(d/2\)，\(B_0 L^{-1/3}\le d\le1\)。其它三轴中两份合起来分别留有固定正宽空段。若 \(A_0\) 包含一只边长 \(s/8\) 的原立方 \(T\)，则
\[
 \boxed{\quad
 \mathcal E\!\left(i(A_0:B_0'\mid T)\right)
 +\mathcal E\!\left(i(A_0:B_0'\mid\chi_\beta(T))\right)
 \le X^{-\delta}.
 \quad}                                                          \tag{MR22a}
\]
\(\chi_\beta\) 是 MR20 在 \(\beta\) 方向自己的大圆读法。包含 \(T\) 指包含全部原边。条件中与 \(A_0\) 重复的部分按链式去掉。

证明从小圆出发。先在两道空段各插入 \(8s\)，使该轴周期加倍。单次在空段内挑一小段 \(g\in[d/8,d/4]\) 作补弧，保留补弧外全部原边。按当层单位，这一步的核差满足
\[
 \|W_g-W_{g+8}\|_{\rm HS}^2
       =Z(2g)-2Z(2g+8)+Z(2g+16)\le C e^{C/d^3}.
\]
由 #107 的短时界和 CP2，三项中的共同 \(h_r\) 完全消去。保留带宽在固定正紧段，核的 Hilbert–Schmidt 范数至多 \(C\sqrt X\)。与 MR8 后的归一一样，TV 至多 \(C X^{-1/2}e^{C/d^3}\)，取 \(B_0\) 足够大即为负幂。另三轴各加倍一次，因各轴已有固定余量可用 CP5。此后每一层 \(j\) 在两道空段中各插 \(8u_j\)，其余轴各加倍一次，全用 CP5。两处原边各自内部的物理间距丝毫不变。到大圆共付
\[
        C X^{-1/2} e^{C/d^3}+C k/X\le X^{-\delta}.
\]
这一步和 MR18 都按原边记录的 TV 比较。这里两道间隔各新增 \(8(u_n-s)\)，两份各自仍能放在边长 \(32s\) 的盒中。开口由哪一侧经过原坐标零点无关紧要，每次在准备插入空段的补带内整体提升，读数保留原来的坐标次序。

在大圆用沿 \(\beta\) 的 L26 和 Pinsker，按 \(U_{\beta,n}\) 给出两份条件积。再对每一份分别用 MR20 和 CU1 的平移错率，故小圆两份的联合律在 TV 负幂内等于
\[
            \sum_g p_g\,\mu_g(dA_0)\nu_g(dB_0'),
\]
其中 \(\mu_g,\nu_g\) 为大圆给这一轴的 \(G_\beta=g\) 后的两份边缘，\(\mu_g\) 中 \(\chi_\beta(T)\) 按混合权平均以负幂错率猜中 \(g\)。因此给 \(Z=T\) 或 \(Z=\chi_\beta(T)\)，小圆联合律到
\(P(dA_0)\nu_{\chi_\beta(T)}(dB_0')\) 的 TV 为负幂。对 \((Z,B_0')\) 取边缘可再把最后的核换成小圆自己的 \(P(dB_0'\mid Z)\)，代价仍为负幂。

为说明从 TV 回到未截断分数，令 \(D=i(A_0:B_0'\mid Z)\)。若刚才的 TV 至多 \(X^{-\eta}\)，对 \(0<z\le1\) 有 \(P(|D|>z)\le C X^{-\eta}/z\)，对 \(z\ge1\) 有 \(P(|D|>z)\le C X^{-\eta}\)。另一方面
\(D=i(A_0:B_0')-i(Z:B_0')\)，由 MR9 的 \(m=1\)、\(d^{-3}=O(L)\) 和通用负尾有
\(P(|D|>C_1L+z)\le C e^{-c_1z}\)。将积分分在 \(X^{-\eta/2},1,2C_1L\) 三点，取 \(c<\min(c_1/4,\eta/(4C_1))\)，得 MR22a。开口比较和控制大偏差都要用短时迹。任一链式子项也有同类结论。确实其期望不超过总 KL，用 Pinsker 控制小尾，再用上式及其余项的负尾控制远端。

取 \(\beta=t,\ A_0=T^-,\ B_0'=T^+\) 或 \(B_0'=(M_i,W_i)\)。这两种 \(B_0'\) 分别以 \(T^+\) 或 \(P_i\) 猜中 \(C^-\) 到负幂错率。由有限字母惊奇度的两段估计，\(j(C^-\mid B_0')\) 也有负幂界。用
\[
 i(T^-:B_0')=j(C^-)-j(C^-\mid B_0')+i(T^-:B_0'\mid C^-)
\]
得 MR6 的加强版
\[
 \begin{split}
 |E\mathcal V-F_k|&\le X^{-\delta},\\
 \mathcal E\!\left(D_i^0-\mathcal V+i(W_i:B^-)-R_i^{B^-}\right)
                &\le X^{-\delta}.
 \end{split}                                                       \tag{MR22b}
\]
第一行还用 \(H(C^-)=H(G)+O(H_*X^{-\delta})\)，可减小 \(\delta\)。\(F\) 绕满三根空间轴，不在 MR22a 的四向留缝范围内。MR22b 的第二行指定了 \(J=B^-\)。

### 4.4　给全镜面的平均误差随不可见熵缩小

记 \(m_*=\lfloor bL\rfloor\)，取 MR21 允许的同一个 \(b>0\)。有某个 \(\delta>0\)，记
\[
       \eta_k=\frac{(L-F_k)_+}{m_*}+X^{-\delta}.
\]
对 §4.2 的 \(Y,T\) 有
\[
 \max\{I(Y:F\mid T),\,I(Y:F\mid B^-)\}\le\eta_k,\qquad
       0\le E(R_i^{B^-}-R_i^F)\le\eta_k.                          \tag{MR22c}
\]
事实上，记 MR21 的左、右两律为 \(Q_m,\bar Q_m\)。因
\(d\nu_u/d\bar\nu_{c(u)}\le1/p(u\mid c(u))\le C X\)，总密度比不超过 \((C X)^m\)。于是
\[
 \begin{split}
 D_{\rm KL}(Q_m\Vert\bar Q_m)
   &\le [1+m\log(CX)]\,{\rm TV}(Q_m,\bar Q_m),\\
 m I(Y:U\mid c(U))
   &=D_{\rm KL}(Q_m\Vert\bar Q_m)
            + I_{Q_m}(Y_1,\ldots,Y_m:U\mid c(U)).
 \end{split}
\]
第一行在密度比 \(u\ge1\) 用 \(u\log u-u+1\le(u-1)\log u\)，在 \(u\le1\) 用上界 \(1-u\)。第二行在左端混合中再保留 \(U\)，按它给出乘积，分解相对熵。末项至多 \(H(U)-H(c(U))\le L-F_k+O(X^{-\delta'})\)，用 CU1、MR20、\(m=1\) 的带号比较和 \(k/X\) 的误差。取 \(m=m_*\)。从 \(c(U)\) 改为 \(C\)，再从 \(U\) 到 \(F\)，按 §4.1 的链式，期望上端最多多出 \(H(c(U)\mid C)+I(Y:F\mid U)\)。从 \(C\) 改为 \(T\) 不增加期望，改为 \(T^-\) 最多增加 \(H(C\mid T^-)\)。这些均可吸入负幂。最后用 MR5 和 \(I(D_i:F\mid B^-)\)。这一步的系数来自实际可排的份数，未令 \(b\) 任意大。

### 4.5　四室仍在同一份样本上

在前三室取 \(D_i^T=i(M_i:E_i\mid W_i,T_i)\)，第四室取 \(D_4^T=D_4^0\)。直接复核 [FA1、FA5–6](../physical-faces141/README.md) 与 [AC5](../physical-advice142/COVER.md)。在 \(t=\pm a\) 读一枚 FA1 号，在对面平移 8 读 \(V\)。此处的号不必等于上文的 \(U\)。令 \(p_i(v)=P(V=v\mid C_i)\)。给 \(C_i,E_i,V\) 后，\(M_i\) 的真核是 \(K_i\)。乘 \(e^{-D_i^T}\) 后将核换成只依赖 \(C_i\) 的归一密度。因 \(C_{i-1}\subset M_i\cup C_i\)，先积 \(E_i\) 再按 \(p_i\) 积 \(V\)，得到
\[
 E\left[\frac{p_{i-1}(V)}{p_i(V)}e^{-D_i^T}\ \middle|\ C_i\right]\le1.
\]
四项取几何平均用 Hölder。FA1 的错率 \(O(1/X)\) 给 \(p_0(V)\ge1/2\)，且 \(p_4(V)=p(V)\le 3/X_r\)，总例外概率 \(O(1/X)\)。所以
\[
 P\left\{\sum_i D_i^T<\log X_r-\log6-4z\right\}
      \le e^{-z}+O(1/X).
\]
前三室由室内核消去分子，得到
\[
 D_i^T=R_i^F+i(M_i:F\mid W_i,T_i)-i(M_i:T_i\mid W_i,F)
           \le R_i^F+O_{\exp}(1)
\]
用 MR22 的 \(Y_i,T_i\) 及通用负尾。第四室由 MR6 已证的第二行
\(D_4^0=\mathcal V+R_4^F+O_{\exp}(1)\)。由 \(\log X_r=L+o(1)\) 和 MR5，MR6 末行在 \(z\le2L\) 上成立，\(O(1/X)\) 吸入指数尾。对 \(z>2L\) 直接对五项信息密度用负尾，连同有限个 \(J\) 选择一起取并即可。至此 MR6 证完。尤其
\[
 \sum_i I(M_i:E_i\mid W_i,J)\ \ge\ L-F_k-O(1).                   \tag{MR23}
\]
整个论证没有把大圆四个边缘的高概率事件重新拼成小圆事件。

## 5　补回哪一条才可能昂贵

### 5.1　只留下三维内端，按分隔方向拆项

以下全用原边。关于短环版三维读面另见 [OA §3、§8](../physical-orbit146/README.md)。这里直接取
\[
 S_i=\{e\in M_i:\ \text{有含 }e\text{ 的原面还含 }M_i\cup W_i
                       \text{ 之外的边}\}.
\]
给 \(S_i,W_i\) 后，\(M_i\setminus S_i\) 所遇面权不读其余记录，故
\(i(M_i:E_i\mid W_i,J)=i(S_i:E_i\mid W_i,J)\) 精确成立。

\(H_i=C_{i-1}\cap D_i\) 由至多 \(1,3,6,6\) 只闭矩形并成，允许重叠。对每个旧编号 \(j<i\) 选择一根空间轴，在该轴上要求 \(|x_\ell-s_j|_{16}\le r_{i-1}\)，各编号选不同轴，其它条件取 \(D_i\) 和旧时间段。每条 \(H_i\) 边都在其中至少一只矩形内。确实每个编号若有静止坐标照顾则两端共用它，否则两端只能都用唯一变化的坐标。各断口的这些短弧互不交。因 \(H_i\subset M_i\cup W_i\)，在任一所选矩形中，若该边不切向落在任一面上，则所有含它的原面全在该矩形中。因此 \(S_i\) 只在这些矩形的三维边界上。这里用的是**重叠覆盖**，没有要求把这些矩形的全部内部独立重抽。

把 \(E_i\) 上时间端面的所有边先归 \(E_i^0\)。其它边按最小的旧编号 \(j\) 归 \(E_i^j\)，要求某端点 \(d_j(x)>r_i\)。这由 MR1 和侧面至少一个端点不在 \(C_i\) 保证。先按 \(E_i^0,E_i^1,\ldots,E_i^{i-1}\) 展开链式。时间项取
\((A,B,C)=(S_i,E_i^0,W_i)\)。每个 \(j\ge1\) 的项再将 \(S_i\) 按上述可同时照顾两端的最小空间坐标 \(\ell\) 分成至多三组 \(S_{j,\ell}\)，按 \(\ell\) 展开链式。取
\[
 A=S_{j,\ell},\qquad B=E_i^j,\qquad
 C=W_i\cup\bigcup_{a'<j}E_i^{a'}\cup\bigcup_{\ell'<\ell}S_{j,\ell'} .
\]
忽略空项。用 \(p\in\mathcal P_i\) 编号，\(\mathcal P=\bigcup_i\mathcal P_i\) 采用互不重复的编号。于是
\[
 R_i^J=\sum_{p\in\mathcal P_i} i(A_p:B_p\mid C_p,J),\qquad
     |\mathcal P|\le4+3(0+1+2+3)=22 .
\]
每项有一根轴 \(\beta\) 的圆距函数 \(v=|t|_{16}\) 或 \(v=|x_\ell-s_j|_{16}\)，对边用中点取值。\(v(A)\le r_{i-1}\)，\(v(B)\ge r_i-O(1/b_{\rm lat})\)。这些支撑都在 \(D_i\) 中。

### 5.2　挖条后的上端

取 \(B_0 L^{-1/3}\le d\le d_0=1/64\)，其中 \(B_0\) 固定充分大。在 \(r_{i-1}\) 到 \(r_i\) 中间一半的区间中，预先选取 \(q\asymp 1/d\) 个互不相交的宽 \(d\) 窗，端点间可另隔 \(d\)。对其中一窗 \([a',a'+d]\)，把 \(C=C_p\) 依 \(v\) 分成左段 \(C_-\)、窗内 \(Z=Z_{p,h}\)、右段 \(C_+\)，\(1\le h\le q\)。记 \(C'=C\setminus Z\)。这些条都在有限张三维面上，且
\[
 |Z_{p,h}|\le C_0(d\, b_{\rm lat}^3+b_{\rm lat}^2).
\]
确实，固定 \(\beta\) 坐标的面要么位于旧端点、当前端点，要么属于其它空间断口，距离所取窗有固定余量。其余面至少有一个自由坐标受窗限。窗取绝对距离，包含两侧相应的带。

\(A,C_-\) 与 \(B,C_+\) 沿 \(\beta\) 落在两条带内，空弧都至少 \(d/2\)。在足够细相容格上这包括从中点回到两个端点的损失。由 MR16 对两大记录的估计，先展开左侧 \(C_-,A\)，再展开右侧 \(C_+,B\)，丢去其余项用负尾，得
\[
        i(A:B\mid C',F)\le C d^{-3}+O_{\exp}(1).
\]
若 \(\beta=t\) 可去掉 \(Cd^{-3}\)。对 \(H=C'\) 或 \(C\) 都有
\[
 i(A:B\mid H,B^-)-i(A:B\mid H,F)
     =i(A:F\mid H,B^-)-i(A:F\mid H,B,B^-)=O_{\exp}(1).
\]
等式用 \((A,B,H)\perp B^-\mid F\)，右边两项是 \(i(D_i:F\mid B^-)\) 的链式子项，故界由 MR22 得到。第一种粗界因而也能转到给 \(B^-\) 的试验。

**改用分隔方向自己的号，去掉 \(d^{-3}\)。** \(T^-\) 在每个所选窗的某一侧完整落下。时间窗上它在远侧。空间窗的中心是 \(s_j\)，\(T^-\) 的对应坐标中心要么是 \(s_j\)，要么相隔至少 4，半宽只有 \(1/16\)。即使最小的窗内端也大于 \(1/16\)。把 \(T^-\) 加到所在侧的记录中，仍有两处至少 \(d/2\) 的空弧。对分隔轴 \(\beta\) 使用 AX4，给 \(U_\beta\) 后这两大记录的条件互信息至多 \(C X^{-1/3}\)。按两侧各自的条件记录在前、\(A,B\) 在后的顺序展开，非负期望给
\[
 I(A:B\mid C',T^-,U_\beta)\le C X^{-1/3}.
\]
其密度为 \(O_{\exp}(1)\)，因为两大记录给号后的密度在 MR14 的 \(\beta=x\) 情形已有此界，删去其它链式项只用负尾。

另一方面 \(D_i\cup T^-\) 在每根轴都有固定空弧，故 MR21a 可把 \(Y\) 取为该并、\(T\) 取为 \(T^-\)。于是 \(i(A:U_\beta\mid C',T^-)\) 作为链式子项有一致指数尾。用
\[
 i(A:B\mid C',T^-)
   = i(A:B\mid C',T^-,U_\beta)
       +i(A:U_\beta\mid C',T^-)-i(A:U_\beta\mid B,C',T^-),
\]
右端末项用负尾。先把 \(T^-\) 换成 \(B^-\)，再用上一段的镜面比较，得到
\[
 \boxed{\quad
       i(A:B\mid C',J)=O_{\exp}(1),\qquad J=F,\ B^- .
 \quad}                                                           \tag{MR24}
\]
对反侧小盒，进一步有
\[
          \mathcal E\!\left(i(A:B\mid C',B^-)\right)
                    \le X^{-\delta}.                              \tag{MR24a}
\]
用 MR22a，\(T=T^-\) 连同它所在侧的全部记录取为 \(A_0\)，对侧的全部记录取为 \(B_0'\)。\(D_i\cup T^-\) 在横向各有固定空弧。具体地，在分解之前就有
\[
       \mathcal E\!\left(i((A,C_-):(B,C_+)\mid B^-)\right)
                              \le X^{-\delta}.
\]
先按 MR22a 给 \(T^-\)，因两大记录都在它的外部，再用室外条件独立精确换成 \(B^-\)。大记录的左右两侧可分别保留任意预定子记录，也可各自按任意顺序分成固定项数应用链式，任一所得信息密度仍有负幂界。特别把 \(A,C_-\) 与 \(B,C_+\) 各按条件记录在前展开即得 MR24a。这个上端只针对删条后仍然给出的真实条件记录。没有把带间的无条件小信息直接当成给整堵墙后的小信息。

另由 MR22c 和 MR24 前的差式，将 \(\delta\) 减小后
\[
       I(A:B\mid C',F)\le\eta_k.                                \tag{MR24b}
\]
即使给全镜面，在 \(L-F_k=o(L)\) 时单个预选切口的余项也趋零。

### 5.3　真正的补条分数和同时判据

在每一项、每一窗、每一种 \(J\) 上，用 \(P\) 的真边缘定义
\[
 \begin{split}
 \Psi_{p,h}^J
  &=\log\frac{p(Z\mid A,B,C',J)\,p(Z\mid C',J)}
                 {p(Z\mid A,C',J)\,p(Z\mid B,C',J)}\\
  &=i(A:B\mid C,J)-i(A:B\mid C',J),\\
 \Psi_p&=\min_{1\le h\le q,\ J\in\{F,B^-\}}\Psi_{p,h}^J .
 \end{split}                                                       \tag{MR25}
\]
第二行由 Bayes 精确成立，\(Z\) 为空取零。它只测补回这一条所改变的交互信息，可以为负。对固定 \(p\)，各项补回后的完整分数在两种 \(J\) 间只差 \(O_{\exp}(1)\)。挖条后的分数用 MR24 和负尾，对两种 \(J\) 和 \(q\) 个窗取并。然后用 MR6 得
\[
 \boxed{\begin{split}
 \left|D_i^0-\mathcal V+i(W_i:B^-)
             -\sum_{p\in\mathcal P_i}\Psi_p\right|
       &\le C\log(2q)+O_{\exp}(1),\\
 P\left\{\mathcal V+\sum_{p\in\mathcal P}\Psi_p
               <L-C\log(2q)-z\right\}&\le C e^{-cz}.
 \end{split}}                                                      \tag{MR26}
\]
证明第二行时对 \(R_i^F\) 直接用上述完整分数与 \(\Psi_p\) 的比较，避免重复计入 \(\mathcal V\)。

**只读三维原边，有更精确的上端。** 固定 \(J=B^-\)，令 \(\Psi_p^-=\min_h\Psi_{p,h}^{B^-}\)。在所有候选位置事前定义分母，看样本后再取最小值。由 MR24a，\(q=O(L^{1/3})\) 个余项的绝对值最大值仍满足负幂界。结合 MR6、MR22b 即得
\[
 \boxed{\begin{split}
 \mathcal E\!\left(D_i^0-\mathcal V+i(W_i:B^-)
                 -\sum_{p\in\mathcal P_i}\Psi_p^-\right)&\le X^{-\delta},\\
 P\left\{\mathcal V+\sum_{p\in\mathcal P}\Psi_p^-<L-z\right\}
                 &\le C e^{-cz},\\
 \sum_p E\Psi_p^-&\ge L-F_k-O(1).
 \end{split}}                                                     \tag{MR26a}
\]
此时全部报告只需 \(B^\pm\)、\(S_i\) 和各只 \(\partial D_i\)，不必实际测量绕满的 \(F\)。第一行甚至可以让每一项根据同一份样本任意择窗。

若两种 \(J\) 都让实得场选择，MR26 首行左端的期望另有上端
\[
                 C\left(\sqrt{q\eta_k}+q\eta_k\right).            \tag{MR26b}
\]
证明用任一信息密度 \(D\) 满足
\(E\min(D^2,|D|)\le C E(e^{-D}-1+D)\le C E D\)。
挖条后的每项用 MR24a–b，完整项在两种 \(J\) 间的差写成 MR24 前的两个信息密度，各自期望至多 \(\eta_k\)。对这 \(O(q)\) 项，\(\min(D^2,|D|)\) 的最大值不超过和。分别在最大绝对值不超过一和大于一时用 Cauchy 和一阶矩，再用 MR22b 即得。故 \(L-F_k=o(L^{2/3})\) 时两种条件全放开择窗也只损失 \(o(1)\) 的平均绝对误差。

取期望还有
\[
 \begin{split}
 I(M_i:E_i\mid W_i)
  &=E\mathcal V-I(W_i:B^-)
       +\sum_{p\in\mathcal P_i}E\Psi_p+O(\log(2q)),\\
 \sum_p E\Psi_p&\ge L-F_k-C\log(2q).
 \end{split}                                                       \tag{MR27}
\]
若把 \(E\Psi_p\) 换为 \(\min_{h,J}E\Psi_{p,h}^J\)，两式中 \(O(\log(2q))\) 均可换为 \(O(1)\)。事实上每个挖条后的期望非负且一致有界，换 \(J\) 的差也有界。即使 \(d=B_0 L^{-1/3}\)，事前按期望挑窗仍只损失常数。

例如，若 \(F_k\le(1-\epsilon)L\) 且 \(\epsilon>0\) 固定，取 \(d=B_0 L^{-1/3}\)。由 \(\mathcal V\) 的通用负尾和 MR6，\(E(\mathcal V)_+\le (1-\epsilon)L+O(1)\)。按 Markov，\(\mathcal V\le(1-\epsilon/2)L\) 有仅依赖 \(\epsilon\) 的正概率下端。MR26 取 \(z=\epsilon L/16\)，\(C\log(2q)\le\epsilon L/16\) 后，至少有一项 \(p\) 使
\[
 P\left\{\Psi_{p,h}^J\ge\epsilon L/88\
          \text{对所有 }1\le h\le q,\ J=F,B^-\right\}\ge c_\epsilon>0.
                                                                    \tag{MR28}
\]
从至多 22 个位置取并即可选出这个事前位置，允许它依层和 \(k\) 变化。对同一项，\(q\asymp L^{1/3}\) 条互不相交。MR28 指每条单独拿掉时都会损失信息。把 \(q\) 条都拿掉的总损失并不由此下界为 \(qL\)。

## 6　按先前结果继续读边时的预测检验

MR24 还有一个用途。每一步只交出有限个字母，可以按已经读出的结果决定下一步读哪几条原边。下式计入实际的选址历史，不按最坏情形把所有可能路径相加。

### 6.1　两侧分别读到任意精度

固定一项及一窗，写 \(X_0=(A,C_-),\ Y_0=(B,C_+)\)，\(J=F\) 或 \(B^-\)。MR24 的证明取 \(A,B\) 为这两份大记录、\(C'\) 为空，给
\[
                 i(X_0:Y_0\mid J)=O_{\exp}(1).                    \tag{MR29}
\]
允许给 \(J\) 附上独立公开随机数。从 \(C=C_p\) 产生有限轮记录 \(\Pi=(D_1,\ldots,D_m)\)。这里 \(D_\ell\) 暂指一个字母，与前面矩形室区分。它是 \(J\)、先前记录、\(C\) 内某组原边 \(S_\ell\) 的函数。\(S_\ell\) 和字母数上端 \(a_\ell\) 必须只由 \(J\) 及先前记录确定。可停止后补单字母。位置本身若另传信息，也须作为字母计费。对窗口 \(h\)，当 \(S_\ell\) 既不含于 \(C_-\) 又不含于 \(C_+\) 时收费 \(\log a_\ell\)。这包含读到窗内边或同时读两侧的情形。总费用记 \(w_h\)。

有与轮数、字母数和算法无关的上端
\[
 i(A:B\mid\Pi,J)
       \le i(X_0:Y_0\mid J)+w_h+O_{\exp}(1).                      \tag{MR30}
\]
为证明，令 \(H_\ell=(J,D_{<\ell})\)，省略实得字母的参数，用
\(p,p_X,p_Y,p_{XY}\) 表示给 \(H_\ell\) 后分别再给空集、\(X_0\)、\(Y_0\)、两者的字母概率。每轮给出字母后，\(i(X_0:Y_0\mid H_\ell)\) 到下一轮的改变量是
\(\log(p_{XY}p/(p_Xp_Y))\)。只读左侧时等于 \(\log(p/p_Y)\)，只读右侧时等于 \(\log(p/p_X)\)。空读任选一侧。收费时用 \(p_{XY}\le1\) 上取
\[
       \log a_\ell+\log\frac1{a_\ell p_X}+\log\frac p{p_Y}.
\]
把所有轮次取到的 \(X\) 分母因子相乘，不出现时取 1。给 \(X_0,H_\ell\)，每一因子的期望至多一，因为在 \(p_X>0\) 上分别求和 \(p\) 或 \(1/a_\ell\)。对 \(Y\) 分母因子同理。分类和字母数只用已公开历史，两个积各自期望至多一。于是两项对数之和有一致指数上尾。望远镜求和，最后由 \(X_0,Y_0\) 各自删记录，用固定次负尾，证 MR30。只要一轮仅依赖一侧与公开历史，就算两侧反复交替读取，也不需为这一轮另付 \(\log a_\ell\)。

按 \(q\) 个窗口平均，记 \(\bar w_p=q^{-1}\sum_h w_h\)，
\(\sigma_j=\max_{e\in S_j}v(e)-\min_{e\in S_j}v(e)\)，空读取零。任一步只可能在碰到这个闭区间的窗口上被收费。故
\[
 \boxed{\qquad
 i(A_p:B_p\mid\Pi_p,J)\le\bar w_p+O_{\exp}(1),\qquad
 \bar w_p\le C\sum_j(d+\sigma_j)\log a_j .
 \qquad}                                                         \tag{MR31}
\]
第一式将 MR29–30 的正误差平均，用指数函数的凸性控制某个固定小指数的矩，**不付** \(\log q\)。第二式用至多 \(C(1+\sigma_j/d)\) 个窗碰到该区间。这里 \(\sigma_j\) 按各自所用的圆距坐标算，可以比真实支撑直径小。

### 6.2　真分子和任意预测核

每项选一套上述读法，\(J\) 可按室预选。给 \(B_p,\Pi_p,J\) 后，用任意归一核 \(Q_p\) 预测 \(A_p\)。以 Haar 为底，记
\[
 \Lambda_p=\log\frac{p(A_p\mid B_p,C_p,J)}
                          {Q_p(A_p\mid B_p,\Pi_p,J)} .
\]
可取有密度的核。若另有奇异部分，分母用绝对连续部分的密度，零分母付无穷。由于 \(\Pi_p\) 是 \(C_p,J\) 的函数，在实得分母为正处略去 \(p\) 下标有
\[
 i(A:B\mid C,J)=\Lambda+
       \log\frac{Q(A\mid B,\Pi,J)}{p(A\mid B,\Pi,J)}
        +i(A:B\mid\Pi,J)-i(A:C\mid\Pi,J).
\]
右边第二项的指数期望至多一，末项用负尾。分母为零处直接用 \(\Lambda_p=+\infty\) 的上端。结合 MR6 和 MR31 得
\[
 \boxed{\begin{split}
 P\left\{\mathcal V+\sum_p(\Lambda_p+\bar w_p)<L-z\right\}
     &\le C e^{-cz},\\
 \sum_p\left[E\,D_{\rm KL}\big(P(A_p\mid B_p,C_p,J)
                   \Vert Q_p(\cdot\mid B_p,\Pi_p,J)\big)
                  +E\bar w_p\right]&\ge L-F_k-O(1).
 \end{split}}                                                      \tag{MR32}
\]
第一式是同一原圆的合并检验。若用公开随机数，固定其任一预选值也成立。几个室的读法可共享独立公开随机数，核无需彼此相容。

若 \(F_k\le(1-\epsilon)L\)，取 \(d=B_0 L^{-1/3}\) 且每轮 \(\sigma_j\le C_0 d\)。在总平均 KL 为 \(o(L)\) 时，
\[
               \sum_{p,j}E\log a_{p,j}\ \ge\ c_\epsilon L^{4/3}.  \tag{MR33}
\]
甚至只要求各项给定真输入后，预测律到真分子的平均 TV 趋零，也有 MR33。确实在真输入边缘后接 \(Q_p\)，事件 \(\{\Lambda_p>z\}\) 的概率至多 \(e^{-z}\)，故在真律上此概率至多 \(e^{-z}\) 加平均 TV。令 \(z=\epsilon L/(8\cdot22)\)，同时用 MR28 前 \(\mathcal V\le(1-\epsilon/2)L\) 的正概率和 MR32 首式，得到 \(\sum_p\bar w_p\ge\epsilon L/4\) 以正概率成立。再用 MR31。

这里预测的是按 §5.1 逐项展开的真分子。\(C_p\) 除了 \(W_i\)，可能还含先前侧面或内端的原边。读法可在这些边中逐次选址。MR33 对所列各项分别计费，共用读数时至多有固定 22 次重复。它没有只向 \(W_i\) 单独索取这么多位，也没有禁止读一次横跨整个几何的高跨度字母。与 [SP §3–5](../physical-split145/README.md) 的多室模拟检验相比，MR32 允许逐项的条件预测失败，并用真实的条件对数损失明确计费。

## 7　适用范围、反查和复算

**分清三种输入。** MR4、MR5、MR6a、MR6c–f、MR6h、MR6j–k 的有限格匹配、分箱和交换恒等式或上界只用相容原格上的正 Wilson 权和镜面对称。它们本身并不迫使条件费用大或小。MR14–16 用普通 S1 高秩列，可以保留两根绕满轴，无须先把两条带沿斜方向投进一个开半圆。[WV1–4](../physical-weave125/README.md) 在其允许的较窄几何给更小的 TV 或 KL，不能把这里的常数费用解读成那里的负幂精度。MR22a 要求沿一根轴留两处指定间隙、其它三轴有共同固定余量，并在所选可用尺度对一侧真实小立方或其读法条件化。MR24a 和 MR26a 用的是反侧小立方的边界。比较对象有一张绕满片时，直接沿横向拉开两份记录的证明就不能使用。

**补条余项仍可能很大。** 取 \(q\) 个独立均匀三元字母 \(Z_1,\ldots,Z_q\)，再取独立均匀 \(A\)。令 \(A+B+\sum_h Z_h\) 模三的结果为一枚独立噪声，三个值的概率为 \(8/10,1/10,1/10\)。给全体字母后 \(i(A:B\mid Z_1,\ldots,Z_q)\) 的指数取 \(12/5\) 或 \(3/10\)。少给任何一枚，指数恒为一。故每条的补回分数与完整分数相同，有两种符号。这个有限表只查 MR25 的方向和重复计费的界限，没有实现真实 Wilson 的局域面权与热迹。要由 MR26a 排除有固定隐藏比例的分支，仍须把实际原面权用到补回一条的上端。若 \(F_k\) 几乎等于 \(L\)，还需检验读到的部分，例如[真实单片谱](../physical-visible145/README.md)。

**物理对照。** 具体模型的量和限序沿用 [CU §10](../physical-cuts130/README.md)。

* 紧 \(U(1)\) 的单色和三色独立 Wilson 对照，在固定物理盒先细化、裸系数 \(B\log(1/a_{\rm lat})\)、\(B>8\) 时，平坦角能造成原片高秩，但 \((1,4,8,32)\) 上实磁模给 \(K(2)/\sqrt{K(1)K(3)}\) 一个严格小于一的上端。该例不满足所用普通 S1。单面振幅和反射本身没有提供非阿贝尔的独有增益。
* 含电磁通量的三色自由 Maxwell，时长 \(t=\rho x\)，固定 \(\rho>0\) 与第三边 \(Z\)。沿长轴传播的最低非零波数给横极化光子 \(E_\gamma=2\pi/x\)。方盒 \(x=Y\to\infty\) 时 \(YE_\gamma=2\pi\)，保留通量有 \(X\asymp x^3\)。先固定 \(Y,Z\) 再令 \(x\to\infty\)，则 \(YE_\gamma\to0\)，\(X\) 有界。两种纵模限序都有 \(xE_\gamma=2\pi\)。四轴同比、固定形状放大时 \(X\) 又不随尺度改变。MR8–10 的长圆只是同一有限物理前缀中的比较，不能用其中一个长盒极限替换上游同比历史。
* 四维共形窗口若在同比形状上有有限正的归零热表极限，就没有从该表得到 \(X\to\infty\) 的理由。这里没有证明 Banks–Zaks 或热边界 \(\mathcal N=4\) 的红外动力学、零模可积性或原相性质。超迹也不提供本文的正条件核。
* 固定物理厚度 \(Z_c=1/T_c\) 下的三维 Ising 型解禁闭临界满足 \(Z_c/u_n\to0\)。它不在所用四向共同放大的正紧形状中。没有给出跨过该临界点的统一混合上端。

本页没有证明普通 S1、指定相的单尺度 \(32\) 门槛、排除全部高秩解法或四维正质量隙。

**复算。** 在项目根目录运行

    python3 -I -B math_tools/handoffs/2026-12-15/physical-reflect147/check.py

[脚本](check.py) 只用标准库，所有比较使用整数和分数。

1. 长 12 的二态正权圆枚举 4096 份构形，逐点核对正反侧的似然比、开桥和两种外部条件的链式。长 8 的三态圆枚举 6561 份构形，对一、二、三箱分别检查反侧匹配、二阶矩和分箱余量。再用长 10 的二态圆核对 1024 份原构形的两种实测墙权重、512 个同墙状态和两种内区交换。另按两根墙边的四种归侧方法检查 MR6j–r，原作用差和内部交换求和共做 32768 次逐点比较。单位四元数八元子群检查 4096 个树规坐标、4096 对换接面和 5184 个有序乘积的 Walsh 系数，含两种非零符号。
2. 四组真实矩形的有限自旋迹交换两轴，另用三态正矩阵检查 81 个端点四元组及 MR11。四个非等权隐号、最多四份记录，核对 1360 个带权字串的乘积界、Jensen、带组分解以及 MR22c 的熵链式在取对数以前的等式。十六节点插值检查五个二进层。另在受扰动的联合表上核对 MR22a 由混合换回自身条件积的 TV 支配。
3. 周期 256 步的四室，按端点和阈值的比较结果合并为 237069 类，代表 68719476736 个室与有向正边的组合。检查旧编号共用坐标、侧墙、时间端面和 22 项分隔，另用更细网格核对条窗与固定坐标面及反侧立方的相对位置。
4. 上述三元噪声表取五条，2187 个状态逐项核对 MR25 的两种符号。对两处开口各检查 128 个自适应样本，五轮中累计字母数乘积取 \(1,2,4,8,16\)，两侧分别检查条件乘积期望及 MR32 的预测恒等式。

各项都是有限代数和几何反查。多数尺度的选择、裸格上的一致常数和先后限由正文证明，未以有限枚举代替。
