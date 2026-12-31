# 只用一只真实八段圆的独立上端

本页给 [PRODUCTS (22)](PRODUCTS.md) 右端的第二条证明，且可作为首选证明。固定有理空间 \(u\mathbf a\)，时间单位取 \(u\)，用 [RECTANGLE](RECTANGLE.md) 的整除选择，另令 \(8/L_0\) 也是正整数的倒数。\(G\) 先取紧连通。只用第 89–91 轮的纸面输入、[OPEN (57)](../physical-irfork105/OPEN.md)、[TWIST](../physical-irfork105/TWIST.md) 和原格本身的多段乘法。**本页不调用**第 105 轮物理多段稿的长圆回传 (18)、(19)，也不用矩阵算子极限。

设 \(n=\ell^{A_0+o(1)},\ \ell=\log H,\ H=\log(1/u),\ \epsilon^{-1}\sim\sqrt{c_G H}\)。\(\mathcal P\) 泛指 \(\ell\) 的固定幂上端，可随处增大。每个 \(H\) 后取顶层 \(N\) 充分大，\(Q\) 为一单位首值归一转移。按 PRODUCTS §1 取实际路径上的带读数及 \(C_y\)，此处只需时间宽度 \(O(\ell^8)\) 个中间格步的带，足以覆盖 R91 的局部段隙核，且读锥长度 \(a_N\) 相对单位为 \(\ell^{8-A_0+o(1)}\)。\(A_0\) 预先取得足够大，使 \(a_N(1+\log H)\) 除以一单位步数后趋零。读带以空间片为中面，读数反射下中心片不变，\(C_{\theta y}=C_y^*\) 由原单步标签反射重排给出。等价地，对每段的种子只作共同核的变量代换，见 [原核输入 (P7)](../../2026-12-12/physical-rg83/INPUT.md) 和 [CELLS §1](../../2026-12-12/physical-rg83/CELLS.md)。所有实际插入只看中心片。

保留 PRODUCTS (24) 的向量 \(F\) 和标签 \(D_f,N_*\)，空间平均除以 \(S=\prod_i(n a_i)\)，分别记相应真算子 \(R_f,R_*\)。八段真空归一迹为 \(B_8=\operatorname{Tr}Q^8\)。要重证的两条估计是
\[
       \|R_*\|\le1-c_*,\qquad
       \left\|\iint e^{|F(y)-F(z)|_\infty/\epsilon}C_y C_z\,dy\,dz
                                  \right\|\le C_* .                \tag{37}
\]
一旦有这两条，直接应用 PRODUCTS §§4–5。那些步骤只使用实际正核，适用于任意段数，最后的 \(-4\log\lambda_\nu\) 在这里换成 \(-\log\lambda_\nu\)。

## 1　远离中心的单段

对实际八段圆，以相距四单位的两条带作观测，联合密度的逐点平方根记为 \(H_{\rm obs}\)。有
\[
 \sqrt{B_8}\|H_{\rm obs}\|\le1+o(1),\qquad
 \sqrt{B_8}\|1_{N_*}H_{\rm obs}1_{N_*}\|\le1-c_0
                                                                \tag{38}
\]
对某个固定 \(c_0>0\)。第一式用 [MOMENTS (M1)–(M2)](../../2026-12-13/physical-renorm91/MOMENTS.md) 和 [MULTI (E17)](../../2026-12-13/physical-renorm91/MULTI.md) 的点态支配，矩形形状用 [RECTANGULAR (E3)、(E5)](../../2026-12-13/physical-renorm91/RECTANGULAR.md) 和 (T1)。第二式在同样的辅助长格偶次矩里按 TWIST §2–3 留一张真实圈指示。只要全体面 \(q\le\epsilon(L_0 n)^5\)，同一张空间片的各基点绕圈，经树搬运后与根圈相差 \(O(\epsilon\mathcal P)\)，填充 \(O(n^2)\) 张面即可。若三条根圈都在各自中心元的小邻域，则 \(F\) 在相应 \(D_f\) 内。连通群上 \(C=\ker\operatorname{Ad}=Z(G)\) 有限，故 \(N_*\) 在此域迫使至少一个空间伴随角离零有固定正下端。矩形的严格真空代价用 [PRODUCTS (28)](PRODUCTS.md) 或直接在 (E4) 的 Fourier 和保留六个坐标单位向量。式 (38) 的误差在乘 \(\sqrt{B_8}\) 后仍趋零，因为坏子密度质量小于每一固定负幂。

若 \(\|R_*\|\to1\) 沿某子列成立，按自伴和逐核正性可取 \(u_*\ge0\)、\(\|u_*\|_2=1\)，使 \(\langle u_*,R_*u_*\rangle\to1\)。从 \(0\le R_*\le Q\) 的**逐核**顺序及 \(0\preceq Q\preceq I\) 得
\[
   \langle u_*,(I-Q^4)u_*\rangle
             \le4\langle u_*,(I-Q)u_*\rangle=o(1).
\]
因此可用 OPEN (57)，半圆取 \(Q^4\)，原短弧为每段的中心读锥。以 \(u_*\) 两端加权的短弧读数次概率记为 \(\mu\)。因为整段开链的中心短弧与直接用 \(u_*\) 加端权的短弧总变差 \(o(1)\)，有 \(\mu(N_*)\to1\)。令 \(\psi\) 为带密度的非负平方根，\(\|\psi\|\le1,\ \|1_{N_*^c}\psi\|=o(1)\)。将 OPEN 的亲和度投影到带后按 (38) 估得
\[
 1-o(1)\le\sqrt{B_8}\langle\psi,H_{\rm obs}\psi\rangle
     \le 1-c_0+(1+o(1))(2\|1_{N_*^c}\psi\|+\|1_{N_*^c}\psi\|^2),
\]
矛盾。这证明 (37) 第一式。这里使用整核的第一份范数上端避免小尾在 \(\sqrt{B_8}\) 下放大。仅靠 OPEN (59) 的周期概率下端不足以直接得到此结论。

## 2　同一张空间片上的两个统计量

令 \(\mathscr X=G^3/G\)，赋予同时共轭轨道的最大弦距 \(d_{\rm orb}\)。除 \(F\) 外，需要一份只读一张片的可测估计 \(\Psi\in\mathscr X\)，它不依赖未知的四维图号。以下补足 [ORBIT §3](../../2026-12-13/physical-renorm91/ORBIT.md) 在换图时的这一点。写
\[
 \mathfrak p(\mathbf g,Y)=[(\exp Y_i\,g_i)_{1\le i\le3}]\in\mathscr X
\]
为四维图的空间背景。给定任一 [SLICE (L2)](../../2026-12-13/physical-renorm91/SLICE.md) 图内参数 \(Y\)，记 \(l=1+C(Y)/\epsilon\)，以 (L10) 的**上界高斯**在横向变量 \(Z_{\rm e}\) 上计算。记 \(\mathcal B\) 为 (L2) 的多项式球。对每一指定时间片 \(t\) 和任意 \(v\ge1\)，将证
\[
 \Pr_Y\left(\mathcal B\ \cap\
 \left\{
 \begin{array}{l}
 d_{\rm orb}(\Psi(t),\mathfrak p)> C\epsilon(l+v)\\
 \text{或}\quad |F(t)-\Phi(\mathfrak p)|_\infty>C\epsilon(l+v)
 \end{array}\right\}\right)\le C e^{-c v^2}.                       \tag{39}
\]
在右式的 \(\Phi\) 只需按任一代表计算。按 (L10) 积分时还保留 \(e^{-c(l-1)^2}\)，两者不可混同。

### 2.1　任意确定性权的片协方差

在固定四维图的横向高斯下，任何一张片的空间边协方差满足
\[
                 \|\operatorname{Cov}(Z_{\rm e}|_t)\|
                                  \le C\epsilon^2 n .               \tag{40}
\]
范数用计数内积。按 (O5) 的证明，每个保留的底频率块剥去 \(\epsilon^2\) 后，协方差上端为 \(C(|p_*|^{-2}+y_0^C)\)，\(y_0=2+\log b_m\)。时间限制时每个空间波数块至多有上端
\[
       \frac C{8n}\sum_{j\text{ 保留}}
           \big[| (p_s,(2\pi j+\theta_4)/(8n)) |_{\mathbb T^4}^{-2}
                    +y_0^C\big]\le C'n .
\]
所有保留的四维模有 \(c_g/n\) 的下端，非首个时间模还有 \(c|j|/n\) 的下端。有限底色分块可取统一常数。故对于任意给定 \(Y\) 后确定的有界边系数 \(b_e\)，
\[
              \frac nS\sum_{e\text{ 在片上}}\langle b_e,Z_{{\rm e},e}\rangle
\]
方差至多 \(C\epsilon^2\)。特别允许各点使用不同的确定性正交旋转。

在 \(B(Y)\) 上，同方向的各空间轴圈都精确为 \(\exp Y_i g_i\)，因 \(Y_i\) 与 \(g_i\) 交换。\(F\) 的一阶导对每条边的系数至多 \(C n/S\)，每个二阶项的总余量在 \(\mathcal B\) 上是 \(O(\epsilon^2\mathcal P)=o(\epsilon)\)。点规变可消去。用 (40) 及有限个实高斯尾即可得到 (39) 对 \(F\) 的部分。

### 2.2　按一张真实片选空间图

预先只对交换空间三元组取有限个空间图，中心记为 \(b=(b_1,b_2,b_3)\)，\(H_b=C_G(b)\)，\(\mathfrak h_b=\operatorname{Lie}H_b\)。用 SLICE §1 的三元组法向小图。每图在较大半径先验证微分和唯一性，另用带固定余量的小半径覆盖，必要时对法向管按轨道距离再缩小。按真实片的三条根轴圈落在哪个小邻域，取第一个合格图。没有合格图时固定输出任意值。球 \(\mathcal B\) 上实际根圈到 \(\mathfrak p\) 的轨道距为 \(O(\epsilon\mathcal P)=o(1)\)，故所选图必能容纳 \(\mathfrak p\) 的稍大法向坐标。当同一 \(Y\) 可选不止一个图时，以下按每个可能的图分别估计后求和，图的总数固定。

选中 \(b\) 后，在所有表示
\[
 U^{\rm sp}=\omega\cdot(\exp W\,B^{\rm sp}(b,z)),\quad
 z\in\mathfrak h_b^3,\quad |z|\le\delta_b,\quad
 \|W\|_2\le\epsilon n^{b_0}
\]
中取使 \(n|\bar W|\) 最小的一个，其中
\(\bar W_i=S^{-1}\sum_x\operatorname{proj}_{\mathfrak h_b}W_i(x)\)。
\(b_0\) 固定足够大。输出 \(\Psi=[(\exp z_i b_i)_i]\)。紧参数域的可测选择可按 ORBIT §3 的闭覆盖细分，失败时固定任取。若同一空间片已有一份候选 \((z,W)\)，按 (O4) 的两表示比较，
\[
             d_{\rm orb}(\Psi,[(\exp z_i b_i)_i])
                        \le C n|\bar W|+O(\epsilon^2\mathcal P).     \tag{41}
\]
复核此处不需 \(W\) 在横向子空间中。由根圈及法向投影，两表示间的规变除去同一个 \(H_b\) 元后在整片上一致为 \(\exp\phi_x\)，\(\|\phi\|\le\epsilon\mathcal P\)。可在 \(H_b\) 内再微调使 \(\phi_x\) 的 \(\mathfrak h_b\) 平均为零。展开两表示，规变线性差分投影平均为零，因为 \(\operatorname{Ad}b_i\) 固定 \(\mathfrak h_b\) 且 \(e^{\operatorname{ad}z_i/(na_i)}\) 保持这一子空间。常值项的相对对数在 \(\mathfrak h_b\)，模长至少为相应坐标差的 \(c/n\) 倍。用极小性后即得 (41)。

### 2.3　跨空间图构造一份候选

在固定的四维图和 \(Y\) 下，空间背景 \(\mathbf h=(\exp Y_i g_i)_i\) 的群交换子至多 \(C\epsilon l\)。对上述任一可能选中的 \(b\)，用三元组法向坐标，给 \(\mathbf h\) 取一次固定共同共轭使
\[
       h_i=\exp w_i\exp z_i b_i,\qquad
       z\in\mathfrak h_b^3,\quad |z|\le\delta_b,\qquad
       |w|+C(z)\le C\epsilon l .
\]
这里把共同共轭包含在 \(h_i\) 的记号内。所有选择在给定 \(Y\) 后确定，不随横向高斯变动。即使只有某些横向取值会选中 \(b\)，估计也在整个未条件的高斯上进行。

将原空间背景与 \(B^{\rm sp}(b,z)\) 分别沿同一无绕回树规约，在根作上述共轭后对齐，再撤去后一树规。两背景的每张空间面距单位至多 \(C\epsilon l/n^2\)。树规后不跨缝的每条内边，沿坐标序插入末步只需至多 \(Cn\) 次交换，故两者差至多 \(C\epsilon l/n\)。跨缝边沿横向移至根轴圈需要 \(O(n)\) 步，每步至多付两个内边差及面差，再加根圈原有误差，合计至多 \(C\epsilon l\)。跨缝边只有 \(O(n^2)\) 条。撤去后一树规不改逐边距离。因此，若对齐后的第一背景相对第二背景的左对数写为 \(D_e\)，则
\[
          \|D\|_\infty\le C\epsilon l,\qquad
               \frac nS\sum_e|D_e|\le C\epsilon l .
\]
以同一对齐规变处理图内样本，点 Haar 可并回。得到一份候选
\[
        W_e=\operatorname{Ad}\omega_e^0 Z_{{\rm e},e}
                              +D_e+O(\epsilon^2\mathcal P)
\]
其中 \(\omega_e^0\) 只读 \(Y\) 和固定空间图。球 \(\mathcal B\) 上这份候选在 \(b_0\) 足够大时合法，因为 \(l\le 1+n^b\)。由 (40)，\(n\bar W\) 的随机线性部分每个坐标方差至多 \(C\epsilon^2\)。再加上 \(w\) 的确定性误差，用 (41) 即证 (39)。这一步避免了让一张片暗中读取共同时间扭转或真实四维图号。

## 3　每一箱的真实记录上端

在紧空间 \(\mathscr X\) 取极大 \(\epsilon\) 分离网 \(x_a\)，按最近点分箱 \(I_a\)，直径至多 \(2\epsilon\)。对任意 \(r\ge1\)，某一网点半径 \(r\epsilon\) 内至多 \(C(1+r)^{3D}\) 个网点。可将所有代表共轭到同一个 \(G^3\) 球中，代表间距仍至少 \(\epsilon\)，用光滑体积的球打包估计即可。总网点数 \(O(\epsilon^{-3D})\)。

在同一八段真圆上，指定任意两张所读中心片 \(t,t'\) 和一对相邻读片 \(s_1,s_2\)。令 \(0\le s\le n^{9/2}\)。有
\[
 \begin{split}
 B_8\Pr\{\,\Psi(t)\in I_a,\ \Psi(t')\in I_b,\ 
               |F(s_1)-F(s_2)|_\infty\ge s\epsilon\,\}
 \le{}& C e^{-c(s^2+d_{\rm orb}(x_a,x_b)^2/\epsilon^2)}
           + e^{-c n^{10}/y_0^C}.
 \end{split}                                                      \tag{42}
\]
允许其中某些时间片相同。证明先在原矩形应用 [MULTI (E17)](../../2026-12-13/physical-renorm91/MULTI.md) 及该页 §2 的具体异常尾。受限真实律由同形状的显式辅助权乘 \(1+o(1)\) 支配，余项至多右边第二项，包含 \(B_8\) 的多项式后仍成立。详见 [RECTANGLE §2 第 2 项](RECTANGLE.md)。用 (L10) 在各固定图上不加权分解，横向积分保持高斯。固定形状的 (L9)、(E3)、(T1) 给 \(B_8/\mathcal M(\epsilon)\le C\)。这里用的是与 [TRANSFER (2)](TRANSFER.md) 方向相反的比较，(L9) 是双侧，固定形状下 \(U_0\asymp C(Y)^2\)，改常数只需 (L8) 的稳定性。

把 \(1+C(Y)/\epsilon\) 及 (39) 中有限个高斯线性统计量除以 \(\epsilon\) 后的绝对值合取最大，按整数壳 \(L\ge1\) 分组。用密度中的一半背景指数或 (39) 的线性高斯尾，每壳可提出 \(C e^{-cL^2}\)。其余条件迫使
\[
   C(Y)\le C\epsilon L,\qquad
   d_{\rm orb}(\mathfrak p,x_a)\le C\epsilon L,\qquad
   s+d_{\rm orb}(x_a,x_b)/\epsilon\le C L .
\]
用 [ORBIT (O3) 及 §2](../../2026-12-13/physical-renorm91/ORBIT.md) 的空间稳定子加强式，第一、二个条件的参数体积至多 \(C(\epsilon L)^{3k}\)。它与 (L10) 的 \(\epsilon^{-3k}\) 抵消，只余 \(L^{3k}\)。对 \(L\) 求和，得 (42)。此处不能把 \(H_b\) 和四维图的共同稳定子等同。

## 4　八段相乘消去箱数

令
\[
 W_{s,a}=\iint 1_{\{\Psi(y)\in I_a,\ |F(y)-F(z)|_\infty\ge s\epsilon\}}
                                      C_y C_z\,dy\,dz,\qquad
 W_s=\sum_a W_{s,a}.
\]
这里 \(\Psi(y)\) 表示对 \(y\) 中心片的估计。各单箱算子不必自伴。由于 \(\Psi,F\) 在反射下不变，展开
\[
      \|W_{s,a}W_{s,b}^*\|_2^2
       =\operatorname{Tr}(W_{s,a}W_{s,b}^* W_{s,b}W_{s,a}^*)
\]
恰得到一次真实八段记录乘 \(B_8\)。其事件至少指定了一对箱号与一对增量。交换伴随位置后 \(\|W_{s,a}^*W_{s,b}\|_2^2\) 同样成立。原核与读锥独立种子的组合按完整原路径的乘积积分计算，八个中心片都属于同一份实际中间格。故 (42) 同时控制这两个 Hilbert–Schmidt 平方。

记 \(c_{ab}\) 为 \(\|W_{s,a}W_{s,b}^*\|^{1/2}\) 和 \(\|W_{s,a}^*W_{s,b}\|^{1/2}\) 的较大者。由 (42) 取四次根并按网点打包求和，
\[
      \sup_a\sum_b c_{ab}\le C e^{-c s^2}
                       \qquad(0\le s\le n^{9/2}).
\]
异常尾的四次根乘全网点数仍小于 \(e^{-c n^9}\)。以 Cotlar–Stein 的有限和估计，得 \(\|W_s\|\le C e^{-c s^2}\)。为清楚起见，展开 \((W_sW_s^*)^m\) 的每个长 \(2m\) 词，分别按位置 \((1,2),(3,4),\ldots\) 和 \((2,3),(4,5),\ldots\) 配对估范数，后一组端点用 \(\|W_{s,a}\|\le1\)。取几何平均给 \(\prod_{i=1}^{2m-1}c_{a_i a_{i+1}}\)。求和后至多为网点数乘最大行和的 \(2m-1\) 次幂。固定有限格先取 \(2m\) 次根并令 \(m\to\infty\)，网点数消失。这里不再调用任何长圆场律。

对 \(s\ge n^{9/2}\)，可通过八段记录或四段记录作一次平方迹上端。用 [RECTANGLE §2 第 3 项](RECTANGLE.md) 的逐面见证移回原方格，得 \(\|W_s\|\le e^{-3s}\)。在真算子上按 \(e^s ds\) 积分，证明 (37) 第二式。

## 5　结论与必要性

将 (37) 代入 [PRODUCTS §§4–5](PRODUCTS.md)，得到 (22) 及其每个固定有理矩形版本。对上端只在固定形状的原格圆上用了有限次比较，极小混合概率来自实际转移正核的压制。与第一条证明相比，本页另需一个不读四维图号的空间估计，以及四个单箱算子给出的真实八段记录。若删去分箱就直接对 \(\|W_s\|_2\) 求界，\(B_8\) 的因子通常仍在，统一指数矩也就失去依据。
