# 两个旁观短周期上的原边分部核查

沿 [Second](../physical-liftclock306/Second.md) 的记号，原律、三路、固定横距及预定性不变。以下逐项核查 E5–25 的替代证明。用 [Projection](../physical-sequence305/Projection.md) 的小盒估计、[Support §3](../physical-liftclock306/Support.md) 的稀疏支撑计数及 [Mirror M2](Mirror.md) 的换序。不需要 E2、E12 或整周伴随集中。

## 结论和尺度

设纵轴为 \(x\)，借道轴为 \(y\)，旁观坐标为 \(v\in\mathbb Z^2\)。两旁观周长为 \(M_1,M_2\ge n\)，只要求
\[
 \varepsilon=\beta^{-1/2},\quad n\to\infty,\quad n\le\varepsilon^{-1/8},\quad
 1\ll g\le n^{1/6},\quad
 R=\lfloor g(\varepsilon n^2)^{-1/3}\rfloor .
\]
在大盒证明内令纵、借道两周期均超过 \(20R+100+2(h+h')\)。接回短段时另取 \(N/\beta\to\infty\)。截断 \(\chi\) 关于 \(v\mapsto-v\) 偶。对每个整数 \(n\le L\le R\)，把 E3–24 的局部半径换成 \(L\)，有
\[
 \boxed{\quad
 \|E[H_L\,\beta v_0\mid\mathcal E_L]\|_p
 \le C_p\left(\frac1{L^3n^2}+\frac{\varepsilon}{n}\right).
 \quad}                                                        \tag{1}
\]
其中 \(H_L=\operatorname{Ad} W_{[-4L,0)}\)，\(\mathcal E_L\) 读时间距超过 \(3L\) 的原边。\(O_p\) 均在原 Wilson 概率的固定阶 \(L^p\) 中，条件投影只用收缩性。特别地，末投影除以 \(\varepsilon\) 为 \(O_p(g^{-3}+n^{-1})\)。以下频繁使用
\[
 R/n\to\infty,\qquad \varepsilon L^3\le g^3/n^2\le n^{-3/2},
 \qquad T=(Ln)^{-1},\qquad B_L=1+n^{-2}\log(2L).
 \tag{2}
\]
不能假设 \(B_L=O(1)\)。但 \(B_L/L\le C/n\) 对整段成立。

## 原场、平滑及散度

E5、E6 和 E10–11 的原证明逐提升成立。E6 还给 \(|\nabla_x u_j|\le C r^{-4-j}\)，由同一差分乘积法则。E5 中 \(\|d\xi\|_p\le C_p\)，因为 \(\varepsilon L^2=o(1)\)。

E7 中每片同一原边的重数至多 \(C(L/n)^2\)，故 \(\|\bar c\|_2^2\le C(L/n)^2L^{-5}\)。原迹估计中的整圆复制只对同一片权作一次，噪声按原边计。于是对 \(|t|\le 1/T\) 有
\[
 \log E e^{t\sum h_{c_j}}\le C+C(t^2 T^2+|t|\varepsilon L).
\]
同侧核小参数条件 \(|t|\varepsilon L\|\bar c\|_1\lesssim\varepsilon/T=o(1)\) 亦成立，常数倍放大无妨。由 (2)，换框和用 \(d\xi\) 代 \(F\) 的两项合计相对 \(T\) 至多 \(C\varepsilon L^2/T\le C n^{-1/2}\)。故 \(\|b_j\|_p\le C_p L^{-j}T\)。这里重新核了大盒的参数，不把 P1 的原半径限制带到大盒。

令 \(\mathcal W=M_1\mathbb Z\times M_2\mathbb Z\)，\(w\) 也表示相应四维旁观位移。E9 的积分等式照旧，散度满足
\[
             \|D_j^\alpha\|_p\le C_p\varepsilon L^{3-j}/n^2,
                         \quad j=0,1.                           \tag{3}
\]
确实，正向插色只在 \(x,y\) 两向。唯有树路逆读同一原边 \(U\) 时可能贡献散度。对 \(x\) 边须 \(x<0,y=0\)，对 \(y\) 边须 \(y<0\)，两者都须 \(v=w\in\mathcal W\)。树路为 \(K U^{-1} C_w\)，其中 \(K,C_w\) 不读 \(U\)，\(C_w=A B\) 是共同基点的两段完整旁观绕圈。记 \(b=\operatorname{Ad}_{U K^{-1}}e_\alpha\)，\(P_w=\operatorname{Ad}_{C_w^{-1}}\)。插色向量去掉权后是 \(P_w b\)。方向 \(U\mapsto e^{t f}U\) 给导数 \(2P_w(f\times b)\)。对三色取迹即
\[
     -2\operatorname{tr}(P_w[b]_\times),\qquad [b]_\times f=b\times f.
\]
零绕项严格为零。\(w,-w\) 权相同，\(b\) 相同。反向项为 \(P_{-w}=\operatorname{Ad}_{BA}\)，而 \(P_w^{\mathsf T}=\operatorname{Ad}_{AB}\)。交换两段扫过 \(|w_1w_2|\) 张小面，含重数，故
\[
     \|P_{-w}-P_w^{\mathsf T}\|_p\le C_p\varepsilon |w_1w_2|.
\]
对称部分与 \([b]_\times\) 缩并为零。以两自由坐标同时上控两种边，对每个 \(w\ne0\) 有
\[
 |w|^2\sum_{x,y}(1+|x|+|y|+|w|)^{-3-j}\le C |w|^{1-j}.
\]
只出现 \(O((L/n)^2)\) 个非零绕数，得 (3)。特别 \(D_1=o_{L^p}(1)\)。这是原概率下的矩界，不能直接宣称逐场的两个矩阵互逆。

## 插色与相邻差分

记 \(z=(x,y,v)\)，\(a=1+|x|+|y|\)。对 \(k>2\) 有
\[
 \sum_{w\in\mathcal W}(a+|v+w|)^{-k}\le C_k(a^{-k}+n^{-2}a^{2-k}).
 \tag{4}
\]
逐二幂环用间距 \(n\) 即得。对 \(v=0\) 去掉零项后还可用 \(C_k n^{-k}\)。据此有 \(A^\#_j\le C\)，任一 \(x,y\) 直段和至多 \(CB_L\)，\(j=1\) 时至多常数。两个旁观方向的插色恒零。故 \(\|\Gamma_{0,z}\|\le C B_L\)，\(\|\Gamma_{1,z}\|\le C\)。E15 的四元数等式给
\[
 \varepsilon Z_0^\alpha\xi_e=\Lambda_{0,e}e_\alpha+O_p(\varepsilon r B_L),
 \qquad d\Lambda_0=dA_0 .                                      \tag{5}
\]

对 \(j=0\) 暂略下标。用 \(\sum_{t:0\to y}\) 表示从零到 \(y\) 的有向边和，负向取相反号。因为旁观段不插色，
\[
 \begin{aligned}
 \Lambda_x(z)&=A_x(z)-A_x(x,0,0)
       -\sum_{t:0\to y}\Delta_x A_y(x,t,0),\qquad
       \Delta_x f(x)=f(x+1)-f(x),\\
 \Lambda_y(z)&=A_y(z)-A_y(x,y,0),\qquad \Lambda_v(z)=0 .
 \end{aligned}                                                     \tag{6}
\]
\(\Delta_x\) 作用到权时，绝对和由 (4) 的 \(k=4\) 逐 \(t\) 相加至多 \(C/(1+|x|)\)。作用到 \(P\) 时，E13 和 E5 逐项付 \(O_p(\varepsilon L)\)，再用直段和。故
\[
 \|\Lambda_{0,e}\|_p\le C_p((1+|x|)^{-1}+\varepsilon L B_L).
                                                                  \tag{7}
\]
这已经能给定性结论。E21 前两类的二幂壳 \(r\asymp t\) 权为 \(O(t^{-4})\)，乘第一项后逐壳上端为 \(C\log(2t)/t\)，尾和一致可小。第二项付 \(O_p(\varepsilon L B_L\log(2L))\)。在固定内壳去掉非零移格只损失 \(O_t(n^{-3})\)，余下用 E19。

## 一次矩、前缀及三次式

E19 的小盒半径取 \(\lfloor n/128\rfloor\)，按 Support §3 可用 P1。旧树路单根原边至多读 \(C(1+L/n)\) 次，前缀单边读数有界。小盒向量场的绝对权和 \(O(n)\)，故测试系数导数乘 \(\varepsilon\) 后付 \(O(\varepsilon(n+L))\)。连同 E5 的 \(d\xi-F\) 和局部边界、作用误差，
\[
 \|E[H_{\ell m}(d\xi)_p^\alpha\mid\mathcal E_L]\|_q\le C_q\mu,
 \qquad \|E[H_{\ell m}\xi_e^\alpha\mid\mathcal E_L]\|_q\le C_q r\mu,
 \qquad \mu=n^{-2}+\varepsilon L^2\lesssim n^{-2}.                \tag{8}
\]
第二式用提升树圈的线性 Stokes。旧树路允许重复。

前缀按 E18 先平滑小分母，再冻结当前树框架，在读到的原边插色。由 (4) 和前缀仅沿有限条固定偏移时间直线，
\[
 |Z_0^\alpha H|\le C B_L,\qquad
 Z_1^\alpha H=H D_\alpha^{\rm pre}+O_p(n^{-3}+\varepsilon L),
 \qquad |Z_1^\alpha H|+|D_\alpha^{\rm pre}|\le C .              \tag{9}
\]
这里 \(D_\alpha^{\rm pre}\) 确定有界，因 \(j=1\) 非零移格的总费用
\(C\sum_{w\ne0}\sum_x (1+|x|+|w|)^{-4}\le C n^{-3}\)，其余在当前框架将每步未微分因子换成一，共付 \(O_p(\varepsilon L)\)。这一步只对 \(Z_1 H\) 需要确定主项。

固定邻域的 \(A_j,\Gamma_j\) 去掉非零移格只付 \(O(n^{-3-j})\)，直接由 (4) 和有限树路得出。E15 的微分式在这里为确定标量乘插入色加 \(O_p(n^{-3-j}+\varepsilon)\)。故 E20 对任一有界系数的固定三次式有 \(O_q(n^{-2})\) 上端。逐项看，分部一个 \(X_j\) 后，边界至多 \(O_q(T)\)，二次和余项至多 \(O_q(\varepsilon L^2+\varepsilon^2L^4)\)，散度及前缀导数至多 \(O_q(\varepsilon(1+B_L))\)，其余两个因子的导数用上述微分式及 (8)。

## E21 和 E22 的统一求和

E21 对 \(X_0\) 分部。除 \(H_{\ell m}\varepsilon Z_0^\alpha Q_1^\gamma\) 外，各项合计
\[
 O_q\big(LT+\varepsilon L^3+\varepsilon^2L^5+
             \varepsilon L(B_L+1)\big)=O_q(n^{-1})
\]
由 (2)、(3)、(9) 及 E10 得。余项可按下面更细的壳和定量处理。

对 \(r=1+|z_p|_\infty\)，记 \(a=1+|x|+|y|\)，\(b=1+|x|\)。邻接边改变坐标一格不影响下述常数。按 (4)–(6) 和 E16，
\[
 \begin{aligned}
 \|\varepsilon Z_0^\alpha\xi_e\|_q
    &\le C_q\big(b^{-3}+n^{-2}b^{-1}+\varepsilon L B_L\big),\\
 \varepsilon Z_0^\alpha(d\xi)_p
    &=\sum_w (du_0)(p+w)P_{z_p,w}e_\alpha+O_q(\varepsilon L B_L),\\
 \sum_w |du_0(p+w)|&\le C(a^{-4}+n^{-2}a^{-2}).
 \end{aligned}                                                    \tag{10}
\]
首行保留 (4) 的两项，差分权沿 \(y\) 求和后也为同一上端。次行由 \(d\Lambda_0=dA_0\) 和 E13 得出，统一换框费 \(O_q(\varepsilon L)\)。对 \(r\le n/8\)，首行左侧去掉范数后的向量还可写成
\[
         \lambda_e^{(0)}e_\alpha+O_q(n^{-3}+\varepsilon L B_L),
     \qquad |\lambda_e^{(0)}|\le C b^{-3},
\]
其中 \(\lambda^{(0)}\) 是 (6) 中仅保留 \(w=0\) 的确定标量。非零移格在该内区离原点至少 \(c|w|\)，两根端点权各付 \(O(n^{-3})\)，沿 \(y\) 的差分权则付 \(O(n\cdot n^{-4})\)。同区次行主项去掉 \(w\ne0\) 付 \(O(n^{-4})\)。

* 导数落在 \(q_p\) 或 \(L_{p,e}\) 上。配对的 \(\xi\) 或 \(d\xi\) 用 E5 后总权分别为 \(C|du_1|r\) 或 \(C|u_1|\)，均至多 \(Cr^{-4}\)。与 (10) 首行前两项相乘，在 \(r\asymp t\) 二幂壳，先对 \(x\) 求和，所得上端
\[
                C t^{-1}(1+n^{-2}\log(2t)).                     \tag{11}
\]
这是因为每个 \(x\) 至多有 \(Ct^3\) 个其余坐标。外区 \(t\gtrsim n\) 之和为 \(O(1/n)\)。内区确定项用 (8)，按 (11) 付 \(O_q(\mu)\)。内区非零移格及全域误差另付 \(O_q(n^{-3}\log(2n)+\varepsilon L B_L\log(2L))\)。
* 导数落在 \(d\xi\) 上。配对的 \(L_{p,e}\) 后总权 \(C|u_1|r\le Cr^{-3}\)。乘 (10) 末行后同样得到 (11)，此时先对 \(x,y\) 求和，剩余至多 \(Ct^2\) 个旁观坐标。这也直接证明了 E22 的绝对和一致有界，外区仍付 \(O(1/n)\)。内区零移格用 (8)，其余误差是 \(O_q(n^{-4}n+\varepsilon L^2 B_L)\)。

由 (2) 上述各误差均为 \(O_q(1/n)\)。所以 E21 的左端为 \(O_q(1/n)\)。全程无 \(n^{-a}\log L\) 单独需要趋零的项。

另一种核对 E22 的方式是按移格卷积。令 \(\langle z\rangle=1+|z|_\infty\)。则
\[
 \sum_{z\in\mathbb Z^4}\langle z\rangle^{-3}
              \langle z+w\rangle^{-4}
 \le C\langle w\rangle^{-3}\log(2+|w|).
\]
分别在 \(|z|\le |w|/2\)、\(|z+w|\le|w|/2\)、其余 \(|z|\le 2|w|\) 和更远处求和即得。对非零二维移格求和仅为 \(O(n^{-3}\log(2n))\)。

## E17、E23、E24

固定 \(\rho_0\) 面的旁观坐标为零。E16 在 \(j=1\) 的非零移格换框费是 \(C_q\varepsilon\sum_{w\ne0}|w|^{-3}\le C_q\varepsilon n^{-3}\)。每个 \((du_1)_{xy}(p+w)\) 对 \(w\mapsto-w\) 偶，包括截断带。按 (3) 中两段换序的同一计算，此处另有共同前缀共轭，故
\[
 \left\|\operatorname{skew}\sum_p\rho_0(p)(d A_1)_p\right\|_q
       \le C_q\varepsilon\sum_{w\ne0}|w|^{-5}|w|^2
       \le C_q\varepsilon n^{-3}.                              \tag{12}
\]
这只替代 E17 的反对称部分，已足以做 E23 的叉积收缩。固定邻域的四元数求导保留 \(\Lambda_1\) 整项，下一项是 \(\varepsilon\) 乘 \(\xi\) 的确定线性式，另付 \(O_q(\varepsilon n^{-4}+\varepsilon^2)\)。这里仅在下一项去掉非零移格。利用 (8)、(9)、(12)、(3) 和 E21，第一次分部的余项为 \(O_q(\varepsilon/n)\)，含 \(\varepsilon^2L^3\) 的 E10 余项。

第二次对 \(X_0\) 分部。除 \(b_0\times b_1\) 和 \(\varepsilon Z_0 b_1\) 外，合计至多
\[
 C_q (T/L)\{\varepsilon L^2+\varepsilon^2L^4+
                    \varepsilon(1+B_L)\}\le C'_q\varepsilon/n.
\]
由 (5) 和 \(\|d^*\psi_1\|_1\le CL^{-2}\)，微分余项付 \(O_q(\varepsilon B_L/L)\)。\(\Gamma\) 项因 \(d^*\psi_1\) 闭而精确消去。剩余矩阵直接取模，E24 改为
\[
 \left\|\sum_e(d^*\psi_1)(e)A_{0,e}\right\|
       \le C L^{-6}(L/n)^2\|u_0\|_1
       \le C L^{-3}n^{-2}=C T^2/L .
\]
第一步只在 \(d^*\psi_1\) 支撑上按原边重数求和。\(b_0\times b_1\) 也付 \(O_q(T^2/L)\)。最后真实归一中点的一阶修正由 E20 再付 \(O_q(\varepsilon n^{-2}+\varepsilon^2)\)，得到 (1)。

## 按滞后取半径

在 Support §3 的短段中保留从 \(-10R\) 开始的临时前缀，仍记向量 \(F_a\)。对 \(0\le j\le 4R\) 有
\[
 \|E[F_a\mid\mathcal P_{a-j}]\|_p\le C_p
 \begin{cases}
 (1+j)^{-5}+\varepsilon,& j<4n,\\
 n^{-2}(1+j)^{-3}+\varepsilon/n,&4n\le j\le4R .
 \end{cases}                                                    \tag{13}
\]
首行用 Projection 半径 \(\min(\lfloor j/4\rfloor,\lfloor n/128\rfloor)\)，小半径直接用单步矩。这段半径与 \(j\) 同阶。次行用 (1) 取 \(L=\lfloor j/4\rfloor\)。两行都先投影到 \(a-4L\) 的历史，取出更早的共同前缀，再用塔性质。末投影为 \(o_{L^p}(\varepsilon)\)。

粗用 \(C_p((1+j)^{-3}+\varepsilon)\) 已足以做 E25 后的滞后和与二幂分列，因 \(R\varepsilon=o(1)\)。支撑为 \(t\) 时每个滞后每方向至多 \(t\) 对，分列总费用 \(O_p(\sqrt t)\)。末投影共付 \(t\,o(\varepsilon)=o_{A_0}(\sqrt t)\)。因此 [Sparse SP2](../physical-sequence305/Sparse.md) 可照 Support §3–4 接回。纵长与 \(\beta\) 之比有界时保留原固定段证明。本核查以那些文献的固定盒极限、单面矩及迹比较为输入，没有重新证明它们。

## 逐场边界与有限复核

[逐场反例](Pointwise.md) 表明 (3) 一般不能换成全场统一的小量。这里散度推导的 \(P_w\) 只在旁观绕圈的共同基点读。E13 和 (10) 的 \(P_{z,w}\) 保留原定义，在旁观坐标为零时还包含共同前缀的共轭。

执行 `python3 -IB wind.py`。以有理数核验 360 对散度换序，其中 140 对的和非零。另核验 1,764 个树路差分与 289 个逐场反例的奇偶组合。这些有限代数检查不代替原律积分和渐近证明。
