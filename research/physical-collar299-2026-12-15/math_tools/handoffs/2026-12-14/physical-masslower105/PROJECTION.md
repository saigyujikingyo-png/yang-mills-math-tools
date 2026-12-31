# 用多个热时长分辨原局部作用

沿用 [LOCAL (8)–(13)](LOCAL.md) 的同一个原格、裸位移和单顶点。以下 \(d_G=\dim_{\mathbb R}G\)，\(D\) 仍为三时长的 \(\chi^2\) 读数。固定一组互异有理数 \(\mathcal T\subset(1,\infty)\)，写
\[
     G_{tv}=\langle R_t,R_v\rangle,\qquad C_t=\langle R_t,\Psi\rangle,
     \qquad I_{\mathcal T}=C^\top G^{-1}C.                           \tag{16}
\]
本页在物理表上以 \(C_t=-(t-1)\partial_x H_t/t\) 为准。先给出原局部作用的读法，再给对全部尺度的上端和热端的精确值。

## 1　先取局部响应的弱极限

物理表在 \(x\) 的每个固定紧段上实解析。这里需要的只是普通矩形的射线。沿每根轴复化，保持其余轴实，真热迹的模由实部所在的普通配分控制。紧段稍扩后普通实配分有一致上界和正下界。逐轴 Chebyshev 展开的多指标系数模至多 \(Cq^{-\max j_i}\)，\(q>1\)，故在更小的共用椭圆内联合解析，见 [PROFILE §3](../../2026-12-12/physical-audit84/PROFILE.md)。对数在实紧段上可局部取支。

令 \(K_t\) 为时间 \(tu/2\) 的首根归一迹，
\(\omega_i=u E_i(u,u,u)/2,\ p_i=e^{-\omega_i}/K_1\)。在按 \(p_i\) 取样的能量表中赋予
\[
       f_t(\omega)=e^{-(t-1)\omega}K_1/K_t-1 .
\]
它们的 Gram 阵正是 (16)。各项的频数非负，若某线性组合方差为零，则一组互异的衰减指数在全部能量上等于常数。按 [第 91 轮短时迹](../../2026-12-13/physical-renorm91/UNIFORM.md) 能量支撑无界。令能量趋于无穷，先消去常数，再从衰减最慢者开始逐项消去，得正定性。紧段上最小特征值有正下端，有限格中最终也正定。

原格的 \(C_t\) 可由 [LOCAL (9)](LOCAL.md) 的一星作用差直接读，满足
\[
 C_t(x)=\lim_{\delta\downarrow0}\lim_{\rm orig}
           \frac1{2\delta}\int_{x-\delta}^{x+\delta}
                  c_G nV(\mathbb E_t L-\mathbb E_1 L)\,dy .          \tag{17}
\]
式中位移随 \(y\) 为 \(-c_Gy\)，先按原限序用两个端点的热熵，再取导数。也可用 (11) 的力。无需假定每个未平均的裸格导数有极限。

在 \(2\in\mathcal T\) 时，令
\[
       E_{\mathcal T,w}=D-2C_2/w+I_{\mathcal T}/w^2\ge0.
\]
该式是 \(\|f_2-\sum_{t\in\mathcal T}(G^{-1}C)_t f_t/w\|^2\)。于是 [LOCAL (13)–(15)](LOCAL.md) 全部可在**实表**直接用 \(I_{\mathcal T}, E_{\mathcal T,w}\)，不再需要外部的下极限。特别 (15) 用
\(\mathcal A(Y)=\int_0^Y w(E_{\mathcal T,w}-\eta D)_+\,dx\)
即足够。对 \(\mathcal T=\{2\}\)，这只用一组真实作用斜率和三个普通配分，剩余量为
\[
               E_{\{2\},w}=D(1-C_2/(wD))^2.                        \tag{18}
\]
两张原片上 \(\Psi\) 向 \(\operatorname{span}(R_t)\) 正交投影时同样减小平方误差，但 (17) 是先对**一次**读数取平均。一般不能用它表示未平均的二次量的极限。相反对任意非负光滑紧支撑 \(\varphi\)，有
\[
 \underline{\lim}\int\varphi I_{\rm raw}\,dx
                    \ \ge\ \int\varphi I_{\mathcal T}\,dx ,          \tag{19}
\]
其中 \(I_{\rm raw}\) 是 (10)。对任意光滑实系数向量 \(v(x)\)，有限格上用
\(I_{\rm raw}\ge 2v^\top C_{\rm raw}-v^\top G_{\rm raw}v\)，再由 (9) 分部积分及热熵紧段收敛取极限，最后用 \(v=G^{-1}C\)。故这些多时长响应也给出实际局部作用对径相关的下界。

## 2　任意物理大小的共同上端

写 \(I_*=\sup_{\mathcal T} I_{\mathcal T}\)，集合只走有限有理时间。上确界可按一列递增集合取。置
\[
  H=\log X,\quad b_-=b(x-\log2),\quad
  B=K_{1/2}/K_1,\quad a=\min(1,4D),\quad
  z=2\log(B/a),\quad \epsilon=\sqrt{XD}.
\]
则有
\[
 \boxed{\quad
 \sqrt{I_*}\le
    7\{\log(1+\epsilon)+2\sqrt D+\sqrt{a(z^2+4z+8)}\}
                    +6\min(H,8b_-). \quad}                         \tag{20}
\]
其中 \(\log B\le27 H(x-\log2)\)，\(b_-\) 可代 [CUBE (1)](CUBE.md) 的上端。这里上控的是所有普通时长可以共同分辨的作用读数，(20) 没有给原对径 \(I_{\rm raw}\) 的反向上端。

证明。对固定物理空间 \(u^3\) 用 [同序号 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md) 逐根变化，左端 \(u/2\)。记
\(g(v)=v u^2[P(\infty,v,u,u)-P(\infty,\infty,u,u)]\)。
用凸性估计 \(g\) 的两侧局部斜率，单轴有
\[
  \limsup_{\Delta\to0}
  \frac{|E_i(u e^\Delta,u,u)-E_i(u,u,u)|}{|\Delta|}
     \le 2E_i+4[g(u/2)-g(u)] .
\]
因为 (R2) 同时控制 \(E_i+g(u/2)-g\) 的上下比率，几何倍率的一阶系数为 2，单独 \(g\) 项的局部变动至多 \(2[g(u/2)-g(u)]\)。对另两轴依次用同一比较并按连续性取极限。又 (X1) 给 \(u[g(u/2)-g(u)]\le\log K_1\le H\)，而 \(u g(u/2)\le8 b_-\) 由压力单调。故各有序 \(\omega_i\) 局部 Lipschitz，几乎处处
\[
               |\omega_i'|\le7\omega_i+6\min(H,8b_-).              \tag{21}
\]
每个紧段内的同一比较及更短时刻的迹上端保证可逐项作一次弱微分。按 (9) 得
\[
       C_t=-\left\langle f_t,\omega_i'\right\rangle_{p}.
\]
确实 \(\partial_x\log K_t=-t\mathbb E_t\omega_i'\)，代入热熵的导数即可。于是 \(\sqrt{I_*}\le\|\omega_i'\|_{L^2(p)}\) 几乎处处。事实上在所有根可微处，相等根的导数相同，因为有序差在该点取极小值。整数 \(t\ge2\) 的 \(f_t\) 已张成中心化的全部能量函数的稠密子空间，对 \(e^{-\omega}\in[0,1]\) 用多项式逼近即可。因此精确有 \(I_*=\operatorname{Var}_p(\omega_i')\) 几乎处处。

按 [CUBE (2)](CUBE.md) 有 \(y_i=k e^{-\omega_i}\)、\(\mathbb E_p(y_i-1)^2=D\)。在 \(y_i\ge1/2\) 用
\(\omega_i\le\log(1+\epsilon)+2|y_i-1|\)。其余部分的概率至多 \(a\)，且
\(\Pr_p(\omega>s)\le B e^{-s/2}\)。以 \(2s\,ds\) 对 \(\min(a,B e^{-s/2})\) 积分，得 \(a(z^2+4z+8)\)。与 (21) 合并即得 (20)。每个有限 \(\mathcal T\) 的左端连续，先从几乎处处推广到每个点，再取上确界。估计 \(B\) 时在时间 \(u/4\) 将空间从 \((u/2)^3\) 逐轴伸到 \(u^3\)，三次 (X2) 各付 3。

## 3　实际热端的有限组响应

为避免与上节的二阶熵混淆，写 \(h=\log(1/u)\to\infty\)。沿同一张原表令 \(d=d_G\)，\(s=3d/2\)，\(\chi=\mathbf1_{d=3}\)。
对每个固定有理 \(t>1\)，
\[
 C_t=\frac{t-1}{t}
       \left[\frac{d}{2h}+
       \frac{\chi}{(t-1)h}
        \left(\frac{t}{\log h-r_1}-\frac1{\log h-r_t}\right)
                     +O_t(h^{-1-\gamma_t})\right]                  \tag{22}
\]
有某个 \(\gamma_t>0\)，\(r_t\) 是 [短盒稿 (52)](../physical-curvature104/README.md) 在形状 \((t/2,1,1,1)\) 的常数。
这一步采用 [原群折叠 (53)](../physical-bend104/FOLD.md)、[回传 (54)–(60)](../physical-bend104/RETURN.md) 及该稿所列的 [解析束和强度积分 (F8)–(F17)](../physical-firstaudit104/README.md) 的纸面前提。具体是在两个固定有理形状取共同整分母，用原群折叠的体积倒数，线性泛函改为
\(Lz=(tz_1-z_t)/(t-1)\)。仍有 \(L V=0\)，所以方体归一、各层场无关标量和 (F15) 的 \(\xi_A\) 项全消。现在 \(L1=1\)，(F15) 中的 \((d/2)\log B\) 需保留。按 (F10) 与 (F18) 的一阶乘积法则，给出 (22) 方括号内的主项。余项与实表的前差分取法照 RETURN (60)，普通矩形只需普通热迹的高阶形状导数。也可另采用覆盖群推广后直接按 [单形状 (F19)](../physical-firstaudit104/README.md) 相减。这里只用每组有限有理时间分母，不使用随 \(h\) 增长的覆盖。

引入下列显式实变量，给出所有有限组的共同解释。取相互独立的
\[
  Y\sim\operatorname{Gamma}(s,1),\quad
  \Pr(N_{k,j}=m)=(1-e^{-\nu_k})e^{-\nu_k m},\qquad
  \nu_k=\pi|k|,\quad 0\ne k\in\mathbb Z^3,\quad 1\le j\le2d,
\]
其中 Gamma 取单位率，\(m=0,1,\ldots\)。写 \(W=Y+\sum_{k,j}\nu_k N_{k,j}\)，其均值和方差有限。令
\[
  L(a)=\mathbb E e^{-aW},\qquad
  F_t=e^{-(t-1)W}/L(t-1)-1,\qquad
  G^\infty_{tv}=\mathbb E F_tF_v.
\]
由 [短时表 (T1)](../../2026-12-13/physical-renorm91/THERMODYNAMICS.md) 中的 \(r=t/2\) 及空间 \((1,1,1)\)，\(K_t/K_1\to L(t-1)\)，所以 \(G\to G^\infty\)。这里 \(W\) 只描述极限热权的无量纲能量分布，没有把它认作相内的新原场。因 \(Y\) 有正密度，\(G^\infty\) 正定。另一方面
\[
        h C_t\longrightarrow g_t=\frac d2(1-1/t)
                =\mathbb E[F_t(s-Y)/3] .
\]
最后等式是在指数倾斜下 \(Y\) 的均值为 \(s/t\)。所以
\[
 \boxed{\quad
 \lim_{h\to\infty} h^2 I_{\mathcal T}
       =g^\top(G^\infty)^{-1}g,\qquad
 \sup_{\mathcal T}\lim_{h\to\infty}h^2 I_{\mathcal T}
       =\frac19\operatorname{Var}\big(\mathbb E[Y\mid W]\big)
       =:J_d .
 \quad}                                                            \tag{23}
\]
第二步仍用整数 \(t\) 和 \(e^{-W}\) 的多项式稠密性。特别有两个严格不等式
\[
 \frac{s^2}{9\,\operatorname{Var}W}<J_d<\frac{s}{9}=\frac d6,\qquad
 \operatorname{Var}W=s+2d\sum_{k\ne0}
                      \frac{\nu_k^2e^{-\nu_k}}{(1-e^{-\nu_k})^2}.
                                                                    \tag{24}
\]
左边是与 \(W\) 配对的 Cauchy 下端。若取等，条件均值须为仿射函数。但在 \(0<W<\pi\) 上它恰等于 \(W\)，而在 \(\pi<W<2\pi\) 上存在正权的振子激发。右边严格，因为后一开区间中无振子与一个最低振子两种可能同时有正的条件概率。整个有限组的常数由同一个一维条件期望约束，比只用一项 \(C_2\) 给出的下界严格强，因在第一个开区间上线性函数不可能等于常数加单一指数。此处**没有**将 \(\sup_{\mathcal T}\) 与热端极限交换。

在 \(d=3\) 时，[check.py](check.py) 的 `uv()` 用
\[
       16\mathcal T=\{17,18,20,22,24,28,32,40,48\}
\]
给出 \(J_3>0.04103\)，且 \(59.03044<G_{22}^{\infty}<59.03045\)。只用一项 \(C_2\) 的值 \( (3/4)^2/G^\infty_{22}\) 低于 \(0.00953\)。复算用已列整数向量除 \(10^7\) 作为 \(v\)，直接下估 \(2v^\top g-v^\top G^\infty v\)，不用浮点矩阵求逆。Gamma 的拉普拉斯因子为 \(t^{-9/2}\)，每个非零格点另乘 \([(1-e^{-\nu_k})/(1-e^{-t\nu_k})]^6\)。删去 \(\|k\|_\infty\ge19\) 后，所删乘积介于 \(1-12(24\cdot19^2+2)20^{-19}\) 和 1 之间，因每壳有 \(24n^2+2\) 项、\(e^3>20\)，相邻壳尾比小于 \(1/2\)。保留的格点按平方长度合并，以 \(10^{-32}\) 为单位逐步向外取整。圆周率用 \(\pi=16\arctan(1/5)-4\arctan(1/239)\) 的交错和包围。

## 4　沿放大方向已实际验过的收益

选任一含 2 的有限 \(\mathcal T\)，写 \(j=g^\top(G^\infty)^{-1}g,\ D_\infty=G^\infty_{22}>0\)。在小盒端取固定函数 \(w=j/(g_2 h)\)。由 (22)、(23) 有
\[
       \frac{E_{\mathcal T,w}}{D}\longrightarrow
                1-\frac{g_2^2}{jD_\infty}<1.                      \tag{25}
\]
因此这个由真实原作用可读的投影版，在每个充分小的物理尺度上都达到 [LOCAL (15)](LOCAL.md) 所用的严格比例，适用于每种允许的非阿贝尔单李代数。也可在 (19) 先取每个固定长度的平移窗口，再令该窗口趋向热端，得到原作用对径协方差的实际下界。具体说对任意非负、积分一的固定光滑紧支撑 \(\phi\)，物理坐标 \(x=\log(u/u_0)\) 有
\[
 \liminf_{H\to\infty} H^2
   \underline{\lim}\int \phi(x+H+\log u_0)\,I_{\rm raw}(x)\,dx
                  \ge J_d .
\]
先对固定 \(\mathcal T\) 用 (19)、(23)，再取上确界。该结论不将大尺度收益从热端外推。(25) 对经过时间投影的读数成立，不能直接代入原始平方误差。长期的 (15) 仍是额外动力学要求。
