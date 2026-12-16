# 第 139 轮　同一压力曲线上的逐根速度与大根尾部

2026-12-16。用 [H1](math_tools/handoffs/2026-12-15/physical-hodge136/README.md) 的同历史反设，在两条长边 \(x,y\) 的任意固定增长列上工作。下面 §1–4 的比较**不要求**第 138 轮的热秩尺度压强极限、不要求方盒达到某个幂次、也不假设一簇根之间有隙。

* [第 137 轮 PE43](math_tools/handoffs/2026-12-15/physical-pressure137/README.md) 给了未定常数的平方根指数矩。这里给出一个明确的临界系数，见 O11。仅用归一首指数的复上端时，O8 的前导速度不能再降。
* 把首指数的整个曲线放进 O13，允许处于一次幂的临界阶。只要曲线比一次幂多降一个对数，平方和律就有正的指数矩。多降超过两个对数，支撑就是有界的。无需假定热秩乘压强平方有界。
* O19 在原两条长边上给出只含普通压力与有限形状观测的必要检验。单个投影及 PE40 的同一直接和都能用。

* [OS1–7](math_tools/handoffs/2026-12-15/physical-order139/STEPS.md) 补充同轮 [SH41–51](math_tools/handoffs/2026-12-15/physical-shell139/README.md) 的另一个分支。对会更换的正半定更新只付步数的一次方。若每次留一整带，任意平衡边缘的联合路径都须 \(X^{1-o(1)}\) 步才可能通过文中的同片重抽检验。

## 1　输入、顺序和真实减法

普通第二层表用 PE25–26 的记号。固定 \(0<\tau<z,\ V=xy,\ \sigma=\min(x,y)\to\infty\)。\(x,y\) 只取 H1 中留出层移余量的增长区间，可取 \(V\le\epsilon^{-1/10^8}\)，其中 \(\epsilon\) 是 H1 的小参数。先作固定物理布局的两层提取，后选层 \(m\) 和增长边。所有根、扭迹和减法来自同一层。记
\[
\begin{split}
 U_i(t)&=v_i(x,y,t)/V,\qquad a(t)=a_m(x,y,t)/V,\qquad b=a(\tau),\\
 Q&={\cal P}_m(\infty,\infty,x,y),\quad
 W_i(t)=U_i(t)+tQ,\quad D(t)=a(t)-tQ,\quad A=\tau D(\tau).
\end{split}                                                       \tag{O1}
\]
这里 \(-v_i\) 是**共同四体积压强减法后**的指数，按 \(v_i\) 从小到大含重数计，\(v_1=-Va(t)\) 对普通全表成立。也可用固定静态磁图中的电投影，此时首指数只取普通上端。按 PE25a、32，
\[
       0\le Q/b\le2\tau/\sigma^2,\qquad
       0\le D(t)\le A/t\quad(t\ge\tau),\qquad
       -W_i(t)\le D(t).                                           \tag{O2}
\]
\(tD(t)\) 非增，因 PE32 可把任意较短的时间当作左端。\(A>0\) 时才用其作分母。在普通正二阶量的 H1 列上，PE41 保证充分晚时 \(b>0\)。如 \(D(\tau)=0\)，下文未作除法的根比较仍成立。

实轴上对每个 \(\eta>0\)，\(\sum_i e^{-l\eta W_i(t)}\) 的全纯延拓在 \(\Re t>\tau\) 的内紧集有上端
\[
             C_*\exp(l\eta D(\Re t)),\qquad l=1,2,\ldots.         \tag{O3}
\]
\(C_*\) 可依赖层、\(\eta\) 和紧集，不能依赖 \(l\)。沿时间 \(l\eta/V\) 取真实热迹，沿 \(t\) 换轴去虚部，投影时对八个酉闭合取绝对值，普通真空归一迹在最短时间作上端，正好给 O3。与 [OR3](math_tools/handoffs/2026-12-15/physical-angle138/ORDER.md) 相比，这里在每层先减去线性项，故可保留完整的 \(D\)。根上加 \(tQ\)，上端上减 \(tQ\)，不得同号相加。

## 2　不要求无穷端可积的扇形公式

任取 \(p>1,\ \theta=\pi/(2p),\ c=\cos\theta\)，写 \(w=t-\tau\)。定义
\[
 L_p(D;w)=\frac{2p}{\pi}\int_0^\infty
        \frac{\sqrt v}{(1+v)^2}D(\tau+cw\,v^{1/(2p)})\,dv .
\]
每一对 \(0<w<w'\) 和同一序号，均有
\[
 \boxed{\quad w^pW_i(\tau+w)\le
          w'^pW_i(\tau+w')+\int_w^{w'} r^{p-1}L_p(D;r)\,dr .\quad}   \tag{O4}
\]
即使 \(\int^\infty t^{p-1}D(t)dt\) 发散，费用仍为两点间的有限积分。\(p=1\) 的连续延拓给 \(L_1=D(\tau)\)，即 PE25 的一侧。

证明。扇形 \(0<\arg w<\theta\) 中取实常数减法
\[
 \Phi(w)=-\frac1\pi\int_0^\infty y^{1/2}D(\tau+c y^{1/(2p)})
         \left(\frac1{y+w^{2p}}-\frac1{y+1}\right)\,dy .             \tag{O5}
\]
这在内紧集绝对收敛，\(\Im\Phi\ge0\)。在 \(w^{2p}\) 的上半平面是负半轴边值
\(\sqrt y D(\tau+c y^{1/(2p)})\) 的 Poisson 延拓，正半轴边值零。即使只用 \(D(\tau)\) 作上端也有可积的 Poisson 尾。正实轴
\(\Phi'(w)=w^{p-1}L_p(D;w)\)。

按 [OR6–7](math_tools/handoffs/2026-12-15/physical-angle138/ORDER.md) 的整行列式证明，用 O3 的各次幂和构造倒根 \(\mu\)，实轴值为 \(e^{-\eta W_i}\)，扇形内 \(|\mu|\le e^{\eta D(\Re t)}\)。加上零根。给 \(\epsilon'>0\)，取 \(\eta\) 小到 \((e^{\eta d}-1)/\eta\le(1+\epsilon')d\) 对整个 \([0,D(\tau)]\) 成立。所有倒根上
\[
           \sup_\mu\Im\{w^p(\mu-1)/\eta-(1+\epsilon')\Phi(w)\}
\]
为次调和函数。局部正离零的有限根群用围线选出，分支交点由连续性补回，减去零根项后为零处用次均值。实边取零，上边 \(w^p=i|w|^p\) 给非正。内部上端 \(C_\eta |w|^p\)。取 \(p<\ell<2p\)，减
\[
      \alpha\Re(e^{-i\ell\theta/2} w^\ell+
                    e^{i\ell\theta/2}w^{-\ell})\quad(\alpha>0).
\]
两端截断再去截断，先令 \(\alpha\downarrow0\)，再在实边用 Cauchy–Riemann，得
\(w^p(\mu_i-1)/\eta-(1+\epsilon')\Phi(w)\) 非增。交叉后仍按序比较。在第 \(i\) 个倒根为零的闭集上所比的量自身非增，故允许中间遇到零。最后送 \(\eta,\epsilon'\downarrow0\)，得 O4。整个过程没有对复倒根取对数。

O4 也给完全显式的二点检验。令 \(\delta=p-1\)，按 O2 及 Euler 积分，
\[
 \begin{split}
 L_p(D;w)&\le \frac{A}{w}\mathcal C(\delta),\\
 \mathcal C(\delta)&=\frac{\delta}{\sin^2(\pi\delta/(2+2\delta))}.
 \end{split}                                                      \tag{O6}
\]
这里所积的幂为 \(v^{\delta/(2p)}\)，积分等于
\(\pi\delta/[2p\sin(\pi\delta/(2p))]\)。因 \(\cos\theta=\sin(\pi\delta/(2p))\)，两次分母同号。

## 3　按根值选角，临界尾速

置 \(u=\log(w/w_0)\)，\(w_0=z-\tau\)，且
\[
                       Y_i(u)=w W_i(\tau+w)/A .
\]
依 O4，对每个 \(\delta>0\)，按分布有
\[
   -Y_i'\le\delta Y_i+w L_{1+\delta}(D;w)/A
            \le\delta Y_i+\mathcal C(\delta).                    \tag{O7}
\]
只在起点有有限根的方向往右用。PE25 的两侧比较保证正实轴上每段根值局部 Lipschitz，且有限根不会在有限段中消失。先取可数稠密的 \(\delta>0\) 去共同零测集，然后可按 \(u,i\) 逐点优化。

取 \(c_0=2/\pi\)。因 \(\csc^2 v\le v^{-2}+1\) 于 \(0<v<\pi/2\)（\(\tan v\ge v\)），在 \(Y\ge1\) 取 \(\delta=c_0/\sqrt Y\) 得
\[
 -Y'\le2c_0\sqrt Y+2c_0^2+(1+c_0^2)c_0/\sqrt Y,\qquad
 -(\sqrt Y)'\le c_0+1/\sqrt Y .                                 \tag{O8}
\]
给定 \(D_0\ge1\)，记 \(G_{D_0}(y)=\max(D_0,\sqrt{y_+})\)，故
\[
    G_{D_0}(Y_i(0))\le G_{D_0}(Y_i(u))+(c_0+1/D_0)u,\quad u\ge0.
                                                                     \tag{O9}
\]
可再对 O8 的右端取倒数积分。这里 \(2/\pi\) 的来源只用了 O3 和首指数的一次幂上端。

**标量检验。** 取 \(W(t)=c_0^2(b_0-\log t)^2/t\)，\(b_0\) 任意实数。它的每个热幂在 \(\Re t>0\) 都符合 O3 的 \(D(x)=1/x\)。事实上写 \(t=\rho e^{i\phi}\)，\(l=b_0-\log\rho\)，
\[
 (\Re t)\Re W(t)=c_0^2[(l\cos\phi-\phi\sin\phi)^2-\phi^2]\ge-1 .
\]
可加首根 \(-1/t\) 的每个热幂并取前常数 2。取 \(\tau=1,\ w_0\to\infty,\ b_0=\log(\tau+w_0e^u)\)，使 \(Y(u)=0,\ \sqrt{Y(0)}=(c_0+o(1))u\) 于 \(u\to\infty\)。所以 O9 的线性系数在这层比较中达界。此检验没有换轴后的整张正谱、压力的同历史约束及二阶总量，不能据此要求实际谱也取等。

令 \(I\) 为普通表 \(w_i^{\rm gap}(z)=v_i(z)+Va(z)\le V^{-6}\) 的编号集，或在任一 PE26 投影内取 \(I_{s_0}\) 即 \(v_i(z)\le1/s_0,\ s_0=\sqrt\sigma\)。统一记 \(I_*\)。给任意 \(\eta>0\)，存在 \(C=C_{\tau,z,\eta}\)，使在充分晚的每层有
\[
 \boxed{\quad
 \sum_{\substack{i\in I_*\\ U_i(z)/b>(\tau/w_0)
                    [C+(c_0+\eta)\log r]^2}} U_i(z)^2
          \le C r^{-4}\quad}                                      \tag{O10}
\]
对普通 \(1\le r\le\sigma\)，对电磁窗 \(1\le r\le\sigma^{1/4}\)。这里和以下的实数 \(r\) 允许取相邻下方二次幂改变常数。

证明。令 \(w'=rw_0,\ t'=\tau+w'\)。先取 \(1/D_0<\eta/2\)，再取 \(C\) 大。门槛上的 \(Y_i(0)\) 至少为所示方括号的平方。由 O9，\(Y_i(\log r)\ge c_\eta Y_i(0)\)，且可预定其最小常数任意大。由于 \(w't'Q/A=O_{\tau,z}(1)\)，在此集有 \(U_i(t')\ge c_\eta U_i(z)/(2r)\)。PE25 正向给 \(U_i(t')\le C_{\tau,z} r[U_i(z)+b]\)。与 PE43a 同样，\(r|v_i(t')|\) 在普通窗为 \(O(r^2[V^{-6}+Vb])=o(1)\)，在投影窗由 \(r^2/s_0\le1\) 有界。在 \(r\) 下方最大二次幂的层单位上 \(t'\) 位于固定正紧段，故由 PE6 这些末根有 \(\sum U_i(t')^2\le C_{\tau,z}r^{-6}\)。得到 O10。

给任一 PE31 的弱极限 \(\omega_z=\lim\sum_{I_*}U_i(z)^2\delta_{U_i(z)/b}\)，有
\[
 \boxed{\qquad
 \int \exp\{c\sqrt{(z-\tau)|v|/\tau}\}\,d\omega_z(v)<\infty
                         \quad(0<c<2\pi).\qquad}                  \tag{O11}
\]
先在每个固定开尾窗传极限，再按整段 \(\log r\) 求和。负半轴由 O2 紧。此处没有宣称等号端点 \(2\pi\) 有限，也没有宣称有限层在 O10 的最大 \(r\) 之外有同一指数矩。

一个直接用途是 PE31 的右导数**唯一确定**极限律。把 \(v+\tau/z\ge0\) 开方并独立随机化符号，O11 给新实律在原点附近的双侧指数矩。偶矩由原矩逐个取得，奇矩全为零，故 Fourier 变换由实原点的一段唯一延拓决定。此处可容许原律在零点有原子。若只掌握有限阶矩，此论证不给出唯一性。

## 4　保留真实首指数的尾部

写 \(d(t)=tD(t)/A\) 于 \(t\ge\tau\)，\(0\le d\le1\) 非增。对任意可测 \(0<\delta(u)\le1\) 且 \(T=\log r\) 有
\[
 \begin{split}
 G(u)&=\exp\left(\int_0^u\delta(t)\,dt\right),\\
 Y_i(0)&\le G(T)Y_i(T)+
     \int_0^T G(u)\frac{w}{A}L_{1+\delta(u)}(D;w)\,du,\qquad w=w_0e^u .
 \end{split}                                                      \tag{O12}
\]
这是 O7 的积分式。希望压低费用时无需保持 \(p\) 恒定。具体可用
\[
 \begin{split}
 d_*(u)&=d(\tau+w_0e^{u/2}/2),\qquad
 S(T)=1+\int_0^T\sqrt{d_*(u)}\,du ,\\
 \delta(u)&=\min(1,e^{-u/4}+\sqrt{d_*(u)}/S(T)).
 \end{split}
\]
于是 \(G(T)\le e^5\)。在 \(v\ge e^{-u/2}\) 上，\(cw v^{1/(2p)}\ge w_0e^{u/2}/2\)，用 \(d_*\) 改进 O6。在其余部分对 \(v^{\delta/(2p)}/(1+v)^2\) 直接积分，得
\[
 \boxed{\quad
 \frac{w}{A}L_p\le\mathcal C(\delta)d_*(u)+\frac{8}{\pi\delta}e^{-u/2},
 \qquad
 Y_i(0)\le G(T)Y_i(T)+e^5(4 S(T)^2+32/\pi).
 \quad}                                                          \tag{O13}
\]
使用了 \(c\ge\delta/2,\ \delta\ge e^{-u/4},\ \delta\ge\sqrt{d_*}/S(T)\)。因此 O10 的范围内还有
\[
  \sum_{\substack{i\in I_*\\ U_i(z)/b>C_{\tau,z} S(\log r)^2}}
       U_i(z)^2\le C'_{\tau,z}r^{-4}.                            \tag{O14}
\]
此处 \(S\) 是当层实际曲线算出的量。证明同 O10，以 \(G(T)\le e^5\) 和 O2 去掉末端线性压强。

在取 \(\omega_z\) 的同一列上可取子列使 \(d\) 逐连续点收敛于 \(d_\infty\)。也可以直接取单调上端。每个固定 \(T\) 先送层极限，再送 \(T\to\infty\)。若 \(d_\infty(\infty)=0\)，则 \(S(T)=o(T)\)，O11 对所有有限 \(c>0\) 成立。更具体，若
\[
 d_\infty(t)\le C(1+\log(t/\tau))^{-\alpha},\qquad \alpha>0 ,
\]
则存在 \(c'>0\) 使
\[
 \begin{array}{ll}
 0<\alpha<2 & \displaystyle\int e^{c'|v|^{1/(2-\alpha)}}\,d\omega_z<\infty,\\[2pt]
 \alpha=2 & \displaystyle\int\exp(\exp(c'\sqrt{|v|}))\,d\omega_z<\infty,\\[2pt]
 \alpha>2 & \operatorname{supp}\omega_z\text{ 有界}.
 \end{array}                                                      \tag{O15}
\]
实际只要 \(\int_\tau^\infty\sqrt{d_\infty(t)}\,dt/t<\infty\) 就有紧支撑。这给 [PE45](math_tools/handoffs/2026-12-15/physical-pressure137/README.md) 之外的一条入口。例如 \(\alpha=1\) 让 PE31 的变换在零点有正收敛半径，\(1<\alpha\le2\) 可得整延拓。O15 的附加衰减尚未对全部原历史证明。

## 5　从分位比较回到普通压力

固定 \(z<z'\)，\(w=z-\tau,\ w'=z'-\tau\)。令 \(J\) 和 \(N\) 分别表示 PE26 的任一二阶系数和其基准计数，可取普通总量，也可取 [SE4](math_tools/handoffs/2026-12-15/physical-sector139/README.md) 的非负直接和。置 \(v(t)=\sqrt{2J(t)}\)。这里 \(v\) 无谱序号，\(N\) 可随层变动。下列所有乘积均在该层组装后取下极限。对于 \(p\ge1\)，取
\[
 \begin{split}
 R&=(w'/w)^p,\qquad
 L=w^{-p}\int_w^{w'}s^{p-1}L_p(D;s)\,ds+(Rz'-z)Q,\\
 r&=w'/w,\qquad L'=(r-1)b .
 \end{split}                                                      \tag{O16}
\]
共同编号上的 \(f_i=U_i(z),\ g_i=U_i(z')\) 有
\[
 f_i\le Rg_i+L,\qquad g_i\le r f_i+L'.
\]
第二式用 PE25 上端（展开时 \(r z-z'=(r-1)\tau\)，与 \(D(\tau)=b-\tau Q\) 中的负项准确抵消，故实际正好为 \(L'\)）。第一式也可逐段使用不同的 \(p\)，后段的 \(L\) 要乘上所有前段的 \(R\)。两者 \(L,L'=O(b)\)，不要求 \(N b^2\) 有界。

以非负量 \(f_i+a(z)\) 乘第一式，把 \(f_i\) 与 \(g_i\) 的内积保留到求和完毕，最后一次用 Cauchy，得
\[
 \boxed{\qquad
   \liminf_m N a(z)L\ \ge\ v(z)[v(z)-R v(z')].
 \qquad}                                                          \tag{O17}
\]
用两侧剩余的乘积 \((Rg_i+L-f_i)(r f_i+L'-g_i)\ge0\) 则有
\[
 \boxed{\qquad
   \liminf_m N LL'\ \ge\
    [v(z)-R v(z')][r v(z)-v(z')].
 \qquad}                                                          \tag{O18}
\]
两处均同 PE29，取两个 \(I_{s_0}\) 的较小基数，计数改动 \(o((s_0V)^2)\)，少掉的根单个绝对值 \(O((s_0V)^{-1})\)。一次和乘 \(O(b)\) 及计数改动乘 \(O(b^2)\) 都是 \(o(1)\)。直接和先在每个扇区配好再连列。对有符号的代数组合，若没有这种非负直接和分解，不能直接这样做。

在 \(p=1\) 时 \(L=(r-1)[b+(z+z'-2\tau)Q]\)。由 PE25a **只在乘积下极限处**去掉 \(Q\)，得
\[
 \boxed{\quad
   \liminf_m N a(z)a(\tau)\ \ge\
        \frac{v(z)[v(z)-r v(z')]}{r-1} .
 \quad}                                                          \tag{O19}
\]
与 PE41 第一行相比，右端增加
\([v(z)-r v(z')]^2/[2(r-1)]\)。O18 在 \(p=1\) 时与 PE30 相同。举例，取 \(J(t)=J(1)t^{-6}\)，\(\tau=1/4,\ z=1,\ z'=2\)，则 \(r=7/3\)，O19 为 \(17J(1)/16\)，原式为 \(527J(1)/768\)。若能用 \(z'\downarrow z\) 两者的导数检验仍相同。

### 5.1　有限形状与一般曲线

不想计算积分时，O6 给 O17–18 中可用的
\[
      L\le \frac{A}{w}\frac{r^{p-1}-1}
                         {\sin^2(\pi(p-1)/(2p))}+(Rz'-z)Q
                      \qquad(p>1).                              \tag{O20}
\]
也可先把 \(y^{1/2}D(\tau+c y^{1/(2p)})\) 里的 \(D\) 在各段换成左端值。O5 两点相减的核非负，每段仅需
\[
      \int_0^b\frac{\sqrt y}{y+u^2}dy
       =2\sqrt b-2u\arctan(\sqrt b/u)
\]
在 \(u=w^p,w'^p\) 的差，无穷端取差的极限。任意有限个真实短边给出同层必要界。这里对 \(D\) 取上端，积分中还可把 \(D\) 换成 \(a\) 的左端值，因 \(D\) 自身非增。

### 5.2　反向的同一扇形

若希望在 O18 内也改进 \(r,L'\)，在 O3 把变量 \(w\) 换成 \(1/w\)，因右半平面保持，仍以 \(\tau\) 为底，Poisson 边值改用
\(D(\tau+c y^{-1/(2p)})\)。因此任取 \(q\ge1,\ c_q=\cos(\pi/(2q))\)，可把 \(r,L'\) 同时换成
\[
 r_*=(w'/w)^q,\qquad
 L'_*=(w')^q\int_{1/w'}^{1/w}s^{q-1}\frac{2q}\pi
       \int_0^\infty\frac{\sqrt v}{(1+v)^2}
          D(\tau+c_q s^{-1}v^{-1/(2q)})\,dv\,ds+(r_*z-z')Q .    \tag{O21}
\]
\(q=1\) 正好恢复 \(L'\)。前后方向的角度无须相同。O21 只用倒根的有界模，允许映到无穷端，因为先在截断扇形内用最大值原理。

### 5.3　不作局部簇假设的三点检验

对同一层同一直接和，取有限多个短边 \(z_j\) 及共同编号。其未归一 Gram 的任一极限 \(G_{jk}\) 半正定、\(G_{jj}=v(z_j)^2\)。给任意非负 \(c_{ij}\) 支撑在 O4、O21 所允许的方向上，记
\[
        d=\sum_{ij}c_{ij}(R_{ij}e_j-e_i),\qquad
        l=\sum_{ij}c_{ij}L_{ij}.
\]
两个不同组合编号为 \(a,b\)，那么
\[
     d_a^\top Gd_b+\liminf N l_a l_b\ge0,\qquad
     (Gd_a)_i+\liminf N a(z_i)l_a\ge0 .                          \tag{O22}
\]
这里下极限沿所取的 Gram 子列。因为每个剩余都是逐根非负的，所以更强地，把各 \(d_a,l_a\) 与全部 \(e_i,a(z_i)\) 同列，若 \(\sqrt N b\) 有界，可沿同一子列取各常数乘 \(\sqrt N\) 的极限。所得矩阵
\((d_a^\top Gd_b+\lim N l_al_b)_{a,b}\) 必为完全正矩阵，即非负列向量的外积和。确实每个有限层恰是这样的和，维数固定时归一到迹一后属于非负单位向量外积的紧凸包。特别可取任意余正矩阵作线性检验。二点处的 Cauchy 分别极值未必能在多点上同时发生。

## 6　同一轮的旁证与失效范围

* [电磁投影](math_tools/handoffs/2026-12-15/physical-sector139/README.md) 将计数直接和扩到 \(C+32K\)，在附加条件 SE1 下处理三长盒、半整数动量和各真实扇区。O17–22 只用该篇 §1 的同层正分解与 H1。
* [角系数](math_tools/handoffs/2026-12-15/physical-geometry139/README.md) 处理热秩尺度的三分量位移及非径向反向模型。不要将完整三维的径向先验作为 O3 的后果。
* [撤去条带](math_tools/handoffs/2026-12-15/physical-shell139/README.md) 在另一条 \(c_n\ge c_*>0\) 的峰列上检验公共标签。两个变量都在同一片，任意非空撤法在一批共同的对面片上几乎清除全部条件 KL。检验使用普通短圆与原 Gauss 半圈核。固定物理宽度上的反向下端尚未取得。

本文只从同一 Wilson 历史的全尾 S1、无严格种子和高热秩小首根偏差列推出必要条件。紧致 \(U(1)\) 与三色自由 Maxwell 在方盒 \(x=Y\) 的第一纵向非零频率乘 \(Y\) 为 \(2\pi\)，在固定 \(Y\) 而 \(x\to\infty\) 时趋零。两者都不能由在固定形状上比较有序根而得到正的体积极限。四维共形热迹若在同时缩放下趋于固定有真空和激发的有限表，则 \(X\) 有界、\(c\) 有正下端，不满足 H1。这里没有断言 Banks–Zaks 或热边界 \({\cal N}=4\) 的特定热谱已达到哪一形状。三维 Ising 类解禁闭点若在固定物理 \(Z_c\)，则 \(Z_c/u_m\to0\)，也不在本篇正紧短周期中。上述三类均没有被逐根公式排除。没有证明真实四维单尺度 \(32\)、S1 或质量隙。未改动三座封存底库及快照。

[复算程序](math_tools/handoffs/2026-12-15/physical-order139/check.py) 只用标准库。O4–6 分别从两点原函数与导数积分检验，O8 用标量实、复例；这些是浮点复算。O16–22 的有限表按有理数重算。解析延拓、H1 中的极限以及上游物理前提均不由脚本证明。
