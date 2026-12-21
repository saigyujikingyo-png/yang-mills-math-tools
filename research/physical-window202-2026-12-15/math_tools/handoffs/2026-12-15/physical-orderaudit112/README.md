# 第 112 轮独核　有序根在两轴同比伸长后的整数谱

复核对象为 [L30–L33](../physical-light112/TRAJECTORY.md)。四式成立。零旁观行的算术输入应显式引用 [LA1、LA4](../physical-lightaudit112/README.md)，因为 [L11](../physical-light112/ARITHMETIC.md) 的正文只处理非零旁观行。以下补上另一端 `z/S → ∞` 的逐整数定律，并给出一个有正整数重数的谱检验。

沿用 [K42、K49、K52](../physical-cone110/README.md)、[同面积实倍率 (67)](../../2026-12-14/physical-cusp108/REAL.md)、[D16–D17](../../2026-12-14/physical-double109/THRESHOLD.md) 的原实表、共同减法、聚点和限序。固定一张 \(X_nJ_n=O(1),\ b_n\to0\) 下的剩余表 \(G\)，固定两根旁观边 \(Y,Z\)。所有增长都在提取完成以后进行。除明确标出的质量非空下端外，无需另加无严格初值。

## 1　L30–L33 的独立复核

用 \(P=2\pi |m|\)，\(m\ne0\)。在同一精确联合标记 \((m,h)\) 内按重数排序，定义
\[
 u=P/S,\qquad W_i(z)=zE_i(z),\qquad
 a_i(z)=(W_i(z)^2-P^2)/z^2,\qquad
 v_i(z)=S(W_i(z)-P)/(2z^2).
\]
[K52](../physical-cone110/EXCESS.md) 两边分别断言 \(W_i\) 非减、\(v_i\) 非增，且
\(a_i=4uv_i+4(z/S)^2v_i^2\)。以下不跟踪本征向量。

对 \(u\to p>0\)，沿每个正整数整除 \(m\) 的事件稳定的子列，记 \(\Omega\) 为
\[
 \Omega_{h,m}=\sum_{d\mid(h,m)}d^{-3}S_d\omega^{\rm prim}_{h/d}
\]
的极限。这里 \(S_d\) 把 \(a\) 推到 \(d^2a\)。当 \(h=0\) 时，所有可能的极限均被 \(\sum_{d\ge1}d^{-3}S_d\omega_0^{\rm prim}\) 控制。该和局部有限，乘任意正热因子 \(e^{-c\sqrt a}\) 后有限，逐项稳定给出相应的加权全变差收敛。非零 \(h\) 只有有限和。沿任意整数列均能对角选出这样的子列。

* 在 \(z/S\to r>0\) 时，LA1 给除以 \(z\) 的能量测度极限
  \(4\pi\int(R_b\delta_{R_b}+{\bf1}_{E>R_b}dE)\,d\Omega(b)\)，其中 \(R_b=\sqrt{p^2/r^2+b}\)。在 \(R_A\) 截断，对每个 \(b\le A\) 恰得 \(4\pi R_A\)。故除以 \(S\) 得 \(T_r(A)=4\pi\sqrt{p^2+r^2 A}\,\Omega[0,A]\)。移动端点在连续点用两侧夹逼。连续能量段与阈值原子缺一不可。
* 在 \(z/S\to0\) 时，若 \(a_i(z)\le A\)，则对每个固定 \(R>0\) 最终有 \(v_i(RS)\le A/(4u)\)，从而 \(a_i(RS)\le A+R^2 A^2/(4u^2)\)。在上端取稍大的连续点，送 \(R\downarrow0\)，用右连续性得 L31，包括原子。这里不要求 \(z\) 有正下端。
* 对 \(\Omega\ne0,\ r>0\)，\(T_r\) 在支撑下端以上严格递增并无界。即使 \(\Omega\) 有空隙也成立，因前面的平方根严格增加。广义逆在任何 \((r,\theta)\in(0,\infty)^2\) 连续，方法是在逆值两侧选连续点给严格夹逼，零下端直接用非负性。对移动 \(r,\theta\) 同样成立，因此得到 L32 的局部一致性。
* L33 可先在共同控制测度的连续点固定 \(A>0\)，令 \(b=\omega_0^{\rm prim}[0,A]>0\)。若 \(0<u\le U\)，两个极限的差至少为
  \[
     \Delta=4\pi b\,\frac{(r_2^2-r_1^2)A}
             {\sqrt{U^2+r_2^2A}+\sqrt{U^2+r_1^2A}}>0 .
  \]
  用控制测度在 \((A,A+\eta]\) 的质量和平方根的连续性，选同一个连续点 \(A+\eta\) 使差仍大于 \(\Delta/2\)。对 \(u\) 在指定正紧段内的任意反例列取整除事件和 \(u\) 的收敛子列，L30–L31 与排序给矛盾。可取 \(c=\Delta/4\)。第一长度的有界窗上端在 \(r_1>0\) 时也是一致的，因任取 \(B>A\) 有 \(T_{r_1}(B)\ge4\pi r_1\sqrt B\,b\)。当 \(r_1=0\) 时仅靠 L31 无法如此做。

还有一个下端和上端同时覆盖所有纵整数的改写。若 \(\omega_0^{\rm prim}[0,A]>0\)，对固定 \(r>0\)，在 \(u\) 的正紧段内、\(z/S\to r\) 时有
\[
 \frac{\#\{i:a_i(z)\le A\}}S
 =4\pi\sqrt{u^2+r^2A}\,\Omega_{0,m}[0,A]+o(1)
 \tag{O1}
\]
于控制测度的连续点一致成立，理由仍为子列反证。非零性仅用于右边有统一正下端。相同的子列论证也给出有界区间内的广义逆比较。这里没有把 L31 升格为等号。

## 2　双长轴极限和新的整数谱

置
\[
 w=\omega_0\{0\},\qquad
 \gamma_m=\Omega_{0,m}\{0\}
          =\frac{w}{\zeta(4)}\sum_{d\mid |m|}d^{-3}\quad(m\ne0).
\]
\(w\) 是 [L7](../physical-light112/MEASURE.md) 的质量平方原点权，和原迹二阶导数中的零能原子 \(2A_G\) 是不同的量。仅有后者非零还不足以把以下 \(w\) 置为正。

对每个固定 \(m\ne0,\ h=0\) 和每个有序编号，存在扩展实极限
\[
 W_{m,i}^{\infty}=\lim_{z\to\infty}z E_i(z)\in[2\pi|m|,\infty].
\]
有限值形成局部有限的正整数重数谱。记其热和为 \(k_m(y)=\sum_i e^{-y W_{m,i}^{\infty}}\)，无穷项计零。下面证明
\[
 \boxed{\displaystyle
 \sup_{m\ne0}\left|y k_m(y)
  - 4\pi\gamma_m(1+2\pi|m|y)e^{-2\pi|m|y}\right|
 \ \longrightarrow0\qquad (y\downarrow0).}
 \tag{O2}
\]
特别对每个固定 \(m\ne0\)，有
\[
 \#\{i:W^\infty_{m,i}\le B\}
      =4\pi\gamma_m B+o(B)\qquad (B\to\infty).
 \tag{O3}
\]
若 \(w>0\)，则在 \(h=0\) 行**每个非零纵整数的每个有限序号**都有有限极限，且
\[
 E_i(z)\le W^\infty_{m,i}/z\quad\hbox{对一切 }z>0.
\]
若某个 \((m,0),\,m\ne0\) 有一根 \(zE_i(z)\) 无界，或者该行有限极限数的下密度为零，则 \(w=0\)。当 \(w=0\)，O3 允许无穷多稀疏有限极限。若 \(h\ne0\)，K42 已直接给出 \(W^\infty=\infty\)。

### 2.1　先固定两长轴之比

为简洁把 \(Y,Z\) 省略。令 \(\mathcal A=tx\)，\(y=t/x\)，用实缝 \(\alpha\in\mathbb R/\mathbb Z\) 定义
\[
 F_{\mathcal A}(y,\alpha)
 =G^{(\alpha,0)}(\sqrt{\mathcal A y};\sqrt{\mathcal A/y})
   -G(\sqrt{\mathcal A};\sqrt{\mathcal A}).
\]
在 \(\tau=\alpha+i y\) 上，换整基和 [K49](../physical-cone110/EXACT.md) 给出完整的 \(SL_2(\mathbb Z)\) 不变性。确切地说，新空间列取 \(c\) 倍原时间列加 \(d\) 倍原空间列，长为 \(x|c\tau+d|\)，故新比值为 \(y/|c\tau+d|^2\)，余缝按同一换基保留。共同减法在此完全相消。

当 \(\mathcal A\to\infty\) 而 \(y>0\) 固定时，\(x\to\infty\)。所有非零纵标记在本形状上的热权为 \(e^{-y W_i(x)}\)，由 K52 在 \(x\ge1\) 时以 \(x=1\) 的可和热权支配。K42 排除 \(h\ne0\) 的有限极限。因此非零纵系数部分趋于
\[
 M(y,\alpha)=\sum_{m\ne0}e^{2\pi i m\alpha} k_m(y),\qquad M(y)=M(y,0).
\]
在正紧 \(y\) 段和全部实 \(\alpha\) 上一致，且在任一有限能窗只有有限个编号可进入，局部整数重数得保留。与 \(x=1\) 的比较只须在这张表上进行。

零纵系数不能解释成正谱，但差 \(F_{\mathcal A}\) 也有极限。事实上对 \(0<y\le1\) 取 \(\alpha_y=\sqrt{y-y^2}\)，则 \(|\alpha_y+i y|^2=y\)。反演后虚部为一，实部为 \(\alpha'_y=-\alpha_y/y\)。因 \(F_{\mathcal A}(1,0)=0\)，有
\[
 F(y,0):=\lim_{\mathcal A\to\infty}F_{\mathcal A}(y,0)
   =M(y)-M(y,\alpha_y)+M(1,\alpha'_y)-M(1).
 \tag{O4}
\]
对 \(y\ge1\) 用 \(F(y,0)=F(1/y,0)\)，其余实角用 \(F(y,\alpha)=F(y,0)+M(y,\alpha)-M(y)\)。这同时证明局部一致极限、连续性和模不变性。记 \(H(y)=F(y,0)-M(y)\)，即实角平均。

### 2.2　大比值时的二次项

[L7](../physical-light112/MEASURE.md) 中令 \(q=tu\)，得到
\[
 t^2d(t)=8\int d\omega(a)\int_0^\infty
          q e^{-q-t^2a/(4q)}\,dq\longrightarrow 8w=:D .
\]
支配用 \(t=1\)，只有 \(h=0\) 可能给 \(a=0\)。对 \(y\downarrow0\)，先固定 \(T>0\)，用 \(W_i\) 的单调性配回 \(x=T/y\)，由 [#108 (10)](../../2026-12-14/physical-cusp108/README.md) 得
\[
 \limsup_{y\downarrow0} y^2 M(y)
 \le \lim_{y\downarrow0} y^2 M_{\ne{\bf 0}}(T;T/y,Y,Z)=T^2 d(T).
\]
右侧的 \(M_{\ne{\bf 0}}\) 包含全部非零三维标记。再送 \(T\to\infty\)，上端为 \(D\)。又 \(M(y)=O(e^{-2\pi y})\) 于 \(y\ge1\)。O4 已给小 \(y\) 时 \(F(y,0)=O(y^{-2})\)，大 \(y\) 时 \(F(y,\alpha)=O(y^2)\) 一致成立。

对小 \(y>0\) 和任意 \(\alpha\)，记
\[
 \rho=\min_{(c,d)\ne(0,0)}|c(\alpha+i y)+d|,\qquad
 \mathcal Y=y/\rho^2 .
\]
最短整数对原始，换基后平移至实部绝对值至多 \(1/2\)。此时模长至少一，故 \(\mathcal Y\ge\sqrt3/2\)。由上一段有
\[
 |F(y,\alpha)|\le C \mathcal Y^2,\qquad
 |\{\alpha:\rho\le b\}|\le C b^2/y\quad(0<b<1).
\]
第二式只须对 \(1\le c\le b/y\) 求并，使用 \(\|c\alpha\|\le b\) 的角测度至多 \(2b\)。当 \(b\ge1\) 直接用总测度一。自 \(\rho\ge y\) 起按二进档求和，得
\[
 \int_{\rho\ge R y}|F(y,\alpha)|\,d\alpha
       \le C/(yR^2)\quad (R\ge1).
 \tag{O5}
\]
故 \(H(y)=O(1/y)\)。由反演 \(\limsup_{L\to\infty} F(L,0)/L^2\le D\)。

反向不需零纵系数的符号。取固定 \(r>1,\ L>r\)，在 [#108 (67)](../../2026-12-14/physical-cusp108/REAL.md) 用 \(t=Lx\)，第二个矩形为 \((t/r,rx)\)，其比值为 \(L/r^2\)。正积分可丢，剩余斜率为 \(d(x)-r^{-2}d(rx)\)。先送 \(x\to\infty\) 得
\[
 F(L,0)-F(L/r^2,0)\ \ge\ D(1-r^{-4})L(L-r).
\]
取 \(r=\sqrt L\) 即得下极限。于是
\[
 \boxed{\displaystyle
   F(L,\alpha)=D L^2+o(L^2)\quad(L\to\infty),\qquad
   M(y)=D y^{-2}+o(y^{-2})\quad(y\downarrow0).}
 \tag{O6}
\]
第一式对实角一致。特别等式中的 \(D\) 来自同一表的逐一长轴极限，未先交换极限次序。

### 2.3　所有有理中心及各自的系数

在 \(\alpha=a/d+y s,\ (a,d)=1,\ d\ge1\) 处，用底行为 \((d,-a)\) 的整换基。新虚部恰为 \(1/(d^2 y(1+s^2))\)。由 O6，对固定 \(d\) 和有界 \(s\) 一致有
\[
 y^2 F(y,a/d+y s)\ \longrightarrow\
       D d^{-4}(1+s^2)^{-2}.
\]
固定 \(R\)，取 \(d\le R,\ |s|\le R\) 的所有中心盒。充分小的 \(y\) 时它们在圆上互不相交，盒外必有 \(\rho\ge R y\)。把上式乘模一相位 \(e^{-2\pi i m(a/d+y s)}\)，积分时 \(d\alpha=y\,ds\)。O5 在外部给 \(y\int|F|\le C/R^2\)。随后送 \(R\to\infty\)，极限盒的尾由 \(\sum_d d^{-3}<\infty\) 及核可积性支付。因而对所有整数 \(m\) 一致，
\[
 y\widehat F_m(y)=D\sum_{d\ge1}\frac{c_d(m)}{d^4}
       \int_{\mathbb R}\frac{e^{-2\pi i m y s}}{(1+s^2)^2}\,ds+o(1).
\]
核的变换为 \(\tfrac\pi2(1+|b|)e^{-|b|}\)，\(b=2\pi m y\)，可从 \(1/(s^2+\lambda^2)\) 的变换对 \(\lambda\) 在一处求导。Ramanujan 和给
\[
 \sum_{d\ge1}\frac{c_d(m)}{d^4}
 =\frac1{\zeta(4)}\sum_{j\mid m}j^{-3}.
\]
这是把 \(c_d(m)=\sum_{j\mid(d,m)}j\mu_{\rm M}(d/j)\) 代入再绝对重排。\(m=0\) 时 \(\sum_{j\mid0}j^{-3}=\zeta(3)\)。由于 \(\widehat F_m=k_m\) 于 \(m\ne0\)，便得 O2。零系数另给
\[
 H(y)=\frac{4\pi w\,\zeta(3)}{\zeta(4)y}+o(y^{-1})
 \qquad (y\downarrow0).
 \tag{O7}
\]
该式只对减去同面积方形后的读数成立。

## 3　另一端的逐整数计数和分位数

取 \(S\to\infty\)，允许 \(m=m_S\ne0,\ u=2\pi|m|/S\to p\ge0\)。取 \(\gamma_m\to\gamma\) 的任意子列，无需固定有限余类。则 \(h=0\) 行上
\[
 \boxed{\displaystyle
  \frac1S\sum_i\delta_{W^\infty_{m,i}/S}
   \ \rightharpoonup\
  4\pi\gamma\,[\,p\delta_p+{\bf1}_{v>p}\,dv\,].}
 \tag{O8}
\]
测试为紧支撑连续函数，或乘任意正热因子后的有界连续函数。无穷端的根忽略。确实 O2 代 \(y=t/S\) 得热变换 \(4\pi\gamma(p+1/t)e^{-tp}\)。半时间上端给加权紧性，\(e^{-v}\) 的多项式矩给唯一性。取固定 \(m,\ p=0,\ S=B\) 并在 \([0,1]\) 计数即得 O3。

**O8 还对每个 \(z/S\to\infty\) 成立，左边改为 \(W_i(z)/S\)。** 逐根有
\[
 W_i(RS)\le W_i(z)\le W_{m,i}^\infty
 \qquad (R>0\ \text{固定，最终成立}).
\]
下界热和来自 O8。对上界热和，在长度 \(RS\) 用 LA1，时间为固定的 \(tR\)。除以 \(S\) 后主项为
\[
 4\pi\int
  \left(\sqrt{u^2+R^2a}+1/t\right)e^{-t\sqrt{u^2+R^2a}}
  \,d\Omega_{0,m}(a).
\]
零点贡献正是 \(4\pi\gamma_m(u+1/t)e^{-tu}\)。其余 \(a>0\) 部分在 \(R\to\infty\) 时对所有 \(m\ne0\) 一致趋零，因 §1 的共同控制测度和 \(R\ge1\) 时的 \(C_t e^{-t\sqrt a/2}\) 支配。由此无需在 \(tR\) 无界时使用 LA1。两端的有序夹逼也允许每个编号独立取 \(z_i\)，只要求 \(\inf_i z_i/S\to\infty\)。对 \(h\ne0\) 上界热和相同但无零点，极限为零。

若 \(B>p\)，有
\[
 \frac{\#\{i: W_i(z)\le BS\}}{S}=4\pi B\gamma_m+o(1),
 \qquad z/S\to\infty ,
 \tag{O9}
\]
其中也允许把 \(W_i(z)\) 换成 \(W^\infty_{m,i}\)。O9 已用子列反证去掉 \(\gamma_m\) 收敛要求。下面仍取 \(\gamma_m\to\gamma\) 的子列。在 \(B=p\) 时若 \(p\gamma>0\) 不可直接计闭窗。若 \(i/S\to\theta>0\)，则
\[
 \frac{W_i(z)}S\ \longrightarrow\
 \begin{cases}
    \max\{p,\theta/(4\pi\gamma)\},&\gamma>0,\\
    +\infty,&\gamma=0 .
 \end{cases}
 \tag{O10}
\]
第一行在 \(p\) 处仅用原锥下端和任意 \(B>p\) 的上夹逼。第二行若编号缺席按无穷取值。对 \(\gamma>0\) 有 \((z/S)^2a_i(z)\to[\theta^2/(4\pi\gamma)^2-p^2]_+\)，对 \(\gamma=0\) 此量趋无穷。后一结论不能直接推出 \(a_i(z)\) 本身离零。

## 4　反向检验和复算

* 两个倍率均须保留。取 \(E(z)=P/z+z\) 则 K52 成立，\(W_i\) 非减且 \(v_i\) 常值，但 \(a_i=2P+z^2\) 严格增加。只凭 K52 无法把 L32 的极限单调性下放到有限长度。
* 若只取分母一，则 O2 在 \(m=2\) 与 \(m=1\) 上的零质量系数之比会变成一。实际比为 \(9/8\)，\(m=6\) 与 \(m=1\) 的比为 \(7/6\)。O3 的斜率无需是整数，各个 \(W_{m,i}^\infty\) 的重数才是整数。
* 端点不能从弱收敛读成闭窗等号。例如将 \(2S\) 个归一能量放在 \(2+1/S\)，除以 \(S\) 后趋向 \(2\delta_2\)，但 \([0,2]\) 内始终无根。这些对照分别检验不等式、算术和取限步骤，均未构造完整原表。

从项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-orderaudit112/check.py
~~~

程序只用标准库，不写文件。有理数及整数核对 K52、整换基、系数重排、单原子分位数和端点反例，浮点求积复查核变换。程序不验证上游物理输入、解析极限或真实谱。本次给出的是剩余聚点的必要谱约束，未排除 \(w>0\)、\(w=0\) 或无严格初值。
