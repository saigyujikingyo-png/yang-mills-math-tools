# AC156　原圆共用一条开弧后还能认出哪一个时长

2026-12-16。四维纯 \(SU(2)\) 基本表示单面 Wilson 律。**正隙仍有待证的物理输入。** 本文把这项输入缩到以下几种普通圆上的读数。

* 对 [BA155](../physical-balance155/README.md) 的原两步试量，BA6 的截断可整个去掉。在其同一外移范围内，投影方差的三角权和至少为 \(J_n/2.584\)，见 AC31。固定外移 \(k/64\) 时，BA34 中 \(4^{-n}\) 可放宽至 \(1/(n\log n)\)，见 AC36。
* 可以换成**两只普通圆的有界试量**。两圆共用一条固定长度的弧，给两张片，问圆的标签。只把两片沿共用开弧向内各移圆长差的八分之一。每个物理层只须 \(O(\log n)\) 个预定时长，检验在有可见方差的时长上，预测方差能否降到原来的 \(1/7000\)。分层重抽时累计降幅达到 9 即够。也有时长数固定、只随 \(n\) 收紧幂次的版本。所需读数精度不随裸格加细，见 AC4–7、AC22–25。
* 若只愿保留 **\(k,33k/2,32k\) 三只普通圆**，AC25a–c 给两次外移各 \(k/8\) 步的测试。此时平均有界方差的门槛为 \(45/(512n)\)，或对入选的两个测试各查累计降幅 \(\log n+3\)。
* 还可只观察**固定物理宽度的一条时间带**。AC40 用 \(k,32k\) 两只原圆上位置相同的两张片。AC41–42 借助另外两只圆，把曲率上端写成一个位置的四个标准条件密度。AC45 只给两片后再抽一次真实圆标签，接受时只读一位。
* AC46 把三步正路径估计推广到任意同奇偶的长度。由此得到 AC50–51，在不等长弧的原圆上直接控制两份开核对数读数的方差与协方差。**AC51a–b 只取两只原圆上的同一固定物理宽度开弧，物理能量读数的方差至多为空间体积量级**。AC52–53 再把固定物理带的条件读数改成六组四圆，理想抽样的期望次数和二阶矩在每个固定层有加细一致上端。

核心是 AC8–14。在原转移上作两步泊松平均，一份核沿复时间向前、另一份沿略快的实时间向后。积分中两点一对直接比较。对虚部取二阶项后，辅助短弧时间得分的方差至多为普通热方差加上**线性**的局部对数迹曲率。泊松平均、复参数和谱导数只在证明里出现。

## 1　同一历史和时间单位

沿 [第 102 轮 (2)、(4)–(5)](../../2026-12-14/physical-affine102/README.md)、[该轮证明 (6)–(9)](../../2026-12-14/physical-affine102/PROOF.md) 和 [第 100 轮的原表与逐相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。用同一十月原历史、同一实际提取、同一物理时钟和各轴共用的全无限体积压强减法。正紧形状的普通谱和压强、原格反射和缝的比较、严格有限初值向第一层表及各指定支撑相的回传均在所引前提内。这里重做下述估计，不重证这些前提。保留完整 Gauss 空间、全部重数、平移标记和中心扇区。

固定 \(u_0>0,\ u_n=2^n u_0\)，取对齐的格步数 \(k\) 逼近物理长 \(u_n\)，空间一律 \((4k,8k,32k)\)。先固定有限物理前缀、辅助盒和有理时长。对每个参考外盒先按原历史加细取第一层表，再沿原外盒提取第二层表，合称 \(\mathrm{orig}\)，最后才放大 \(n\) 或前缀长。所有形状在同一原格共用裸值。可先令 \(4\mid k\) 并对齐每个固定前缀的有限公分母，或用相容整数逼近。涉及概率律时所有弧均为整步。下极限在每一步按此先后取，不把一项较好的裸格值代作物理输入。

原一步实对称转移 \(T\) 两端各带半磁权，含点规投影。可先除首根。写 \(K_j=T^j,\ Z_j=\operatorname{Tr}T^j\)，实际核乘法用复合，概率密度中的相乘为逐点。相对于两片的积 Haar，整数步核严格正。连续和复幂只用于谱及希尔伯特空间估计，零根在正实部取零。本稿 \(x\) 是**全圆长除以 \(k\)**。令
\[
 \begin{aligned}
 z(x)&=\log Z_{kx},\qquad v(x)=z''(x)
     =\operatorname{Var}_{p(x)}(-k\log\lambda),
       \quad p_j(x)=\lambda_j^{kx}/Z_{kx},\\
 W(x)&=\min(x-1,32-x)\quad(1\le x\le32),\\
 J&=\tfrac12[z(1)+z(32)]-z(33/2)
    =\tfrac12\int_1^{32}W(x)v(x)\,dx,\qquad
 J_n=\lim_{\rm orig}J,\qquad Y_n=1+\sum_{0\le i<n}J_i .
 \end{aligned}                                                     \tag{AC1}
\]
在同一截面除首根不影响二次差。每个固定物理层上，正紧时段内任一固定阶谱导数一致有界，稍短正时长的热迹即可支配。沿原限导数也收敛，这可在稍大紧段用下一阶导数的界逐次取差商得到。下文 \(o_n(1)\) 总先在固定层送零，常数无须在 \(n\) 上一致。由第 102 轮上述各式，首根归零后
\[
 1+\lim_{\rm orig} z(1/2)\le C Y_n,\qquad
 \text{无严格有限初值}\ \Longrightarrow\quad
       Y_N\ge c\log N\quad(N\text{ 充分大}) .
                                                                    \tag{AC2}
\]
第二式用 \(A_n\le(256/45)J_n\)。严格有限初值在上游前提下给 \(\inf_\xi\Delta_\xi>0\)。特别 \(\liminf_N\sum_{n<N}J_n/\log N<45/256\) 充分。AC2 没有使用面积增长上端。

## 2　直接可问的测试

取整数 \(L\ge3\)，可随 \(n\) 改变，令
\[
 h=1/(4L),\qquad x_i=1+ih,\qquad
 I=\{-L,\ldots,125L-1\},\quad I_0=\{0,\ldots,124L-1\},
 \quad I_*=\{-L+1,\ldots,125L-3\}.
\]
对每个 \(i\in I_*\) 取 \(s=kx_i/2,\ l=kh\)，可取 \(32 L\mid k\)。掷公平位 \(B\in\{-1,+1\}\)。分别抽一只 \(2s\) 或 \(2s+l\) 的普通圆。从中指定一条长 \(s\) 的共用弧，另一条长 \(s+j l,\ j=(1+B)/2\)。在共用弧上取距各自端点 \(r\) 步的两片 \(W_r\)。题目只给这两片，隐藏标签和其余原场。记
\[
 \begin{aligned}
 p_{j,r}&=\frac{K_{s-2r}K_{s+2r+jl}}{Z_{2s+jl}},\qquad
 F_r=E[B\mid W_r]=\frac{p_{1,r}-p_{0,r}}{p_{1,r}+p_{0,r}},\\
 D_i(r)&=E F_r^2=\frac12\int\frac{(p_{1,r}-p_{0,r})^2}
                                        {p_{1,r}+p_{0,r}},\\
 r_*&=l/8,\qquad G_i=D_i(r_*)/D_i(0).
 \end{aligned}                                                     \tag{AC3}
\]
若分母为零，取 \(G_i=0\)。这是两个时长各自按原律积分。\(F_r\) 的范围为 \([-1,1]\)。\(D_i(r)\) 也等于用这两片预测公平位时，最优均方误差相对常数零降低的量。不能用某一分类器未能认出的次数给 \(D_i\) 上端。

取
\[
 L=L_n=1+\lceil 2\log_2(n+2)\rceil,\quad
 d_n=\underline{\lim}_{\rm orig}\max_{i\in I_*}D_i(r_*),\qquad
 g_n=\underline{\lim}_{\rm orig}
       \max_{\substack{i\in I_*\\D_i(0)\ge n^{-2}}}G_i
 \quad(n\ge1).
                                                                    \tag{AC4}
\]
空集最大值取零。下列三种输入**各自足够**。
\[
 \boxed{\begin{array}{ll}
 {\rm (a)}&\displaystyle \limsup_{n\to\infty} g_n<1/6561,\\[2mm]
 {\rm (b)}&\displaystyle d_n\to0,\qquad
       \liminf_{N\to\infty}
       \frac{\sum_{1\le n<N} L_n^2 d_n}{\log N}=0,\\[2mm]
 {\rm (c)}&\displaystyle \bar d_n=o\!\left(\frac1{n\log^2(n+2)}\right),
              \quad
 \bar d_n=\underline{\lim}_{\rm orig}
       \frac1{|I_*|}\sum_{i\in I_*}D_i(r_*).
 \end{array}
 \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0 .}                 \tag{AC5}
\]
例如 (a) 只要最终有严格余量地达到 \(1/7000\) 或以下。(c) 可每次均匀选一个 \(i\) 再给出该 \(i\) 下的预测，取平均时保留这个形状信息。用到的时长都在 \(3/4\) 至 \(32+1/4\) 之间。外移物理距离趋于 \(u_n/(32 L_n)\)，并未要求对所有整数温度同时成立。

若要**事先固定时长清单**，给定任意 \(\epsilon>0\)，固定一个满足
\(8/(L-1)<\min(1,\epsilon)\) 的整数 \(L\)。仍用 AC3–4 中的定义，只把 \(L_n\) 换成这个 \(L\)。有
\[
 \boxed{\quad g_n=O(n^{-\epsilon})\quad\text{或}\quad
         \bar d_n=O(n^{-1-\epsilon})
         \quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0 .\quad}    \tag{AC6}
\]
这里固定的是相对于 \(u_n\) 的温度比，两圆仍在同一格上，外移是 \(k/(32L)\) 步。AC5–6 都不用面积上端，也不用普通 S1 的特殊热秩分支。

分层读法也只使用 AC3 的普通场。在共用弧上预先取
\(0=r_0<r_1<\cdots<r_m=r_*\)。给 \(W_{r_{j-1}}\) 后中间的原开弧与位无关。因此
\[
 \begin{aligned}
 F_{r_j}&=E[F_{r_{j-1}}\mid W_{r_j}],\qquad
 \theta_{ij}=\frac{E\,\operatorname{Var}(F_{r_{j-1}}\mid W_{r_j})}
                        {D_i(r_{j-1})},\\
 G_i&=\prod_{j=1}^m(1-\theta_{ij})\le
                   \exp(-\textstyle\sum_j\eta_{ij}),
       \qquad 0\le\eta_{ij}\le\theta_{ij}.
 \end{aligned}                                                     \tag{AC7}
\]
零分母时取 \(\theta=1\)。两对片的坐标族不用嵌套。只条件在**两片**上时须用真实混合后验。若另给位和一批预定格室的全部补场，且不动 \(W_{r_j}\)，所得条件方差的平均只会更小。实际先选位，在对应的普通圆给补场后联合重抽这些格室，旧读数变化的均方除以 \(2D_i(r_{j-1})\) 可取为 \(\eta_{ij}\)。对任意同样支撑、保真平稳更新，改除以 \(4D_i(r_{j-1})\) 即可，两端各减同一条件均值。室间无共面、无共边时可条件独立重抽。均须保留碰到补场的原面。

在 AC5(a)，对入选时长有 \(\sum_j\eta_{ij}\ge9\) 即够，因为 \(e^{-9}<1/7000\)。可取 \(m\asymp 2^n/L_n\) 份尽量等长的段，固定原限后每段是上下有界的正物理宽。此时平均每段所需的降幅为 \(O(L_n 2^{-n})\)。各段可只更新旧片附近一批空间和时间直径有界的原格室。所需上端只问一种读数。这里没有证明实际降幅或生产格上一次真条件重抽的费用。

## 3　带权复时间估计

### 3.1　一对点的比较

以下凡出现 \(e^{t\mathcal L}\) 均指辅助算子，取
\[
 \mathcal L=(T^2-I_{\rm op})/2,\qquad
 c=\sqrt{1+\theta^2},\quad p=\frac{2c}{1+c},\quad q=\frac2{1+c}
       \quad(\theta\in\mathbb R).
\]
有 \(p+q=2,\ p=cq\)。设 \(F(t)=e^{(1+i\theta)t\mathcal L}F_0\)，
\(H(t)=e^{c(d-t)\mathcal L}H_d,\ 0\le t\le d\)，其中 \(F_0,H_d\) 是严格正连续函数。则
\[
         \frac{d}{dt}\int |F(t)|^p H(t)^q\le0 .                     \tag{AC8}
\]
这里的 \(i\theta\) 用虚数单位。实时间的辅助半群是
\(e^{-t/2}\sum_{j\ge0}(t/2)^j T^{2j}/j!\)，逐点保正。仅 \(T^2\) 的正核及其对称性用于下一步。

确实 \(\theta=0\) 时为常数。其它情形 \(p>1\)，在 \(F=0\) 处第一导数取零。标量对角项因 \(p=cq\) 相消。将 \(T^2\) 的核积分中 \((x,y)\) 与 \((y,x)\) 配对，除共同正常数和 \(H_xH_y\)。令 \(A=|F_x|/H_x,\ B=|F_y|/H_y\)。对相位差取最大值，所需不等式恰为
\[
 \sqrt{(A^{p-1}B+B^{p-1}A)^2+
           \theta^2(A^{p-1}B-B^{p-1}A)^2}
                       \le A^p+B^p .                               \tag{AC9}
\]
在 \(AB>0\) 时令 \(z_0=\tfrac12|\log(A/B)|\)，除以 \(2(AB)^{p/2}\) 后两侧平方为 \(1+c^2\sinh^2(qz_0)\) 与 \(\cosh^2(pz_0)\)。由 \(\sinh(cu)\ge c\sinh u\) 得证。零值取连续延拓。没有把 \(T\) 当作保持常数的马氏核。有限格紧空间上各次微分和积分均合法。

### 3.2　短弧的时间得分

取正整数 \(a,b,d\)，\(a>d\)。暂以 \(a\) 表示短弧格步数。固定核的一个端点，把 AC8 用在另一个端点，再对前一端点积分。取
\[
 f_t=e^{t\mathcal L}K_{a-d},\qquad
 M(t)=\int f_t K_b=\operatorname{Tr}(T^{a-d+b}e^{t\mathcal L}),
       \qquad \pi=\frac{f_d K_b}{M(d)} .
\]
积分不标变量时均为两片积分。以 \(F_0=K_{a-d},\ H_d=K_b\) 应用 AC8。初端用 \(p=q+2(p-1)\)，末端用 Hölder，得到
\[
 \begin{aligned}
 \int |f_{(1+i\theta)d}|^p K_b^q
        &\le M(cd)^q Z_{2(a-d)}^{p-1},\\
 \int |f_{(1+i\theta)d}|K_b
        &\le M(cd)^{1/c}
             [Z_{2(a-d)}Z_{2b}]^{(1-1/c)/2}.
 \end{aligned}                                                     \tag{AC10}
\]
令 \(\mu=(\log M)'(d),\ \sigma^2=(\log M)''(d)\)。在固定有限格，\(f_d\) 有严格正下端。第二行对数在零处取 \(\theta^2\) 项，左边为
\[
 \frac{d^2}{2}\left[E_\pi\!\left[\left(\frac{\mathcal L f_d}{f_d}\right)^2\right]
                                  -\frac{M''(d)}{M(d)}\right],
\]
其中第一项表示比值的二次矩。右边为
\(\tfrac12[d\mu-\log M(d)+\tfrac12\log(Z_{2(a-d)}Z_{2b})]\)。因得分均值为 \(\mu\)，得到有限格界
\[
 \boxed{\quad
 \operatorname{Var}_\pi\!\left(\frac{\mathcal L f_d}{f_d}\right)
 \le \sigma^2+
 \frac{\log Z_{2(a-d)}+\log Z_{2b}-2\log M(d)+2d\mu}{2d^2}.
 \quad}                                                            \tag{AC11}
\]
展开只在同一有限格求导，不把核的下端带入任何极限。右式首项是普通谱上的方差，后项在取回真整步后只余两段切线差。

### 3.3　取回原圆

以下取 \(x=(a+b)/k,\ \delta=d/k\)。假定 \((a-d)/k,b/k,\delta\) 在固定正紧段内。写
\[
 P_{a,b}=K_a K_b/Z_{a+b},\qquad
 {\cal E}(a,b,d)=
 \frac{z(2(a-d)/k)+z(2b/k)-2z(x)+2\delta z'(x)}{2\delta^2}.
                                                                    \tag{AC12}
\]
两个端点相对 \(x\) 的位移和为 \(-2\delta\)，故分子是两个非负切线差之和。它对 \(z\) 加任何仿射项不变。令 \(S=k\mathcal L f_d/f_d\)，直接由谱给
\[
 \begin{aligned}
 \|\pi-P_{a,b}\|_1&=O_n(k^{-1}),\\
 E_\pi S &=z'(x)+O_n(k^{-1}),\\
 \operatorname{Var}_\pi S&\le v(x)+{\cal E}(a,b,d)+O_n(k^{-1}),\\
 \left\|\,\pi(S-E_\pi S)-
    P_{a,b}\left(k\frac{\mathcal L K_a}{K_a}
                  -E_{P_{a,b}} k\frac{\mathcal L K_a}{K_a}\right)
                                               \right\|_1&=O_n(k^{-1}).
 \end{aligned}                                                     \tag{AC13}
\]
证明先除首根。对正根记 \(E=-k\log\lambda\ge0,\ m=k(\lambda^2-1)/2\)，则
\(0\le m+E\le E^2/k,\ |m|\le E\)。在 \(j=0,1,2\) 时
\[
 \left|m^j e^{\delta m}-(-E)^j e^{-\delta E}\right|
       \le C(1+E^{j+2})/k.
\]
乘上 \(\lambda^{a-d}\) 后可用更短正时间迹求平方和，零根不贡献。故
\[
 \|f_d-K_a\|_2+\|k\mathcal L(f_d-K_a)\|_2=O_n(k^{-1}),\qquad
 k^j M^{(j)}(d)=\partial_x^j Z_{kx}+O_n(k^{-1}).
                                                                    \tag{AC14}
\]
这里 \(Z_{kx}\) 的导数只在正实轴上取。分母 \(M(d),Z_{kx}\) 均至少一。分别乘 \(K_b\) 后用 Cauchy，AC11 乘回 \(k^2\)，即得 AC13。**末行只在一范数内取回中心化带符号密度**。没有把 \(\pi\) 上得分的二阶矩直接移到 \(P_{a,b}\) 上。在 AC3 上 \(f_d\) 可以对两个 \(b\) 共用，正是这一点允许下节使用有界读数。

## 4　两只原圆的标签有多少可见方差

在 AC3 取 \(r=r_*\)。短弧 \(a=s-2r_*\) 对两种位相同，长弧 \(b_j=s+2r_*+jl\)。设
\[
 m_i=h\int_{x_i}^{x_i+h}v(t)\,dt,\qquad
 H_i=m_{i-1}+m_i+m_{i+1}+m_{i+2}.
                                                                    \tag{AC15}
\]
\(m_i\) 在 \(I\) 上定义，\(H_i\) 在 \(I_*\) 上定义。二者写成极限量时加上标 \(\infty\)，逐项先取原限。它们只用于证明，AC3 的实际读数无需这些数值。

### 4.1　共用短弧迫使两种均值不同

给两概率密度 \(p_0,p_1\) 和一个共同实函数 \(S\)。均值分别为 \(\mu_j\)，方差为 \(V_j\)。在两均值的中点居中，用 Cauchy 得
\[
 (\mu_1-\mu_0)^2
 \le \left(\tfrac12\int\frac{(p_1-p_0)^2}{p_1+p_0}\right)
                 [2(V_0+V_1)+(\mu_1-\mu_0)^2].
                                                                    \tag{AC16}
\]
用 \(d=l/4\)，两只圆分别取 AC13 的 \(\pi_j\)。短弧及 \(d\) 相同，故 \(S=k\mathcal L f_d/f_d\) 是同一个函数。应用 AC16，均值之差乘 \(h\) 为 \(m_i+o_n(1)\)。因为
\[
 \frac{2(a-d)}k=x_i-h,\qquad
 \frac{2b_j}k=x_i+(2j+1/2)h,\qquad
 \frac{a+b_j}k=x_i+jh,
\]
AC12 的两个切线差由其端点间的 \(v\) 以三角权积分，权高至多 \(2h\)。故 \(h^2{\cal E}(a,b_j,d)\le16 H_i\)。

还须控制恰落在采样点的极窄峰。对 \(x=x_i+jh\)，谱上的中心化能量 \(U=E-E_{p(x)}E\) 满足
\[
 \log E_{p(x)} e^{\pm h U}
             =z(x\mp h)-z(x)\pm h z'(x)\le H_i .
\]
若 \(H_i\le1\)，由 \(\cosh u\ge1+u^2/2\)，
\(h^2v(x)\le2(e^{H_i}-1)\le4H_i\)。若 \(H_i>1\)，由凸性将步距换成 \(h/H_i\)，对应的对数矩至多一。因此在两端均有
\[
                  h^2 v(x_i+jh)\le4\max(H_i,H_i^2).
                                                                    \tag{AC17}
\]
没假设相邻两个峰宽与 \(h\) 可比。

记三角散度为 AC16 括号中的数。它等于 \(1-2\int p_0p_1/(p_0+p_1)\)，对两密度的一范数扰动至多付两倍误差和。故可用 AC13 **第一行**把 AC16 右侧有界的散度换回 \(D_i(r_*)\)。将 AC16 乘 \(h^2\)，得到
\[
 \boxed{\qquad
 m_i^2\le81\,\max(H_i,H_i^2)\,D_i(r_*)+o_n(1).
 \qquad}                                                           \tag{AC18}
\]
常数来自 \(1+4(4+16)=81\)。即使在固定物理层上 \(H_i\to0\)，上式也不先除小分母。

### 4.2　内侧两片及保留比例

在 \(r=0\)，对 \(p_{0,0}\) 而言密度比 \(p_{1,0}/p_{0,0}\) 是 \(K_{s+l}/K_s\) 除以它的均值。平方积分中分母正好消去。故
\[
 \begin{aligned}
 D_i(r_*)&\le D_i(0)\\
 &\le \min\left(1,\frac12
       \left[\exp\{z(x_i)+z(x_i+2h)-2z(x_i+h)\}-1\right]\right)\\
 &\le \min(1,m_i+m_{i+1})\le\min(1,H_i).
 \end{aligned}                                                     \tag{AC19}
\]
第一步用 AC7，第二步用 \((p_0+p_1)^{-1}\le p_0^{-1}\)，第三步用高为 \(h\) 的三角权和 \(e^u-1\le2u\) 于 \(0\le u\le1\)。当 \(m_i^\infty>0,\ H_i^\infty\le R m_i^\infty\) 时，AC18–19 给
\[
 \boxed{\quad
 \underline{\lim}_{\rm orig}D_i(r_*)\ge
    \frac{\min(1,m_i^\infty)}{81 R^2},\qquad
 \underline{\lim}_{\rm orig}G_i\ge\frac1{81 R^2}.
 \quad}                                                            \tag{AC20}
\]
第二式利用 \(\max(H,H^2)\min(1,H)=H^2\)。这给出了一个动力学限制。若一格承载相邻四格中一定比例的斜率变化，沿真实开弧只走 \(l/8\) 步，原来可见的标签方差必保留一定比例。

## 5　端部余量和时长数

### 5.1　挑出一格

下文 \(m,H\) 取固定层的原限，省略上标。由 AC1–2 及首根归零后的 \(z\) 递减、凸，
\[
 J_n\le31 L\sum_{i\in I_0}m_i,\qquad
 \sum_{i\in I}m_i\le4h\lim_{\rm orig} z(1/2)\le C hY_n .
                                                                    \tag{AC21}
\]
第一式用三角权最高 \(31/2\)，第二式用 \(x=3/4\) 处导数与 \(1/2\) 至 \(3/4\) 的割线。

任选 \(0<\rho\le1\)，令
\(w_i=\rho^{\operatorname{dist}(i,I_0)}\)，距离按格号计。取使 \(w_i m_i\) 最大的一格 \(i_*\)，只在证明中挑选。则
\[
 J_n\le 3844 L^2 w_{i_*}m_{i_*},\qquad
 R_\rho=1+2/\rho+1/\rho^2 .
\]
若 \(i_*\notin I_*\)，它离核心至少 \(L-1\) 格。若 \(i_*\in I_*\)，则 \(H_{i_*}\le R_\rho m_{i_*}\)。由 AC20 得到二择一
\[
 \boxed{\begin{aligned}
 &J_n\le C L\rho^{L-1}Y_n\\[-1mm]
 &\quad\text{或存在一个 }i\in I_*\text{ 满足}\\
 &\underline{\lim}_{\rm orig}D_i(r_*)\ge
       \frac{\min(1,J_n/(3844L^2))}{81 R_\rho^2},\qquad
   \underline{\lim}_{\rm orig}G_i\ge\frac1{81R_\rho^2}.
 \end{aligned}}                                                    \tag{AC22}
\]
在 \(J_n=0\) 时取第一行。这里同一个 \(i\) 适用于整层原限，先按每个普通总时长的热谱确定。没有对 \(\liminf\) 和变动位置的最大值作互换。

在 AC5(a) 取 \(\rho=1/2\)，有 \(R_\rho=9\)，\(81R_\rho^2=6561\)，\(L\rho^{L-1}\le L(n+2)^{-2}\)。若 AC22 的第二项给出的 \(D_i(r_*)\) 下界严格大于 \(n^{-2}\)，则在充分晚原格 \(D_i(0)\ge n^{-2}\)，由 AC4 有 \(g_n\ge1/6561\)。这被 (a) 排除。故充分晚有
\[
 J_n\le C L(n+2)^{-2} Y_n+C L^2 n^{-2}.
\]
因为 \(Y_n\ge1\)，递推 \(Y_{n+1}=Y_n+J_n\) 的乘法增量可和，\(Y_n\) 有界，违反无严格初值时的 AC2。

在 (b)，最终 \(d_n<1/6561\)，故 AC22 第二项若出现就给 \(J_n\le 3844\cdot6561 L^2 d_n\)。一般地，若
\[
 J_n\le a_n Y_n+b_n,\qquad a_n,b_n\ge0,\qquad \sum a_n<\infty ,
\]
则 \(Y_N\le e^{\sum a_n}(Y_{n_0}+\sum_{n_0\le n<N}b_n)\)。取 \(a_n=C L(n+2)^{-2}\) 即证 (b)。

在 AC6 取 \(\rho=(n+2)^{-2/(L-1)}\)，则
\(R_\rho^2\le16(n+2)^{8/(L-1)}\)。若 \(g_n=O(n^{-\epsilon})\)，它最终严格小于 \(1/(81R_\rho^2)\)。AC22 的第二项迫使 \(J_n\le C_L(n+2)^{8/(L-1)}n^{-2}\)，可和。若按 \(\bar d_n\) 检验，固定 \(L\) 有 \(d_n\le|I_*|\bar d_n\)，同一项给
\(J_n\le C_L(n+2)^{8/(L-1)}n^{-1-\epsilon}\)，也可和。第一项的 \(L(n+2)^{-2}\) 照旧可和。

### 5.2　只查均匀随机一格

在 AC5(c) 再取 \(\rho=1/2\)。设
\[
 M=\sum_{i\in I}w_i m_i,\qquad
 A=\{i\in I_*:H_i\le18 m_i,\ m_i>0\}.
\]
将有限和换序，\(\sum_{i\in I_*}w_i H_i\le9M\)。故坏格的加权质量至多 \(M/2\)。边界缺掉的质量至多 \(C 2^{1-L}hY_n\)。因此
\[
 \begin{aligned}
 M&\le 2\sum_{i\in A}m_i+C2^{1-L}hY_n,\\
 \sum_{i\in A}\min(1,m_i)&\le 81\cdot18^2 |I_*|\,\bar d_n .
 \end{aligned}                                                     \tag{AC23}
\]
第二式用 AC20 和有限和下极限。若右侧小于一，左侧可直接去掉截断。因此
\[
          J_n\le C L^2 \bar d_n + C2^{1-L}Y_n .
                                                                    \tag{AC24}
\]
(c) 给 \(\sum_{1\le n<N}L_n^2\bar d_n=o(\log N)\)，按上一节递推即证。更一般地，末尾只需 \(\limsup_n 81\cdot18^2 |I_*|\bar d_n<1\) 和该前缀和除以 \(\log N\) 的下极限为零。这里没有要求慢时长恰好不落在采样网点之间。

### 5.3　标准条件读数和精度

AC3 中若可以给 \(W_r\) 按真实后验独立补抽两枚标签，则二者乘积均值就是 \(D_i(r)\)，每次绝对值至多一。等价地，在混合律抽 \(W_r\)，给这两片后分别核算两种普通圆的条件权。已知的是实际圆律及公平先验，**后验的归一分母没有免费提供**。

也可从真实两片的前缀计算。对 \(j=0,1\) 依同一次序逐一读两片原空间边，\(p_{j,e}(u\mid\eta)\) 是给前缀后的下一边密度。按 [PM5–6](../physical-moment154/README.md)，以单位四元数写 \(u\)，在该只普通圆的真条件场读这条边六张面的另外三条边，形成合力 \(A\)，则
\[
 p_{j,e}(u\mid\eta)
   =E_j\left[\left.\frac{\exp(A\cdot u)}
              {\int_{S^3}\exp(A\cdot t)\,dt}\right|\eta\right],
 \qquad
 F_r=\tanh\!\left(\frac12\sum_{e}
                   \log\frac{p_{1,e}(u_e\mid\eta_e)}
                            {p_{0,e}(u_e\mid\eta_e)}\right).
                                                                    \tag{AC25}
\]
两边都使用**同一份**已读值。有限格正密度保证条件版本，可保留 \(6V\) 根边，\(V=1024k^3\)。全程不变裸参数、不插值任意面温度，也不拿 [RX155](../physical-resolve155/README.md) 的部分删面律冒充原圆。另一种标准读法是直接在 AC7 的原场给补场后真重抽，降幅用同一批格室的联合差平方。

(a) 涉及的 \(D_i(0)\) 至少 \(n^{-2}\)，故两项绝对误差 \(o(n^{-2})\) 足以分辨有固定余量的比例，筛选可保守纳入所有估计值达到 \(n^{-2}/2\) 的条目。(c) 需要 \(o(1/(n\log^2(n+2)))\) 的平均绝对误差。在能精确抽那两个后验标签的理想模型里，独立重复 \(O(\varepsilon^{-2})\) 次给单个均值均方根误差 \(\varepsilon\)，同样适用于随机选格的平均。若同时查最大值，须另控制所有位置的误差。AC25 的对数总误差绝对值若至多 \(\varepsilon\)，则 \(F_r\) 的误差至多 \(\varepsilon/2\)。逐边绝对相加会要求单项对数误差 \(O(\varepsilon/V)\)。这里说的加细一致精度只指最终有界期望，不指各条件积分。没有证明高维条件抽样或同一前缀下另一只圆的归一化能低成本实现。

### 5.4　只留三个时长，累计降幅改看对数

允许降幅随层号增长，还可在 [PM2](../physical-moment154/README.md) 的三只圆上直接做两次试验。取 \(a=k/2,\ b=16k,\ r_*=k/8,\ t=2r_*\)，令 \(P_{u,v}=K_uK_v/Z_{u+v}\)。表中每行独立掷公平位选择一列。预测者知道行号与设计，只给两片，隐藏列号。沿该行共用弧从两端各向内走 \(r_*\) 步。
\[
\begin{array}{c|c|cc|cc}
 &\text{共用弧长}&\text{起始 }-&\text{起始 }+&
                   \text{移后 }-&\text{移后 }+\\ \hline
 1&a+t&P_{a+t,a-t}&P_{a+t,b-t}&P_{a,a}&P_{a,b}\\
 2&b+t&P_{a-t,b+t}&P_{b-t,b+t}&P_{a,b}&P_{b,b}
\end{array}
\tag{AC25a}
\]
第二行走的是长臂。中间圆起始两片的间隔必须分行选定，移动后才有同一份中间律。记两行按 AC3 而得的预测方差为 \(D_1(r),D_2(r)\)，取
\[
        d_n^\circ=\underline{\lim}_{\rm orig}
                     [D_1(r_*)+D_2(r_*)]/2 .
\]
在有限格就有
\[
  (1-e^{-J})\max(1/2,(3-e^J)/2)\le D_1(r_*)+D_2(r_*),\qquad
  \boxed{\quad\limsup_n n d_n^\circ <45/512
                    \ \Longrightarrow\ \inf_\xi\Delta_\xi>0.\quad}
                                                                    \tag{AC25b}
\]
确实对 \(H(p,q)=\|\sqrt p-\sqrt q\|_2/\sqrt2\)，有
\(H(p,q)^2\le\tfrac12\int(p-q)^2/(p+q)\)。由 PM2，
\(H(P_{a,a},P_{b,b})^2=1-e^{-J}\)。在共同的 \(P_{a,b}\) 处用三角不等式再平方即得 \(1/2\) 那项。

另一个系数也逐点可核。令 \(x=\sqrt{P_{a,a}},\ y=\sqrt{P_{b,b}}\)，中间律为 \(e^Jxy\)。函数
\[
 A(u)=\frac{(x^2-u)^2}{x^2+u}+\frac{(y^2-u)^2}{y^2+u}
\]
是凸的，且 \(A(xy)=(x-y)^2,\ A'(xy)=-2(x-y)^2/(x+y)^2\)。用切线估 \(A(e^Jxy)\)，再用 \(xy/(x+y)^2\le1/4\)，积分除二即得。于是先有 \(J_n\le-\log(1-4d_n^\circ)=O(1/n)\)，再有 \(J_n\le (2+o(1))d_n^\circ\)。由 AC2 得后式。

例如，在每行的原圆上使用 AC7 的分层重抽。只要充分晚的各层在同一批原格上有
\[
            D_j(0)\ge 1/(16n)
              \quad\Longrightarrow\quad
                   \sum_i\eta_{ji}\ge\log n+3,\qquad j=1,2 ,
                                                                    \tag{AC25c}
\]
就有 \(n d_n^\circ\le 1/16\)。两行都可用 \(\asymp2^n\) 份固定正物理宽度的层。这里直接读最终两个有界预测的绝对精度为 \(o(1/n)\)，用累计降幅时还须对每步分母保留余量。AC25c 将初始方差只按一估计，未给常数降幅。AC5(a) 才把累计要求压到与层号无关。

## 6　独核 BA6 并去掉截断

本节改回 [BA2–5](../physical-balance155/README.md) 的原两步读数，不再按 AC3 混合。全长 \(2s=kx,\ k/2<s<16k,\ w_s=kW(x)/2\)。在对径片 \(X,Y\) 记
\[
 U_s=K_{s+2}/K_s,\quad c_s=Z_{2s+2}/Z_{2s},\quad
 A_s=\tfrac k2(U_s/c_s-1),\quad V_s=E_{P_{s,s}} A_s^2.
\]
共用半圆内的两片 \(W_r\) 仍按 AC3 取法。将另一条半弧加两步，在共用弧中条件桥相同，故
\[
 \begin{aligned}
 F_{s,r}=E[A_s\mid W_r]
      &=\tfrac k2\left(\frac{K_{s+2r+2}}{c_s K_{s+2r}}-1\right),
       \quad B_s(r)=E_{P_{s-2r,s+2r}} F_{s,r}^2,\\
 V_s&=\tfrac{k^2}{4}
       \left(\frac{Z_{2s}Z_{2s+4}}{Z_{2s+2}^2}-1\right)
          =v(x)+O_n(k^{-1}).
 \end{aligned}                                                     \tag{AC26}
\]
等号用 [PM2](../physical-moment154/README.md) 的中间圆。也能从 BA4 直接把 \(K_s\) 与 \(A_s\) 的逐点乘积展开后复合。\(F_{s,r}\) 方差随 \(r\) 非增，只因给外一对片后的内桥把前一个条件均值送到后一个。以 \(a=s-2r,\ b=s+2r\)，在给 \(W_r\) 的短弧加两步，得到另一得分
\[
 G_{s,r}=\frac{k}{2}\left(\frac{K_{a+2}}{c_s K_a}-1\right),
       \qquad E_{P_{a,b}} F_{s,r}G_{s,r}=V_s .
                                                                    \tag{AC27}
\]
分别加两步与同时加四步的归一化核对即可。**不对 \(G_{s,r}\) 直接假定二阶矩的一致上端**。

### 6.1　带截断的短弧配对

保持 \(a,b,d\) 满足 AC13 的紧段条件。对两步预测有
\[
 \boxed{\qquad
 V_s\le\sqrt{B_s(r)}\,\sqrt{v(x)+{\cal E}(a,b,d)}+o_n(1).
 \qquad}                                                           \tag{AC28}
\]
在固定物理层和所定紧段内误差一致。证明需要在加两步的**短弧**上截断配对，真正截断的是内侧试量。

令 \(L'=k^{1/4}\)，将 \(A_s\) 截到 \([-L',L']\) 为 \(A^c\)，记 \(F^c=E[A^c\mid W_r]\)。有
\[
 E[A_s^2{\bf1}_{|A_s|>L'}]=O_n(k^{-1/2}),\qquad
 E_{P_{a,b}}F^cG_{s,r}=E_{P_{s,s}} A^c A_s .
                                                                    \tag{AC29}
\]
首式独核如下。设 \(H_t=K_t/\sqrt{Z_{2t}}\)，\(D=H_{s+2}-H_s\)。核在热时间稍扩的正紧段有二阶导数二范数 \(O_n(k^{-2})\)。在 \(|D|>\alpha H_s\) 上按 \(D\) 的符号选反向，令 \(m=\lceil2/\alpha\rceil\)，取 \(\alpha\asymp L'/k\)。由 \(H_{s\mp2m}\ge0\)，两种方向之一的余项 \(|H_{s\mp2m}-H_s\pm m D|\) 至少 \(m|D|/2\)。两余项各自的二范数至多 \(C_n m^2/k^2\)。故该区间的 \(\int D^2\le C_n/(k^4\alpha^2)\)。由 \(E(H_{s+2}/H_s)=1+O_n(k^{-2})\) 得首式。第二式用共同长弧 \(b\) 内从两端各入 \(r\) 的同一个真桥。加两步的短弧配这个桥后，推到内片的密度比正是 \(1+2 A_s/k\)。所以截断不破坏配对。

用 AC13 的末行，注意其括号内是 \(c_s G_{s,r}\)，而 \(c_s=1+O_n(k^{-1})\) 在首根归零后成立。则
\[
 \begin{aligned}
 E_\pi F^c(S-E_\pi S)&=c_s E_{P_{s,s}} A^c A_s +O_n(L'/k)
                       =V_s+o_n(1),\\
 E_\pi(F^c)^2&\le E_{P_{a,b}}(F^c)^2+O_n((L')^2/k)
                       =B_s(r)+o_n(1).
 \end{aligned}
\]
后式用条件期望的二范数收缩及 AC29。Cauchy 和 AC13 即证 AC28。若用 \((k/2)\log U_s\) 在各自的 \(P_{s,s}\) 下居中，再进行同一真桥预测，则 [PM25–28](../physical-moment154/README.md) 的三步不等式和正差商尾给二范数误差 \(O_n(k^{-1}\log k)\)。AC28 两边可整体替换，对极小分母不先取比。

### 6.2　全区间的明确常数

对 \(0\le r_s\le w_s/64\) 取任意预定整数，定义
\[
 {\cal B}=\frac2{k^2}\sum_{k/2<s<16k} w_s B_s(r_s),\qquad
 {\cal V}=\frac2{k^2}\sum_{k/2<s<16k} w_s V_s,\qquad
 C_*=1+32\left[\log(1024/713)-5/16\right].
                                                                    \tag{AC30}
\]
有
\[
 \boxed{\qquad
 \frac{J_n}{C_*}\le \underline{\lim}_{\rm orig}{\cal B}
       \le\overline{\lim}_{\rm orig}{\cal B}
       \le\lim_{\rm orig}{\cal V}=J_n,\qquad C_*<2.584 .
 \qquad}                                                           \tag{AC31}
\]
故在同一上游前提下，仅须
\[
 \liminf_{N\to\infty}
  \frac{\sum_{n<N}\underline{\lim}_{\rm orig}{\cal B}}{\log N}
                <\frac{45}{256 C_*}
 \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0 .
                                                                    \tag{AC32}
\]
这里不用先假定 \(\underline{\lim}_{\rm orig}{\cal B}\to0\)。读数仍是 BA 的两步核比，有效差精度为 \(k^{-1}\) 量级，AC5 的有界标签另有其精度。

证明。右端等号由 AC26 及网距 \(2/k\) 的 Riemann 和，正是 AC1。另可用 BA8 的整数三角差，\(V_{s-1}\) 与 \(V_s\) 平移一步共付 \(O_n(k^{-1})\)。左端先限制到 \(W(x)\ge\eta>0\)。取 \(d/k=W(x)/8\) 向下取整。\(4r_s/k\le W/32\)。AC12 左右两个切线差向左的半径至多 \(9W/32\)，向右至多 \(W/32\)。因此
\[
 {\cal E}\le E_*(x)+o_{n,\eta}(1),\qquad
 E_*(x)=\frac{32}{W(x)^2}\left[
 \int_0^{9W(x)/32}(9W(x)/32-u)v(x-u)\,du+
 \int_0^{W(x)/32}(W(x)/32-u)v(x+u)\,du\right].
                                                                    \tag{AC33}
\]
各项非负，求和时不要求 \(r_s\) 连续。交换积分，对于 \(0<\alpha<1\)，用 \(W(x)\le W(y)+|x-y|\) 得
\[
 \int_{x>y}\left(\alpha-\frac{x-y}{W(x)}\right)_+dx
 \le W(y)\int_0^{\alpha/(1-\alpha)}
               \left(\alpha-\frac u{1+u}\right)du
 = W(y)[-\log(1-\alpha)-\alpha].
\]
右移同理。代入 \(\alpha=9/32,1/32\)，有
\(\int W E_* \le(C_*-1)\int W v\)。将 AC28 乘 AC30 的权求和后用 Cauchy，取原下极限得
\(J_n-O_n(\eta^2)\le\sqrt{C_*J_n\underline{\lim}_{\rm orig}{\cal B}}\)。
右侧积分估计用的是每个固定层的光滑谱函数，端部遗漏按 \(v=O_n(1)\) 估计。让 \(\eta\downarrow0\) 得 AC31，\(J_n=0\) 直接由上端。AC31 单独重证 BA6 并给更强下端，不依赖 BA13–18 的对数核比较。

另对照 BA 的原证明。BA11 用短弧加两步的开根差时，截断上端 \(\sqrt{k}\) 所付余项在乘回 \(k\) 后是 \(O_n(k^{-1/2})\)。BA15 只用导数反向的整数网点非负。BA16 先减短核 \(F\)，才有两因子各 \(O(\sqrt X)\)。BA17a 的加权最大点离中心小于 \(1/4\)，因 \(64X/16>2X\)，所以可在半径 \(1/4\) 上作半盘比较。BA18 的远段积分先换非负积分给对数核，按格点求和时奇点最近项确须保留。BA19 的端部用固定有限层后再取层数极限。没有发现这些环节改变 BA6 结论的错误。

## 7　固定 \(k/64\) 和 BA22–24、BA34 的独核

仍用 BA 的两步试量。取 \(r=k/64,\ d=k/16\)，半圆范围同 AC26。在 AC12 两端点都落在全时长 \(x\in[1/2,34]\) 内。设
\(X^\#=\tfrac12[z(1/2)+z(34)]-z(69/4)\)。减去两端割线，凸性给整个区间上剩余函数在 \([-2X^\#,0]\) 内。在 \([1,32]\) 用左右割线夹导数，导数绝对值至多 \(4X^\#\)。由 AC28–30，
\[
 \begin{aligned}
 V_s^2&\le B_s(r)\,[v(x)+C X^\#]+o_n(1),\\
 V_s&\le \Gamma_s[v(x)+C X^\#]+o_n(1),\qquad
                  \Gamma_s=B_s(r)/V_s,\\
 J_n^2&\le C X_n^\# b_n^*,\qquad
 b_n^*=\underline{\lim}_{\rm orig}{\cal B}(r),\qquad
 X_n^\#=\lim_{\rm orig}X^\#\le C Y_n .
 \end{aligned}                                                     \tag{AC34}
\]
第二式直接在 AC28 对两倍乘积用 \(2ab\le a^2+b^2\)，不除小量。零方差取零比例。第三式用 \(J\le X^\#\) 及同一权 Cauchy，末步用 AC2。特别
\[
 \boxed{\quad
 \liminf_N\frac{\sum_{n<N}\sqrt{b_n^*}}{\sqrt{\log N}}=0
 \quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0 .
 \quad}                                                            \tag{AC35}
\]
因为 \(\sqrt{Y_{n+1}}-\sqrt{Y_n}\le C\sqrt{b_n^*}\)。这加强 BA22(i) 的 \(\log\log N\) 分母。

### 7.1　原来按时长均匀的比例

核对 BA22(ii) 时采用其额外的[同表面积上端](../../2026-12-14/physical-affine102/AREA.md)，从而 \(Y_n=O(4^n)\)。首根归零后在 \([1,32]\) 有 \(v(x)\le C(1+z(1/2))^2\)，可用 AC17 的同一矩估计，在正紧内用 \(\pm1/4\) 割线。故 AC34 第二式对所有 \(s\) 平均后给
\(J_n\le C Y_n^2 c_n\)，其中 \(c_n\) 是 BA20 的均方根比例的原下极限。由
\(1/Y_n-1/Y_{n+1}\le C c_n\)，无严格初值时求尾和得
\(\sum_{n\ge N}c_n\ge c4^{-N}\)。BA22(ii) 的尾和顺序及 \(4^N\) 系数正确。

BA23 的每步塔式只用了原圆上共用弧的 Markov 性，可照 AC7 用 \(A_s\) 代替标签。零分母后方差始终为零。联合重抽保守下端的分母 \(2\operatorname{Var}\) 和只保稳时的 \(4\operatorname{Var}\) 次序正确。逐项乘 \(1-\theta\le e^{-\eta}\)，在均方根里须取 \(e^{-2\sum\eta}\)。故 BA24 确由 BA22(ii) 得出。没有把整圆在时间层上的传播步数当作 Hamiltonian 能量。

### 7.2　方差加权的有限时间表

在 BA34 原来的网格上同样保留面积上端。令 \(M=4^n\)，\(x_i\) 为 \([1,32]\) 的 \(M\) 个等分中点，\(2s_i=kx_i\)，\(v_i=V_{s_i},\ g_i=\Gamma_{s_i}\)。则
\[
 \boxed{\quad
 \forall\,\epsilon>0,\quad
 \limsup_{n\to\infty}\underline{\lim}_{\rm orig}
 \frac{\sum_i v_i\,
        {\bf1}_{\{v_i\ge n^{-2},\ g_i\ge\epsilon/(n\log n)\}}}
      {M n^{-2}+\sum_i v_i}=0
 \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0 .
 \quad}                                                            \tag{AC36}
\]
这里只从 \(n\ge2\) 起算。BA34 采用更小门槛 \(\epsilon 4^{-n}\)，故亦成立。

复查等分网格的用途。记 \(S_0=1+z(1/2)\ge1\)。在固定 \(n\) 的充分晚原格有 \(S_0\le C Y_n\le C' M\)。谱上 \(x\ge1\) 的热权取 \(E>L\) 的零阶和二阶矩之和至多 \(C\exp(S_0-L/4)\)，由 \(e^{-E/2}\) 提出短时迹即可。取 \(L=8S_0\) 分段得全二阶矩 \(O(S_0^2)\)。再取 \(L=C_0(S_0+\log(n+2))\)，在
\(v(x)=\frac12\sum_{a,b} p_a(x)p_b(x)(E_a-E_b)^2\)
中去掉任一能量超过 \(L\) 的项代价 \(O(n^{-3})\)。保留项的热权在同格内之比不超过 \(\exp(C(L+S_0)/M)\)，因 \(|z'|\le C S_0\)。此常数可依赖同一历史，独立于 \(n\)。AC26 给
\[
 J_n\le C\left(n^{-3}+
          \underline{\lim}_{\rm orig}\frac1M\sum_i v_i\right).
                                                                    \tag{AC37}
\]
所以网格足以捕捉窄峰，未用固定步距代替 BA34 的指数细网。

无严格初值时，由 AC2 有 \(Y_n\ge c_0\log n\) 于充分大 \(n\)。只保留 \(J_n\ge c_0/(4n)\) 的项，令加一后的前缀为 \(Y'_n\)。扣除量至多 \((c_0/4)\log n+O(1)\)，故 \(Y'_n\asymp Y_n\)。存在无穷多个保留的 \(n\) 满足
\[
                    J_n/Y_n\ge c_1/(n\log n).
                                                                    \tag{AC38}
\]
否则最终
\(\log Y'_{n+1}-\log Y'_n\le J_n/Y'_n\le Cc_1/(n\log n)\)
在保留项成立，其余为零。取 \(c_1\) 足够小，求和违反
\(\log Y'_n\ge\log\log n-O(1)\)。

在这些层，AC37 给平均方差至少 \(c J_n\)。在 \(g_i<\epsilon/(n\log n)\) 的格点，AC34 第二式用 \(v(x_i)=v_i+o_n(1)\) 后移项，有
\(v_i\le C\epsilon Y_n/(n\log n)+o_n(1)\le C'\epsilon J_n+o_n(1)\)。
低于 \(n^{-2}\) 的方差对平均的贡献也可忽略。故固定充分小的 \(\epsilon>0\)，在这些层的充分晚原格上 AC36 的比至少 \(1/3\)，矛盾。这个改进保留 BA34 原来的外移宽度与方差加权。由 BA23，对 \(v_i\) 抽到的可见时长若以趋一概率有
\(\sum_j\eta_{s_i j}\ge(1+\epsilon)\log n\)，也已足够。AC5(a) 中的常数 9 则用于另一种有界标签、另一组时长和另一外移宽度。

## 8　只观察固定物理宽度的一条时间带

### 8.1　两只普通圆，两个相同位置

另取 \(0<\alpha\le1/2,\ a=\alpha k\)。在 \(k\) 与 \(32k\) 两只原圆上，**都在 \(0,a\) 取两片**。写
\[
 D(\alpha)=\tfrac12\int
 \frac{(P_{a,k-a}-P_{a,32k-a})^2}{P_{a,k-a}+P_{a,32k-a}},\qquad
 d_n(\alpha)=\underline{\lim}_{\rm orig}D(\alpha).
\]
给两片后，宽为 \(a\) 的带内条件律相同，故直接给这条带的全体内部原场也得到同一个后验。在固定层上取 \(d=a/2\) 对齐，用 AC13、16，得
\[
 \begin{aligned}
 J_n &\le C Y_n \sqrt{d_n(1/2)},\\
 J_n &\le C \big(Y_n+2^{5n/2}\big)\sqrt{d_n(\alpha_n)},
               \qquad \alpha_n=2^{-n-2}.
 \end{aligned}                                                     \tag{AC39}
\]
确实，均值差为 \(z'(32)-z'(1)+o_n(1)\)，且
\(J\le(31/4)[z'(32)-z'(1)]\)。均值差及两个 \(v\) 的平方根都由 \(C Y_n\) 上控，用 AC2、17 的割线和矩估计。首根归零后 AC12 的分子至多 \(2z(\alpha)\)。当 \(\alpha=1/2\) 用 AC2。当 \(\alpha=\alpha_n\) 时，短弧物理宽为 \(u_0/4\)，原限的 \(z(\alpha_n)\le C(u_0)2^{3n}\) 由[第 85 轮 (P1)](../../2026-12-12/physical-thermal85/PRESSURE.md) 的正时间空间体积上端。再除以 \(2(d/k)^2\) 只付 \(C2^{5n}\)。因此辅助得分 \(S/u_n\) 在第二种几何中的方差上端为 \(C(2^{3n}+Y_n^2/u_n^2)\)。这里仍只在两份辅助概率上使用这一方差，AC16 的散度一步返回原圆。

分别对 \(\log Y_n\) 作差和在 \(Y_n\) 上用 AC22 后的可和递推，有
\[
 \boxed{\quad
 d_n(1/2)=o\!\left(\frac1{n^2\log^2 n}\right)\quad\text{或}\quad
 d_n(\alpha_n)=o\!\left(\frac{2^{-5n}}{n^2}\right)
      \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0 .
 \quad}                                                            \tag{AC40}
\]
第一项只问相同半个底长上的两片，第二项的物理带宽在所有层相同，三根空间轴继续共同放大。若只在短圆抽前缀，可用 [PM16–17](../physical-moment154/README.md) 的 \(C_P\) 乘 6 上控 \(D(\alpha)\)，因为其 PM18 证明直接上控的是三角散度。仍要在同一前缀下预测两份密度，不能只测任意一对局部试量的均值差来代替散度上端。

### 8.2　四只普通圆，只查一个位置的四份条件密度

还有一个带符号的读法。它不用 AC11，也不需构造后验。在同一物理层取
\[
 a_0=\alpha k,\quad a_1=2\alpha k,\qquad
 b_0=(1-\alpha)k,\quad b_1=(32-2\alpha)k,\qquad
 P_{ij}=K_{a_i}K_{b_j}/Z_{a_i+b_j}.
\]
四个普通圆各取相隔 \(a_i\) 的两片。各圆都在同一份两片取值上写密度。逐场有
\[
 \begin{aligned}
 C_\alpha
  &=\log\frac{P_{10}P_{01}}{P_{00}P_{11}}
    =z(1)+z(32)-z(1+\alpha)-z(32-\alpha),\\
 \frac{4\alpha}{31}J&\le C_\alpha\le 2J .
 \end{aligned}                                                     \tag{AC41}
\]
每种开核在分子分母各一次，全部约去。在 \([1,32]\)，\(C_\alpha\) 对 \(v\) 的积分核是 \(\min(\alpha,W)\)，直接与 AC1 比较即可。对 \(\alpha=\alpha_n\)，只读实际物理宽 \(u_0/4,\ u_0/2\) 的片对，四圆总长为 \(u_n,\ u_n+u_0/4,\ 32u_n-u_0/4,\ 32u_n\)。读点的物理时间跨度不再增长。

按 PM §2.1 的相同次序揭开两张空间片。两棵树上的边先读，独立点规使它们在每种律下都为乘积 Haar，与树规后的其余场独立。余下 \(4V+2\) 个位置包括六圈。按 \(P_{00}\) 抽一份前缀和下一边 \(u\)，位置 \(e\) 事先均匀选。用 AC25 的四元数合力分别在四只普通圆上给同一前缀算下一边密度，记
\[
       B_e=\log\frac{p_{10,e}(u\mid\eta)p_{01,e}(u\mid\eta)}
                        {p_{00,e}(u\mid\eta)p_{11,e}(u\mid\eta)} .
\]
不用逐位置符号，精确地
\[
 \boxed{\begin{aligned}
 &C_\alpha=(4V+2)\, E_{e,P_{00}}B_e,\\
 &\liminf_N\frac1{\log N}\sum_{n_0\le n<N}
       \alpha_n^{-1}\lim_{\rm orig} (4V+2)\, E_{e,P_{00}}B_e
            <\frac{45}{1984}
       \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0 .
 \end{aligned}}                                                    \tag{AC42}
\]
第二行亦可把 \(\alpha_n\) 换成任意事前对齐、逐层固定的 \(0<\alpha_n\le1/2\)。若用 PM4 的对数裸轨道，六圈可整个略去，系数改成 \(4V-4\)。此时每层 \(4V/k^3=4096\)。需要分辨的是 \(O(\alpha_n/(nk^3))\) 量级的有符号平均并保留常数余量。各项可能相消。四次条件积分都是普通圆上给原片前缀的条件律，局部合力只用六张真面。没有声称未知条件律可由无条件的邻域边缘替代。

### 8.3　同一前缀跨四只圆的对数可积性

给出 AC42 在有参考面的位置上的精度核查。对每个固定层，所有固定阶的 \(B_e\) 绝对矩都有加细一致上端，常数可以随层增长。这里不能直接套用 PM8 的几何平均。用 \(R=P_{00}\)，先证
\[
    E_R(R/P_{ij})^{1/1024}\le C_n .
                                                                    \tag{AC43}
\]
按原限对齐偶步。任一弧长 \(t\) 加 \(2m\le t\) 步，取 \(c_1+c_2=t-m\) 尽量等长，将 [PM26](../physical-moment154/README.md) 用在 \(T^m\) 和 \(K_{c_1}(X,\cdot),K_{c_2}(Y,\cdot)\)，得
\[
    K_{t+2m}(X,Y)
         \ge\frac{K_t(X,Y)^3}
                {K_{2c_1}(X,X)K_{2c_2}(Y,Y)} .
\]
\(a_1/a_0=2,\ b_1/b_0\le62\)，至多六次不超过加倍的增长就够。每条弧迭代后分子为原核的 \(q=3^j\) 次幂，分母是若干对对角核的幂积，每对读两端各一次，指数之和为 \((q-1)/2\)。每个对角核积分是正时长的迹，各时长与 \(k\) 之比在固定层有正下端。令 \(\tau=1/1024\)。在 \(R^{1+\tau}P_{ij}^{-\tau}\) 中，原两开核的指数分别为 \(1-(q_1-1)\tau,1-(q_2-1)\tau\)，均非负。用二范数估它们，用一范数估每一对对角核。Hölder 所用倒指数之和恰为
\[
 \frac{2-(q_1+q_2-2)\tau}{2}+\frac{(q_1+q_2-2)\tau}{2}=1 .
\]
归一化配分在固定层也有上端，证得 AC43。

在任一已读前缀，\(R_{\le e}/P_{\le e}\) 是 \(R/P\) 在 \(P\) 下的条件均值，故 AC43 用 \(1+\tau\) 次凸性保留。记 \(r_e=p_{00,e}\)，\(B_0=c_{6\beta}^{-1}\) 为 PM5 的热浴密度上端。对 \(p_e=p_{ij,e}\) 有
\[
   \frac{B_0}{p_e}
   =\frac{B_0}{r_e}\,
      \frac{R_{\le e}}{P_{\le e}}\,
      \frac{P_{<e}}{R_{<e}},\qquad
       E_R(B_0/p_e)^{1/2048}\le C_n .                              \tag{AC44}
\]
第一因子用有参考面的 PM7–8 在 \(R\) 自身的负半阶矩，第二用 AC43，第三的期望为一。Hölder 可取 \(1/(2+1024+1)\)，再减至所写值。AC42 中 \(\log B_0\) 相消。这只给跨前缀对数的一致矩，不保证 PM9 原来截停方式的二阶矩。

例如每次独立抽一份给定前缀的合力，以 PM5 密度在 \(u\) 处的值除以 \(B_0\) 为接受概率，记首次通过的序号为 \(G\)。另取独立正整数 \(L_*\) 使 \(\Pr(L_*\ge j)=j^{-2}\)。试到 \(G\wedge L_*\)，输出 \(\sum_{j<G,\ j\le L_*}j\)。给定前缀和 \(u\)，均值正好是 \(-\log(p_e/B_0)\)，独立条件合力的期望次数小于二。该输出非负，逐项对调期望合法，四份按 AC42 的符号组合。由 AC44，其 \(1+\eta\) 次绝对矩在固定层有上端，可取 \(\eta=1/8192\)。确实令 \(N_*=\min(G-1,L_*)\)，用 \(\Pr(N_*\ge j)=(1-p_e/B_0)^j j^{-2}\) 求 \(E N_*^{2+2\eta}\)，上端为 \(C_\eta(B_0/p_e)^{2\eta}\)。这个无偏构造可能有很重的尾，没有给它有限方差或实际运算上端。

### 8.4　同一四圆公式的有界标签读法

如果给定两片后能独立重抽真实的圆标签，AC41 还有一种只读一位的方式。均匀抽一对位 \((i,j)\)，抽对应的普通圆及其指定两片。给定这两片，按真实后验再独立取一对位 \((i',j')\)。只在 \(i\ne i'\) 且 \(j\ne j'\) 时接受。接受时若两对位为 \(10,01\) 的任一排列，输出 \(+1\)，另两种排列输出 \(-1\)。拒绝则从头独立再做，**连两片一起重抽**。

记 \(M=\frac14\sum P_{ij}\)，给片后的标签概率为 \(q_{ij}=P_{ij}/(4M)\)。两份标签此时同律独立。两种接受信号的条件概率之比为 \(q_{10}q_{01}/(q_{00}q_{11})=e^{C_\alpha}\)，不依赖片值。因此
\[
 \begin{aligned}
 E[\mathrm{输出}\mid\mathrm{接受}]&=\tanh(C_\alpha/2),\\
 \Pr(\mathrm{接受})&=\frac18\int
       \frac{P_{00}P_{11}+P_{10}P_{01}}{M}
      \ \ge\ \frac14\left(\int\sqrt{P_{00}P_{11}}\right)^2 .
 \end{aligned}                                                     \tag{AC45}
\]
第二行用 AC41 的 \(C_\alpha\ge0\) 和 Cauchy。AC43 及 Jensen 给亲和度至少 \(C_n^{-512}\)，因为在 \(R=P_{00}\) 下
\(E_R[(\sqrt{P_{11}/R})^{-2/1024}]\le C_n\)。所以固定物理层的平均尝试次数有加细一致上端，但这个上端随 \(n\) 可能非常大。若接受后输出的原限均值为 \(o(\alpha_n/n)\)，则 \(C_{\alpha_n}=o(\alpha_n/n)\) 在逐层原限成立，AC42 给共同正隙。取 \(\alpha_n=2^{-n-2}\) 时只读固定物理带内的两片。后验计算包含完整归一化，若不直接给出这种条件抽样，仍可用 AC25 的同前缀密度乘积计算。AC45 本身没证明后验抽样能在生产格上实现。

## 9　短弧读数也可直接用未改动原场的对数

AC13 只在一范数内传递带符号密度。现在证明，真的**对数**核比在任一不等长圆上都有加细一致的固定阶矩，二阶矩还可以保留 AC11 给出的线性曲率费用。这一节不预设弱场展开。末尾 AC52–53 用同一个路径估计改进 AC42 的独立条件读数代价。

### 9.1　将三步不等式沿路径求和

令 \(f,g\) 严格正，\(M_j=\langle f,T^j g\rangle,\ N=\|f\|_2\|g\|_2\)。在有限格对任意 \(m\ge1,\ r\ge0\) 整数有
\[
 \boxed{\quad
 \left(\frac{M_{m+2r}}{N}\right)^{1/(m+2r)}
      \ge\left(\frac{M_m}{N}\right)^{1/m}.
 \quad}                                                            \tag{AC46}
\]
只需 \(T\) 的核非负对称，以下在严格正情形证明。固定 \(m\)，置 \(f_i=T^i f,\ g_i=T^{m-i}g,\ \rho_i=f_i g_i/M_m\)，令 \(R_i=E_{\rho_i}\log(f_i/g_i)\)。在第 \(i\) 步的两点律 \(f_{i-1}(x)T(x,y)g_i(y)/M_m\) 下，函数
\[
             \frac{g_{i-1}(x)f_i(y)}{f_{i-1}(x)g_i(y)}
\]
的均值恰为 \(M_{m+2}/M_m\)，对数均值恰为 \(R_i-R_{i-1}\)。这就是 [PM26](../physical-moment154/README.md) 在每一步取对数后保留两个边缘项。沿 \(i=1,\ldots,m\) 用 Jensen 再相加，
\[
 \begin{split}
 m\log(M_{m+2}/M_m)&\ge R_m-R_0\\
 &=2\log(M_m/N)
     +D_{\rm KL}(\rho_m\Vert g^2/\|g\|_2^2)
     +D_{\rm KL}(\rho_0\Vert f^2/\|f\|_2^2).
 \end{split}
\]
得相隔两步的结论，逐次复用即可。非负 \(f,g\) 取正近似。可把 AC43 的六次加倍换成一次 AC46，下面更重要的是步距很短的情况。

### 9.2　小核处向后取样

以下 \(a/k,b/k\) 在固定正紧段，取 \(c\) 为不超过 \(a/4\) 的最大偶整数。在固定的两片 \(X,Y\) 处令
\[
 D=\sqrt{K_c(X,X)K_c(Y,Y)},\qquad
 F(v)=K_{a+kv}(X,Y)/D,\qquad y=F(0),\quad y_+=F(2/k).
\]
先除首根。在 \(\Re(a+kv)>c\) 有一份模至多一的解析版本。确实把两端 \(K_{c/2}\) 的行向量与中间 \(T^{a+kv-c}\) 配对，后者算子范数至多一。因而零点附近固定小实段上每个固定阶导数有一致上端。\(0<y,y_+\le1\)，且 \(\|D\|_2=Z_c\)。

取 \(m=\lfloor a/2\rfloor\)。在长 \(t\) 弧分出 \(i+j=t-m\) 的两端，\(i,j\) 尽量等长。只取 \(a-t\) 非负偶数且至多 \(a/8\)，于是充分晚有 \(2i,2j\ge c\)。用首根归零后的对角核递减和 AC46，\(f=K_i(X,\cdot),\ g=K_j(Y,\cdot)\) 有 \(N\le D\)。从 \(t\) 推到 \(a\)，另从 \(a\) 推到 \(a+2\)，得
\[
       F((t-a)/k)\le y^{m/(m+a-t)},\qquad
                      y_+/y\ge y^{2/m}.                            \tag{AC47}
\]
前式的作用是，小核的同一对端片在一段较早整数时刻也必须给出小核。

任取固定整数 \(p\ge3,\ q=2p,\ \eta=1-1/(2p)\)。把向后的小段选得足够短，使上式第一个指数在其中至少为 \(\eta\)。选 \(\tau\) 为 \(c_0 y^{\eta/q}\) 向上取整至 \(2/k\) 的正倍数，令 \(c_0>0\) 足够小。对充分细格，\(0,-\tau,\ldots,-(q-1)\tau\) 全在该段。用这些点作 \(q-1\) 阶插值，所有节点值至多 \(y^\eta\)。在 \(0\) 至 \(2/k\) 的插值多项式的导数至多 \(C_q y^\eta/\tau\)，由把间距放回一的 Lagrange 基函数即可。\(2/k\) 处余项至多 \(C_q(2/k)\tau^{q-1}\)，因为插值节点含零且 \(2/k\le\tau\)。故
\[
 k|y_+-y|\le C_q(y^\eta/\tau+\tau^{q-1})
             \le C_p(y^{1-1/p}+k^{1-p}).
                                                                    \tag{AC48}
\]
最后用 \(\eta(1-1/q)\ge1-1/p\)。所有取样值都是正整数步，没有在分数时间取核对数。

由 AC47–48 逐点有
\[
  y\,|k\log(y_+/y)|^p\le C_p,\qquad
 0\le y_+-y-y\log(y_+/y)\le C_p k^{-2}.
                                                                    \tag{AC49}
\]
在 \(y_+\le y\) 时，负对数乘 \(k\) 至多 \(C|\log y|\)，用 \(e^t-1-t\le t^2/2\) 于 \(t\le0\)。在 \(y_+>y\) 且 \(y\ge k^{-p}\) 时，正相对增量至多 \(C k^{-1} y^{-1/p}\)，余项用相对增量的平方乘 \(y/2\)。在 \(y_+>y\) 且 \(y<k^{-p}\) 时，绝对增量至多 \(Ck^{-p}\)，用 \(u\log^p(1+C/u)\) 在 \(0<u\le1\) 有界即可。此处没有声称未取对数的核比有同阶矩。

### 9.3　原不等长圆上的协方差

记
\[
 L_a=\tfrac k2\log(K_{a+2}/K_a),\qquad A_a^\circ=k\mathcal L K_a/K_a .
\]
与 AC26 的 \(A_s\) 分开，这里的 \(A_a^\circ\) 尚未归一及居中。由 AC49，
\[
 E_{P_{a,b}}|L_a|^p\le C_{n,p},\qquad
 \|K_a(L_a-A_a^\circ)\|_2\le C_n/k,\qquad
 E_{P_{a,b}}L_a=z'(x)+O_n(k^{-1}).                                 \tag{AC50}
\]
第一式只需 \(\int D K_b\le Z_c\sqrt{Z_{2b}}\)，第二式只需 \(\|D\|_2\)。第三式由第二式和谱差商。交换 \(a,b\) 也成立。进一步
\[
 \boxed{\begin{aligned}
 \operatorname{Cov}_{P_{a,b}}(L_a,L_b)&=v(x)+O_n(k^{-1}),\\
 \operatorname{Var}_{P_{a,b}}L_a&\le v(x)+{\cal E}(a,b,d)+o_n(1).
 \end{aligned}}                                                    \tag{AC51}
\]
第一式在 \(\int (K_a L_a)(K_b L_b)\) 用 AC50 的二范数替换，因 \(\|k\mathcal L K_a\|_2,\|k\mathcal L K_b\|_2=O_n(1)\)。替换后正是同一热权下 \(k(\lambda^2-1)/2\) 的二阶矩，居中后用 AC14 的谱比较。

第二式的 \(d\) 满足 AC13 的条件。令 \(H=L_a-E_{P_{a,b}}L_a\)，将它截到 \([-k^{1/4},k^{1/4}]\) 得 \(H^c\)。AC50 的三阶矩给 \(E_{P_{a,b}}H H^c=E_{P_{a,b}}H^2+o_n(1)\)。又由 AC50 和 AC13 末行，\(P_{a,b}H\) 与 \(\pi(S-E_\pi S)\) 的一范数差为 \(O_n(k^{-1})\)。故
\[
 E_{P_{a,b}}H^2=E_\pi H^c(S-E_\pi S)+o_n(1),\qquad
 E_\pi(H^c)^2\le E_{P_{a,b}}H^2+o_n(1).
\]
Cauchy 即证。特别在 \(a=s-2r,\ b=s+2r\)，AC51 第一行是原两片上两份**实际开弧对数读数**的协方差。长弧 \(L_b\) 在给 \(W_r\) 的原律下居中后与 AC26 的 \(F_{s,r}\) 二范数相差 \(o_n(1)\)。可由 AC26 的有限格协方差和 AC51 交叉检验，也可直接从下一段的条件期望论证得到。

确实，由 AC26，\(F_{s,r}=(A_b^\circ-E_{P_{a,b}}A_b^\circ)/c_s\)。AC50 首先给出与居中 \(L_b\) 的一范数差 \(O_n(k^{-1})\)。AC29 在任意增大的截限 \(u\le k^{1/4}\) 同样给 \(E[A_s^2{\bf1}_{|A_s|>u}]\le C_n/u^2\)。对事件 \(|F_{s,r}|>2u\) 先从 \(A_s\) 中除去 \(|A_s|\le u\) 的部分，再用条件收缩，可得 \(E[F_{s,r}^2{\bf1}_{|F_{s,r}|>2u}]\le4C_n/u^2\)。\(L_b\) 的尾用 AC50。故一范数收敛升级为二范数收敛。结合 AC51 和 Cauchy 又得 AC28。这条证明在末端不必先把对数读数换成有界函数再交给真桥。

### 9.4　两只原圆，给同一物理宽度的开弧读能量

在 AC39 的 \(\alpha_n=2^{-n-2}\) 上，固定 \(a=\alpha_n k\)，记 \(P=P_{a,k-a}\)，\(Q=P_{a,32k-a}\)。两只普通圆均只给长 \(u_0/4\) 的同一条开弧的两端。取物理单位的读数
\[
 {\cal H}(X,Y)=\frac{k}{2u_n}\log\frac{K_{a+2}(X,Y)}{K_a(X,Y)},\qquad
 T_n=\lim_{\rm orig}u_n(E_Q{\cal H}-E_P{\cal H}).
\]
未除首根时两边加同一个常数，只有均值差及各自的方差使用。由 AC50、51 和 AC39 的费用估计，有
\[
 \boxed{\begin{aligned}
 &T_n=\lim_{\rm orig}[z'(32)-z'(1)]\ge 4J_n/31,\\
 &\overline{\lim}_{\rm orig}\max_{R=P,Q}
              \operatorname{Var}_R {\cal H}
       \le C(u_0)\left(2^{3n}+Y_n^2/u_n^2\right)
       \le C'(u_0)\,u_n^3 .
 \end{aligned}}                                                    \tag{AC51a}
\]
只有最末一个不等式另用同表面积上端 \(Y_n=O(4^n)\)。在原开弧上任选一步的两端 \(D,E\)，给 \(X,Y\) 后核比就是 \(K_3(D,E)/K_1(D,E)\) 的条件均值。应先积分再取对数。由第 102 轮直接有
\[
 \boxed{\quad
   \liminf_N\frac{\sum_{n_0\le n<N} T_n}{\log N}<\frac{45}{1984}
                 \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0 .
 \quad}                                                            \tag{AC51b}
\]
该条件只查同一普通开弧能量的有符号均值差，不需要把未知总配分拿来定零点。没有声称它是单点作用。若能精确读出该积分并有独立原场，在最末上端下，每只圆 \(O(n^2 u_n^5)\) 份足以把均值差的均方根误差控制到 \(O(1/(n u_n))\)。要分清严格余量，常数须相应选取。开核比本身的相对精度仍需 \(O(1/(kn))\) 或更细。AC51a 控制的是完成开弧条件积分后的热涨落，没有控制一次数值积分的误差。

### 9.5　仍只读一根边，保住有限二阶矩

若重视 AC42 单项的理想条件样本费用，可用一份固定有限的温度清单，换掉 AC44 后的重尾输出。仍取 \(0<\alpha\le1/2\)，另置 \(\delta=7\alpha/8,\ r=15/8\)。取 \(N=7\)，在 \(\alpha\le1/4\) 时可用 \(N=6\)。用
\[
 a_0=\alpha k,\quad a_1=(\alpha+\delta)k,\qquad
 b_j=(1-\alpha)k+\frac{r^j-1}{r^N-1}(31-\delta)k,\quad 0\le j\le N .
\]
对每个 \(0\le j<N\)，把 \(a_0,a_1\) 和 \(b_j,b_{j+1}\) 组成 AC41 的四圆。同一位置四份对数仍用 AC42 的符号。各组分别从本组 \(R=P_{a_0,b_j}\) 抽前缀，记均匀选 \(j,e\) 及下一边后的读数为 \(B_{j,e}\)。中间两份配分逐组相消，得到
\[
                 C_\delta=N(4V+2)\,E_{j,e,R} B_{j,e}.
                                                                    \tag{AC52}
\]
AC42 第二行中的 \(\alpha_n\) 换成 \(\delta_n=7\alpha_n/8\)，读数相应换成上式。这里只改时长和两片间距，裸参数始终相同。取 \(\alpha_n=2^{-n-2}\)，即每层只读物理宽 \(u_0/4,15u_0/32\) 的两种片对。

确实 \(b_N/b_0=(32-r\alpha)/(1-\alpha)\le r^N\)，在 \(\alpha\le1/4\) 时至多 \(1009/24<r^6\)。故 \(b_{j+1}/b_j\le r\)，在每组中每条弧的增加量 \(\Delta\) 至多是原长 \(t\) 的 \(7/8\)。事先对齐使 \(t\) 为 32 的倍数、\(\Delta\) 为偶数。取两端各留 \(t/32\)，中间长 \(m=15t/16\)，AC46 给出
\[
 K_{t+\Delta}\ge
 \frac{K_t^{1+\Delta/m}}
      {(K_{t/16}(X,X)K_{t/16}(Y,Y))^{\Delta/(2m)}} .
\]
故 AC43 的证明可以取 \(\tau=15/14\)，因为 \(1-\tau\Delta/m\ge0\)。于是对各组内的四个整片律 \(P\) 以及相应的所有已读前缀，有 \(E_R(R/P)^{15/14}\le C_n\)。在有参考面的边，令 \(F=\beta(1-z_{\rm ref})\) 为参考面价。对 \(p_e\) 用 Cauchy 得
\[
 \begin{aligned}
 E_R\sqrt{B_0/p_e}
 &\le \left(\int\frac{R_{\le e}^2}{P_{\le e}}e^{F/30}\right)^{1/2}
        \left(\int P_{<e}B_0 e^{-F/30}\right)^{1/2}
 \le C_n .
 \end{aligned}                                                     \tag{AC53}
\]
第一项的平方在 \(R\) 下用 \(15/14,15\) 的 Hölder 和 PM7 的 \(E_R e^{F/2}\) 上控，第二项用 \(B_0 c_{\beta/30}\le C\)。给定实际前缀的 PM9 以 \(\Pr(L_*\ge j)=j^{-1/2}\) 截停，输出 \(\sum_{j<G,\ j\le L_*}j^{-1/2}\)。均值仍为负对数，次数期望及二阶矩都至多 \(C\sqrt{B_0/p_e}\)。故四份的次数期望与输出二阶矩在每层有加细一致上端。保留六圈时应另行处理其条件密度，或在 PM4 的尺度下整项略去。即使可按要求独立抽真条件合力，均匀单位置直接平均到整个 \(C_\delta\) 的均方根误差 \(\varepsilon\) 仍可要 \(O_n(V^2/\varepsilon^2)\) 份。没有用独立场假设去替真实 Markov 链给出运行时间上端。

## 10　三个物理反查

**紧 \(U(1)\) 的 Maxwell 支和三色自由 Maxwell。** 只在紧圆群有相应非零模极限时作此对照。平坦角、零模与量子化通量另计。取纵长 \(x_\parallel\)，固定的两横宽 \(Y,Z\)，纵动量 \(\pm1\) 的横极化振子能量 \(E=2\pi/x_\parallel\)。方盒 \(x_\parallel=Y\) 有 \(YE=2\pi\)，\(t=Y/2\) 的半周移奇行亏量至少 \(4e^{-\pi}\)。固定 \(Y,Z\) 后先令 \(x_\parallel\to\infty\)，则 \(YE\to0\)，在 \(t=x_\parallel/4\) 则 \(tE=\pi/2\)。方盒能标不提供固定横宽下纵长方向的物理下端。对一个偏振的这一对模式，写 \(w=tE\)，则
\[
 J_{\rm pair}=\log\frac{(1-e^{-33w/2})^2}
                            {(1-e^{-w})(1-e^{-32w})}.
                                                                    \tag{AC54}
\]
固定形状同比伸长时为正常数。固定 \(t=Y/2\) 先伸纵长，极限为 \(\log(33^2/128)\)。一色有两个偏振，三色有六个。独立因子逐项加曲率，不把三色自由场的桥当成原 \(SU(2)\) 桥。

还可直查 AC28 中的方向。对单实振子，时长 \(2s\) 的两弧为 \(a=s-2r,\ b=s+2r\)，这里用实际时间。由两份 Mehler 核相乘，两端坐标的标准正交和差方差为
\[
 \sigma_+^2=[E(\tanh(Ea/2)+\tanh(Eb/2))]^{-1},\qquad
 \sigma_-^2=[E(\coth(Ea/2)+\coth(Eb/2))]^{-1}.
\]
长弧对数核的长度导数居中后，对两份独立标准正态平方减一的系数为
\(-E^2\sigma_+^2/(4\cosh^2(Eb/2)),\ E^2\sigma_-^2/(4\sinh^2(Eb/2))\)。
短弧将系数中的 \(b\) 换成 \(a\)。两读数协方差 \(v=E^2/(4\sinh^2(Es))\)，长弧方差除以 \(v\) 得
\[
 \frac12\left[
 \left(\frac{\cosh(Ea/2)}{\cosh(Eb/2)}\right)^2+
 \left(\frac{\sinh(Ea/2)}{\sinh(Eb/2)}\right)^2\right].
                                                                    \tag{AC55}
\]
同形时不衰减，固定 \(s,r/s\) 先伸纵长时趋于 \([1+(a/b)^2]/2\)。AC3 的有界标签在同形非平凡自由因子上，\(h\downarrow0\) 时其三角散度为 \(h^2/4\) 乘相应的长弧时间得分方差再加 \(o(h^2)\)，这里长度单位取 \(u_n\)。这是对非退化高斯密度作二阶展开，\(r_*=h/8\) 在该单位下趋于零，故该因子的保留比例趋于一。固定物理带宽虽占全圆越来越少，仅一张片的振子方差 \(\coth(Et/2)/(2E)\) 在 \(t,32t\) 下已有不同的比值。不能由带宽相对趋零宣布 AC40 通过。

**四维共形表。** Banks–Zaks 共形窗或热边界的 \(\mathcal N=4\) SYM，若已处理零模、热费米子取反周期且同形无量纲热谱有限并含不同指数，严格凸性使 \(J_n\) 保持正量。AC41 的 \(C_{\alpha_n}/\alpha_n\) 也有正下端。若另有 AC8–14 用到的正核结构，AC31 的投影方差不能消失。未将纯单面 Wilson 的旋转、正性、局部力及逐相回传借给含物质的模型。

**三维 Ising 解禁闭临界。** 固定 \(Z=Z_c\) 只增长另外三边时，若有非平凡三维临界热谱，对应的三时长曲率可保持正量。固定 \(Y,Z_c\) 再先伸纵长时的 \(Y\gamma_-(Y,Z_c)\) 可以严格正。只有在 [SH1](../physical-shape153/README.md) 的同表、角度、非零标记及 \(m_G(Z_c)=0\) 等前提下才另有 \(Y\gamma_-<21/5\)。这两种几何均不能代替 AC1 的原四维共同缩放。这里没有跨过临界周期的一致正隙。

## 11　复算和仍缺的物理输入

从项目根运行

~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-arc156/check.py
~~~

只需 Python 3 和 NumPy，离线确定性运行，不改动文件。它逐项检查下列有限算例。

* 一个单点两环的四元数群 \(Q_8\) 模型，64 个片值，有磁交换子、两份半磁权及共轭 Gauss 平均。另有三态正定转移，逐点严格正但矩阵平方根含负元。辅助半群按不同的首根倍率取值，检验 1592 组 AC9、120 组 AC8–11 以及 AC13 一范数回收。\(Q_8\) 惰性核的最大误差在 \(k=32,128,512,2048\) 约为 \(0.01709,0.004264,0.001065,0.0002663\)。
* 在原整数闭链直接核算两标签、逐段桥、截断配对及四圆逐点恒等式。18 组 AC25a–c 单独检查第二行长臂及中间圆的对齐。用对应的连续正半群做 AC31 的一维积分，八组投影方差与曲率之比约在 \(0.9357\) 至 \(0.9715\) 间。它们只检验方向和常数余量。
* 90 组 AC46 逐步检查路径 Jensen 所用的均值、对数均值和两端熵下界。AC47–51 用 \(k=64,256,1024,4096\) 比较真实开核对数和差商。AC51a 验证一步桥条件积分及三种开弧在两只圆上的斜率差。另验 85 组 AC52–53 的有理时长对齐、分段消去和跨前缀矩。
* 144 组有限弧差和 420 组时间网格。窄峰另用 \(D=2^{8192}\) 重能级 \(E=\log D/(1+h/2)\)，底根一份，非平凡根 \(D\) 份。用全平均与恒等算子构成的正半群精确合并对角、非对角两类。\(h=1/28\) 时两端 \(v\) 最大约 \(1.70\cdot10^{-36}\)，AC15 的格内质量约 199，外移后标签方差超过 \(0.999\)。这检验跨过窄峰的有界标签，未把这个谱当作原 Wilson 形状史。
* 60 组 Mehler 核的和差独立计算，复查长弧、短弧顺序及纵长限。没有测试任意条件前缀上的真实四维抽样效率。

文献旁查了 [Shkolnikov 关于可逆有限马氏链的估计](https://arxiv.org/abs/1201.4510)，其摘要讨论熵增长与全变差。本文没有调用其中的定理，AC8–14 的估计由上面的两点计算给出。

尚缺的是原历史在无界物理层上的真实响应，例如 AC5 的有界标签降幅、AC32 的两步投影方差、AC36 中的慢时长权，或 AC40、42、45 的固定物理带读数。任何一项在所列前提下通过均足够。有限格快检没有提供这项低温输入，没有给出无条件的质量隙或完成原表的形式化核验。
