# 第二十轮来源核查与同一个源的定量谱窗下界

主控提出以时间解析延拓和空间格锥排除低能段内的整段空白。下文对**中央片局域词**给出定量形式。删去的中间谱窗可以有很小的正质量。证明给出了它和低能质量之间的幂次不等式。常数的用途是明确量词，最后的算例说明这组常数离实用的数值证书仍很远。

## 1　结论与三时刻输入

采用[上一轮的联合谱和各空间方向交叉尾](../mirror-state/SPECTRUM.md)。固定四维无限格、有限耦合、平移不变的 Wilson Gibbs 态。也可以只把下文用到的三个谱条件作为假设。令 g 为中央片函数，原二范数为 1，三个空间坐标的支架端点宽度至多 W。设 \(\nu(dE,dp)\) 为它的时间正转移与空间平移联合谱，质量为 1。可含 \(E=0,\infty\)。用
\[
 \lambda=e^{-E},\quad s=S(E)=\lambda+\lambda^{-1}-2,\quad
 u(p)=2-2\cos p,\quad \Phi(s)=8(\sqrt{1+s/4}-1),\quad
 S_*=4+\Phi(4+\Phi(4)).
\]
\(\lambda=0\) 时记 \(s=\infty\)。任选 \(0<b<c<S_*\)，设
\[
 L_b=\int_{0<s\le b}\sqrt{s(s+4)}\,d\nu,\qquad
 \epsilon=\nu(b<s<c).
\]
则有仅由 b、c 决定的显式正数 \(C_{b,c},a,\kappa\)，使
\[
 \boxed{L_b\ \le\ C_{b,c}\,e^{aW}\epsilon^\kappa.}                 \tag{1}
\]
特别地，若有限正能量支撑里有 \(s_0<S_*\)，则整个 \([s_0,S_*]\) 都在时间 s 边缘的支撑中。这个断言逐源成立。它排除了这一区间里的孤立低簇，却仍允许连续支撑中嵌有原子。它没有给谱测度的绝对连续性，也不给质量隙。

只读同一个源的三个时间矩就能为左侧给下端。置
\(\lambda_b=(b+2-\sqrt{b(b+4)})/2,\ C_j=\langle g,P^j g\rangle\)，其中 \(C_0=1\)。对任意整数 \(j\ge0\)，
\[
 L_b\ge \frac{2}{1-\lambda_b}
     [(1+\lambda_b) C_{j+1}-\lambda_b C_j-C_{j+2}]_+.             \tag{2}
\]
逐点看 \(\lambda^j(1-\lambda)(\lambda-\lambda_b)\)，在 \(\lambda<\lambda_b\) 时非正。在另一侧除以 \(\lambda^{-1}-\lambda=\sqrt{s(s+4)}\)，所得商至多 \((1-\lambda_b)/2\)。真空项恰好消失，转移核项在 \(j=0\) 时非正。若 \(\nu(0<s<b)>0\)，则有某个 j 使右边严格正。取一段严格位于 \((\lambda_b,1)\) 的闭区间承载正质量，该段的正项终将超过至多 \(O(\lambda_b^j)\) 的负项。

## 2　一个定量的解析延拓步骤

设 f 在以 \(z_0\) 为心的半径 \(8r\) 闭圆盘的邻域解析，模至多 M，在 \(z_0+[-r,r]\) 上模至多 A。则
\[
 \sup_{|z-z_0|\le r}|f(z)|\le 7 M^{2/3} A^{1/3}.                 \tag{3}
\]
把 \(z=z_0+r(w+w^{-1})/2\) 代入。在 \(|w|=1\) 及 \(|w|=8,1/8\) 取 Laurent 系数，第 j 个至多 \(\min(A,M8^{-|j|})\)。当 \(|z-z_0|\le r\) 时可以选 \(1\le|w|\le1+\sqrt2<3\)。用 \(\min(A,B)\le A^{1/3}B^{2/3}\) 后总和因子至多 \(1+2\sum_{j\ge1}(3/4)^j=7\)。

若沿一条曲线，半径 \(8r\) 的各盘均在解析域且有同一 M，每步中心移动至多 r。由三圆定理在 \(r,2r,4r\) 使用几何平均，旧半径 r 上界 B 变成下一盘的 \(\sqrt{BM}\)。至多 K 步后得到
\[
 |f|\le 7 M^{1-\theta} A^\theta,\qquad \theta=2^{-K}/3.           \tag{4}
\]
可将 A 先取与 M 的最小值，覆盖步数小于 K 的情形。若 A 为零，由一致性定理直接传递。

## 3　第一次传播给低簇的 Fourier 系数

令 \(x\in\mathbb Z^3,\ n=|x|_\infty\)。面对时间频率 \(\tau\) 和 \(v=u(\tau)\)，写
\[
 F_x(v)=\int_{E=\infty}e^{ip\cdot x}\,d\nu+
       \int_{0<E<\infty}\frac{\sqrt{s(s+4)}}{s+v}e^{ip\cdot x}\,d\nu.
\]
**输入一**为时间正转移的双向矩 \(\lambda^{|t|}\)。其 Poisson 表示给出上式相对 \(d\tau/(2\pi)\) 的密度。\(E=0\) 另在 \(\tau=0\) 给原子，以下实弧与它不相交。这里的无限能量项是常数函数。

**输入二**为沿任意普通空间轴的交叉尾总变差上界及 \(S(E_i)\ge u(\tau)\)。选达到 n 的轴。若 \(n\ge W\)，把两词分别放在闭半空间，再走至少 \(n-W\) 步。在 \(\pi/3\le\tau\le2\pi/3\) 上，切向时间频率迫使空间转移能量 \(E_i\ge2\operatorname{arsinh}(1/2)>1/2\)。其余空间平移只乘模 1 的因子。尾的总变差由两端向量的谱 Cauchy 至多 1。当 \(n<W\) 可直接用原场的时间酉谱 Cauchy。两种情形合起来给
\[
 \int_1^3 |F_x(v)|\,dv\le 4\pi D_n,\qquad
 D_n=\exp[-(n-W)_+/2].                                         \tag{5}
\]
换元用 \(|dv/d\tau|\le2\)。这个步骤仅需一个坐标的空间锥，亦容许先对两端不同的复词估计交叉尾。没有假设固定切向动量下存在逐点有界密度。

在 \([1,3]\) 上有 \(|F_x|,|F'_x|\le2\)，因 \(\sqrt{s(s+4)}\le s+2\)。若 \(D_n\le1/4\)，在长度 \(\sqrt{D_n}\) 的实段取平均，再用导数界，得 \([3/2,5/2]\) 上 \(|F_x|\le (4\pi+1)\sqrt{D_n}\)。否则直接用 2。将 \(b<s<c\) 的贡献从 \(F_x\) 中删除，得到 H。故同一实段上
\[
                   |H|\le16(\sqrt{D_n}+\epsilon).
\]

取
\[
 q=(b+c)/2,\quad d=\min(1,(c-b)/2),\quad r=d/16,\quad
 \Gamma=\partial([-q,2]+i[-1,1]),\quad \ell=2q+8 .
\]
H 的割口包含于 \((-\infty,-c]\cup[-b,0]\)。沿 \(\Gamma\) 的半径 \(8r\) 闭盘距割口至少 \(d/2\)，故 H 在各盘模至多
\[
 M=1+2(q+6)/d
\]
（用 \((s+2)/|s+v|\le1+(|v|+2)/|s+v|\)）。以 \(z_0=2\) 为起点，任一点走较短的半周即可。置
\[
 K_1=\lceil(q+4)/r\rceil,\quad \theta=2^{-K_1}/3,\quad
 a=\theta/4,\quad C_\Gamma=112\,\ell M.
\]
由 (4) 和逆时针轮廓积分，正测度
\(\mu(dp)=\int_{0<s\le b}\sqrt{s(s+4)}\,d\nu(s,dp)\) 满足
\[
 |\widehat\mu(x)|=\left|\frac1{2\pi i}\oint_\Gamma H(v)\,dv\right|
   \le C_\Gamma\big(e^{-a(n-W)_+}+\epsilon^\theta\big).          \tag{6}
\]
轮廓与两类割口距离均为正，积分可与谱测度交换。极大 s 处用上面的统一比值界，未要求一阶能量矩。若 \(\epsilon=0\)，此式已给 \(\mu\) 的空间实解析密度。

## 4　第二次传播利用空间禁区

**输入三**为同一时间正谱的三动量格锥
\[
       s\ge u(p_1)+\Phi(u(p_2)+\Phi(u(p_3))).
\]
设 \(p_*=(\pi,\pi,\pi)\) 且
\(\rho=\min(1/2,\sqrt{(S_*-b)/24})\)。在 \(p_*\) 的环面半径 \(2\rho\) 最大模盒内，右侧至少为 \(S_*-12\rho^2>b\)。这是因为 \(4-u(\pi+t)\le t^2\) 且 \(\Phi\) 为 1-Lipschitz。因此 \(\mu\) 在此盒内严格为零。

当 \(0<\epsilon\le1\)，取 \(N=\lfloor\log(1/\epsilon)\rfloor\)。当 \(\epsilon=0\)，可用任意整数 \(N\ge0\)。取相对归一 Haar 的正卷积核及卷积
\[
 K_N(p)=\prod_{i=1}^3
       \frac{4^N\cos^{2N}(p_i/2)}{\binom{2N}{N}},\qquad f_N=\mu*K_N .
\]
其 Fourier 支架逐坐标不超过 N，系数模至多 1，常数项为 1。由 (6)，在此频宽内 \(\epsilon^\theta\le e^{-an}\)，故
\[
 |\widehat f_N(x)|\le 2 C_\Gamma e^{aW} e^{-an}.
\]
对任意 \(h\in[-\pi,\pi]^3\) 看单个整函数 \(f_N(p_*+th)\)。当 \(|\Im t|\le a/(6\pi)\)，指数增加至多 \(an/2\)。用 \(n\ge\sum_i|x_i|/3\) 逐轴求和得到共同上界
\[
              M_2=2 C_\Gamma e^{aW}(1+12/a)^3 .
\]
对实数 \(|t|\le\rho/\pi\)，核与 \(\mu\) 的支架在至少一个坐标上相距 \(\rho\)。用 \(4^N/\binom{2N}{N}\le2N+1\) 和 \(\cos^{2N}(\rho/2)\le e^{-N\rho^2/4}\)，得到
\[
 |f_N(p_*+th)|\le (b+2)(2N+1)^3 e^{-N\rho^2/4}
               \le B_b e^{-N\rho^2/8},\qquad
 B_b=(b+2)(1+48/\rho^2)^3 .
\]
末步由 \((2N+1)e^{-N\rho^2/24}\le1+48/\rho^2\)。取
\[
 r_2=\min(\rho/4,a/192),\quad K_2=\lceil1/r_2\rceil,\quad
 \theta_2=2^{-K_2}/3,\qquad \kappa=\theta_2\rho^2/8 .
\]
以 \(t=0\) 为心，沿实轴走到 1，\(8r_2\) 半径的盘都留在上述复条带。由 (4) 有
\[
 |f_N(p_*+h)|\le 7 M_2^{1-\theta_2} B_b^{\theta_2} e^{-N\kappa}.
\]
对 h 积分，左侧积分等于正测度总质量 \(L_b\)。用 \(e^\kappa<2\)，得 (1)，可取
\[
 \boxed{C_{b,c}=14\max\!\big(2C_\Gamma(1+12/a)^3,\ B_b\big).}     \tag{7}
\]
若 \(\epsilon=0\)，令 N 趋于无穷即可。同一个证明在只假设 \(s\ge u(p_i)\) 时仍可改用单坐标禁区，阈值相应降到 4。

## 5　从一份低能输入到任意预定的有限时间表

设式 (2) 给 \(L_{b_0}\ge l>0\)，其中 \(0<b_0<S_*\)。在 \((b_0,S_*)\) 中任取 d 个闭包互不相交的开窗 \((b_i,c_i)\)，令
\[
 w=\min_i \left(\frac{l}{C_{b_i,c_i} e^{a_i W}}\right)^{1/\kappa_i}.
\]
每个窗的**同源**谱质量至少为 w。映至 \(\lambda\) 后，令 t 为全部闭包上的最小 \(\lambda\)，\(\Delta\) 为不同闭包的最小距离，单窗时令 \(\Delta=1\)。对任意 \(0\le j_1<\cdots<j_d\)，设 \(D=d(d-1)/2\)，则
\[
 \boxed{\quad
 \lambda_{\min}\!\left((C_{j_i+j_k})_{i,k=1}^d\right)
 \ \ge\ w \left(
   \frac{t^{\,\sum_i j_i-D}\Delta^D}{d^{\,d-1}}
             \right)^2 .\quad}                                 \tag{8}
\]
证明可免去预设粒子色散支线。在每个窗按其归一正谱独立抽一个点，按 \(\lambda\) 从小到大记为 \(x_i\)。矩阵 \(V_{ik}=x_i^{j_k}\) 的行列式至少为
\(t^{\sum j_i-D}\prod_{i<k}(x_k-x_i)\)。归纳证明如下。各行提出 \(x_i^{j_1}\)，从末行向上逐行减去前行，沿第一列展开。余下行列式是把指数换为 \(j_k-j_1-1\) 后在每个区间 \([x_i,x_{i+1}]\) 各积分一次，再乘 \(\prod_{k=2}^d(j_k-j_1)\ge(d-1)!\)。在积分内用归纳假设。普通 Vandermonde 行列式按完全相同的操作恰用因子 \((d-1)!\)，于是得到所称下界。最大奇异值至多 d，故最小奇异值至少为该行列式下界除以 \(d^{d-1}\)。对任意复系数向量 y，原 Gram 二次型至少为 \(w E\|Vy\|^2\)，即得 (8)。

应用时必须先取得同一态、同一源严格正的 l。若只知道局域性、跳跃和时间转移单射，上述论证仍未把该源的谱底压到 \(S_*\) 以下。反过来，给定 (2) 的任何严格正种子后，式 (8) 适用于该源的一切预定有限时间表，包括连续多项式源。它与[上一轮的符号剪切源](../mirror-state/INNOVATION.md)的无条件定性正定有不同的前提。它没有给出将时间波逼近到 1% 相对误差所需的空间盒上端。

## 6　反向核验与数值规模

对 \(r\in(0,1)\)，在 \(\mathbb Z^4\) 取协方差 \(r^{\sum_i|x_i|}\)。它是四个 Poisson 因子的乘积，各普通轴都有正的一步转移矩，点读数的时间谱却只取 \(\lambda=r\)。在一个二轴平面折叠，相关为 \(D(n,k)=r^{2\max(|n|,|k|)}\)。沿切向频率 \(\pi\) 的一步斜向系数
\[
 \sum_{k\in\mathbb Z}(-1)^kD(1,k)=-r^2(1-r^2)/(1+r^2)<0.
\]
故不能代替斜向输入。取 \(r=1/8\) 时 \(s=49/8\) 已大于任一单动量下限 4，仍小于 \(S_*\)，说明单动量锥不足以给式 (1) 的全区间。取 \(r=1/16\) 时 \(s=225/16>S_*\)，这个标量二点表还满足三动量锥，故也说明仅凭上述三个谱输入，不能径直排除阈值以上的所有平坦支线。此例没有 Wilson 作用。

从项目根运行，仅用 Python 标准库，不写文件。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed20-sources.py

[程序](seed20-sources.py)用有理数核验 1170 个矩试验、0 至 40 阶卷积核以及 1582 个广义 Vandermonde 行列式，另用浮点圆周积分检验两个端点、删中窗和留数方向。三点例的加权低簇质量为 0.3，极点 \(s=9/4\) 已删除。\(S_*\simeq9.454342644059\)。取 \(b=2,c=4\)，得到 \(K_1=112\)，
\[
 K_2=11963051962064242856134263542523101184,\qquad
 \kappa=2^{-K_2}/96.
\]
这是极弱的正下端。复算把 \(\kappa\) 保留为指数表达式，避免浮点下溢。没有将任何原生产数据代入，也未取得新的统计上端。

## 7　公开来源和移用范围

* [Aizenman 与 Duminil-Copin，预印本 v4 命题 5.3](https://arxiv.org/pdf/1912.07973v4#page=26)给最近邻铁磁模型的单轴转移谱表示。[Qiu，引理 2.1 与推论 2.2](https://arxiv.org/pdf/2611.35889v1#page=9)给其三维反射正核的轴、斜转移及矩表示。这两处为 (5) 的输入形式提供对照。本文使用的四维三动量锥与有限宽交叉尾来自项目[联合谱推导](../mirror-state/SPECTRUM.md)，须独立核对。最小反向测试就是第 6 节的斜方向负系数。
* [Bros 与 Epstein，Property C](https://arxiv.org/pdf/hep-th/0204118#page=13)从微因果及所有惯性系正能推导连续时空谱支撑边界的洛伦兹不变性。[Hegerfeldt，第 2 节](https://arxiv.org/pdf/quant-ph/9806036#page=3)用半有界实时间生成元和正观测的解析唯一性讨论局域化。两者均不能直接推出这个有限格距的谱窗不等式。本文在正实弧起步，直接核算每次延拓损失。
* [Kuchment，式 (18) 附近](https://arxiv.org/pdf/0807.1342#page=16)在周期椭圆算子的孤立带簇上，以轮廓表示其解析 Floquet 投影。[Kuchment 与 Levendorski](https://arxiv.org/abs/math-ph/9810002)研究周期椭圆算子的绝对连续性。这里没有可直接套用的解析算子纤维族。我们先对标量配对核传播小量，再借空间禁区取得 (1)。一般晶格散射工作也会另加色散支线条件，例如 [Dybalski，第 2 节条件 3](https://arxiv.org/pdf/1608.08750#page=4)。这些对照没有排除嵌入的阈值原子。
* GitHub 直接核读了 [OpenAI 的 Chebyshev 系数界](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/Analysis/Cotype/ChebyshevBounds.lean#L32-L90)和 [Anthropic 的解析函数积分及导数上界](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/lattices/proof/QL/Analysis/Calculus/Holomorphic.lean#L25-L72)。前者在实区间由正交性逐系数控制，后者显式要求在邻域内可积支配。式 (3) 对应把实段与复圆的两份系数上界取小，式 (6) 则保留统一比值上界以免误用能量一阶矩。[十月构造中的 PVM 接口](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Spectral/Projection.lean#L15-L47)用于核对标量正测度与投影平方的对应。没有运行这些外部 Lean 项目，也没有把文中的推论归为外部已证明定理。
* 2026 年 12 月 3 日按项目 48 小时规则读回 GitHub、INSPIRE 与 arXiv 缓存，命令为 `python3 -B math_tools/tool.py feeds | sha256sum`，结果为 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`，沿用[上轮对应批次](seed19-sources.md)。以上是定向复核，不作优先权主张。

