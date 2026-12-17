# 第 163 轮　慢一形式加权的伴随拉普拉斯谱尾

2026-12-17，式号 MC。取基本 \(SU(2)\) 的原四维 Wilson 律。把位置和场同时按慢一形式的分量平方抽取，极小伴随谱的上界仍有盒内体积指数。估计不依赖归一化分量的逐点上界，也不要求该场的普通小概率能乘以全格体积。关键是只同时微分**互不共面**的原边。本文的低谱均指辅助算子。接共同热史的条件结论见第 6 节。

## 1　两个空间，两个谱投影

沿 [WF1–6](math_tools/handoffs/2026-12-15/physical-forms162/README.md)，四维各裸周期同为 \(L\)（足够大），正原边集合 \({\cal E}\)，单位三球度量，
\[
 d\rho=Z^{-1}e^{-\beta S}\,dU,\quad
 S=\sum_{p}(1-\operatorname{Re}\operatorname{tr}U_p/2),\quad B=1+\beta,\quad \beta\ge1 .
\]
取 \(dU\) 为积概率 Haar。用右不变正交架，向量 \(b_e\) 的切向量是 \(b_e U_e\)，颜色三维。令 \(H_1=\beta^{-1}(d^*_\rho d+dd^*_\rho)\) 在配置流形的一形式上作用，记
\[
 {\cal W}=\mathbf1_{[0,1]}(H_1)L^2(\rho),\qquad
 \|b\|^2=E_\rho\sum_{e\in{\cal E}} |b_e|^2 .                       \tag{MC1}
\]
可取复数系数。紧流形椭圆性使每个有限格上的这些向量都光滑。这里不限制精确梯度、点规或平移。

另取 \(D=2,3,4\) 个固定坐标方向。在这 \(D\) 维的每张平行周期片上取
\[
   (d_U h)_{x,i}=h_x-\operatorname{Ad}(U_{x,i})h_{x+i},
 \qquad A_U=d_U^*d_U,\qquad 0\le A_U\le 4D I .                  \tag{MC2}
\]
不钉点，不去常数。对四种出边**各自**作用，四个方向和各片作直和，同名仍记 \(A_U\)。这是**给定原场以后**的空间矩阵，谱投影随场而变。内积号 \((\, ,\,)_x\) 按全体起点、分量和方向求和，不含 \(E_\rho\)。

**定理。** 存在与 \(\beta,L\) 无关的正 \(c,C,\eta\)，\(C\eta<1\)。对所有 \(0<t\le\eta/B\) 及一切 \(b\in{\cal W}\)，
\[
 \boxed{\quad
 E_\rho (b,\mathbf1_{[0,t]}(A_U)b)_x
       \le C(CBt)^{c\min\{t^{-D/2},L^D\}}\|b\|^2 .
 \quad}                                                        \tag{MC3}
\]
[KT22](math_tools/handoffs/2026-12-15/physical-kinetic162/README.md) 是普通律对全格最小根的并集估计。这里在左边保留投影，允许空间上远离标记处的罕见低模。若把它换成按全格最小根截断，不主张还可省掉全体积因子。

## 2　互不共面多边导数的总和

令 \(D_a\) 是某一边的三个右不变单位 Lie 导数之一，\(e(a)\) 为这根边。允许的 \(I\) 是**无序**的导数集，边各不相同，任一基面至多含其中一根。不同边导数可交换，记其乘积为 \(D_I\)，在上述右架中逐分量求导。定义
\[
 M_k(b)=\sum_{|I|=k}\|D_I b\|^2,\qquad
 R_k(b)=\sum_{|I|=k}\sum_{a}\|D_aD_I b\|^2 .                       \tag{MC4}
\]
第二式的末根完全不限制，可与 \(I\) 重合或共面。令 \(m_k,r_k\) 为在 \({\cal W}\) 单位球上的上确界。则存在绝对常数 \(C_0\)，使
\[
  m_0\le1,\qquad k m_k\le r_{k-1},\qquad
  r_k\le(C_0 B)^{k+1}\quad(k\ge0).                                \tag{MC5}
\]
中式来自删除任一选中边，同一集合有 \(k\) 种删法。

**证明。** 设标量扩散 \(H_0=\beta^{-1}\sum_a(-D_a^2)+\sum_a(D_a S)D_a\)。在右架中
\[
 H_1= H_0 I+\beta^{-1}\sum_a C_a D_a+W .
                                                                    \tag{MC6}
\]
恒定联络矩阵 \(C_a\) 只在边 \(e(a)\) 自身三个分量上作用且一致有界。由 WF4 展开右架 \(\nabla_a=D_a+\Gamma_a\) 即得，\(C_a=-2\Gamma_a\)，剩下的 \(W\) 由 \(\operatorname{Hess}S\)、\(\sum_a(D_a S)\Gamma_a\) 及 \(\beta^{-1}(2I-\sum_a\Gamma_a^2)\) 构成。故 \(W\) 是常数与单面矩阵的和，单面矩阵只作用于该面四根边，行列和以及一次导数行列和都有绝对上界。相应地
\[
 \|W\|_{\rm op}\le C,\quad
 \sum_s |(D_s W)v|^2\le C|v|^2,\quad
 \sum_s\left|\sum_a(D_sD_a S)v_a\right|^2\le C\sum_a|v_a|^2 .
                                                                    \tag{MC7}
\]
这些都是逐场界。每根边六个面，每面四条边。第二式按相邻行列的有界交叠求和，第三式也可用于带任意附加分量的 \(v_a\)。

标量球 Laplace 与所有 \(D_s\) 交换，因单边左右平移都是等距。每个单面系数被 \(I\) 中两根不同边导过即为零。记 \(J=I\setminus\{s\}\)。精确交换子为
\[
 [D_I,H_1]b=\sum_{s\in I}
 \left\{ (D_s W)D_J b+
  \sum_a (D_sD_a S)D_aD_J b+
  \sum_{a:e(a)=e(s)}((D_aS)I_{\rm mat}+\beta^{-1} C_a)[D_s,D_a]D_J b
 \right\}.                                                       \tag{MC8}
\]
第二项凡 \(D_sD_a S\ne0\)，\(a\) 与 \(J\) 没有重根，故排序如式中所写。第三项的括号为同边导数的有界线性组合。先用有 \(k\) 项的 Cauchy，再固定 \(J\) 把所有 \(s\) 求和，MC7 给
\[
 \sum_{|I|=k}\|[D_I,H_1]b\|^2
          \le C k(R_{k-1}(b)+M_{k-1}(b)) .                       \tag{MC9}
\]
右侧保留不受限的最后一次求导。若只收同色的末根，上述推导不成立。

由 WF4，\(\sum_a\|D_a v\|^2\le C B(\langle v,H_1 v\rangle+\|v\|^2)\)，所以 \(r_0\le CB\)。对 \(D_I b\) 使用同一式子。因 \(H_1 b\) 仍在同一单位球，交换到右侧的主项总和至多 \(m_k\)。MC9 和 Cauchy 给
\[
 r_k\le C B\big(m_k+\sqrt{m_k k(r_{k-1}+m_{k-1})}\big)
     \le C' B(r_{k-1}+m_{k-1}) .                                 \tag{MC10}
\]
取 \(C_0\) 充分大，由 \(k m_k\le r_{k-1}\) 归纳完成 MC5。证明用到了原单面作用的局部性。普通高阶椭圆正则性的体积依赖不够这里使用。

## 3　球面小盘，按梯度标记而非按整盒并集

一根边在其余场给定后是 \(d\mu=e^{s\cdot U}dU/a\)，\(|s|\le6\beta\)。取任意固定二维正交投影 \(P\)（在 \(\mathbb R^4\)），\(0<r\le1/4\)。对任意光滑向量 \(\psi\) 有
\[
 \int_{|PU|\le r}|\psi|^2d\mu
   \le C r\sqrt B\int (|\psi|^2+B^{-1}|\nabla\psi|^2)d\mu .        \tag{MC11}
\]
这个界允许 \(\psi\) 依赖被积分的边。令 \(h=\psi\sqrt{d\mu/dU}\)，\(F=s\cdot U\)。一次分部积分给
\[
 \int|\nabla h|^2dU
   =\int\left(|\nabla\psi|^2+
          \left[-\tfrac12\Delta F-\tfrac14|\nabla F|^2\right]|\psi|^2\right)d\mu
   \le\int (|\nabla\psi|^2+9\beta|\psi|^2)d\mu ,
 \quad\Delta F=-3F.                                               \tag{MC12}
\]
在 \(|z|=|PU|\le1/2\) 用 \(U=(z,\sqrt{1-|z|^2}e^{i\theta})\)，Haar 是常倍的 \(dz\,d\theta\)，度量双向有界。乘一个覆盖 \(1/4\) 盘、支撑在 \(1/2\) 盘内的截断。对每个 \(\theta\)，Cauchy 和
\(\|H\|_{L^4(\mathbb R^2)}^2\le2\|H\|_2\|\nabla H\|_2\)
给小盘费用至多 \(Cr\|H\|_2\|\nabla H\|_2\)。后一个不等式对 \(H\) 的模沿两轴分别以 \(2\int |H||\partial_i H|\) 控制平方，两者相乘再积分即可。对 \(\theta\) 再用 Cauchy 和 MC12 得 MC11。

取远隔的三格微胞，中心出发在最前两个所选方向取正正、负负两个基面，绕回同一根。令 \({\cal B}_r\) 表示存在同一个单位色向量，使两次伴随搬运相对原向量的弦距各不超过 \(r\)。依 [KT22](math_tools/handoffs/2026-12-15/physical-kinetic162/README.md) 的两环几何，若两环虚部为 \(u,v\)，在 \(|u|\ge|v|\)、\(u\ne0\) 时有
\[
             |v\times(u/|u|)|\le r .                             \tag{MC13}
\]
在第二环保留一根私有原边，这只事件被该边的二维小盘覆盖。交换两环给另一只小盘。零虚部的零集可忽略。微胞预先隔开足够远，例如在各 \(D\) 方向间隔六格，故每胞任择一根私边均互不共面。选边只按两种覆盖分支，先取并集再固定选择。不按场挑选后直接套条件律。

固定 \(k\) 只微胞，按每胞两种选择展开。给所有选中私边的补集，选中边条件独立，各小盘的平面已确定。依次用 MC11，每次把上次的导数也当作 \(\psi\) 的分量。归一条件律和小盘均无需微分。对每一项的任意原边 \(e\)，得到
\[
 E_\rho |b_e|^2\mathbf1_{\cap_{i=1}^k{\cal B}_{r,i}}
 \ \le (C r\sqrt B)^k
       \sum_{j=0}^k B^{-j}
       \sum_{\substack{|I|=j\\ I\ {\rm 允许}}}\|D_I b_e\|^2 .      \tag{MC14}
\]
两种选择的因子 \(2^k\) 已收入 \(C^k\)。允许的 \(I\) 依 MC4。右端把选中的边子集放大到所有允许集，每个集合只按无序计一次。特别地，左边的 \(k\) 只微胞可按 \(e\) 预选，求和仍有
\[
 \sum_e E_\rho |b_e|^2\mathbf1_{\cap_i{\cal B}_{r,i}(e)}
              \le (C r\sqrt B)^k\|b\|^2 .                        \tag{MC15}
\]
由 MC5，\(\sum_{j\le k} B^{-j}M_j(b)\le C^k\|b\|^2\)（\(k\ge1\)）。这一步免去了 \(V\) 或 \(\sup|b_e|\)。

## 4　有限传播抑制远处的坏盒

取 \(l=\min(\lfloor 1/r\rfloor,L)\) 足够大，各片划分为边长介于 \(l/2\) 和 \(2l\) 的矩形（\(l=L\) 用整片）。在每盒预取恰 \(2k\) 个上述隔开的微胞，\(k=\lfloor c_0 l^D\rfloor\ge1\)，\(c_0>0\) 足够小。少于 \(k\) 个好胞的盒称坏盒。用片内图距，\({\cal N}_s\) 是距任何坏盒至多 \(s\) 的点，按原点标记全部四方向。由 MC15
\[
 E_\rho\|\mathbf1_{{\cal N}_s}b\|_x^2
      \le C(1+s/l)^D (C r\sqrt B)^k \|b\|^2 .                     \tag{MC16}
\]
每个起点按确定次序列至多 \(C(1+s/l)^D\) 个整盒；每盒至多 \(4^k\) 种 \(k\) 胞选择。列表长度不同时只对有效起点加总。这里的 \(s\) 为格步。

逐场令 \(A_G\) 为 MC2 在好盒并集 \(G\) 的主子矩阵，不改对角。由 KT22 的盒内模长 Poincaré，存在 \(\kappa>0\)
\[
                 \kappa r^2 I\le A_G\le4D I.                     \tag{MC17}
\]
确实每个好中心 \(x\) 有 \(r^2|h_x|^2\le4\sum_{e\in\text{两环}}|(d_Uh)_e|^2\)；这些中心占盒内固定比例。标量 \(|h|\) 沿边差不大于协变差，相对盒均值的平方和至多 \(C l^2\) 倍盒内差分平方和。控住均值以后用 \(l\le1/r\) 即得。丢掉跨盒边只减小能量。

令 \(t=\kappa r^2/2\)，\(J=4D\)，\(a=2t\)，\(\mathsf T_s\) 为第一类 Chebyshev 多项式，定义
\[
 p_s(z)=
 \frac{\mathsf T_s((J+a-2z)/(J-a))}
      {\mathsf T_s((J+a-2t)/(J-a))}.
                                                                    \tag{MC18}
\]
在 \([0,t]\) 上它至少为一，在 \([a,J]\) 上绝对值至多 \(2e^{-c s r}\)，因分母是 \(\cosh(s\,\operatorname{arcosh}(1+2t/(J-a)))\)。把 \(b\) 分成近部 \(\mathbf1_{{\cal N}_s}b\) 和远部 \(v\)。对近部只用正交投影的收缩性。远部与坏盒的距离大于 \(s\)，故 \(p_s(A_U)v\) 完全等于 \(p_s(A_G)v\) 的零延拓，逐单项式成立。于是
\[
 \|\mathbf1_{[0,t]}(A_U)b\|_x
 \le \|\mathbf1_{{\cal N}_s}b\|_x+2e^{-c s r}\|b\|_x .           \tag{MC19}
\]
**不**把 \(p_s\) 用于近部，因它在零附近可能极大。

写 \(y=r\sqrt B\)，先只考虑 \(y\) 足够小。若 \(l<L\)，取 \(s=\lceil k\log(1/y)/(cr)\rceil\)，则 \(s/l\le C k\log(1/y)\)，而
\((1+k\log(1/y))^D\le C y^{-k/2}\)。若 \(l=L\)，整片只有一盒，直接在好片上用 MC17 排除，在坏片上用 MC16 取 \(s=0\)。两种情形均有
\[
 E_\rho\|\mathbf1_{[0,t]}(A_U)b\|_x^2
           \le C (C y)^{k/2}\|b\|^2 .                            \tag{MC20}
\]
代回 \(t\)，调小 \(\eta\) 得 MC3。特别 \(t\ll L^{-2}\) 时指数按 \(L^D\) 饱和，小盘因子仍随 \(t\) 收缩。

## 5　短时热平滑以及所有固定阶负矩

MC3 的右边可以把 \(\|b\|\) 放宽成 \(U\)，左边容许任意形式
\[
   b\in\bigcap_{j=0}^\infty\operatorname{Dom}H_1^j,\qquad
   \|H_1^j b\|^2\le (2j)!\,U^2\quad(j\ge0).                       \tag{MC21}
\]
特别地 \(b=e^{-H_1}b_0,\ U=\|b_0\|\) 可用，因 \(x^{2j} e^{-2x}\le(2j)!\)。局部的多边导数估计在热平滑后仍足够，后续无需把光谱投影当作保正算子。

将 \(U\) 归到一，写 \(r_{k,j}=R_k(H_1^j b),\ m_{k,j}=M_k(H_1^j b)\)，\(F_{k,j}=(k+2j)!/k!\)。取绝对常数 \(A\) 充分大，则
\[
 r_{k,j}\le (AB)^{k+1}F_{k+1,j},\qquad
 m_{k,j}\le(AB)^k F_{k,j}/\max(1,k).                              \tag{MC22}
\]
先对所有 \(j\) 有 \(m_{0,j}\le F_{0,j}\)。MC6–10 现在给
\[
 r_{k,j}\le CB\left[m_{k,j}+\sqrt{m_{k,j}m_{k,j+1}}+
      \sqrt{k m_{k,j}(r_{k-1,j}+m_{k-1,j})}\right] .              \tag{MC23}
\]
\(k=0\) 时末项置零。对 \(k\) 归纳，已知前一层 \(r\) 后由删边即得本层 \(m\)，继而末项至多 \(\sqrt2(AB)^k F_{k,j}\)。中项除去 \((AB)^k\) 后至多
\[
 \frac{F_{k,j}\sqrt{(k+2j+1)(k+2j+2)}}{\max(1,k)}
       \le 3 F_{k+1,j}.
\]
这给 MC22。特别 \(F_{k,0}=1\)，所以 MC14–20 无须更改。

令 \(p>0\) 固定，取 \(L\ge L_p\)，\(\eta\) 仍可缩小，\(K=\min(B^{D/2},L^D)\)。对 MC21 的同一 \(b\)
\[
 \begin{split}
 E_\rho(b,A_U^{-p}\mathbf1_{[0,\eta/B]}(A_U)b)_x
                  &\le C_p B^p e^{-cK}U^2,\\
 E_\rho(b,A_U^{-p}b)_x&\le C_p B^p U^2 .
 \end{split}                                                       \tag{MC24}
\]
确实令 \(t=\eta/(Bz)\)，\(z\ge1\)，MC3 右端至多 \(C(C\eta/z)^{cK}U^2\)。选 \(L_p\) 并在 \(B\) 小时把 \(\eta=\eta_p\) 取得足够小，使实际下界 \(c\min((B/\eta)^{D/2},L^D)\ge2p+1\)，再按 \(p z^{p-1}\) 积分并保留端点。由 KT22 零根是普通律零测集，式中按单调极限解释。由 MC3 及谱序还得 \(\forall b\in{\cal W}\)
\[
 E_\rho(b,A_U b)_x\ge c B^{-1}\|b\|^2 .                          \tag{MC25}
\]
这些上、下界同时对一切线性组合成立。空间矩阵不是配置空间一形式算子的函数，证明不要求二者对易。

## 6　带入同一热史的真实号表

以下才用 [S1](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md) 的普通无界分支、[CF1–3](math_tools/handoffs/2026-12-15/physical-clock160/README.md)、[KT1](math_tools/handoffs/2026-12-15/physical-kinetic162/README.md)。保留[原提取](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)及其全部假设。热量 \(X=K_n(1)^2/K_n(2)\to\infty\) 取 \(u(1,4,8,32),u=2^nu_0\) 的全 Gauss 表，工作圆四边均为 \(16u=La\)。先给固定物理前缀及精度，再取足够晚外盒和依外盒的充分细相容格，最后加长前缀。保留真实整数时步、真实首根归一、指定支撑相和颜色读法。

对 KT1 的 \(g_j\) 只需该处的平方和、互斥、平顶及读错率和平均梯度，不需要逐场梯度上界。令
\[
 h_j=e^{-H_0}g_j,\quad \widehat g_j=\chi(h_j),\quad
 \chi=0\ (x\le3/5),\quad\chi=1\ (x\ge4/5),\quad
                   0\le\chi\le1,\quad|\chi'|\le C                 \tag{MC26}
\]
取光滑截断。标量热半群保正、保常数，故 \(\sum h_j\le1\)，新表闭支撑互斥。由谱展开，
\[
 \sum\|g_j-h_j\|^2\le\sum\langle g_j,H_0g_j\rangle
                   \le C/(XL^2).
\]
因而新表平顶覆盖 \(1-O(1/X)\)，对原片对号的读错率为 \(O(1/X)\)，每列质量至多 \(C/X\)（\(\chi(x)\le5x/3\)）。点规与平移不变性不变。令 \(p>0\) 固定。从 \(dh_j=e^{-H_1}dg_j\) 及 MC24 得
\[
 \boxed{\quad \sum_j E_\rho
  (d\widehat g_j,(I+A_U^{-p})d\widehat g_j)_x/\beta
        \le C_p B^p/(XL^2) .\quad}                                \tag{MC27}
\]
对 \([0,\eta_p/B]\) 部分还可乘 \(C_p e^{-c\min(B^{D/2},L^D)}\)。梯度上的截断乘子 \(\chi'(h_j)\) 是**整场一个数**，与 \(A_U\) 可交换。可对真速度协方差只要求
\[
 \beta E[v_s v_s^\top\mid U_s]\preceq M_s(I+A_{U_s}^{-p}),
      \qquad w^2=B^p\left(\int_0^T\sqrt{M_s}\,ds\right)^2          \tag{MC28}
\]
其中 \(M_s\) 是确定非负数，亦可只在水平子空间比二次型。若满足 KT9 的平稳运动、同一可逆端点核、独立重复 \(m\) 次等假设，\(w^2\le c_p XL^2\)，用 KT2–9 和 KT13–15 原证明，得对任一固定 \(\tau>0\)
\[
 \begin{aligned}
 \Pr\{A(U_0)=A(U_m)\}\le X^{-\tau}
   &\ \Longrightarrow\ m w^2\ge c_{p,\tau}XL^2\log X,\\
 mw^2=o(XL^2\log X)
   &\ \Longrightarrow\
 {\rm dim}\,\mathbf1_{(X^{-\tau},1]}(|C_{0m}|)\ge X^{1-o(1)} .
 \end{aligned}                                                    \tag{MC29}
\]
\(A\) 在此为 KT7 的真片对号，\(C_{0m}\) 为首末片对的中心化条件期望。B14 下同样可用原单片。第 162 轮 KT23–24 是用场上确界和全体积并集；MC27 允许不假设两者之间有足够余量。特别是 \(D=2\) 也无需把 \(\log V\) 放进 \(B\)。保留的 \(B^p\) 仍不能在物理限序中当作常数。

从 WF3 得到的同一 \(X-O(1)\) 维精确梯度带**无需**再作 MC26，两种 MC24 界和 MC25 都直接适用。下一节提高四维的系数，亦不假定这些梯度有易于控制的密度。

## 7　不假定小曲率的四维系数

以下 \(D=4,\ \beta\to\infty,\ L/\sqrt\beta\to\infty\)。结论对 \(b\in{\cal W}\) 一致。为清楚区分两种限制，记 \(\mathrm d_0\) 为对场上颜色向量的**模长**作普通空间差分，四个分量分别办理。对任意固定 \(\delta>0\)
\[
 \boxed{\quad E_\rho(b,A_U b)_x\ \ge\
       (1-\delta)E_\rho\|\mathrm d_0|b|\|_x^2
           +\frac{25/8-\delta}{\beta}\|b\|^2 .\quad}               \tag{MC30}
\]
\(25/8\) 来自两个横向色的真实积分，和 WF22 的同值数字来源不同。普通律的 [E1](math_tools/handoffs/2026-12-14/physical-limitaudit100/EDGE.md) 有 \(24g_4\)；那里先以普通概率排除大量粗面。这里允许标记集中在极罕见的场。不使用不受控的密度换元。

### 7.1　随机小盒与有噪条件中心

设 \(b\) 已归一。按
\(\rho(dU)|b_e(U)|^2\) 抽 \((U,e)\)。给 \(e\) 独立均匀抽一只格点小盒 \(Q=[1,q]^4\) 的平移，记 \(F\) 为其内部边。每个 \(e\) 都有至少 \(m_\beta\to\infty\) 只候选，按 \(e\) 预选，候选的内部边不交。先固定 \(q\)。对任何 \(a<25/8\)，小盒协变 Neumann 底满足
\[
 \lim_{q\to\infty}\limsup_{\beta\to\infty}
     \Pr_{\rm 标记}\{\beta\lambda^N_Q\le a\}=0 .                 \tag{MC31}
\]
上极限含允许的全部标记和候选方案，\(m_\beta\) 的下界沿所用列趋无穷。以下直接证明。

用 \({\cal B}=(\nabla^2 S)_{F,F}\)，为内部边 Hessian 的主块，包含跨边界的单面贡献。对任一固定的内边导数 \(D_a\)（小盒局部坐标）
\[
  E_{\rm 标记}\left|\frac{D_a |b_e|^2}{\sqrt\beta |b_e|^2}\right|^2
       \le \frac{4}{\beta m_\beta}
                   \sum_{e,g,j}\|D_{g,j}b_e\|^2\le C/m_\beta .     \tag{MC32}
\]
分母为零处置零。由 MC5 的 \(r_0\) 即可。有限个内边一起仍为 \(o_q(1)\)。令 \(s_a=\sqrt\beta\,D_a S\)，用 \(D_a\) 对 \(s_a |b_e|^2 e^{-\beta S}\) 分部，\(D_a^2S\le6\)，得 \(E_{\rm 标记}s_a^2\le6+o(1)\)。从而在固定盒所有子列极限中，内边原作用力为零。

给 \(\epsilon>0\) 固定，每根内边加独立环境噪声
\[
       Y_g=U_g+Z_g/\sqrt{\epsilon\beta},\qquad
                        Z_g\sim{\cal N}(0,I_4) .                   \tag{MC33}
\]
把 \(Y_g\) 归一到 \(\widehat U_g=Y_g/|Y_g|\)。外边保持原样。置
\[
 z_g=\sqrt\beta\log(U_g\widehat U_g^{-1}),\qquad
 c_a=\sqrt\beta\,D_a S(\widehat U),
\]
主值对数只需在单位元附近，余处可用有界延拓。\(z\) 紧，因通常意义下 \(U_g\widehat U_g^{-1}\) 距单位元为 \(O_{\Pr}(\beta^{-1/2})\)；由 Hessian 和力矩估计，\(c\) 也紧。在任一极限中给 \((U^0,c)\) 后，\(U^0\) 取所有所需内边及外部一层的极限，
\[
 {\cal B}^0+\epsilon I>0,\qquad
 z\ \sim\ {\cal N}(-({\cal B}^0+\epsilon I)^{-1}c,
                                ({\cal B}^0+\epsilon I)^{-1}).    \tag{MC34}
\]
此处的 \(>0\) 先对所取固定 \(\epsilon\) 成立。由于 \(U^0\) 的原边缘与噪声强度无关，对可数列 \(\epsilon\downarrow0\) 分别应用即知 \({\cal B}^0\ge0\) 几乎处处。

具体地，按**固定 \(Y\)** 对 \(U\) 的右架内边导数除以 \(\sqrt\beta\) 分部。同时乘任意有界、只读 \(e,Q,Y\) 及外边的函数。对紧支撑光滑测试 \(\phi(z)\) 得到极限方程
\[
 E[\partial_a\phi(z)\mid U^0,c]
    =E[\phi(z)(c+({\cal B}^0+\epsilon I)z)_a\mid U^0,c] .          \tag{MC35}
\]
原场密度导数给 \(s_a=c_a+({\cal B}^0 z)_a+o_{\Pr}(1)\)，右架导数和协变 Hessian 的联络差乘原力而消失。噪声负对数导数为 \(\epsilon\sqrt\beta\langle U_g-Y_g,D_aU_g\rangle\to\epsilon z_a\)（差依概率趋零）。标记导数由 MC32 消失。可用局部对数坐标的光滑截断，支撑在小固定球上，截断导数贡献 \(O_q(\beta^{-1/2})\)。对固定 \(\epsilon,q\) 各项由上述二矩及高斯矩一致可积。条件方程的测试可从可数稠密族取，分布意义下把律乘 \(\exp(c\cdot z+z^\top({\cal B}^0+\epsilon I)z/2)\) 后所有偏导为零。有限非零概率迫使精度正定并给 MC34。

MC35 还允许把**任意预定有限个由 \(Y\) 及外边确定的紧值变量**带入联合极限和条件中。先抽共同子列，再乘这些变量的连续函数即可，不要求它们本身作为 \(Y\) 的函数连续。这一点要用于随条件中心选出的方向投影。

### 7.2　平行方向、秩和横向迹

把 MC2 限到 \(F\)，写 \(T(U)=d_{U,Q}\)。将
\(P_\beta=\mathbf1_{\ker T(\widehat U)^*}\) 一同取极限 \(P\)。若小根事件发生，选相应单位向量 \(w_\beta\)。沿收敛的实现，任何极限方向 \(w\) 满足 \(T(U^0)w=0\)，每点长为 \(1/\sqrt n\)（\(n=q^4\)）。且
\[
 0\le P\le \Pi=\mathbf1_{\ker T(U^0)^*},\quad
 {\rm rank}(\Pi-P)\le3,\qquad
 \|P J_w z\|^2\le a,\quad (J_w z)_g=[z_g,w_x],\quad g=(x,y).
                                                                    \tag{MC36}
\]
前两式由 \(P_\beta T(\widehat U)=0\) 和连通图的平行截面维数至多三得到。末式先对 \(T(U)w_\beta\) 左乘 \(P_\beta\)，减去精确为零的中心项，再乘 \(\sqrt\beta\) 求极限。微分的负号不影响范数。可用有限维 Skorokhod 实现，或将小根事件指示及方向同取弱极限；极限事件包含在**存在**这样的 \(w\) 的集合内。若极限没有平行截面，事件自动消失。

固定 \(U^0,c,P\) 和一个这样的平行单位截面。作盒内点规变换使 \(\sqrt n w_x\) 处处为同一单位 \(v\)。所有内边在保 \(v\) 的圆群内。写 \(L\) 为此段中 \({\cal B}^0\) 在每边 \(v^\perp\) 上的实对称矩阵，令 \(d\) 为 \(T(U^0)\) 对垂直色的限制。则
\[
 0\le L\le24I,\qquad Ld_{\rm int}=0,\qquad
 d_{\rm int}= d\big|_{\text{边界点取零}} .                        \tag{MC37}
\]
此二色空间为不变空间。内面随共同轴向旋转不变，跨边界面只有一根内边，给出的同边块为标量。驻点时对内部点规微分，梯度的齐次等变变换给零，从而第二式成立。每条边六面，连同十八个邻块的行和上端为 24。\(d_{\rm int}\) 单射，因为沿内边平行而在边界为零的截面全零。只在其值域的正交补 \(D_0\) 中计算，令
\[
 r_0=\dim D_0=2|F|-2(q-2)^4=6n+O(q^3),\qquad
 H={\rm tr}_{D_0} L\le 12 |F|,\quad 0\le H/n\le48 .              \tag{MC38}
\]
\(D_0\) 中允许有零根。对同边 \(g\) 记 \(l_g=\sum_{p\ni g}\operatorname{Re}U_p\)（四元数实部）。每张内面上任意两根异边的混合二阶块在垂直二色中为正交阵。事实上沿 WF21 的读序搬到同一首点后，该双线性型为 \(c_p\langle a,b\rangle+\sin\theta_p\langle v,a\times b\rangle\)，其中 \(U_p=c_p+v\sin\theta_p\)。逆边的定向和搬运也正交。一对异边至多共一个内面。故
\[
 {\rm tr}_{D_0} L^2
   =2\sum_{g\in F} l_g^2+2\cdot12\cdot6(q-1)^2 q^2
   \ge H^2/(8n)+144n-O(q^3).                                     \tag{MC39}
\]
这里二次项是 \(H\) 的平方，未假定六个钉的均值相同。

给 \(0<\epsilon\le1\)，对 \(0\le x\le24\)
\[
 (x+\epsilon)^{-1}\ge
 (8+\epsilon)^{-1}+\frac{8-x}{(8+\epsilon)^2}
                +\frac{(x-8)^2}{(8+\epsilon)^2(24+\epsilon)}.       \tag{MC40}
\]
精确余项用 \(x+\epsilon\) 代最后一个 \(24+\epsilon\)。加总 MC40 后，MC38–39 给出的下端关于 \(H/n\in[0,48]\) 递减，二次项的导数符号由 \(H/(4n)-16\le-4\) 给出。于是
\[
 n^{-1}{\rm tr}_{D_0}(L+\epsilon I)^{-1}
 \ge \frac{6}{8+\epsilon}+
      \frac{48}{(8+\epsilon)^2(24+\epsilon)}-O(q^{-1})
 = \frac{25}{32}-O(\epsilon+q^{-1}) .                             \tag{MC41}
\]
若用 \(15/2\) 替换 MC40 的两个基准 8 所在的一切同源项，极限下端为 \(47/60\)，MC30 可相应取 \(47/15-\delta\)。下文用 \(m_* =47/15\)。这个选点只涉及未闭合的原场横向积分。

在 \(v^\perp\) 上 \(J_w\) 是 \(2/\sqrt n\) 乘统一九十度旋转，在轴方向为零。该旋转保持 \(d_{\rm int}\) 的像及其正交补。由 \(d\) 比 \(d_{\rm int}\) 至多多 \(O(q^3)\) 列，MC36 从内点约束到 \(P\) 只再损失 \(O(q^3)+3\) 维。故 MC34 的条件协方差 \(\Sigma=({\cal B}^0+\epsilon I)^{-1}\) 满足
\[
 {\rm tr}(P J_w\Sigma J_w^*P)
    \ge m_*-C\epsilon-C/(\epsilon q),\qquad
     \|P J_w\Sigma J_w^* P\|_{\rm op}\le4/(\epsilon n).             \tag{MC42}
\]
上界仅用了 \(\|J_w\|=2/\sqrt n\)。下界的丢失项使用 \(\|\Sigma\|\le1/\epsilon\)，无需 \(P\) 保持逐色分解。

给 \(U^0,c,P\) 后，\(z\) 的条件均值可很大。再投影掉所有 \(P J_w E[z\mid U^0,c,P]\) 的张成空间（维数至多三），对所有 \(w\) 同时进行。所得线性高斯量中心化，MC42 的下端再减至多 \(12/(\epsilon n)\)。平方长度的方差是两倍协方差平方迹，至多 \(C/(\epsilon^2 n)\)，用 \(\dim F_{\rm 色}=3|F|\le12n\)。对平行空间的至多三个标准正交基向量及两两归一化和作极化，可对所有 \(w\) 一致，总偏差对固定 \(\epsilon\) 依概率趋零。上述界只依赖 \(q,\epsilon\)，可先针对 \(a<m_*\) 选小的 \(\epsilon\)，再取 \(q\) 足够大，最后按 MC34 的固定盒极限取 \(\beta\) 足够大。这就证明了 MC31，且可将其中 \(25/8\) 改为 \(m_*\)。

### 7.3　标记宏观盒与谱投影

把四维格分成边长在 \(s=\lfloor\alpha\sqrt\beta\rfloor\) 到 \(2s\) 的盒，\(\alpha>0\) 固定小。每盒内排满边长 \(q\) 的小盒。以 \(\beta\lambda_Q^N\le a\) 的小盒及余点为坏点。坏点比例大于 \(\theta\) 的宏观盒为异常盒。按 MC31 抽标记后，取其所在宏观盒内均匀小盒，候选数至少 \(c(s/q)^4\)。对任何预定有限层相邻宏观盒（包括各个斜向）也可同样抽。故对任意固定整数 \(j\ge0\)
\[
 \lim_{q\to\infty}\limsup_{\beta\to\infty}
 E_\rho\|1_{\{\text{到异常盒至多 }j\text{ 盒}\}}b\|_x^2=0 .        \tag{MC43}
\]
只用 Markov 和有限并集。与 [EDGE E3](math_tools/handoffs/2026-12-14/physical-limitaudit100/EDGE.md) 的逐场部分一致，对每个实向量 \(u\) 有
\[
 (u,A_U u)_x\ \ge\
 (1-C_{q,\xi}a/\beta-Ca\alpha^2)\|\mathrm d_0|u|\|_x^2
 +\frac{a(1-\xi)(1-2\theta)}{\beta}\|u\|_x^2
 -\frac a\beta\|1_{\rm 异常盒}u\|_x^2 .                           \tag{MC44}
\]
这里 \(0<\xi<1\)。写作模长乘单位向量后，边能量恰是模长差平方与两端模长之积乘角差平方的和。好小盒的角项至少 \(a q^4\min_Q|u|^2/\beta\)，盒内路径给 \(q^4\min_Q|u|^2\ge(1-\xi)\|u\|_Q^2-C_{q,\xi}\|\mathrm d_0|u|\|_Q^2\)。正常宏观盒用标量 Poincaré 控坏点的质量，至多 \(2\theta\) 倍该盒总质量加 \(Cs^2\) 倍模长差平方。复向量按实虚加和，再用模长收缩。依次取 \(a\) 近 \(m_*\)，\(\xi,\theta,\alpha\) 小，\(q\) 足够大，\(\beta\) 足够大，得 MC30 的 \(m_*\) 版。

进一步，任意固定 \(a_0<m_*\)，
\[
  \sup_{\|b\|=1,\ b\in{\cal W}}
 E_\rho\|\mathbf1_{[0,a_0/\beta]}(A_U)b\|_x^2\longrightarrow0 .    \tag{MC45}
\]
可取 \(a_0>0\)。先用 MC44 使正常区域主子矩阵底大于 \(a_1/\beta,\ a_0<a_1<m_*\)。MC18–19 以分界 \(a_1/\beta\)、分母点 \(a_0/\beta\) 和次数 \(\lceil j\sqrt\beta\rceil\) 给远项 \(2e^{-c j}\)，此时至多涉及 \(O_\alpha(j+1)\) 层相邻宏观盒，MC43 适用。先为目标精度固定 \(j\)，再固定 \(q\)，最后取极限。与 MC24 合并，得任意固定 \(p>0\)
\[
 \limsup\ \sup_{\|b\|=1,\ b\in{\cal W}}
 E_\rho(b,(\beta A_U)^{-p} b)_x\le (15/47)^p .                     \tag{MC46}
\]
MC21 中令 \(U=1\)，允许形式本身的长度小于一。抽标记时用未归一化质量，若 \(\|b\|\to0\)，直接以 MC24 的两倍阶数和 Cauchy 得零；在 \(\|b\|\) 有下端的任何子列，MC32 的分母再除以一个固定正数，证明原样成立。特别对所有 \(\|b_0\|=1\)，
\[
 E_\rho(e^{-H_1} b_0,(\beta A_U)^{-p}e^{-H_1} b_0)_x
   \le (15/47)^p\|e^{-H_1} b_0\|^2+o(1) .                         \tag{MC47}
\]
这用来逐列控制真实号表时，误差按原始该列 \(dg_j\) 的能量乘回，故总误差不乘号数。

## 8　普通背景、同史限制和可推翻的读数

* 若额外有 \(\sup_U\sum_e|b_e|^2\le M\|b\|^2\) 且 \(\log(M L^4)=o(\beta^2)\)，四维的 \(m_*\) 可回到普通 \(24g_4\)。直接用 [EDGE E1](math_tools/handoffs/2026-12-14/physical-limitaudit100/EDGE.md)，事件外标记质量至多 \(CM L^4 e^{-c\beta^2}\)。以模长差不超过协变差控制异常处。这里采用上文四维限序。若还满足 MC21 且 \(U/\|b\|\) 有界，则同样由 MC24 与 Cauchy 得 MC46 的增强版。比如 [PF35–40](math_tools/handoffs/2026-12-15/physical-force163/README.md) 的非极慢像，\(t\ge2\) 时先取出 \(e^{-H_1}\)，剩余乘子至多一，PF36–37 给所需归一和上确界；PF40 有限即足够。对 PF34 的极慢部分不能自动这样做。MC30 和 MC46 适用全部 \({\cal W}\)，不附加密度条件。
* 它们可从真实标量检验。例如在去常数、全点规和平移不变、\(H_0\le1\) 的空间把
\[
 {\cal R}_p(f)=\frac{E_\rho(df,(\beta A_U)^{-p}df)_x}
                 {\beta\langle f,H_0 f\rangle}                    \tag{MC48}
\]
作为二次型商；WF3 要求同史上存在 \(X-O(1)\) 个方向，辅助能量根和 \(O(L^{-2})\)，整个张成空间的 MC48 不超过 \((15/47)^p+o(1)\)。因是全低谱带结论，只算成一个较小的 MC48 并不能排除该分支。更直接的排除条件是以满足 MC28、KT9 的真实动力学给 MC29 的匹配概率上端 \(X^{-\tau}\)，且步长和总费用同时低于该处的两个界。没有以加速器形式代替实际同史证据。
* **阿贝尔对照。** 紧致 \(U(1)\) 或三份 Maxwell 的伴随表示逐场平凡，MC13 中两环同时固定一切颜色，MC36 中的李括号为零，MC24 的逆矩失效。对附带外加电荷的标量探针则可出现很小的低谱尾，故单看这种现象不能得隙。自由纵模 \(2\pi/x\) 在方盒 \(x=Y\) 给 \(Y E=2\pi\)，固定 \(Y\) 后纵长 \(x\to\infty\) 给零，未调换这两个极限。
* **共形与短圈。** MC8 用到纯单面权，带物质的 Banks–Zaks 及热边界 \(\mathcal N=4\) 场不能直接用这套同边导数估计；即使另有类似估计，也未排除共形标度。固定短边 \(Z=Z_c\) 的三维 Ising 解禁闭慢化同样不能由辅助动力学下端排除。本文排除的是依赖协变逆矩奇异点获得过快重抽的方案，没有证明真实四维的物理刚度、S1 全尾上端、有限纵长的单尺度 32 或指定相的正质量隙。

## 9　复算

在本目录执行 `python3 -I -B check.py`，依赖 Python 与 NumPy。MC5、23、38–41 的标量用整数或分数；MC13、19、36、39、44 用固定种子的矩阵和独立两端规变。非平坦对照同时删去横向旋转项检验失败，有限传播的远部由主子矩阵和全矩阵分别计算。有限检验不替代 MC31 中的子列取限和上游物理前提，没有生成生产链。
