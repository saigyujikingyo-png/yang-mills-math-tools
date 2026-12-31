# 沿单份流线跨过的区间

2026-12-17，主控 SF16–31。仍用 [SF1–4](FAMILY.md)。这一页导出可分别检查的单份统计量。固定阈值的结论只用真起点分布，不在元胞间另加独立性。

## 1　空间流的平均价和总作用的实际行程

写 \(y=Y/\sqrt M\)，\(\mu\) 是 \(y\) 在普通原律下的分布。以 \(E_{\sigma,\rho}\) 表示公平符号与真场的独立联合，记
\[
 \begin{split}
 \alpha&=\langle Dy,W\rangle,\qquad v_0=E_{\sigma,\rho}\alpha^2,\\
 C_{\rm sp}&=E_{\sigma,\rho}|K_*a|^2,\qquad
 {\cal R}_\gamma=\max_{0\le t\le1} y(X_t)-\min_{0\le t\le1}y(X_t) .
 \end{split}                                                     \tag{SF16}
\]
这些量不取条件于总作用的重新平衡副本。\(K_*\) 和 SF9 后相同，自动去掉均值。由 [TT21](../physical-trace172/PHASE.md)，在指定原提取
\[
 C_{\rm sp}+L^2 v_0\le C L^2 d_*,\qquad d_*=\beta^{-3/2}.         \tag{SF17}
\]
TT21 对每个 \(b\) 都适用，因为每根上 \(|b|\le1\)、点规不变且 \(m=m_A\) 符合时长条件。若在某档另有更小的同式上端也可原值代入。特别是全零模**单付** \(v_0\)，不再用 \(L^2\) 放大其瞬时速度。

沿 [ZR74](../physical-zero173/FREQUENCY.md) 取同一个固定非负时间函数 \(\xi\)，用 \(I(\xi)^2/E I(\xi)^2\) 作联合改权，记作星号律。密度有一致上界。任意 \(R\ge1\)，记 \(p_R=\mathbb P_*({\cal R}_\gamma\le R)\)。有
\[
 \boxed{\quad
 1-\Gamma_m^{(N+1)} \ \ge\
   c\,\frac{(p_R-Ce^{-cM})_+^2}{1+C_{\rm sp}/N}
          \exp(-C R^2/N)-Ce^{-cNM}.
 \quad}                                                         \tag{SF18}
\]
特别 \(p_R\) 有共同正下端时，\(N\gtrsim 1+C_{\rm sp}+R^2\) 即得截尾前的真实反对称表有固定正损失。\(N\) 为奇数，常数可依赖这个正下端和比较因子。上式也可在 \(N=1\) 原样用。没有以改权后的热迹代替原配对。

取 \(J=K_*a,\ p_x=(Y(X_t)-c_l)/M\)。用 \(l\) 最靠近 \(y(X_0)/\sqrt N\) 的整数，超出 SF2 范围的起点丢弃。由 [RT36](../physical-return171/TIME.md) 的 \(E e^{Y/2}\) 估计，丢弃质量至多 \(C e^{-cNM}\)。余线上 \(|p|^2/N\le2{\cal R}_\gamma^2/N+1/2\)，所取 \(J,p\) 恰满足 SF2，\(A_N\) 上端为
\[
 C e^{2C_3{\cal R}_\gamma^2/N}\int_0^1(\nu_N(X_t)+|K_*a(X_t)|^2/N)\,dt .
\]
积分项的星号均值至多 \(C(1+C_{\rm sp}/N)\)，因 [ZR5](../physical-zero173/CURRENT.md) 的相对雅可比在 \([e^{-2},e^2]\) 内。SF4 中代入 \(\varphi=\xi\)，公平号平均后用 [SH6](../physical-shell169/DUAL.md)，再在所选线上对该积分和其倒数用 Cauchy 即证。由 \(E_*{\cal R}_\gamma^2\le C m v_0\) 可先取 \(R^2=C(1+m v_0)\)。下一节可把 \(m\) 次数换成更小的项。

## 2　仅用一个时刻的直方图

给长度 \(R\) 的互不重叠区间 \(I_j=[t_0+jR,t_0+(j+1)R]\)，端点归属任取。截面函数 \(g\ge0\) 可依赖原律，定义
\[
 {\cal C}_\mu(I)=
   \inf_{\int_I g(u)\,du=1}\int_I g(u)^2d\mu(u).
                                                               \tag{SF19}
\]
可只取半开小格上的阶梯函数，以下都取有限分段再求下确界。若把 \(I\) 分成 \(H_i\)，长度 \(l_i\)，该表给出的值恰为
\[
 \left(\sum_i\frac{l_i^2}{\mu(H_i)}\right)^{-1}
 \le\frac{\mu(I)}{R^2}.                                         \tag{SF20}
\]
任一正长小格质量零时取零。由 Cauchy 及 \(g_i\propto l_i/\mu(H_i)\) 即得。若 \(\mu\) 有密度 \(p\)，细化等分格的极限为 \((\int_I du/p(u))^{-1}\)，可由连续测试的稠密性或逐点微分及 Fatou 得到。主判据不需密度版本。

令 \(d\tau(u)= E_{\sigma,\rho}(|\alpha|\mid y=u)\,d\mu(u)\)。所有 \(j\) 共用同一原场及符号分布。对任意 \(t_0\) 都有
\[
 \begin{split}
 \Pr_*({\cal R}_\gamma\ge 2R)
   &\le C\sqrt m \sum_j\inf_{H\subset I_j}
                         \frac{\tau(H)}{|H|}\\
   &\le C\sqrt{m v_0}\left(\sum_j{\cal C}_\mu(I_j)\right)^{1/2}.
 \end{split}                                                     \tag{SF21}
\]
上式下确界只用正长度的子区间。令 \(u(t)=y(X_t)\)，有 \(\dot u=\sqrt m\,\alpha(X_t)\)。行程至少 \(2R\) 的线完整穿过某个 \(I_j\)，对位于其中的 \(H\) 必有 \(\int\mathbf1_H(u(t))|\dot u(t)|\,dt\ge |H|\)。给定每区间的 \(H\) 后取并集、星号上端及 ZR5，得首行。对每个阶梯表，最小比值不大于按 \(g_i |H_i|\) 作凸组合的 \(\int g\,d\tau\)。全体区间合用一次 Cauchy 得次行。有限裸格上 \(Y\) 有界，余下区间可直接取零。没有将同一份上不同时刻的概率相乘。

SF21 对隔得很开的多个峰有用。假如所有概率除 \(\eta\) 外落在任意多段，每个 \(I_j\) 留有区间并总长至少 \(R/4\) 在这些段以外，则
\[
             \Pr_*({\cal R}_\gamma\ge 2R)
                \le C\sqrt{m v_0\eta}/R.                         \tag{SF22}
\]
可先把段取有限，或直接对可测集合逼近。只需 \(\mu\) 的有限粗表时用分段端点。直方图可散布在整个能量轴上。若只集中于 \([c_0-R/4,c_0+R/4]\)，条件当然成立。

## 3　算到副本数

固定 \(k>0\)，记 \(M_k=\inf_c \int |y-c|^k d\mu\)，\(R>0\)，\(T=m v_0\)。用 SF22 和 \(p_R\) 的平凡二阶速度估计，分别取 \(R\) 为 \(C_k(1+(T M_k)^{1/(k+2)})\) 及 \(C(1+\sqrt T)\)。故
\[
 N\ge C_k\left[1+C_{\rm sp}
                 +\min\{T,(T M_k)^{2/(k+2)}\}\right]
 \quad\Longrightarrow\quad 1-\Gamma_m^{(N+1)}\ge c_k.            \tag{SF23}
\]
特别 \(M_2=\beta^2\operatorname{Var} S/M\)，即每点比热的 \(256\) 倍。\(k=2\) 只须 \(O(\sqrt{T M_2})\) 的零模余量。此处是**实际行程**的充分条件，没有用 \(\int u(t)^2dt\) 代替峰值。

若 \(\mu\{|y-c_0|\ge C_0(R_0+r)\}\le C_0 e^{-c_0' r^2}\) 在 \(1\le r\le r_*\) 上成立且 \(A\sqrt{\log(2+T)}\le r_*\)，\(A\) 取足够大，则可换成
\[
 N\ge C\left[1+C_{\rm sp}+R_0^2+\log(2+T)\right].                 \tag{SF24}
\]
更一般，中心取若干个，若按 SF22 的布局留出空档，仍只付单峰半径的平方。按 [RT38](../physical-return171/TIME.md) 取 \(R_0^2=C V\lambda_\beta^2,\ r_*=c\sqrt V\) 可在 DA1 下恢复相应上界。这一档在原提取不额外要求比热有界。\(R_0\) 不能在指定裸点自行置零。

反向地，若 \(N\ge1+C_{\rm sp}\)，\(1-\Gamma_m^{(N+1)}\to0\)，则对每个固定 \(B>0\) 都有
\[
 \Pr_*({\cal R}_\gamma>B\sqrt N)\longrightarrow1 .
                                                               \tag{SF25}
\]
故 \(T/N\to\infty\)。对任何固定 \(k>0\)，都有 \(TM_k/N^{1+k/2}\to\infty\)。任给按 \(B\sqrt N\) 排布、达到 SF22 留空比例的峰族，尾质量 \(\eta\) 必有
\(\liminf T\eta/N\ge c B^2\)，其中常数与 \(B\) 无关。若只知道 \(C_{\rm sp}\le L^2d_* C\)，则该零模必要条件只在 \(N\gtrsim L^2d_*\) 读，不能由固定两份迟滞直接推出。\(N\asymp L^2d_*\) 时 SF25 要求穿过的实际总作用差 \(|\Delta Y|\) 比 \(L^3\sqrt{d_*}\) 还大任意固定倍。这里只是在反设中强制同一原场流线经过大能量差。

## 4　尖峰和分隔检查

只保留有界密度比、单时刻矩和速度二矩时，SF23 的幂次一般不能再降。令 \(R\to\infty\)，\(w=R^{-k}\)，在单位圆上以均匀相位为起点，匀速绕行一圈。读 \(y(t)=R\psi((t+t_0)/w)\) 的周期延拓，\(\psi\) 是支撑在 \((0,1)\) 的光滑非负峰，最大值一。则
\[
 M_k\asymp1,\qquad T=E|\dot y|^2\asymp R^{2+k},\qquad
 {\cal R}_\gamma=R .                                             \tag{SF26}
\]
第一式由总长 \(1-w\) 的零段与固定比例的高峰段得。该例只是对所用统计量的强度检查。它没有实现 ZR4 的单调势流或 Wilson 作用。反过来，任意多座彼此极远的峰，只要总长 \(R\) 的每一段都留有正比例的零质量间隔，SF21 精确排除 \(2R\) 行程，即使 \(M_k\) 极大。这两种情形在二次均值表中都能混淆。

## 5　允许的裸区间和不可任意移动的历史

这节说明何处能让 SF24 的 \(R_0=0\)。先固定格数，裸参数改写成 \(s\in[B,2B]\)。\(L\ge 2\lceil(5B)^3\rceil\)，\(B\gg1\)，
\[
 F(s)=V^{-1}\log\int e^{-s S},\qquad
 G(s)=\left|s^2 F''(s)-9/2\right|.
\]
所有概率与场上的梯度在正在使用的 \(s\) 取。给定 \(I\subset[B,2B]\)，\(w=|I|>0\)；记
\(H_B=C(1+\log B)^C\)，可逐式调整。用 [DA59](../physical-audit149/README.md) 的无源档，
\[
 \big|\{s\in I:\ \sup_{0<|h|\le B/8}
    |h|^{-1}\textstyle\int_{[s,s+h]}G >\xi\}\big|
    \le C \xi^{-1} H_B B^{-1}(w+1),\qquad 0<\xi\le1 .              \tag{SF27}
\]
这里积分两端无序。证明中可将稍外伸的区间拆在至多三个可用的倍长段，\(R=L\)。所以任一 \(w'\) 长的段上 \(\int G\le H_B(w'+1)/B\)。若 \(\xi\le 2H_B/B\)，取平凡上端。否则超过阈值的段均短于 \(2H_B/(B\xi)\le1\)，故只用 \(I\) 扩一单位的积分。取紧子集、略扩大坏段开覆盖、按长段优先贪心取有限互不交段，三倍膨胀后全盖，最后用内正则性，即得 SF27。扩段可限制在 \(I\) 两边各一单位再加任意小量，阈值降任意小量。

任取 SF27 例外外的 \(s\)。对 \(Y_s=sS\)，在 \(|t|\le1/16\) 有
\[
 \left|\log E_s e^{t(Y_s-E_sY_s)}
       -\frac94 Vt^2\right|\le C Vt^2(\xi+|t|).
                                                               \tag{SF28}
\]
因为左侧第一项恰等于
\(V s^2t^2\int_0^1(1-r)F''(s-rst)dr\)；
\(s^2/(s-rst)^2=1+O(|t|)\)，再按 SF27 在**所有**所需长度上的均值估计。于是
\[
 \Pr_s\{|Y_s-E_sY_s|\ge R\sqrt M\}
     \le2\exp[-c\min(R^2,R\sqrt V)] .                            \tag{SF29}
\]
若在 \(p_h(1)\) 和 \(m_A\) 满足[共同输入](../physical-current174/INPUT.md)的原裸点另证 SF27 非例外条件，则
\[
    N\ge C(1+L^2d_*+\log(2+m_A d_*))
       \quad\Longrightarrow\quad1-\Gamma_{m_A}^{(N+1)}\ge c .      \tag{SF30}
\]
只需在实际参数上检验 SF28 的两侧上界至 \(t=\pm A\sqrt{\log(2+m_A d_*)/V}\)，其余长度可不用。更直接取任一大 \(B_0\) 及 \(R\ge1\)，设 \(C_+=\log E e^{tY}, C_-=\log E e^{-tY},\ t>0\)。有
\[
 \mu\{|y-c_0|\ge R\}
 \le2\exp\left(\frac{C_++C_-}2-t\sqrt M R\right),\quad
      c_0=(C_+-C_-)/(2t\sqrt M).
                                                               \tag{SF31}
\]
若右端 \(\le R^2/[B_0(1+T)]\)，可用 SF22。这样只用同一格数、同一四维普通圆、同一个压力二阶差。\(B_0\) 取大到覆盖 SF22 常数。也可代入 \(R=c\sqrt N\) 读取反设 SF25 强制的压力二阶差下界。

**量词。** SF27 对每个预定 \(L\) 成立，在 \(w\ge B^{-1+\zeta}\)、固定 \(0<\zeta<1\) 时可让相对例外长度与 \(\xi\) 同趋零，任意固定个盒还可并集。它不覆盖随 \(s\) 任意选择的 \(L\)，也不保证指定历史的裸系数避开例外集。SF28 给出沿非例外点的中心化总作用高斯极限，方差按 \(V\) 归一为 \(9/2\)，来自固定实矩母函数直接取限。这里不用单点高斯极限推出 SF29。SF29 所需的偏差范围可以随物理层和细格扩大。
