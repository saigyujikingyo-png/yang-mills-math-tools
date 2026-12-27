# 第 112 轮　压强折扣的独立核查与大压强时的短时读数

沿用[同轮 B1–B6](../physical-pdouble112/README.md)的单张 Wilson 实表、全部 Gauss 谱和重数、共同四体积减法、标记、固定正紧空间盒 \(I\) 和原相接口。以下假设 \(X_nJ_n=O(1)\) 且无严格初值。先在原历史固定形状、精度后加细、扩盒，以下层号和长度只在所得实表上选取。本页为条件推论，未核实原运行中的费用。

**新增结论。** 小下降若发生在 \(T\)，则在合格压强 \(B_n\) 的倒数乘任一固定倍数时，下降仍有统一的正二次下端。即使 \(U p_n^{(x)}\to\infty\) 也适用。用第 4 节选出的未来有限前缀作 \(B_n\) 无须另验压强增长。若未来按固定偏移的增长慢于 \(4^j\) 一个指数因子，可直接用当层 \(p_n^{(x)}\)。第 5 节给出 B1、B3 的发散量均通过而新检验失败的数值模型。

## 1　负侧谱窗和普通热迹

写 \(p_n^*=p_n^{(x)}=\mathcal P_n(\infty,\infty,\infty,x)\)，固定 \(x>0\)。同一层用 \(H=X_S(1)\)，\(R(t)=H-X_S(t)\)，\(S=S_n\in I\)，\(T\ge2\)，\(T_0=\min(T,\sqrt H)\)，\(\pi_i=e^{-w_i}/K_n(1;S)\)，\(d_i=H\pi_i-1\)，\(d_-=\max(-d,0)\)，
\[
 U=H\mathbb E_\pi[d_-\min(1,T_0d_-)],\qquad
 M_n(v)=H\mathbb E_\pi[d_-^2\,\mathbf1_{0<d_-\le v}].
\]
设沿所选列
\[
 R(T)=o(\min(H,T^2)),\qquad
 0\le p_n^*\le B_n\to0,\qquad
 b_j^*=\lim_n 4^{-j}p_{n+j}^*/B_n,\qquad
 \sum_{j\ge0}\sqrt{b_j^*}<\infty .                                  \tag{P1}
\]
末两项可换为每一条固定偏移共同收敛的子列都满足级数条件。由 [A4–A5](../physical-atomaudit111/MOVING.md)，\(T_0p_n^*\to\infty\)，故 \(B_n>0\) 最终成立。存在 \(c_0,c_1>0\)，只依赖实表、\(I,x\)，使
\[
 \boxed{\quad
 \inf_{\epsilon>0}\liminf_n M_n(\epsilon B_n)\ge c_0,\qquad
 \inf_{D>0}\liminf_n
       \frac{R(D/B_n)}{(D/B_n)^2}\ge c_1 .
 \quad}                                                             \tag{P2}
\]
常数独立于级数和、\(\epsilon,D\) 和所选列。先固定任意 \(D\)，此时 \(2\le D/B_n\le T_0\) 最终成立。下端没有覆盖随层发散的 \(D_n\)，例如 \(D_n=T_0 B_n\) 时它必然失效。

还有一个两端都截掉的窗。取固定 \(\eta\in(0,c_0/2)\)，则对每个固定 \(\epsilon>0\)
\[
 \liminf_n H\mathbb E_\pi\!
 \left[d_-^2\,\mathbf1_{\eta/U<d_-\le\epsilon B_n}\right]
 \ \ge\ c_0-\eta .                                                   \tag{P3}
\]
事实上 \(T_0d_-\le1\) 部分的二阶质量由 [A10](../physical-atomaudit111/TIME.md) 至多付 \(C R(T_0)/T_0^2=o(1)\)，其余 \(d_-\le\eta/U\) 部分由 \(U\) 的定义至多付 \(\eta\)。这也解释了为何 \(UB_n\) 必须趋于无穷。第二条 P2 由第一条直接得到。置 \(t=D/B_n\)，在 \(d_-\le1/t\) 的负侧
\[
 1-(1-d_-)^{t-1}\ge\frac{(t-1)d_-}{1+(t-1)d_-}\ge t d_-/4 .
\]
由 [A9](../physical-atomaudit111/TIME.md) 及 \(R(t)\le R(T_0)=o(H)\)，有 \(R(t)\gtrsim t^2 M_n(1/t)\)。

因此只要一条 P1 列上测得下列任一现象，即与无严格初值冲突。

* 对某个固定 \(0<\alpha<2\)，有 \(B_n^\alpha H\mathbb E_\pi[d_-^{2-\alpha}\mathbf1_{0<d_-\le B_n}]=O(1)\)。由 P2 此量的下极限至少为 \(c_0\epsilon^{-\alpha}\) 对所有 \(0<\epsilon<1\) 成立。
* 只测普通热迹时，若 \(\liminf_{D\to\infty}\liminf_n R(D/B_n)/(D/B_n)^2=0\)，P2 已矛盾。也可检验 \(\sum_{k\ge0:\,2^k\le T_0B_n} R(2^k/B_n)/(2^k/B_n)^2\)，其下极限必须为无穷，先取任一固定有限项数即可。

## 2　保留极限零原子，先证纯二次

置 \(V=1/B_n\)，故 \(V\to\infty,\ V=o(T_0)\)。沿任一满足 P1 的列，若某个**固定** \(\epsilon>0\) 上 \(\limsup_n M_n(\epsilon B_n)\le h\)，则对每个固定 \(s>0\)
\[
 0\le\limsup_n V^{-2}[Z_n(sV;S)-h_n]
 \le C s^2,\qquad
 \limsup_n V^{-2}[Z_n(sV;S)-h_n]
 \le h s^2+C s/\epsilon .                                           \tag{P4}
\]
这里 \(h\) 是谱窗上端，区别于参考迹 \(h_n\)。将 \(r=sV-1,\ N=T_0-1,\ u=1+d\) 代入 B5 的幂余项。正侧费用为 \(O((r/N)^2 R(T_0))=o_s(V^2)\)。负侧有
\[
 0\le u^r-1-rd\le\min(r^2d_-^2,r d_-).
\]
先用 [N11](../physical-noatom111/README.md) 全部取二次项，再以 \(d_-=\epsilon/V\) 为界分别取二次和一次项。\(Z_n(sV)=H\mathbb E_\pi u^r[Z_n(1)/H]^{sV}\)，恢复最后的因子只付 \(O_s(V)=o_s(V^2)\)，因为 \(Z_n(1)=H+O(1)\)、\(V=o(\sqrt H)\)。下端由 N4 的非负余项给出。另由 B4，\(a_n(S)=O(\log V/V)\)。

在[移动立方 B7–B15](../physical-pdouble112/MOVING.md)中将长度选择量 \(U\) 换为 \(V\)。选同一个固定二进幂 \(c=2^d>2\max(1,x,\sup_{S\in I,i} S_i)\)，\(m=n+d\)，\(L^3\le V<8L^3\)，\(L\) 为二进幂。关键的层上端为
\[
 L^3 p_m\le c^4,\qquad b_m+a_m(1/2,1,1)=O_c(\log L/L^3),\qquad
 \limsup_n4^{-j}L^3p_{m+j}\le c^4 b_j^* .
\]
第一条只用 \(p_n^*\le B_n\)。在 B9–B10 中，整数倍率数目固定，\(L^3/V\in(1/8,1]\)，可先取收敛子列，用凸性夹住每个趋于正数的时间参数。起点上端由 P4 传入，移动缝的费用仍为 \(o_{s,t}(L^6)\)。所得局部一致极限
\[
 F(s,t)=\lim_n L^{-6}[Z_m(sL;t,L,L)-h_m],\qquad t>1 ,
\]
满足
\[
 0\le F(s,t)\le C_t s^2,\qquad
 F(s,t)\le C_t(h s^2+s/\epsilon).                                   \tag{P5}
\]
\(C_t\) 可对所有这些列共用。它来自紧盒和有限倍率，缝误差在每列上消失。B10 的下端仍由双轴上端与凸外推给出。

第一条 P5 已足以从零积分两次得到 B11，且
\[
 F(s,t)=s^2\int f(-sv)\,d\nu_t(v),\qquad
 f(y)=\int_0^1(1-u)e^{uy}\,du,\qquad
 \operatorname{supp}\nu_t\subset[0,\infty),\quad
 \nu_t(\mathbb R)=2\lim_{s\downarrow0} F(s,t)/s^2 .
\]
负 \(v\) 会产生指数增长，正性排除之。此处**保留** \(\nu_t(\{0\})\)。B13–B15 只用总质量公式与非负支撑，故仍有 \(\nu_t(\mathbb R)\lesssim t^{-6}\) 于足够大的 \(t\)，且 \(F(s,z)/s^2\) 在 \(\Re z>1\) 全纯，在每个 \(\Re z\ge a>1\) 对 \(s>0\) 一致有界。

按[有序修正 B16–B18](../physical-pdouble112/SUPPORT.md)，用 P1 的级数，正端支撑上界 \(k(t)\) 满足 \(tk(t)\to0\)。该迭代起始开窗放在 \(k(t)\) 之上，末端用全部二阶质量，因此不要求零点无质量。对 \((1-u)du\,d\nu_t(v)\) 经 \(uv\) 的正推前用 [N23–N27](../physical-noatom111/SECTOR.md)，可知在所有充分大的 \(t\) 上 \(F(s,t)/s^2\) 与 \(s\) 无关。对每个固定 \(s\)，用 \(F(s,z)/s^2-F(1,z)\) 的全纯唯一性回到 **全部** \(t>1\)。再由第二条 P5 送 \(s\to\infty\) 得
\[
 \boxed{\quad F(s,t)=s^2 F(1,t),\qquad F(1,t)\le C_t h\quad(t>1).\quad} \tag{P6}
\]
级数尾可以任意慢地消失。若直接在支撑引理生效的首个 \(t\) 读数，门槛可能依赖整条尾，无法由这一读法推出共同的 \(c_0\)。

## 3　跨列统一下界

若 P2 第一条没有共同 \(c_0>0\)，可对每个整数 \(i\) 选一条 P1 列和一个固定 \(\epsilon_i>0\)，在进一步子列上 \(M_n(\epsilon_i B_n)\le1/i\)。按上节提取局部极限 \(F_i\)。对任一固定 \(j\ge1\)，P6 给
\[
                 F_i(1,2^{j+1})\longrightarrow0\qquad(i\to\infty).
\]
现让 \(j\) 增大。先选 \(i=i(j)\) 使 \(2^{6j}F_i(1,2^{j+1})<1/j\)，再从该列选足够晚的一层。令 \(M=m+j,\ \ell=L/2^j\)。由 B13 及其前的换层等式，可同时做到
\[
 \begin{gathered}
 \ell\to\infty,\quad 16^{2j}b_m\to0,\quad q_M\ell\to0,\quad
 p_M\ell^3\le c^4 2^{-j}\to0,\\
 \ell^{-6}[Z_M(\ell;2,\ell,\ell)-h_M]\longrightarrow0 .
 \end{gathered}                                                     \tag{P7}
\]
最后一行由 \(2^{6j}F_i\) 及按固定 \(j\) 可任意缩小的误差得到。对固定整数 \(r\)，最终 \(b_{M+r}\le16^{j+r}b_m\to0\)。至此才提取 \(M\) 层的带标记聚点 \(G\)。由[局部绕数和曲率 §3–4](../../2026-12-14/physical-windcheck108/PRESSURE.md)，\(C_G(2)>0\) 且二进起点 \(v_0\) 至 \(\ell\) 的归一曲率误差和至多
\[
 C\big[(p_M\ell^3)^{1/4}+(q_M\ell)^{1/4}+v_0^{-1/4}\big].
\]
先固定足够大的 \(v_0\)，再取层号足够晚，按 [A8](../physical-atomaudit111/MOVING.md) 正差递推使 P7 末行有严格正下端，矛盾。不需要在不同 \(G\) 之间先假设 \(C_G(2)\) 有共同正下界。此步也没有将 \(\epsilon_i\) 直接当作趋零的层内窗来取弱极限。

## 4　有限前缀与指数折扣

以下为了使两份短时读数总有定义，取 \(x\ge\sup_{S\in I,i}S_i\)，于是小下降列上 \(p_n^*\le a_n(S)/\operatorname{vol}(S)\to0\)。记
\[
 Q_{n,k}=\left(\sum_{j=0}^k 2^{-j}\sqrt{p_{n+j}^*}\right)^2,\qquad
 P_{n,\gamma}=\sup_{j\ge0}\gamma^{-j}p_{n+j}^*,\quad 1<\gamma<4 .
\]
在任意小下降列上可用 \(B_n=Q_{n,k_n}\)（任意 \(k_n\to\infty\)，含全和）、\(B_n=P_{n,\gamma}\)。确实 \(p_{n+j}^*\le4^jp_n^*\) 由 [P3 热压比较](../../2026-12-12/physical-thermal85/PRESSURE.md) 给出，且整条尾有共同上端。先截固定前缀再估几何余和，得两量均趋零。前者的每个固定前缀在 P1 归一后的平方根和至多一，后者由 \(\sum(\sqrt\gamma/2)^j\) 控制。若每个固定 \(j\) 有 \(\limsup_n p_{n+j}^*/p_n^*\le A\gamma^j\)，也可直接取 \(B_n=p_n^*\)。此处未将逐偏移上极限移进无限上确界。

更具体地，有共同 \(c_*>0\)，使每个固定 \(D\ge1\) 都有有限 \(k,\delta>0,n_0\)，对所有 \(n\ge n_0,S\in I,\ T\ge2\)，
\[
 R(T)\le\delta\min(H,T^2)
 \ \Longrightarrow\
 \begin{cases}
  2\le D/Q_{n,k}\le T_0,\\
  M_n(Q_{n,k}/D)\ge c_*,\\
  R(D/Q_{n,k})\ge c_*(D/Q_{n,k})^2 .
 \end{cases}                                                        \tag{P8}
\]
取 \(c_*<\min(c_0,c_1)\)。若某个固定 \(D\) 失败，按 \(k\to\infty,\delta\downarrow0,n_0\to\infty\) 取反例列，用前段和 P2 矛盾。

同一个 \(c_*\) 还可给出压强跳跃。任给 \(A\ge1,1<\gamma<4,D\ge1\)，存在 \(\delta>0,J,n_0\)，使上述小下降门槛下，若将 P8 右侧的 \(Q_{n,k}\) 换为 \(p_n^*\) 后有任一项失败，必有
\[
               p_{n+j}^*> A\gamma^j p_n^*
                          \quad\text{某个 }1\le j\le J.             \tag{P9}
\]
否则沿反例令 \(J\to\infty,\delta\downarrow0\)，可用 \(B_n=p_n^*\)。同[连续层 B19–B21](../physical-pdouble112/WINDOWS.md)，当 \(T_m=\sqrt{H_m}\ge2\)，每层均满足小下降门槛且各自用 \(p_m^*\) 代入 P8 右侧时至少一项失败，区间长度仍至多 \((1/2+\zeta)\log_2\log(2H_l)+O(1)\)。任给 \(\zeta>0\)，先选 \(\gamma\) 使 \(1/\log_2\gamma<1/2+\zeta\)，再取足够小的 \(\delta\) 同时满足 P9 和 B21。两端用 B21，按 P9 跨步且不越过右端。这里没有要求 \(U_m p_m^*\) 有上端。

## 5　单空间反向对照

令整数 \(b\to\infty,\ k=4^{b^3},\ N=k^4,\ m=N-1-(1+b^3)k^2\)，取时间一的四组未归一热权

|重数|热权|
|---:|---:|
|\(1\)|\(1+1/k\)|
|\(k^2\)|\(1-1/k\)|
|\(b^3 k^2\)|\(1-1/(kb^2)\)|
|\(m\)|\(1+[(1+b)k-1/k]/m\)|

总和 \(N\)，令 \(T=kb^3\)。只作数值对照，给每个固定偏移相同的读数 \(p_{n+j}^*=1/k\)。这些读数没有 Wilson 压强来源。若 \(z_i\) 表示表中热权，令 \(r_t=\sum_i(z_i^t-1)\)，\(q_t=\sum_i(z_i^t-1)^2\)，则
\[
  N-X(t)=\frac{Nq_t-r_t^2}{N+2r_t+q_t}.
\]
故 \(H=N-1-1/b+o(1)\)。在 \(T\)，首项平方至多 \(e^{2b^3}=o(k^2)\)，两组负偏差的平方和为 \((1+o(1))b^3k^2\)，末组平方和 \(O(b^8)\)，且 \(r_T=O(b^4 k^2)\)。于是 \(R(T)\sim b^3 k^2=o(T^2)\)，并由 \(d_i=Hz_i/N-1\) 得 \(U\sim bk\)。这样 \(Up_n^*\to\infty,\ R(T)(p_n^*)^2\to\infty\)，符合 B1、B3 的数值下端。

但对每个固定 \(D>0\)，在 \(t=Dk\) 第二组给出 \(k^2(1-e^{-D})^2+o_D(k^2)\)，第三组至多 \(O_D(k^2/b)\)，其余与 \(r_t^2/N\) 均为 \(o_D(k^2)\)。所以
\[
 \lim_n\frac{R(Dk)}{(Dk)^2}=\frac{(1-e^{-D})^2}{D^2}
                    \ \longrightarrow0\quad(D\to\infty).
\]
等价的缺陷可在 \(M_n(1/(2k))\sim1/b\) 处直接看到。这个例子展示额外读数的效力，缺少真换轴和绕数条件，不能作为 Wilson 反例。P2 仍允许二阶质量集中到 \(o(B_n)\) 且大于 \(1/T_0\) 的窄层。

## 6　B1–B21 的审计结论与复算

* B1 的前缀非负递增，若二重下极限有限，能逐次选层使增长的前缀有共同上端，随后才提取每一固定偏移。反向只需这条列有共同上端。普通热迹版取四次幂是 \(R Q_{n,k}^2\)。B2 与该普通版等价。换成无限全和给单向推论，不能用它替代有限前缀的反例选择。
* B4–B6 的一致常数在固定 \(s\) 后使用，时间门槛可依赖 \(s\)。B8、B13 中分别付 \(16^d\) 的换层因子与 \(4^j\) 的 P3 因子。B14 的质量公式需要先固定 \(j,k\) 取层极限，再送短时参数趋零。B16 的正向修正为 \(L(r-1)[a_m(\tau,L,L)+(r+1)(t-\tau)W_m]\)，反向为 \(L(r-1)a_m(\tau,L,L)\)。B18 的有界开窗与末端紧闭窗使用相反方向的弱极限，末端费用按 \(4^N(A_k/A_{k+N})^2\) 计。旧证明用线性上端排除零点，本页用纯二次保留它。
* B19 的 \(J,\delta\) 对预选 \(\gamma<4\) 固定。B21 对一般 \(x\) 需要跳过开头若干层后才有上界。\(1/2+\zeta\) 的系数不提供 \(\zeta=0\) 的有界余项。单用 \(\gamma=4\) 时指数折扣的上确界就是本层压强，不能据 P3 直接推出 P1。

在项目根运行以下只读标准库检查。

~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-pa112/check.py
~~~

脚本核验幂余项、截窗、换层、支撑倍率、几何折扣、四组热权恒等式和本页链接。有限复算不验证 Wilson 输入、解析延拓、弱收敛和无穷极限。
