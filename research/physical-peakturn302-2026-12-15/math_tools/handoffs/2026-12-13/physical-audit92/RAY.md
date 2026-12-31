# 斜射线与一张实表上的积分递推

本页在[放大步骤](RESTART.md)的第三步首次接触盒工作。沿用[同一余类的实割缝](../physical-barrier91/SLIT.md)和[同一积分的重复检验](../physical-spectral92/INTEGRAL.md)。这里把整条积分射线转过固定角度，按[余弦界 (A2)](COSINE.md)化为另一个真实时间的正积分。每次只换 \(U\)，所有实比较和复比较共用一枚 \(q\)。

## 1　积分的初值和实轴改进

采用 [RESTART (B1)–(B5)](RESTART.md) 的符号。这里 \(s_0=0.8440409,\ d_{\max}=1.84404095\)，\(\ell=b\log m\)，\(p/b<s_0\)。定义
\[
 I_U(z)=\ell\int_a^\infty e^{-\ell z x}D_U(x)\,dx
                   \qquad(\Re z>p/b).
\]
它在实轴上非负、不增，且 \(|I_U(z)|\le I_U(\Re z)\)。我们要反复增强以下估计
\[
 I_U(s_0)\le B e^{\ell(1-d)}
                 \qquad(a^j\le U\le1).                             \tag{C1}
\]
起步时 \(j=2N,\ d=8/5\)。在 \(a\le x\le1\) 上用 (B4)，因为
\[
 \lim_{\gamma\uparrow 1/3}
       \min_{x>0}\{x^{-\gamma}+s_0x\}
            =\tfrac43(3s_0)^{1/4}>8/5 .
\]
在 \(x\ge1\) 上用 (B5) 的首指数及 1 处的两列无符号和，得积分至多 \(C B e^{-s_0\ell}\)。这就给初值。

设 (C1) 对 \(j\ge2,\ 8/5\le d\le d_{\max}\) 已成立，置
\[
                   y=d/(4s_0)\in(0.47,0.55).
\]
在 \(U\ge a^j\) 时
\[
             D_U(y)\le B e^{\ell(1-3d/4+o(1))}.                    \tag{C2}
\]
为从正积分回到这个指定点，在 \(y\) 丢掉 \(t_U E_i>100\ell\) 的项，按 \(t_U y^\gamma\) 的热迹上端，总费用 \(\le 3B e^{-10\ell}\)。剩余各项在 \([y,y+\ell^{-2}]\) 上沿同一实支用 [横轴角度比较](../../2026-12-12/physical-thermal85/ROOTS.md)，左端参数可取 \(UXa^2\)，倍率为 \(1+O(\ell^{-2})\)。每个保留的正项在整段至少为起点的 \(1-o(1)\) 倍，余弦系数保持，首指数乘时间为 \(o(1)\)。将此段代入 (C1) 得 (C2)，其中 \(\log\ell=o(\ell)\)。

由 (B3) 和 \(q^3>B e^\ell\)，任一 \(q\nmid n_{i,X}\) 的真编号满足
\[
                  t_U E_i\ge\ell(3d/4-o(1)).
\]
绝对误差 \(O(m^{-100})\) 足够。取 \(U\ge a^{j-1},\ a\le x\le y\)，比较 \(U'=Ux/y\ge a^j\) 的 \(y\) 点。这和 \(U\) 的 \(x\) 点有完全相同的空间截面。对 \(1-\cos(2\pi n_{i,X}/q)>0\) 的每一项，把时间从 \(t_{U'}\) 变到 \(t_U\)，比值为 \((y/x)^\gamma\)。由 (C2) 得
\[
 D_U(x)\le B\exp\{\ell[1-(3d/4)(y/x)^\gamma+o(1)]\}.                \tag{C3}
\]

对任意预定的有限实区间 \(s_0\le S\le S_1\) 和任意固定 \(\epsilon>0\)，取 \(\gamma\) 足够接近 \(1/3\)，有
\[
 I_U(S)\le B e^{\ell[1-d(S/s_0)^{1/4}+\epsilon]}
                              \quad(U\ge a^{j-1}).                  \tag{C4}
\]
在 \(x\le y\) 用 (C3)，把费用最小值放到全部正实轴，极限为
\[
 \min_{v>0}\{(3d/4)v^{-1/3}+(d/4)(S/s_0)v\}
                       =d(S/s_0)^{1/4}.
\]
显式最小值连续，故在该紧区间一致。在 \(x\ge y\) 用同一个 \(U\) 的 (C1) 得费用 \(d+(S-s_0)y\)，由凹性至少为同一下端。

## 2　转动整条射线

设 \(S>0,\ T\ge0,\ 0\le\phi<\pi/2\)，记
\[
 c=\cos\phi,\qquad A=S\cos\phi+T\sin\phi,\qquad \tau=a^2 .
\]
本节只用紧集内的 \(S,T,\phi\)，其中 \(S\ge s_0,\ c\ge\sqrt3/2,\ A c^{1/\gamma}\ge s_0\)。对 \(U\ge a^{j-2}\)，由 (A2) 和 \(x=\tau+r e^{-i\phi}\) 得
\[
 |D_U(x)|\le e^{o(1)}D_{U c^{1/\gamma}}\big((\tau+r)c^{-1/\gamma}\big).   \tag{C5}
\]
确实 \(M=g(UX\tau)+1\le3\log m+1\)，故 \(t_U M=o(1)\)。右侧时间是 \(c\,t_U\)，空间轴长是 \(UX(\tau+r)\)。有 \(U c^{1/\gamma}\ge a^{j-1}\)，其余两边、真实标记、分母和共同面积减法完全相同。与实谱计数相比，这一式保留了实际余弦系数，对任意 \(r>0\) 成立，无须再给复谱尾另选截点。

把 \(I_U(S+iT)\) 的路径改成从 \(a\) 绕 \(\tau\) 顺时针转至 \(\tau+(a-\tau)e^{-i\phi}\)，随后沿 \(r\ge a-\tau\) 的射线走至无穷。无穷远的圆弧由 (B5) 消去。其上 \(\Re((S+iT)x)\ge S\Re x\)，而 \(P_U,Q_U\) 的模之和至多 \(C B e^{\ell(p/b)(\Re x-1)}\) 当 \(\Re x\ge1\)。在小圆弧上对每个中间角用 (C5) 及 (B4)，顶多付 \(3e^{o(1)}B e^{\ell(1-c a^{-\gamma})}\) 的点值。此处实自变量为 \(a\cos^{-1/\gamma}\psi\in[a,1]\)，其中 \(\psi\) 是中间角。

射线上 \(\Re((S+iT)x)=A(\tau+r)+(S-A)\tau\)。令 \(v=(\tau+r)c^{-1/\gamma}\)，下限为 \(a c^{-1/\gamma}\ge a\)。丢掉一段正积分造成的减少后得到
\[
 \begin{split}
 |I_U(S+iT)|
 &\le e^{o(1)+\ell(A-S)\tau} c^{1/\gamma}
                         I_{U c^{1/\gamma}}(A c^{1/\gamma})\\
 &\qquad + O\big(\ell B e^{\ell(1-c a^{-\gamma})}\big).           \tag{C6}
 \end{split}
\]
这解释了每一步从 \(j\) 变到 \(j-2\) 的原因。下半平面取共轭。

极限 \(\gamma\uparrow1/3\) 时最优实自变量为
\[
 \begin{split}
 \Phi(S,T)&=\max_{u\ge0}\frac{S+Tu}{(1+u^2)^2},\\
 u_*&=\frac{T}{2S+\sqrt{4S^2+3T^2}},\qquad \phi=\arctan u_* .
 \end{split}                                                       \tag{C7}
\]
对分式求导得到 \(T-4Su-3Tu^2\) 的符号，故 \(u_*<1/\sqrt3\) 且 \(\Phi\ge S\)。在 \(S\ge s_0 K,\ K>1\) 的固定紧段上，取 \(\gamma\) 充分接近 \(1/3\) 后仍有 \(A c^{1/\gamma}\ge s_0\)。由 (C4)、(C6) 及连续性，任意固定 \(\epsilon>0\) 下，先取足够小的 \(a\)，再定 \(\gamma<1/3\)，有
\[
 |I_U(S+iT)|\le C_\epsilon B
       \exp\{\ell[1-d(\Phi(S,T)/s_0)^{1/4}+\epsilon]\}
                                     \quad(U\ge a^{j-2}).         \tag{C8}
\]
只在确定好的有限轮廓段上使用。这里的 \(K\) 是略大于一的轮廓伸缩数。

## 3　用同一条轮廓读两次

[MAP](MAP.md) 给出固定 \(K>1,\ \Delta>0\) 和一条从下到上、横坐标至少 \(s_0K\) 的轮廓。其左侧全纯检验所需的 \(F\) 满足
\[
 \Re F(S+iT)=d(\Phi(S,|T|)/s_0)^{1/4}-1,\qquad
                    F(s_0)>d-1+4\Delta.                          \tag{C9}
\]
取
\[
 {\cal T}(z)=
   \frac{\exp\{\ell(a z-\eta\sqrt{8-z})\}}{(1-z/8)^2}
                      [1+\cosh(\ell F(z))].
\]
负实轴上 \(F\) 的两侧纯虚且互为相反数，整个方括号全纯，实谱上非负。取 \(\eta>0\) 足够小，保留 \({\cal T}(s_0)\ge c_0 e^{\ell(d-1+3\Delta)}\)。按 MAP 的无穷远估计，把足够高处的两尾改成竖线，记所得路径为 \(\Gamma\)。由 (C8) 和紧段上 \(\Re\sqrt{8-z}\) 的正下端，取 \(a,\epsilon\) 足够小，再令 \(\gamma\) 接近 \(1/3\)，有
\[
 \left|\int_\Gamma {\cal T}(z) I_U(z)\,dz\right|
   +\left|\int_\Gamma \frac{{\cal T}(z) I_U(z)}{z-s_0}\,dz\right|=o(B).
                                                                    \tag{C10}
\]
确实紧段上 \(\Re F>0\) 且 \(\epsilon+a\Re z<\eta\Re\sqrt{8-z}/2\)。竖尾上 \(|\Re F|-\eta\Re\sqrt{8-z}<-1\)，由 (C1) 及 \(S>s_0\) 付 \(I_U\)，再用二次分母积分。常数及参数次序见末节。

由 (B5) 逐项积分可写
\[
 I_U(z)=\sum_i\frac{e^{a\ell(\lambda_i-z)}}{z-\lambda_i}
       -\sum_j\chi_j\frac{e^{a\ell(\nu_j-z)}}{z-\nu_j}.
\]
两列在 \(a\) 的无符号和有限，路径与所有实极点分离，故 (C10) 可逐项交换。乘子 \(e^{a\ell z}\) 在闭合积分中正好消去，余下的增长由平方根衰减和二次分母支付。先从内侧逼近有限轮廓段，再向左闭合，除以 \(2\pi i\) 后两个结果为
\[
 \begin{split}
 &\sum_i {\cal T}(\lambda_i)-\sum_j\chi_j{\cal T}(\nu_j),\\
 &{\cal T}(s_0)I_U(s_0)+\sum_i\frac{{\cal T}(\lambda_i)}{\lambda_i-s_0}
                   -\sum_j\frac{\chi_j{\cal T}(\nu_j)}{\nu_j-s_0}.
 \end{split}
\]
由于 \(\nu_j\le o(\ell^{-2})\)，原点附近 \(F=O(\sqrt z)\)，对 \(\nu\le0\) 用余弦有界，故 \(|{\cal T}(\nu_j)|\le3 e^{a\ell \nu_j}\) 对充分大的 \(m\) 成立。两处 \(\nu_j\) 的贡献均为 \(o(B)\)。第一式的剩余项全非负，故 \(\sum_i{\cal T}(\lambda_i)=o(B)\)。第二式的分母绝对值至少 \(s_0-p/b>0\)，故 \({\cal T}(s_0)I_U(s_0)=o(B)\)。这就把 (C1) 中 \(d\) 增为 \(d+\Delta\)，有效范围变成 \(U\ge a^{j-2}\)。

## 4　共同选择与矛盾

先用 [MAP](MAP.md) 的临界幂余量在整个闭段 \([8/5,d_{\max}]\) 选择同一 \(K,\Delta\)，并使 \(0<\Delta<(d_{\max}-1-s_0)/2\)。令 \(N\) 为使 \(8/5+N\Delta>1+s_0\) 的最小正整数。依次选 \(\eta\)、路径截高、(C8) 的 \(\epsilon\)、\(a\) 和 \(\gamma\)，最后才选大 \(m\)。所需 \(U\) 始终在固定正紧区间，所有轮次有限，常数不随表改变。

从 \(j=2N\) 起迭代到 \(j=0\)，有 \(I_1(s_0)=o(B e^{-s_0\ell})\)。但在 \(1-1/\ell\le x\le1\)，由 (B5) 得 \(P_1(x)\ge e^{-p/b}B,\ |Q_1(x)|=o(B)\)。仅积分这一段即有 \(I_1(s_0)\ge c B e^{-s_0\ell}\)，矛盾。由 [RESTART](RESTART.md) 的末节完成原相传递。
