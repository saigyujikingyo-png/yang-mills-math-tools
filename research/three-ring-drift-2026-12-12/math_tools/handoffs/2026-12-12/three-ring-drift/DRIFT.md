# 两条外臂各加一步

同一完整 Gauss 转移、同一空间尺寸和裸耦合。假定实对称转移 \(T\) 核严格正，算子非负，所有正实幂迹有限。对规范零空间只用正实部幂。普通 Wilson 转移满足这些有限格要求。取 \(K_b=T^{b/a}\)，\(F(b)=\log {\rm Tr}\,K_b\)，允许 \(T\) 乘任一正数。对 \(0<t<R\) 记
\[
 J_R(t)=F(t)+F(2R-t)-2F(R).
\]
本页的 \(H^2=\int(\sqrt{dP}-\sqrt{dQ})^2\)，取值在 \([0,2]\)。积分参照均为原截面 Haar 测度。

## 一、整数格上完全消去仿射部分

原圆 \(R\) 固定一张片 \(y\)。距它 \(s,s+a\) 放相邻两片 \(x,x'\)。用星号表示换位后再将两条外臂各加一步。
\[
 \begin{split}
 \omega_s(y,x,x')&=e^{-F(R)}K_s(y,x)\,T(x,x')\,K_{R-s-a}(x',y),\\
 \omega_s^*(y,x,x')&=e^{-F(R+2a)}K_{R-s}(y,x)\,T(x,x')\,K_{s+a}(x',y).
 \end{split}                                                        \tag{1}
\]
第二式也是真实普通热圆。不能给它使用第一式的归一。对原圆两片定义
\[
 p_s(x,y)=e^{-F(R)}K_s(x,y)K_{R-s}(x,y),\quad
 r_s(x,y)=e^{-F(2s)}K_s(x,y)^2,\quad
 g_s=E_{p_s}\log(K_s/K_{R-s}).
\]
平方为逐点平方。由 (1) 两个边缘分别是 \(p_s,p_{s+a}\)，有
\[
 D(\omega_s\Vert\omega_s^*)=
      g_s-g_{s+a}+F(R+2a)-F(R).                                    \tag{2}
\]
历遍 \(s=b,b+a,\ldots,R-b-a\)，其中 \(0<b<R/2\) 为格距整数倍，得
\[
 \begin{split}
 \sum_s D(\omega_s\Vert\omega_s^*)&=2g_b+
              \frac{R-2b}{a}[F(R+2a)-F(R)]\\
 &\le 2J_R(2b)-2D(p_b\Vert r_b)\le 2J_R(2b).                       \tag{3}
 \end{split}
\]
用了 \(g_{R-b}=-g_b\)、\(g_b=F(2b)-F(R)-D(p_b\Vert r_b)\)，以及
\((F(R+2a)-F(R))/(2a)\le (F(2R-2b)-F(R))/(R-2b)\)。若 \(R-2b=a\) 最后一个割线次序反过来，故 (3) 的范围定为 **\(R-2b\ge2a\)**。下文取四整除周期、\(b=R/4\)。也可将所有邻步 \(a\) 改为同一格上长度 \(l>0\)，中央核为 \(K_l\)，且 \(l\mid(R-2b),\,2l\le R-2b\)。本节无真空占优、单重或空间维数假设。

## 二、恢复同一原圆上的换位

\( \omega_s^\top(y,x,x')=\omega_s(y,x',x)\)。固定 \(R\)，在任意细格子列上只假定
\(J_R(t_0)\le B_R<\infty\)，\(0<t_0<2b\)，\(b\) 与 \(R/2\) 的物理距离固定且为正。下述余项常数可以依赖 \(B_R,R,b,t_0\)。先固定 \(R\) 细化是必需的。
\[
 \boxed{\quad
 \left(\sum_s H^2(\omega_s,\omega_s^\top)\right)^{1/2}
      \le \sqrt{2J_R(2b)-2D(p_b\Vert r_b)}+O_R(\sqrt a).
       \quad}                                                       \tag{4}
\]
若仅求 (4) 的右侧可把负扣除去掉。

**居中。** 取 \(L_u=e^{-uF'(R)}K_u\) 并记
\(F_c(u)=F(u)-u F'(R), Z_c=\exp F_c(R)\)。对 \(t_0\le u\le 2R-t_0\)，
\[
 0\le F_c(u)-F_c(R)\le B_R .
\]
左侧由凸性，右侧用两端的非负偏差之和恰为 \(J_R(t_0)\)。对 \(b\le s\le R-b\)，在固定稍大的开区间内，\(L_s\) 及其前三阶导的 Hilbert–Schmidt 范数都至多 \(C_R\sqrt{Z_c}\)。确实，记 \(E\) 为居中后的实能量，其正负尾用时距 \(2s\pm\epsilon\) 的迹控制，\(|E|^{2j}\le C_{\epsilon,j}e^{\epsilon |E|}\)。一维 Sobolev 不等式在再缩小些的闭区间给出共同非负包络 \(M(x,y)\)，包含 \(L_s,L_s',L_s''\) 的绝对值，\(\|M\|_2\le C_R\sqrt{Z_c}\)。先在 \(s\) 的实数区间上取核的 \(H^3\) 版本，再保留全部所用格点。一律不需要非格点的核逐点为正。

**平方根。** 若 \(u=s,s+a\)，向导数反向取一步长，取 \(\sqrt{L_u/M}\) 向上对齐原格，最小为 \(a\)，最大限制在固定内边距。格点非负与 Taylor 余项给
\[
 |L'_u|\le C_R(\sqrt{L_uM}+aM),\qquad
       (\sqrt{L_{s+a}}-\sqrt{L_s})^2\le C_R a^2 M.                 \tag{5}
\]
第二式在两值最大者不超过 \(a^2 M\) 时直接成立，否则对核差用前式和 Taylor，再除以较大平方根。包络为零处差为零。取 \(a\) 足够小，使上述内边距可用。

**两条臂。** 原圆换位律 \(\omega_s^\top\) 的密度按 \(x,x'\) 顺序为
\(L_{R-s-a}(y,x)L_a(x,x')L_s(x',y)/Z_c\)。
先把 \(R-s-a\) 加到 \(R-s\)，再把 \(s\) 加到 \(s+a\)，其中间归一为 \(e^{F_c(R+a)}\)。把第一处平方根差乘其余核积分，(5) 的费用上端为
\[
 \frac{C_R a^2}{Z_c}\int M(y,x)L_{s+a}(x,y)\,dx\,dy\le C_R' a^2 .
\]
第二处同样。必须先按级联积掉中央一步，居中后 \(L_a\) 的算子范数未必有一致上端。三个归一的对数差为 \(O_R(a^2)\)，因 \(F_c'(R)=0\) 且邻域内二阶导由相同的两尾迹控制。于是
\(H^2(\omega_s^\top,\omega_s^*)\le C_R a^2\)。在步号和场变量的直和空间用三角不等式，代入 \(H^2\le D\) 与 (3)，得到 (4)。

## 三、给第 61 轮的费用

沿 [DRIFT (19)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12/math_tools/handoffs/2026-12-12/innovations60/DRIFT.md) 的近端一单位时间、远片在 \([R/3,5R/12]\) 平均的布局，两个方向的 \(s\) 各自单射且落在 \([R/4,3R/4-a]\)。远片数至少 \(R/(24a)\)，近端步数为 \(1/a\)。按其方便的松常数，
\[
 \overline{\sum}\,(H_x^2+H_y^2)
       \le 96\,J_R(R/2)/R+o_R(1)
       \le 96\,J_R(t)/R+o_R(1)\qquad(t<R/2).                       \tag{6}
\]
条件为同盒 \(J_R(t)\) 在细化期间有共同有限上端，固定 \(R\) 需 \(t<R/2\) 的严格内余量。若 \(t\) 可变但至多 \(K\log R\)，先在 \(R/3\) 作包络即可。式 (6) 只替换反向漂移。两端各自的标记条件信息以及近距四点行和另计。
