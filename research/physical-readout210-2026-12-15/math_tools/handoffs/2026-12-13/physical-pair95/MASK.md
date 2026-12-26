# 普通圆上的三张片可以各自抹掉中心标号

[NEUTRAL (6)–(8)](../physical-order95/NEUTRAL.md) 的有限中心群记为
\(H,\ k=|H|\)，均值投影为 \(\Pi\)，
\(Z_0=\operatorname{Tr}K_R\Pi,\ d_0=Z/Z_0\in[1,k]\)。
固定 \(k\)。保留该页的几何、正窗和原提取输入。
取 \(\ell=C\log R+O(1),\ \delta=1\)。

**试验。** 只抽普通 \(R\) 圆，在 \(0,\ell,\ell+1\) 或
\(0,\ell,-\ell-1\) 读三张空间片。每张独立均匀施加一次 \(H\) 翻转并隐藏翻转标号。
公平交换后两张片，记后验平方均值为 \(\bar T_n\) 或 \(\bar T_f\)。
也可只保留每片的规范轨道和中心商。
在同一原提取的先细后大限序下，
\[
 \boxed{\qquad
   \liminf_R\liminf_N \bar T_n=0
   \quad\text{或}\quad \liminf_R\liminf_N \bar T_f=0
   \quad\Longrightarrow\quad
        \Delta_\xi\ge3/(2C)\quad\text{对全部指定支撑相}.\qquad}       \tag{M1}
\]
不需两张额外片，亦不需估计半圆权。
下面的比较用到错报率随盒趋零；没有断言两种三片律相同。
[NEUTRAL §3](../physical-order95/NEUTRAL.md) 的不等例仍成立。

## 1　把判别事件往返传两次

把零电荷投影放在未读半圆，读出的半圆内可以有独立随机化。由
[NEUTRAL (7)](../physical-order95/NEUTRAL.md)，对任一事件 \(E\)，
\[
              (d_0/k)\,P(E)\le P^0(E)\le\sqrt{d_0\,P(E)} .         \tag{M2}
\]
若各栏独立均匀翻转，投影后的三栏律恰好由
\(K_t^0=K_t\Pi\) 在三个空弧相乘得到。对乘积事件，在每栏先平均读数，
得到与 \(\Pi\) 对易的乘法算子，便可把对侧的一份投影移过并复制到各弧。
再用单调类即可。两栏同理。对两条完整带使用该页第 2 节的
带核 \(B(dy)\Pi\)，所需条件是每侧读数在该带整体的一次翻转下不变。
全带内部逐时独立翻转一般会破坏这一条件下所用的读数。

反设有更低正窗。在 [TAIL §3](TAIL.md) 的原两带试验中，
可将空间锚点限制在边长 \(R/8\) 的子盒，仍有 \(M\asymp R^3\)，
绝对行和上端不增。选三张不穿过支架的截面，所以两侧读数各自中心不变。
对两套布局，可用同一半圆包含全部读点。用正号称命中率较大的一票，
则有固定 \(p_0,\beta>0\) 与事件 \(E\)，满足
\[
 P_+(E)\ge p_0-o(1),\qquad P_-(E)\le R^{-\beta+o(1)}.
\]
第一次用 (M2)，得到
\(P^0_+(E)\ge p_0/k-o(1),\
  P^0_-(E)\le\sqrt{d_0}\,R^{-\beta/2+o(1)}\)。
这一步之后就能在投影的正核 \(K^0\) 上工作。
若为调齐两空臂而扩带，原事件只读原来两条带，不读新增点。

按 [TAIL (T3)–(T5)](TAIL.md) 及其第 3 节，用 \(K^0\) 的两座真实桥
和正中段，分别得到投影远、近票的常数 \(c,\sigma>0\)，使事件
\[
             E_*=\{\log(P^0_+/P^0_-)>\sigma\log R\}
\]
在各自的投影三片正序票上概率至少 \(c\)，反序票上至多 \(R^{-\sigma}\)。
这里的两票符号现在指三片排序。\(E_*\) 逐片规范、逐片中心不变，
可直接当作普通三片各自抹去中心后的事件。
这三张片在一个半圆内，第二次用 (M2)，方向反过来，得
\[
 \boxed{\qquad
 \bar P_+(E_*)\ge c^2/d_0,\qquad
 \bar P_-(E_*)\le (k/d_0)R^{-\sigma} .\qquad}                      \tag{M3}
\]
因此普通三片试验的总变差有固定正下端，平方后下控 \(\bar T_n,\bar T_f\)，
证明 (M1)。\(E_*\) 只用于证明存在性，实际检验不要求先计算投影核。
(M3) 也允许把 (M1) 换成 [TAIL §6](TAIL.md) 的有界 \(A_{\gamma\log R}\)
条件。只证明固定后验二矩下端时，(M2) 通常无法把三片事件传回普通圆。
关键是保留原两带负票的小概率，穿过两次桥比较。

**粗带。** 依 [FIVE §2](../physical-order95/FIVE.md) 的真实操作，
为每一栏在顶层先沿全时间轴施加这一栏的翻转，再只使用该栏分离的局部粗化读锥。
三个掩码独立，后两栏再投同一公平位。按该页逐栏条件信息替换，
给定所有翻转和符号后用 (B9)，每栏每步付 \(2\eta_j\)，
故 (M1) 仍成立。对 \(A_{\gamma\log R}\) 改用
[TAIL §6](TAIL.md) 的每栏损失，仍为 \(o(1)\)。
本结论不需要假定粗化核和跨绕圈的中心翻转对易。
若再使用 [SLAB §2–3](../physical-order95/SLAB.md) 的附加前提，
可先独立隐藏每栏的时间方向并只报告各栏轨道。
(M1) 给出该页三栏删去中心标号所需的低窗敏感性。
[NOISE §4](../physical-order95/NOISE.md) 的独立解码与超长截断也可接到 (M1)。

## 2　普通两片也可各自抹掉中心

记 \(\bar p,\bar q\) 分别为普通时间距离 \(\ell,\ell+1\)
时两列各自独立均匀翻转的律，\(\bar v=\operatorname{TV}(\bar p,\bar q)\)。
记 \(F^0,\bar F\) 为投影、普通抹中心的远票。相应对数比为
\[
 L^0=\log(F^0/(F^0)^\top)
      =w^0(z,y)-w^0(z,x),\qquad
         w^0=\log(K_{\ell+1}^0/K_\ell^0)
\]
（逐点比）。注意 \(L^0\) 用的是投影律。即使普通票的真对数比不等于它，
由 (M2) 及换票仍有
\[
     \bar F(L^0<-t)\le(k/d_0)e^{-t},\qquad
 E_{\bar F}(-L^0)_+\le1+\log(k/d_0).                               \tag{M4}
\]
另一方面 (M3) 给 \(\bar F(L^0>h)\ge c^2/d_0\)，\(h=\sigma\log R\)。

凡逐个 \(z\) 单调且 1-Lipschitz 的有界截断 \(\phi_z\)，
在普通远票下积分 \(\phi_z(w^0(z,y))-\phi_z(w^0(z,x))\)，
负部期望由 (M4) 控制，整个积分只用 \(\bar q-\bar p\)。
按 [TAIL §4](TAIL.md) 用投影热迹 \(Z_0(t)=\operatorname{Tr}K_t\Pi\)
取 \([a,b]\) 及截断区间 \([a-h,b+h]\)，投影票的两个坏尾概率之和至多
\(2e^{-k_*}\)，普通票由 (M2) 至多 \(2(k/d_0)e^{-k_*}\)。故
\[
 (J_0+2k_*+2h)\bar v
 \ \ge\ h\,[\bar F(L^0>h)-2(k/d_0)e^{-k_*}]
                                      -1-\log(k/d_0) .             \tag{M5}
\]
其中 \(J_0\le J+2\log k\)，只用 \(Z_0(R)\ge Z(R)/k\)
及两侧 \(Z_0(t)\le Z(t)\)。取足够大的固定 \(k_*\)，低窗便迫使
\(\bar v\ge c_1\log R/R\)。
同一结论按两栏替换适用于上述三栏操作只保留两栏的粗带。
这里没有把普通两票之差的符号直接换成投影两票之差的符号。

## 3　只用普通抹中心两片的相对熵证书

按 [TAIL §5](TAIL.md) 取逐行成比例的试核，令
\[
 \bar D=D(\bar p\Vert L_s\odot C_s)+D(\bar q\Vert L_u\odot C_u) .
\]
试核依旧按 [PAIR (P1)](PAIR.md) 的四个 Schatten 范数归一，
空间可保留原片坐标，只将观察时的翻转隐去。
设 \(U_s^0=K_\ell^0/Z_0(R)^s\)，投影两片律为 \(p^0=U_s^0\odot U_{1-s}^0\)。
由 (M2) 有 \(\bar p\le (k/d_0)p^0\)。记 \(A=k/d_0\)，则
\[
 E_{\bar p}(L_s/U_s^0)\le A,\qquad E_{\bar p}(C_s/U_{1-s}^0)\le A .
\]
因此
\[
 E_{\bar p}|\log(U_s^0/L_s)|
       \le D(\bar p\Vert L_s\odot C_s)+2+3\log A .
\]
确实负部期望至多 \(1+\log A\)，对数均值上界由
\(D(\bar p\Vert L_s\odot C_s)-D(\bar p\Vert p^0)
       - E_{\bar p}\log(U_{1-s}^0/C_s)\)
及 Jensen 给出。另一项同理。所以存在逐锚点的平移 \(c(z)\)，使
\[
 \int |w^0-c(z)|\,d(\bar p\wedge\bar q)\le\bar D+4+6\log A .
\]
截在 \([c(z)-M,c(z)+M+h]\) 并用 (M4) 得
\[
 h\,\bar F(L^0>h)
 \ \le\ (2M+h)\bar v+
 h\left(\bar v+\frac{\bar D+4+6\log A}{M}\right)+1+\log A .
\]
令 \(M\) 在两个变项间取几何平衡。由 (M3) 得以下普通两片判据，
\[
 \boxed{\qquad
   \liminf_R\liminf_N\bar v\left(1+\frac{\bar D}{\log R}\right)=0
        \quad\Longrightarrow\quad \inf_\xi\Delta_\xi\ge3/(2C) .
       \qquad}                                                    \tag{M6}
\]
当 \(\bar v=0\) 时直接送 \(M\to\infty\)。该条件不需抽取投影票，
也未把具有邻时读锥的粗化坐标直接当成正转移片。
普通原族上 (M1)、(M5) 逆否形式或 (M6) 的真实上端均未证出。
