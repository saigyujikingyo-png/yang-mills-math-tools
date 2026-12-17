# 不改变近片次序的短距离判据

以下的第三片始终在 \(\ell+\delta\)，三处都沿同一个正向读。
保留 [THREE](../physical-speed94/THREE.md) 的曲率费用
\[
 J= S(R-\delta)+S(R+\delta)-2S(R),\qquad
 S(t)=\log\operatorname{Tr}K_t
\]
并取首根归一。以 \(T_N=T(\ell,\delta)\) 表示三张真实空间片
\(0,\ell,\ell+\delta\) 中只交换后两张的公平后验平方均值。

## 1　有限格复核

(94) 的两个符号来自 \(P\preceq D\) 与 \(PD^{-1}P\preceq P\)。
前者的二次型差是以 \(P(x,y)X(x)X(y)/2\) 为权的
\([f(x)/X(x)-f(y)/X(y)]^2\) 的积分，后者要用 \(P\succeq0\)。
在 (95) 中，未归一正桥左右两边分别要用 \(L_l\) 与 \(L_{c-\delta}\)。
先积掉 \(x\) 得 \(L_{l+\delta}\)，积掉 \(y\) 得 \(L_c\)，
故投影损失为 \(A_l-A_{l+\delta}\)。两侧多出的项均非负。
在 (96) 中，调和平均核 \(G\) 在固定 \(z\) 下的算子正性
来自 \(K_\delta\) 的正性与非负对角夹乘的积分。
按 \(G\) 的行和归一为 \(P_G\)，对任意 \(g\) 的预测差平方的最小值
为 \(\langle f,(I-P_G^2) f\rangle\)，同端差平方为
\(2\langle f,(I-P_G) f\rangle\)。
于是 Cauchy 后有 \(V_l^2\le8TV_l+4T^2\)，所取根 \(4+2\sqrt5\) 正确。
这里 \(2l+3\delta\le R\) 使 \(V_{l+\delta}\ge0\)。

记 \(A=K_l,\ B=K_{l+\delta},\ C=K_d,\ D=K_{d+\delta}\)，
带内权为 \(d\lambda\)。真布局的密度为 \(AD,BC\)。
令 \(s>0\) 同时乘两个比 \(B/A,D/C\)。
有
\[
 (BC-AD)\left(\frac{sB-A}{sB+A}-\frac{sD-C}{sD+C}\right)
   =\frac{2(BC-AD)^2}{s^{-1}AC+AD+BC+sBD}.
\]
积分后左边即 \(V_l^s+V_d^s\)，在 \(2d+\delta\ge R\) 时 \(V_d^s\le0\)。
先取 \(s_0=\sqrt{\int AC/\int BD}\)，再按 (98) 用
\(s=s_0 e^\theta\) 作有限覆盖。这里 \(s_0\) 是热迹**比的平方根**。
两侧同时偏大的尾及同时偏小的尾各付 \(e^{-k}\)，得到 (97)。
对 (99) 和 (105)，可分别取乘子
\((1-e^{-\omega})^2\) 和 \((1-e^{-\delta\omega})(1-e^{-\omega})\)。
二者在全部实轴非负，单位空白留在读数一侧的带内。
原低窗质量、\(k=2g_1l+O(1)\) 和 \(l\ge\epsilon R\) 足以吸收多项式。
这里 (105) 使用 \(\delta\asymp R\) 或固定一步，原式的常数并未延拓到 \(\delta\downarrow0\)。

## 2　用带内预测保住常数级信号

给 \(C_0>0,\ 0\le\alpha<3/2\)，取 \(\ell=C_0\log R+O(1)\)，
真实物理步 \(1\ge\delta\ge R^{-\alpha-o(1)}\)，均按格对齐。
若某指定支撑相有 \((0,(3/2-\alpha)/C_0)\) 内的正谱，则有
\[
 \boxed{\qquad
    T_N(\ell,\delta)\ \ge\ \frac{c}{1+J}\
           \ge\ \frac{c'}{1+R\delta}.
 \qquad}                                                        \tag{O1}
\]
常数只需对充分大的原盒和每盒充分深的指定细化统一。
第一步把 [LOCAL §2–5](../physical-poweraudit94/LOCAL.md) 的**两条带**
直接接到 (97)，此处不把其远片试验当成近片试验。

写出接合所需的量。按 [WINDOW §1–2](../../2026-12-12/physical-audit84/WINDOW.md)
取实有界原词 \(U\)，正窗 \([e_0,g_0]\) 有固定正质量，
其中 \(g_0<g_1<(3/2-\alpha)/C_0\)。
对 \(n=1/a,\ k=\delta/a\) 取
\[
 V=n^{-1}\sum_{j=0}^{n-1}\tau_{ja}U,\qquad
 W=(1-\tau_\delta)V/(2\delta)
     =(2k)^{-1}\sum_{j=0}^{k-1}\tau_{ja}(1-\tau_1)U .
\]
两词幅界一，时间宽度固定。正窗中 \(W\) 的反射谱乘子至少为
\((1-e^{-e_0})^2e^{-2g_0}/4\)，所以可先取固定 \(r\)
满足 \(Q_r(W)\ge2e^{-g_1r}\)。
在空间步距二的网取 \(M\asymp R^3\)，以横线表示平移平均，令
\[
 F_s=\overline{(\theta W)\tau_s V},\quad
 Y=\overline{(\theta W)\tau_\ell W},\quad
 P=2\tau_{-H}F_\ell-\tau_{-2H}F_\ell,\qquad
 F_\ell-F_{\ell+\delta}=2\delta Y .
\]
这里最后一式逐构形成立。负带的词已作一次差分，正带只读 \(V\)。
把同一个 \(P\) 固定在负带内，不在另一个布局中重新生成预测。
取 \(H=O(1+\ell)\) 如 [门槛核查](AUDIT.md)，
[MIRROR (12)](../../2026-12-12/relative-pressure61/MIRROR.md)
给 \(E|P-F_\ell|^2=O((1+\ell)^3/R^3)=o(\delta^2 e^{-2g_1\ell})\)，
对 \(Y\) 两侧的预测误差同样成立。门槛只施于 \(Y\) 两侧各自的词，
由 [GATE (114)](../physical-speed94/GATE.md) 的证明得
\(\Pr(Y>e^{-g_1\ell}/4)>p_0=e^{-g_1r}/8\)。
这些步骤都在同一原场上，未用对径四插入。

在两带上只读事件 \(P-F>\delta e^{-g_1\ell}/4\)。
取 \(F=F_\ell\) 时命中率为 \(o(1)\)，
取 \(F=F_{\ell+\delta}\) 时至少 \(p_0-o(1)\)。
故充分大、充分细时 \(T_{\rm move}\ge p_0^2/4\)。
总带宽为 \(O(1+\ell)\)，\(d=R-\ell-\delta-w\) 满足 (97) 的全部条件。
在 (97) 用固定覆盖参数 \(k_*=\log(16/p_0^2)\)，即得 (O1) 第一项。

## 3　曲率只收一阶体积差

由 \(S\ge0\) 凸且递减，
\[
 0\le J\le S(R-\delta)-S(R)
 \le \frac{\delta}{R/2-\delta}\,[S(R/2)-S(R-\delta)] .
\]
由 [COOL (12)](../../2026-12-12/physical-cooling85/COOL.md)
沿同一原提取逐盒有 \(S(R/2)\le H(R/2)=O(R^2)\)。
因而 \(J=O(R\delta)\)，证明 (O1)。

* 固定 \(\delta=1\)，若 \(\liminf_R\liminf_N R T_m(\ell,1)=0\)，
  则所有指定相满足 \(\Delta_\xi\ge3/(2C_0)\)。
  此处取 [GATE (111)](../physical-speed94/GATE.md) 的 \(m(R)\) 与
  [COARSE (102)–(103)](../physical-speed94/COARSE.md)，误差乘 \(R\) 仍趋零。
  若同时可控 \(J\)，可直接以 \((1+J)T_m\) 代替 \(R T_m\)。
* 取 \(\delta\asymp1/R\)，例如固定 \(R\) 后在真格向上取整，
  只要 \(\liminf_R\liminf_N T_N(\ell,\delta)=0\)，
  就有 \(\Delta_\xi\ge1/(2C_0)\)。这个版本仅用真片，
  在上述 \(m(R)\) 上没有保证两相邻粗带的读锥能分开。

两项均为条件归约。没有把 \(J\) 的线性上界改写成常数，
也没有声称近片与远片的后验在所有格长上相同。
