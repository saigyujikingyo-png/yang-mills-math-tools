# 三带全部放进对数宽度，定性趋零仍足够

本页把同轮 [GATE](../physical-speed94/GATE.md) 的双侧预测截断
与 [BRIDGE (Z1)](BRIDGE.md) 的任意位移结合。
在近距布局中先用一次时间差分作反射积，
再把反射积写成**同一负带**和两份正带位置读数之差。
因此只需比较相差很小的两个布局，第三片无需放到对径。

## 1　判据

取 \(C>0,\ \ell=C\log R+O(1)\) 为整数物理长度。
给定任意固定 \(0<\epsilon<1\)，按 [COARSE3 §2](COARSE3.md)
将 \(m=m(R)\) 取为 \(b_m\) 首次达到 \(\log(2R)^\epsilon\) 的层，
在上游 RECURSION 先定 \(K>1/\epsilon\)。
三带中心依次取
\[
                     0,\quad \ell,\quad -\ell-\delta_R\pmod R ,
\]
名义不对称量可取 **\(\delta_R=1\)**，也可只取**一个粗格步**
\(\delta_R=1/d_m\)。只交换后两栏。
取 [COARSE](../physical-speed94/COARSE.md) 用同一原方体逐层生成的
三带完整输出，公平位后验平方均值记为 \(T_m\)。
沿同一原提取、原正窗及上游局部核和几何输入，有
\[
 \boxed{\qquad
   \liminf_{R\to\infty}\liminf_{N\to\infty}T_m=0
           \quad\Longrightarrow\quad
               \Delta_\xi\ge 3/(2C)\quad\text{对全部指定支撑相。}
        \qquad}                                                    \tag{L1}
\]
三带都在宽 \(2\ell+\delta_R+o(1)\) 的一段时间内。
总共只读 \(R^3\exp[O_\epsilon(\log(2R)^\epsilon)]\) 个群元坐标。
这未给各坐标联合状态数或检验复杂度的上端。
\(T_m\) 仍是完整后验。指定的几个特征不能代替其上端。

还有一个无需粗化核的版本。给定实际原格长 \(0<\delta_R\le1\)，
允许先固定盒再取任何对齐的细化，满足
\[
                  \delta_R\ge R^{-\alpha-o(1)},\qquad 0\le\alpha<3/2 .
\]
对真实三片的 \(T_N=T(\ell,R-2\ell-\delta_R)\)，若两层下极限为零，
则
\[
                       \Delta_\xi\ge(3/2-\alpha)/C .                \tag{L2}
\]
在此版本可以不使用任何粗化层的相对熵输入。
取 \(\alpha=0\) 即覆盖 (L1) 里的两种不对称量。

## 2　单位平均把小时移变成有界正窗见证

反设某指定支撑相在 \((0,g_0)\) 有正谱，
取 \(g_0<g_1<(3/2-\alpha)/C\)。
按 [WINDOW §1–2](../../2026-12-12/physical-audit84/WINDOW.md)
取实原词 \(U,\ |U|\le1\)，时间支架位于固定 \([0,w]\) 内部。
它的真实反射矩写成 \(Q_s(U)=\int e^{-s\omega}d\eta(\omega)\)，
有固定正窗 \(\eta([e_0,g_0])\ge c_0>0\)。
所有格点足够大且足够细后共同成立，允许每格选择一份实词。
以下时间平移只写 \(\tau_s\)。

写 \(n=1/a,\ k=\delta_R/a\)，其中 \(1\le k\le n\)。
取
\[
 V=\frac1n\sum_{j=0}^{n-1}\tau_{ja} U,\qquad
 W=\frac{V-\tau_{\delta_R}V}{2\delta_R}
   =\frac1{2k}\sum_{j=0}^{k-1}\big(\tau_{ja}U-\tau_{1+ja}U\big).
\]
最后一个等式是有限和的消项。故 \(|V|,|W|\le1\)，
支架宽度都不超过 \(w+2\)，即使 \(\delta_R\) 很小也一致。
在两侧反射配对中 \(W\) 对应的谱乘子为
\[
               \left[\frac{1-e^{-\omega}}{2k}
                         \sum_{j=0}^{k-1}e^{-ja\omega}\right]^2 .
\]
这从固定有限格上逐项移位得到。原窗上它至少为
\((1-e^{-e_0})^2 e^{-2g_0}/4\)。
故可取一个充分大、随后固定的整数 \(r\)，使
\[
                     Q_r(W)\ge2e^{-g_1r}.                          \tag{L3}
\]
本页没有给 \(V\) 额外作空间差分。

## 3　两种乘积都能由同一侧读数预测

在固定间距二的空间网取 \(M\asymp R^3\) 份真实平移，包括
\(V_i,W_i\)。定义同一原场的三个实读数
\[
 X_0=M^{-1}\sum_i (\theta W_i)\tau_\ell V_i,\qquad
 X_1=M^{-1}\sum_i (\theta W_i)\tau_{\ell+\delta_R} V_i,\qquad
 Z=M^{-1}\sum_i (\theta W_i)\tau_\ell W_i .
\]
下标只区分这两个位置，此处 \(X_0,X_1\) 都是乘积平均。
在同一原场逐点有
\[
                            X_0-X_1=2\delta_R Z.                    \tag{L4}
\]
对 \(F=Z\) 和 \(F=X_0\) 取
\(F_\pm=2\tau_{\pm H}F-\tau_{\pm2H}F\)。
其中 \(H=4B+2\)，\(B=O(1+\ell)\) 为足够大的整数，
使所有乘积单项在各轴以相应空间锚点、时间零为中心时半宽至多 \(B\)。
每个 \(F_-\) 都在靠近零的负带内部，每个 \(F_+\) 都在从 \(\ell\)
开始的正带内部，两带宽为 \(O(1+\ell)\)。
\(Z_-,Z_+\) 由 \(t=\ell/2\) 反射互换。

按 [DOUBLE (D6)–(D7)](../../2026-12-12/innovations62/DOUBLE.md)
及 [原轴镜对 (12)](../../2026-12-12/relative-pressure61/MIRROR.md)
的整份乘积时间二阶差分估计，同时有
\[
       \|F-F_\pm\|_2^2\le C (1+\ell)^3/M
                   =o(\delta_R^2 e^{-2g_1\ell}).                   \tag{L5}
\]
这里只需对同类的整份读数作空间平移行和。
每个单项在宽 \(O(\log R)\) 的盒内，实格原链接数可以随格变，
时间二阶差分的二点行和上端为 \(O((1+\ell)^3)\)。
这正是 [GATE (113)](../physical-speed94/GATE.md) 所用的输入。
末尾来自 \(2\alpha+2Cg_1<3\) 的严格余量。
无需 GATE (115) 的对径四个插入，也不在 \(X_0\) 与 \(X_1\) 间假定独立。

## 4　反射截断排除稀有信号

沿 GATE 的同侧门槛法，置 \(h=e^{-g_1\ell}/2\)，
\(G_\pm=\mathbf1_{\{Z_\pm\le h\}}\)。
若 \(\Pr(Z>h/2)\le e^{-g_1r}/8\)，由 (L5) 和切比雪夫，
两边各有 \(\Pr(G_\pm=0)\le e^{-g_1r}/4\)。
将每个正带的 \(W_i\) 乘以同侧 \(G_+\)，负带乘以对应反射 \(G_-\)。
这些读数的相对位置在带内固定。改变两带间隔不会改变任一侧的边缘。
在距离 \(r\) 上，(L3) 至多损失两份 \(e^{-g_1r}/4\)，
故每项的反射矩仍至少 \(e^{-g_1r}\)。
新读数有界，支架可占满空间，时间宽仍是 \(O(\log R)\)。
原正转移给每项在 \([0,\ell]\) 上的对数凸性，零距绝对值至多一。
因此
\[
          e^{-g_1\ell}\le \mathbb E[Z G_-G_+]
              \le h+\mathbb E|Z-Z_-|
              =\tfrac12 e^{-g_1\ell}+o(e^{-g_1\ell}) ,
\]
矛盾。所以充分大的原盒上
\[
                         \Pr(Z>e^{-g_1\ell}/4)>e^{-g_1r}/8 .        \tag{L6}
\]
这一节与 GATE 的证明相同，只把原词换成了 (L3) 的 \(W\)。
保留的门槛始终属于各自一侧。

## 5　只平移一次正带

取负带含 \(\theta W_i\) 及
\(P=(X_0)_-=2\tau_{-H}X_0-\tau_{-2H}X_0\) 所用的全部读数，
正带只须含 \(V_i\)。在近侧空弧为 \(\ell\) 时读到 \(X=X_0\)。
负带不动，令近侧空弧变为 \(\ell+\delta_R\)，读到 \(X=X_1\)。
两种布局里 \(P\) 的实际读点完全相同。
在两带内用同一个可测事件
\[
                     P-X>\tfrac14\delta_R e^{-g_1\ell}.
\]
在第一种布局下，由 (L5) 概率为 \(o(1)\)。
在第二种布局下，按同一原场计算，(L4) 和 (L6) 保证
\(P-X_1=(P-X_0)+2\delta_R Z\) 达到门槛的概率至少
\(e^{-g_1r}/8-o(1)\)。
这个比较只是在证明中耦合两种布局。
事件实际只用一份负带预测和当前的正带读数，未同时观测两种布局。

由 \(\mathrm{TV}^2\le T_{\rm move}\) 和 [BRIDGE (Z1)](BRIDGE.md)
得到
\[
   T_N=T(\ell,R-2\ell-\delta_R)
             \ge \tfrac12(e^{-g_1r}/8-o(1))^2 .                    \tag{L7}
\]
远侧余臂足够长，因为总带宽与 \(\ell\) 都是 \(O(\log R)\)。
这就证明了 (L2)。
对于 (L1)，三处中心在第 \(m\) 层对齐，间距至少 \(\ell\)，
\(\delta_R\) 只影响两侧的不对称量。
按 [COARSE3 (C3)–(C4)](COARSE3.md)，得到 \(T_N\le T_m+o(1)\)。
此处 \(1/d_m=R^{-o(1)}\)，故 (L7) 所需的 \(\alpha=0\) 成立。
这证明 (L1)。没有推出这些真实粗带后验确实趋零。

若 \(\ell\to\infty,\ \ell=o(\log R)\)，其余条件不变、\(\alpha<3/2\)，
(L5) 对任意固定的有限正窗都有余量。
在这样的序列上，任一指定相有有限正能量就阻止相应的后验平方趋零。

## 6　小时移阈值的精确校准

沿 [FIXED §3](../physical-speed94/FIXED.md) 的独立符号对照，
现在把时移也随盒缩小。取一位的正转移
\(K_t(x,y)=(1+xy e^{-\Delta t})/2\)，\(x,y=\pm1,\ \Delta>0\)，
三片弧长为 \(\ell,\ R-2\ell-\delta_R,\ \ell+\delta_R\)。设
\[
       a_0=e^{-\Delta\ell},\qquad b_0=a_0 e^{-\Delta\delta_R},
               \qquad c_0=e^{-\Delta(R-2\ell-\delta_R)} .
\]
给全套 \(R^3\) 位一次共同换序，不给各位独立的顺序。
记一位的两票亲和度为 \(\mathcal A\)，后验平方为 \(T_1\)。
只有两张待交换片取相反符号时才有差异。直接列八个格点得
\[
 \begin{split}
 1-\mathcal A
    &=\frac{1-c_0}{4(1+a_0 b_0 c_0)}
      \left[\sqrt{(1+a_0)(1-b_0)}
                -\sqrt{(1-a_0)(1+b_0)}\right]^2,\\
 T_1&=\frac{(1-c_0)(a_0-b_0)^2}
                     {2(1+a_0 b_0 c_0)(1-a_0 b_0)} .
 \end{split}                                                        \tag{L8}
\]
两个平方根之差乘其和恰为 \(2(a_0-b_0)\)，
故即使 \(\delta_R\to0\)，仍有
\(1-\mathcal A\sim e^{-2\Delta\ell}(1-e^{-\Delta\delta_R})^2/4\)。
若 \(\ell=C\log R+O(1),\ \delta_R=R^{-\alpha+o(1)}\le1\)，则
\[
        R^3(1-\mathcal A)=R^{3-2C\Delta-2\alpha+o(1)} .
\]
按 [FIXED (123)](../physical-speed94/FIXED.md) 的
\(1-\mathcal A^{R^3}\le T\le1-\mathcal A^{2R^3}\)，
在 \(C\Delta+\alpha<3/2\) 时 \(T\to1\)，严格大于时 \(T\to0\)。
取精确的 \(\ell=C\log R,\ \delta_R=R^{-\alpha}\) 时，
等号处 \(R^3(1-\mathcal A)\) 趋于正数，
\(\alpha>0\) 时为 \(\Delta^2/4\)，\(\alpha=0\) 时为
\((1-e^{-\Delta})^2/4\)。这校准 (L2) 的 \(\alpha\) 与 \(C\) 的共同系数。
没有用独立位模型验证原方体的粗化上端。
