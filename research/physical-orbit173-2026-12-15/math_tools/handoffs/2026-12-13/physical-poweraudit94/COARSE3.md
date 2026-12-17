# 粗带只须近三维数量的坐标

这里把 [BRIDGE (Z1)](BRIDGE.md) 接到
[COARSE (101)–(104)](../physical-speed94/COARSE.md)。
全页依赖第 84 轮 [RECURSION (B5)–(B9)](../../2026-12-12/physical-axis84/RECURSION.md)、
该页所引局部核与群几何条件，以及原相见证。
没有另证原粗化核的相对熵余量。
记 \(T_m(u,v)\) 为在第 \(m\) 层三带 \(0,u,u+v\)
上只交换后两栏的公平位后验平方，按 COARSE 的同一原方体真实联合律读取。

## 1　有限步的实际位置

取正格长 \(l,\delta\)，真实三片在
\[
                            0,\quad l,\quad R-l-\delta.
\]
三段弧长是 \(l,R-2l-\delta,l+\delta\)。
取 \(l\ge3,\ R-2l-\delta\ge C_g\)，其中 \(C_g\) 足够容纳固定的两条见证带
和一单位空白。令 \(\delta\) 在实际格点上，允许随盒改变。
在原相 \((0,g)\) 有正谱时，按 [完整带](../physical-speed94/BANDS.md) 的
正测度 \(\eta\)，在固定 \(0<e_0<g_1<g\) 上有
\[
 \begin{split}
 Q_l-Q_{l+\delta}-Q_{l+1}+Q_{l+1+\delta}
   &=\int e^{-l\omega}(1-e^{-\delta\omega})(1-e^{-\omega})\,d\eta\\
   &\ge c\,\min(1,\delta)e^{-g_1l}.
 \end{split}
\]
两因子在整轴同号，正窗上可逐点用凹性取最后一项。
两处布局之一有至少一半的均值差。
用 (Z1) 和读数上确界一得到
\[
              T(l,R-2l-\delta)\ge
                       c'\min(1,\delta)^2 e^{-2g_1l}.              \tag{C1}
\]
这里不引入以 \(R\) 为底的多项式费用。
只要格点上 \(\delta=1\)，便直接得到固定物理不对称量的 (Z4)。

把中心都对齐到第 \(m\) 层，真实第一格 \(N\) 取在其后。
三片最小圆距满足 COARSE 的分离要求时，
同一逐栏信息替换给
\[
              T_m(l,R-2l-\delta)
                \ge c'\min(1,\delta)^2 e^{-2g_1l}
                            -6\sum_{j>m}\eta_j .                   \tag{C2}
\]
\(\eta_j\) 在这里是粗化层的误差，与第一式的频率测度 \(\eta\) 无关。
交换必须按显示位置替换，三栏须来自同一份原方体的真实层核。

## 2　保留原 (B7) 自带的 \(\log(2R)\)

记 \(L=\log(2R)\)。在 COARSE 使用的 \(\nu=P_R\) 情形，
\(x_j=b_j+L\)，故原上端还有
\[
 D_j\le e^{-c_0(b_j+L)^2}
   \le e^{-c_0 L^2} e^{-c_0 b_j^2},\qquad
             6\sum_{j>m}\eta_j\le C e^{-c_0L^2-c b_m^2}.             \tag{C3}
\]
第二步与 (103) 用相同的 \(3^{j-m-1}\) 求和，
把第一因子提到求和号外。原时钟最终至少线性增长即可。
这保留了同一原方体的优势，无需引入不同矩形的比较律。

固定任意 \(0<\varepsilon<1\)。在 RECURSION 预先取
\(K>1/\varepsilon\)，取 \(m\) 为越过 \(b_m\ge L^\varepsilon\) 的首层，
并满足该页的固定起点要求。
由原时钟增量有 \(b_m=O(L^\varepsilon)\)，
且 \(L\le b_m^K\)。由 (104) 的坐标计数部分
\[
       \#\{\text{三带群元坐标}\}
          \le C(R d_m)^3 x_{m+1}^{301}
          \le R^3 \exp[O_\varepsilon(L^\varepsilon)]
          =R^{3+o(1)} .                                           \tag{C4}
\]
这里的 \(\log d_m=O(b_m)\)，并且 \(x_{m+1}=O(L)\)。
由 \(b_m=O(m^2)\) 和 \(d_m\ge c\,3^m\) 可知 \(d_m\) 超过 \(L\) 的每个固定幂。
当 \(R\) 充分大，三带互相隔离，
所需半径 \(O(x_{m+1}^{301}/d_m)\) 和 (B6) 的宽度都满足上游几何限制。
这只数每个样本的坐标，未上控联合状态数、训练复杂度或估计噪声。

于是对任意对齐序列
\(3\le l_R=o(L^2)\)，取 \(\delta=1\)，在充分大原盒和每盒充分深原细化上
\[
 \boxed{\qquad
          T_m(l_R,R-2l_R-1)\ge c_g e^{-2g l_R},
             \qquad \#\{\text{群元坐标}\}\le R^3 e^{O_\varepsilon(L^\varepsilon)} .
           \qquad}                                                \tag{C5}
\]
也可在每盒取一个正格步 \(\delta=1/d_m\)，则左边用
\(d_m^2 T_m(l_R,R-2l_R-1/d_m)\) 替代。
确实 \(2g_1l_R+2\log d_m=o(L^2)\) 仍被 (C3) 吸收。

特别取 \(l_R=\lfloor C_0\log R\rfloor\)，\(C_0>0\)。
若在某无界原盒列上有
\(T_m(l_R,R-2l_R-1)\le R^{-b+o(1)}\)
沿各盒任意深的指定细化成立，则
\[
                              \Delta_*\ge b/(2C_0).
\]
这里只要求一个多项式上端。若 \(l_R\to\infty\) 更慢，
则只须上控相应的 \(e^{-2b_0l_R+o(l_R)}\) 即可推出 \(\Delta_*\ge b_0\)。
这些上端尚未取得。

## 3　若要最长的最小片距

换回 COARSE (104) 的 \(b_m\) 首过 \(\sqrt R\log(2R)\)，
三带坐标数上端为 \(\exp[O(\sqrt R\log R)]\)，误差为
\(O(e^{-cR\log^2 R})\)。
令 \(\delta=1\)，把 \(l=(R-1)/3\) 向下对齐第 \(m\) 层。
三段弧长都为 \(R/3+O(1)\)，最短弧达到了三点可能的最大比例。
由 (C2) 同样有
\[
                   T_m(l,R-2l-1)\ge c_g e^{-2gl}.
\]
这里使用的是真实远片换序。三段若恰好等长，交换完全对称，
便没有信号。保留一单位的不对称量至关重要。
