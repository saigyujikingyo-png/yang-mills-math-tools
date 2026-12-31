# 第 288 轮　裸矩形的条件热核与长边网格的比较窗口

本轮给出普通四维基本表示 Wilson 原格上两种可区分性结论。一个检验针对独立 Haar，另一个针对真实远处信息。临界窗内两者的答案可以不同。

* **长路。** [Long LQ1–10](math_tools/handoffs/2026-12-15/physical-tube288/Long.md) 取每轴约 \(M\) 点的 \(d\) 维网格，\(\tau=b/\beta\to\infty\)。保留管外及旋转后的粗边，比较律为同一管外与独立 Haar 粗边。阈值是 \(d\log M/(12g)\)，其中 \(g\) 为三维图拉普拉斯格林核的对角元。上侧任意固定相对余量使双向熵趋零。下侧加每环一位管外符号即总变差趋一。若同时给出原始开边框架与整份记录，则另一阈值为前者四倍。
* **不加符号。** [Window W1–12](math_tools/handoffs/2026-12-15/physical-tube288/Window.md) 对 \(\tau=o(\beta^{1/24})\) 给无记录下侧与临界窗。置 \(I=4\sum_f e^{-3g\,{\rm per}(f)/\beta}\)，求和只计每张粗面一次。\(I\to v<\infty\) 时粗边律到独立 Haar 的总变差趋于 \(2\Phi(\sqrt v/2)-1\)，两向相对熵各趋 \(v/2\)。同时它与真实远场记录的互信息趋零，且可用显式弱 Wilson 律生成。所用 \(\beta\) 条件在全空间常用裸轨迹的临界尺度上仍不够。
* **查边。** [Query Q2、Q7](math_tools/handoffs/2026-12-15/physical-tube288/Query.md) 在第 277 轮同一条件峰圆上给出带停止的费用下界。[Cycles CQ1–5](math_tools/handoffs/2026-12-15/physical-tube288/Cycles.md) 在长直段上把两向相对熵按独立环数付费。森林揭露不必付费，但不能把原始开边与邻近标架同时交给观察者。
* **短路。** 本页下半的 H2–3 是基础速率。[Reset C1](math_tools/handoffs/2026-12-15/physical-tube288/Reset.md)、[Conjugate S6–13](math_tools/handoffs/2026-12-15/physical-tube288/Conjugate.md)、[Time D*](math_tools/handoffs/2026-12-15/physical-tube288/Time.md) 依次保留传输幅度、同时两列的共轭噪声及实际总热时间，将定阶缩放密度、一范误差加强到 \(O_{A,m}(b^{-1/24})\)，两向熵及管外互信息到 \(O_A(b^{-1/12})\)。覆盖 \(1\le a\le b\le A\beta\) 及所有周期至少 \(4b\)。
* **共用框架。** [Mesh](math_tools/handoffs/2026-12-15/physical-tube288/Mesh.md)、[Sharp](math_tools/handoffs/2026-12-15/physical-tube288/Sharp.md) 与 D* 给整张粗表每边的双向熵费用。保留重边。[Joint A1](math_tools/handoffs/2026-12-15/physical-tube288/Joint.md) 对固定裸格盒的全部原边与远处全部原边给互信息上端。另见[多端点传递比较](math_tools/handoffs/2026-12-15/physical-tube288/Twist.md)、[有限颜色截断](math_tools/handoffs/2026-12-15/physical-tube288/Poisson.md)、[固定格数的时间](math_tools/handoffs/2026-12-15/physical-tube288/Fixed.md)、[多边形](math_tools/handoffs/2026-12-15/physical-tube288/Polygon.md)及[适用范围与核验](math_tools/handoffs/2026-12-15/physical-tube288/INPUT.md)。

## 矩形和乐的条件比较

四维普通周期 \(SU(2)\) Wilson 原场，面作用为 \(\beta(1-\Re U_p)\)，\(\Re U=\operatorname{Tr}(U)/2\)，底测度为概率 Haar。四周期至少 \(4b\)。主证明可先沿用 [Ordinary 的 O1](math_tools/handoffs/2026-12-15/physical-perimeter287/Ordinary.md) 及 [Fan 的 P2](math_tools/handoffs/2026-12-15/physical-perimeter287/Fan.md) 的单矩形矩界。[局部替代](math_tools/handoffs/2026-12-15/physical-tube288/Local.md) 去掉 O1 和偶周期假设，给出一整层电面联合高斯上端。

第 67 轮已有长矩形固定表示首项（spatial-perimeter67/WIDE.md）、固定距离两列（spatial-perimeter67/TUBES.md）及正紧热时间的粗网格律（spatial-perimeter67/NETWORK.md）。下文沿用其电流、正核和横管方法，重新给出定量证明。新增部分包括按自然长度缩放的所有定阶密度导数、趋零热时间、所有短边统一、真管外条件下的双向熵，以及近邻双列中有序随机漂移的控制。

## 1　结论与记录

取整数 \(1\le a\le b\)，\(\beta,b\to\infty\)，\(b\le A\beta\)，固定 \(0<A<\infty\)。\(H\) 是一只 \(b\times a\) 矩形的有序群积，在任一角点取原框架。写
\[
 s^2=b/\beta,\qquad
 G(z)=\int_{[-\pi,\pi]^3}\frac{e^{ip\cdot z}}{2\sum_i(1-\cos p_i)}
                                      \frac{d^3p}{(2\pi)^3},
 \qquad g=G(0),\quad G_j=G(je_1).
\]
用 \(k_t\) 表示单位三球上生成元 \(\Delta/2\) 的热密度。取
\[
 t=\frac{2}{\beta}\{b(g-G_a)+a(g-G_b)\}.                              \tag{H1}
\]
有 \(t\asymp s^2\)。确实 \(G(z)\ge0\)，由 Fourier 积分 \(g-G(z)>0\) 于 \(z\ne0\)，且 \(G(z)\to0\)。式 H1 只作首阶等价参数。若 \(a\to\infty\)，可在无速率的结论中用 \(2g(a+b)/\beta\)。若 \(a\) 固定，用 \(2(g-G_a)b/\beta\) 即可。特别 \(a=1\) 时 \(6(g-G_1)=1\)，热时间为 \(b/(3\beta)+O(1/\beta)\)。

令 \(n\) 为不超过 \(b^{1/12}\) 的最大奇数，\(L=\lfloor n/32\rfloor\)。下列删边只指从条件记录中移去相应变量，Wilson 作用及全部积分不变。

* \(a>n\) 时，每一侧首尾各留 \(2L+4\) 根细键在记录中。在其余每一纵步，移去以该侧为中心、横向三维半宽 \(L\) 的全部同向纵键。不同管的被移去边无共面耦合。小片两侧的横树可放在扩大一格的盒内。
* \(a\le n\) 时，以一根长边为轴，在全部 \(b\) 步移去半宽 \(4n\) 的同向纵键。每片同时包含两长边。两端短接头保留在记录中。

记其余**全部**原边生成的记录为 \(\mathcal O\)，给记录后的 \(H\) 的密度为 \(p\)。凡 \(m\ge0\) 固定，\(\nabla^m\) 取任一 \(m\) 阶单位不变方向导数的乘积，有
\[
 \boxed{\quad E\left[s^{3+m}\|\nabla^m(p-k_t)\|_\infty\right]
                    \le C_{A,m} b^{-1/96}.\quad}                    \tag{H2}
\]
以及
\[
 \begin{split}
 E\|p-k_t\|_1 &\le C_A b^{-1/192},\\
 E\{D(p\Vert k_t)+D(k_t\Vert p)\}&\le C_A b^{-1/384}.                 \tag{H3}
 \end{split}
\]
所有界也适用于记录的任一子 \(\sigma\) 代数，包括不取记录。特别 \(I(H;\mathcal O)\le C_A b^{-1/384}\)。估计在普通圆下平均，未声称对每个管外赋值一致。本证明取 \(O(b^{1/12})\) 格角部留白，同时让截面增长。

证明分见[横截面与两列](math_tools/handoffs/2026-12-15/physical-tube288/Rows.md)、[基本表示的尖锐下界](math_tools/handoffs/2026-12-15/physical-tube288/Transport.md)及[高表示与密度](math_tools/handoffs/2026-12-15/physical-tube288/Density.md)。先在每一片把三维 Dirichlet 格林核的协方差分离出来。基本表示的周界损失上端由沿另一轴的正核及实际最小电流给出。两端相合后，剩余有序漂移的均方为 \(o(s^2)\)。窄矩形要同时保留两列的交叉协方差。仅靠 P2 的无常数尾估计不能确定漂移是否耗掉同阶方差。

## 2　固定比例留白的障碍

取方形，每边两端各将 \(\lfloor\delta b\rfloor\) 根留在条件记录中，\(0<\delta<1/2\) 固定，其余取相同半宽 \(L\) 管。沿任何 \(s\) 收敛的子列，均可选表示 \(j\) 令 \(\lambda_j s^2\to v\in(0,\infty)\)。若 \(s\to0\)，可选 \(j=\lfloor1/s\rfloor\)，否则取 \(j=1\)。由 [R4–6](math_tools/handoffs/2026-12-15/physical-tube288/Rows.md)，给该记录后，条件矩阵均值的算子范在 \(L^1\) 趋于 \(e^{-2gv(1-2\delta)}\)，因为未改动的因子保持酉，只有活动步的指数进入范。目标热核的对应系数趋于 \(e^{-2gv}\)。由逆三角，条件密度对目标的平均一范距离下极限至少为两者之差，严格正。即使只求一范趋零，也必须在这种条件方案下把相对留白送零。该反查不妨碍完整原律的热核极限。

## 3　对闭路族可直接使用的范围

[固定格数与统一热时间](math_tools/handoffs/2026-12-15/physical-tube288/Fixed.md) 给出四维公式 \(t_*=\langle J,G_4J\rangle/\beta\)，\(J\) 为闭路的有向边流。对 \(b\to\infty\) 可用它替换 H1 并保留速率，对 \(b\) 有界则给出无速率的缩放密度与熵极限。固定一格方形的准确首时间为 \(1/(2\beta)\)。[有限折线](math_tools/handoffs/2026-12-15/physical-tube288/Polygon.md) 将正向结论推广到无重复网格边的有序闭路，并说明为何同一方环正向绕两圈可以不服从任何单位中心热核。

给定固定数目的上述矩形，若被移去的各组边之间无共同作用面，每只矩形的活动边、角部读边、局部定规树及一层外锚边均避开其它组的活动边，则给共同外部后群积条件独立，各自仍有相同的条件密度。对这份联合律，比较乘积热核时两向平均熵可相加。由数据处理，按指定次序取群积可与总热时间 \(\sum_j t_j\) 比较。这里每只矩形须在其给定的原角点框架读取，或只用共同外部把各框架平移、共轭。若闭路共边，必须保留同一边的读数，不能直接套乘积结论。绕圈拓扑、固定格数的微观环以及任意自交词不在 H1 的断言内。

## 4　复算

在本目录运行下列命令，依赖 NumPy。有限矩阵算例检验双列的二阶生成元、缩放、非交换有序乘积的压缩估计、三维端路的占用率及新旧条件律的区别。概率极限依赖正文推导。完整 Lean 检查在原工程的 4.32 环境另加 `--lean`。

~~~sh
python3 -B check.py
~~~
