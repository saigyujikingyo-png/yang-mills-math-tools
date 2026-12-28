# 不再有足够的中间层时直接用原格

在 \(1\le b\le y_N^{2P}\) 取 \(j=N,t=b,n=L\)，
\(y=y_N,\ V=n^3,\ \mathcal N=V/b^3\)。只用顶层真实 Wilson
和原时间转移。可以不要求 (5)。
直接在两原片间比较，**没有扩锥，也不增加片距**。
取 \(T\) 为 \(b y^2\) 的四倍向上取整再调奇偶，
盖与片相距 \(q\sim T/2\)，两片距 \(b\)。
空间内盒长度 \(h\) 取 \(y^{30P+200}\) 向上取整，
大盒 \(H\) 再大一个足够高的固定幂。
设
\[
 \begin{split}
 \omega(p)&=2\operatorname{arsinh}
             \sqrt{\sum_{i=1}^3\sin^2(p_i/2)},\\
 a_{D,b}&=2D b^3\int_{[-\pi,\pi]^3}
                    i(e^{-b\omega(p)})\frac{d^3p}{(2\pi)^3},\\
 c_{D,b}&=2D b^3\int_{[-\pi,\pi]^3}
                    c(e^{-b\omega(p)})\frac{d^3p}{(2\pi)^3}.
 \end{split}                                                        \tag{47}
\]
两个积分在所有 \(b\ge1\) 上有正常数上下界，随 \(b\to\infty\)
分别趋 \(a_D,c_D\)。记 \(a=a_{D,b}{\cal N}\)，
用同一格积分把 \(i\) 改成 \(a_s+b_s/s\) 得 \(\mathcal F_{s,b}\)。
对 \(P'\ll P_b,\ d=D(P'\Vert P_b)=O({\cal N})\) 和任意共同变量 \(J\)，有
\[
 \begin{split}
 I'(X:Y)&\ge a-2\sqrt{a d}-6d-o({\cal N}),\\
 I'(J:X,Y)+s^{-1}I'(X:Y|J)&\ge
      \mathcal F_{s,b}\mathcal N-2\sqrt{a d}/s-(2+4/s)d-o_s(\mathcal N).
 \end{split}                                                        \tag{48}
\]
与 (46) 比，少一笔向外围扩带费。下端适用于有界 \(b\)，
不把连续积分替换进固定格步公式。

**证明。** 以原始 \(M_l=I\) 用 [TILING](TILING.md)。
在一条包含整段两盖的读数上用 (42)，覆盖 \(2u\) 的选择可取
\(10T\le u\le C T y\)，由同一串奇块长选取。
(43) 取 \(u b^3\) 代 \(u t^3\)。没有下推种子。
真盖片的 (33) 按 \(q\) 的固定正比例留空，
\(\log K_q=O(V/q^3)=o({\cal N})\)。
此处可直接用 [第 98 轮 TRACE (13)](../../2026-12-13/physical-source98/TRACE.md)，
因为所有用到的格长只是 \(y\) 的固定幂。
侧壁每边对数密度上端 \(O(y)\)。
因此 (45) 和其后的推论保持。

单胞高斯相关直接用
[第 98 轮 BRIDGE (22)](../../2026-12-13/physical-source98/BRIDGE.md)，
横频 \(p_i=\pi k_i/h_i\)。
三指标全正时两个极化，一个零指标时一个极化，其余没有。
每色非平凡项的相关为
\[
   {\sinh(q\omega)\over \sinh((q+b)\omega)}\le e^{-b\omega}
\]
（盖等距，可精确取 \(T=2q+b\)）。
频率按 \(bp\) 缩放，网距趋零，\(q/b\to\infty\)。
离开零点的正紧区间用几何级数一致比较，
原点的对数奇性及无穷远尾按 [MODES §5](MODES.md) 一样可和，
坐标面取零指标的低重数误差为 \(o(1)\)。
得单胞总和 \(a_{D,b} h_1h_2h_3/b^3+o(h^3/b^3)\)。
按 (41) 的证明，(48) 成立。若仅使用 [TRACE](../../2026-12-13/physical-source98/TRACE.md)
中 \(q\) 的上端，所需空间长度条件
\(\min n_i\ge 2q^4\) 对充分大的 \(N\) 一致成立。

**固定步与中点的奇偶性。** 原片精确互信息上端也可沿
[WALL](WALL.md) 的原格版本取得，盖片费和壁费同上。
(15) 用 \(M_l=I\) 时无气体，因此 \(I_b=a_{D,b}\mathcal N+o(\mathcal N)\)。
\(D(P_b\Vert Q_b)\) 用 LAW (1) 及格点热迹，不能预设两笔均分。
若 \(b\) 为奇数而固定，用整数中片得到的条件独立费用不必等于 \(c_{D,b}\)；
这里只在 \(b\to\infty\) 或 \(b\) 偶数取整数半步。
[审计补证](../physical-oddaudit100/README.md) 单独计入时间周期二，
从热迹推出两笔首项相等。[ODD](ODD.md) 在奇数步构造了最优的条件独立标号。
