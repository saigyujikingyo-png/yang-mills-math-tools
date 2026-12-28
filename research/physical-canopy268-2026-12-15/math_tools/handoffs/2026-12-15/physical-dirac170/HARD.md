# 典型总能壳上可以取近等分的原单片硬号

2026-12-17。DK80–90。接 [DK68–75](SLICE.md)。把片上的面读数同四维 Wilson 力作一次更精细的比较，就能检验带换序负票的真实双份动力学。下文是**另造的硬号** \(A^\circ\)，未改用这个号去估计 [真号 \(A\)](../physical-stride168/INPUT.md)。

用 DK53 的同一批好壳，取 \(r=\lfloor\beta^{1/12}\rfloor\)，编号数 \(2\le M=o(\sqrt r)\)。在先定物理前缀再加细格的限序下也可取与真号相同的 \(M=X+O(1)\)。有事先指定、点规不变及中心偶的 \(A^\circ\)，只读 \(-L/8\) 空间片上一个 \(O(r)\) 盒，除壳概率至多 \(Ce^{-cV^{1/8}}\) 外，
\[
 \boxed{\begin{aligned}
 &\left\|{\rm Law}_E(A^\circ(U),A^\circ(U'))-
               {\rm Unif}\{1,\ldots,M\}^{\otimes2}\right\|_{\rm TV}\le C/r,\\
 &\Pr_E\{A^\circ(U_m)\ne A^\circ(U_0)\}
             \le C[(mM^2/r)^{1/3}+r^{-1}],\\
 &1-\Gamma_m^\circ\le C[(mM^2/r)^{1/3}+r^{-1}],\qquad m\ge1 .
 \end{aligned}}\tag{DK80}
\]
第二行是原双份 (29) 平稳壳内首末的第一份读数。第三行按 SH6 的原乘积律及 \(p_j^\circ=\Pr_\rho(A^\circ=j)\) 归一，含换序负票。下文还给壳内的共同正谱窗及不能接到真号的定量依据。

## 1　原 Wilson 分部给出的径向全变差

沿用 DK73 的剖面和 DK74 的 \(W,P_0,T_0\)。记
\[
     \sigma^2=\langle W,j\rangle,\qquad R=|G|/\sigma,\qquad
     p(s)=\sqrt{2/\pi}\,s^2 e^{-s^2/2}\,{\bf1}_{s>0}.
 \tag{DK81}
\]
这里 \(j=d^* b\) 是确定电流，\(\sigma\) 不随场和壳改变。DK74 最后的时间频率积分直接给 \(\sigma^2\le C\)。由
\[
 \langle d w,d W\rangle=1-\langle w,P_0^{T_0}j\rangle=1+o(1),
 \quad \|d w\|_2\le C,\quad \|dW\|_2^2\le\sigma^2
\]
得 \(\sigma^2\ge c\)。余项可用 DK74 和 \(\|w\|_\infty\le C/r\)。

令 \(\Xi\) 为第一份中离开 \(W\) 支撑盒的全部边及第二份的全部空间边。也可删除其中任意部分。储备用第二份 DK41 中的稠密时间边组。对 \(\widetilde V_a,\widetilde F_a\) 用 DK75 的定义，令 \(\widetilde N_{ab}=\widetilde V_a G_b\)。在好壳上
\[
 \|\widetilde F-G\|_{2,E}\le C/r,\qquad
 \|\widetilde N-\sigma^2 I_3\|_{2,E}\le Cr^3/\sqrt\beta .
 \tag{DK82}
\]
第一式是 DK75 在这个 \(r\) 上的误差。第二式的直接项按 DK69，\(\|W\|_\infty\le C,\ \sum_i c_i\le Cr^2\)，平坦主项为 \(\langle W,j\rangle I_3\)。树路导数只落在片内，单步转速至多 \(C/\sqrt\beta\)，乘路长、\(\sum|b_p|\) 和 \(\|\sqrt\beta\operatorname{Im}P_p\|_{2,E}\le C\)，给相同上端。

在 DK46 换成 \(\widetilde V_a,\widetilde F_a\)，对有界光滑向量 \(\Phi(G,\Xi)\) 作切向分部。场不动 \(\Xi\)，故
\[
 E_E H'\,\widetilde F\cdot\Phi =
                  E_E Q'\sum_{a,b}\widetilde N_{ab}\,\partial_b\Phi_a .
\]
用 DK41–42，\(H'-18=O(\beta^{-1})\) 逐场，\(Q'\) 有逐场常数上端、\(\|Q'-18\|_{2,E}=O(V^{-1/8}+\beta^{-1})\)。由 DK82 得
\[
 \left|E_E\{\sigma^2\operatorname{div}_G\Phi-G\cdot\Phi\}\right|
     \le {C\over r}\big(\|\Phi\|_\infty+\|\nabla_G\Phi\|_\infty\big).
 \tag{DK83}
\]
右边没有 \(\Xi\) 的导数。这里使用的三维高斯分部只是比较目标，左端取原壳律。

给 \(|f(s,\Xi)|\le1\)，令 \(\bar f(\Xi)=\int_0^\infty f(s,\Xi)p(s)ds\)。先取光滑函数，置
\[
 u(s,\Xi)=\frac{\int_0^s (f(t,\Xi)-\bar f(\Xi))p(t)\,dt}{p(s)},
 \qquad \Phi(z,\Xi)=u(|z|/\sigma,\Xi)\frac z{|z|}.
 \tag{DK84}
\]
在零点延为零。分子也可写为负的尾积分。对 \(s\le1\) 用首端积分，对 \(s\ge1\) 用尾积分并对 \(t^2 e^{-t^2/2}\) 分部，得
\[
 |u|\le C\min(s,s^{-1}),\qquad
 u'+(2/s-s)u=f-\bar f,\qquad |u'|\le C .
\]
所以 DK83 右侧至多 \(C/r\)。零点 \(u(s)/s\to(f(0)-\bar f)/3\)，向量场为 \(C^1\)，可在每个有限格先光滑逼近。左端花括号恰为 \(\sigma(f(R,\Xi)-\bar f(\Xi))\)。对有界连续函数逼近，再按有限 Borel 测度的正则性取全变差，得到
\[
 \boxed{\displaystyle
   \left\|{\rm Law}_E(R,\Xi)-p(s)ds\otimes{\rm Law}_E(\Xi)\right\|_{\rm TV}
             \le C/r .}
 \tag{DK85}
\]
所需测试只取可数稠密族再延拓，可共用一批壳。即便给总能壳，也不曾把两份先当独立。特别地，第二份同一位置的 \(R'\) 由 \(\Xi\) 决定，再用交换后边缘界，\((R,R')\) 离两个独立 \(p\) 的全变差至多 \(C/r\)。把第二读数换成同份半周期平移，仍有该界。

## 2　原整色的首末硬号损失

令 \(D=\int_0^R p(s)ds\)，\(A^\circ=1+\lfloor M D\rfloor\)。有限场有 \(D<1\)。DK85 给 DK80 首行，及 \(p_j^\circ=1/M+O(1/r)\) 一致成立。原单份 \(D\) 是 \(G\) 的一致 Lipschitz 函数，视为双份中第一份的读数。DK70 与 SC17 给
\[
  \langle D,(I-T) D\rangle_E\le C/r,\qquad
  E_E |D_m-D_0|^2\le C m/r .
 \tag{DK86}
\]
这里 \(D_m\) 仅指时刻 \(m\) 的读数。末步用 \(0\le T\le I\)。起始位置离任一内部切点小于 \(\delta\) 的壳概率至多 \(2M\delta+C/r\)，全变差只付一次。其余换号须 \(|D_m-D_0|\ge\delta\)。取 \(\delta=(m/(Mr))^{1/3}\)，得 DK80 第二行。两份互换后相同，故 SH6 给第三行。若改用原单份 \(H_0\) 扩散，以 DK70 的导数上端积分后代替 DK86，也有同阶原律首末上端。

用 \(b_{jk}^\circ=(I_j^\circ I_k^{\circ\prime}-I_k^\circ I_j^{\circ\prime})/\sqrt{2p_j^\circ p_k^\circ}\)，\(I_j^\circ={\bf1}_{A^\circ=j}\)。在同一批壳上不同无序对严格正交，平方范数为 \(1+O(M^2/r)\)。再由 SC4 及 Markov 可要求所有列的固定投影平方和至多 \(Ce^{-cV}\)，损失的壳概率仍在上述余量内。SH6 的首末差估计逐壳给
\[
 \binom M2^{-1}\sum_{j<k}
  \langle b_{jk}^\circ,(I-T^m)b_{jk}^\circ\rangle_E
         \le C[(mM^2/r)^{1/3}+r^{-1}] .
\]
左侧在条件壳上用实际平方范数减去留存项。取 \(m=\lfloor c_0 r/M^2\rfloor\)，\(c_0>0\) 足够小，则 \(1-T\ge1/m\) 部分的平均平方投影小于 \(1/8\)，因该处 \(1-T^m\ge1-e^{-1}\)。把各列除以真实壳范数后对正压缩取迹，至少 \(cM^2\) 维共同系数有
\[
 \|\mathbf1_{(0,\, C M^2/r]}(I-T) v\|_E^2\ge\tfrac12\|v\|_E^2 .
 \tag{DK87}
\]
所以有界原单片号、同壳近均匀、同壳近独立，以及剔除所有固定向量仍留大量慢方向，这几项可以同时出现。

## 3　为什么没有得出真号反例

由 DK85，对读取另一对空间片 \(\mathcal S'\) 的任意预测 \(\widehat A\)，逐壳有
\[
  \big|\Pr_E(A^\circ=\widehat A)-1/M\big|\le C/r .
 \tag{DK88}
\]
同一原场的多数远处空间平移亦如此，因为 \(O(r^3)\) 的扩大盒只占消失比例。与真号的半周期吻合及全平移平均误差完全不同。新硬号在 \(m=o(\beta^{1/12}/M^2)\) 有高留存，未覆盖 \(XL^2\log X\) 量级。DK85 的有界剖面和扩展盒只用于本反查，未向原 \(A\) 的总作用量回归或 DK26 传递额外假设。

## 4　在同一张片上把 \(M^2\) 换成对数代价

取 \(q=\lceil\log_2 M\rceil,\ M^2 q=o(r)\)，在同一片上预设 \(q\) 个扩大盒彼此分开的 DK81 读数。沿原限序有足够空间，可把这些盒排在边长 \(O(qr^3)\) 的一个区域内。各自的分位数位置记为 \(D_i\in[0,1)\)。由 DK85，从一份及另一份的 \(2q\) 个坐标里逐个提出一个，剩余的同份其它盒及异份所有空间片仍属于它的 \(\Xi\)。所以其联合律离 \(2q\) 个独立均匀变量的全变差至多 \(Cq/r\)。保留另两片的全部空间边作为附加条件变量也成立，此时比较对象是独立均匀积乘附加变量真实边缘。

取
\[
 N=\sum_{i=1}^{q-1}2^{q-1-i}{\bf1}_{D_i\ge1/2},\qquad
 U_*=(N+D_q)/2^{q-1},\qquad A^* =1+\lfloor M U_*\rfloor .
 \tag{DK89}
\]
在均匀比较律中，\(U_*\) 均匀，不必令 \(M\) 为二幂。于是真壳上 DK80 首行及 DK88 对 \(A^*\) 各有 \(Cq/r\) 的误差。对于每个前位，DK86 及一次切点比较给 \(C[(m/r)^{1/3}+1/r]\) 的变位上端。若前位全不变，最后一位只要考察由首端 \(N\) 选定的区间内至多两个内部切点，因为 \(M/2^{q-1}\le2\)。用 DK85 单独提出末位，首端在这些切点 \(\delta\) 内的概率至多 \(4\delta+C/r\)。再用 DK86 得相同的变位上端。故
\[
 \boxed{\displaystyle
 1-\Gamma_m^*\le Cq[(m/r)^{1/3}+r^{-1}],\qquad
 \dim {\bf1}_{(0,\,C q^3/r]}(I-T)\big|_{\rm 反对称}\ge c M^2 .
 }\tag{DK90}
\]
第二式仍是同一批好壳上的共同重叠结论，取 \(m=\lfloor c_0 r/q^3\rfloor\) 重做 DK87 即得。各列平方范数误差至多 \(CM^2 q/r=o(1)\)，固定投影按 SC4 处理。这里为延长留存而用的是同一张空间片内的多个位置，没有多抽副本。即使有对数改进，这个时间依旧比宏观过渡短得多。
