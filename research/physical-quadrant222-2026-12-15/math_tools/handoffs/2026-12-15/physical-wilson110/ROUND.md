# 把新网放回同一原物理圆

采用 [#109 CHAIN](../../2026-12-14/physical-bath109/CHAIN.md) 的普通圆 \(l=8d\) 与 [#109 ODD](../../2026-12-14/physical-bath109/ODD.md) 的实 Gauss 函数、普通首根归零热迹和一根空间轴的半周期平移 \(g\)。热浴在四维配置上，物理转移在三维单片上。以下更新包括环绕**整个时间方向**的连通集，其时间支撑无法放在一个 \(o(l)\) 的窗口中。

## 1　一次往返重抽

在 [MESH §3](MESH.md) 的 \(M=648\) 张网中取任意固定顺序，\(P_i=I-Q_{C_i}\) 是按完整真实条件律给整张网重抽的正交投影。令
\[
 T=P_M\cdots P_1,\quad
 P=\tfrac12(T^*T+gT^*Tg),\qquad D=I-P,\qquad
 G=\sum_{i=1}^M Q_{C_i}.
\]
这里 \(T\) 仅指一遍更新，与物理转移无关。\(P\) 表示公平选原次序或其半移像，按一遍和逆序一遍作条件重抽。算子 \(P\) 自伴、半正定、保持常数、保正，并与 \(g\) 及点规变对易。单个更新不要求保持半移字符。全网表按重数在 \(g\) 下不变。
\[
          L^{-1}G\preceq D\preceq L G,\qquad L=M(M+1)/2 .          \tag{17}
\]
证明写 \(f_0=f,\ f_i=P_i f_{i-1}\)。则 \(\|f\|^2-\|Tf\|^2=\sum_i\|f_i-f_{i-1}\|^2\)。由三角不等式
\(\|Q_{C_i}f\|\le\sum_{k\le i}\|f_k-f_{k-1}\|\)。反向由收缩性得
\(\|f_i-f_{i-1}\|\le\sum_{k\le i}\|Q_{C_k}f\|\)。平方求和再对半移像平均即得。固定有限格上 \(P\) 紧。确实每一遍覆盖所有边，各次更新相对于被重抽边积 Haar 的条件密度有有限统一上端。保留每根边最后一次出现的变量，余下按积 Haar 积去，得到有界转移密度。原律与全积 Haar 的密度比有正下端，故 \(T\) 为 Hilbert–Schmidt 算子。没有声称这种密度上端随格距一致。

也可取 [MESH §4](MESH.md) 的 \(M=1296\) 张开链，所有下式相同。取以下任一行。始终 \(w=24R,\ m=\lfloor l/(8w)\rfloor\)，固定物理形状先沿原提取，\(m\to\infty\)。

| 网的格步参数 \(R\) | \(m^{-2}\) 的量级，固定 \(la\to u\) | (18) 中的误差 |
|---|---|---|
| [PINS (11)](PINS.md)，取 \(p=3\) | \(\asymp (a\log(2+\beta)/u)^2\) | \(o(a^3)\) |
| [WIRE (6)](WIRE.md) | \(a^{\,2-11/\pi^2+o(1)}\) | 零 |

第一行的实际网臂长为 \(O(a\log\log(1/a))\)，整张网仍贯穿全部四个周期。由 [MESH (16)](MESH.md) 及 (17)，对任意有界 \(h\)
\[
 \boxed{\quad \langle h,Dh\rangle
     \le C\langle h,H_w h\rangle +\epsilon_a\|h\|_\infty^2 ,
             \qquad m^2\epsilon_a\to0 .\quad}                       \tag{18}
\]
对逐点范数有界的 Hilbert 值函数也成立，按分量相加时在 (16) 的同一坏事件上先求点态平方和。第二行适用于全部 \(L^2\) 函数。两行的 \(C\) 都可取 \(216LM\)。比较的方向是用短窗口上的慢试量推出整张网的慢试量。第一行不能把有小 \(L^2\) 质量的坏场从任意谱投影中直接删去。

## 2　不用有界费用的判据

在 \(u_j=2^j u_0,\ u_0>0\)，固定空间 \(u_j(4,8,32)\)，普通圆 \(la\to u_j\)。\(g\) 沿长轴。记同一空间首根归零热迹 \(K_j(s)\) 的实际时间为 \(s u_j\)，\(K_{-,j}\) 只计 \(g\) 奇谱。令
\[
 \rho_j=1-2K_{-,j}(1)/K_j(1),\quad L_j=K_{-,j}(1/2)/\sqrt{K_j(1)}.
\]
令 \(\mathcal F\) 为 \(|f|\le1\) 的实 Gauss 单片读数，\(gf=-f\)，片时刻可选 \(0,l/2\) 任一。对这两个时刻取较大上端，因为更新次序未要求保持时间平移。定义
\[
 \begin{split}
 U_j&=\lim_{\Lambda\to\infty}\underline{\lim}_{\rm orig}
     \sup_{F\in\mathcal F}
        \|\mathbf1_{[0,\Lambda/m^2]}(D)F\|_2^2 ,\\
 B_j(\tau)&=\underline{\lim}_{\rm orig}\sup_{F\in\mathcal F}
     \langle F,P^{\lfloor\tau m^2\rfloor}F\rangle,\qquad \tau>0 .
 \end{split}
\]
则
\[
 \boxed{\qquad U_j=\lim_{\tau\downarrow0}B_j(\tau),\qquad
                      1-\rho_j\le L_j\sqrt{2U_j} .\qquad}            \tag{19}
\]
第一式上，\(P=I-D\) 的标量谱在窗口内给下端 \((1-\Lambda/m^2)^{\lfloor\tau m^2\rfloor}\)，外面至多该值。取原下极限后，固定 \(\Lambda\) 送 \(\tau\downarrow0\) 得一向，固定 \(\tau\) 送 \(\Lambda\to\infty\) 得另一向。每个操作只对有限格上的上确界使用逐项不等式。

为说明 (18) 只有有界版本也足够，复核 [#109 (B25)](../../2026-12-14/physical-bath109/ODD.md) 的光滑步骤。对 \(F=f(X_0),F'=f(X_{l/2})\) 选窗口 \(H_w\) 的 [#109 (B1)–(B3)](../../2026-12-14/physical-bath109/CHAIN.md)，记交替投影积为 \(B\)，平滑为 \(A_0\)，接触总速率界 \(b\le4\)。由二项式多项式尾估计，
\[
 \Re\langle F',F\rangle\le
      \|B^nF\|\,\|B^nF'\|+4e^{-m^2/(2n)} .
\]
写 \(z=\|B^n F\|,\ h=A_0 B^nF\)，则 \(\|h\|_\infty\le1,\ \|h\|\le z\)，
\(\|h-B^n F\|^2\le1/(2n+1)\)，
\(\langle h,H_wh\rangle\le b/[2(2n+1)]\)。在 \(h\) 上用 (18) 再作谱分解，得
\[
 z^2\le \langle F,B^nF\rangle
 \le \sqrt{U(\Lambda)}\,z+\frac1{\sqrt{2n+1}}+
  \sqrt{\frac{m^2}{\Lambda}
      \left(\frac{Cb}{2(2n+1)}+\epsilon_a\right)} ,
\]
其中 \(U(\Lambda)\) 为相应有限格的上确界。记末两项之和为 \(E_n\)，由 \(2z\sqrt{U(\Lambda)}\le z^2+U(\Lambda)\) 得 \(z^2\le U(\Lambda)+2E_n\)。对另一片同样成立。取 \(n=\lfloor m^2/t\rfloor\)，先固定 \(t,\Lambda\) 按原限序，再放大 \(\Lambda\)，最后 \(t\to\infty\)。在最大的奇根 \(\nu\) 的实本征函数取符号，由 [#109 (B6)](../../2026-12-14/physical-bath109/ODD.md)，对径内积至少为 \(2\nu^l/K(l)\)。奇根热概率和至多为最大热概率的平方根乘 \(K_-(l/2)/\sqrt{K(l)}\)，得到 (19)。若奇谱为空，左端为零。

由 [#103 (22)–(23)](../../2026-12-14/physical-turnaudit103/ONE.md)，最终 \(L_j\sqrt{2U_j}\le15/(14j)\) 就给严格初值。更一般可把 \((1-L_j\sqrt{2U_j})_+\) 代作该页 (22) 中的 \(\rho_j\) 下端。没有估出真实冷端的 \(B_j(\tau)\) 或 \(L_j\)。

## 3　有界费用时只测一个固定更新时长

改为空间 \(u_j^3\)、时间 \(la\to u_j/2\)，热迹 \(K_j(s)\) 现在用物理时间 \(s u_j/2\)。按 [#109 (B8)](../../2026-12-14/physical-bath109/ODD.md) 的全部前提，特别是
\[
 X_j=K_j(1)^2/K_j(2),\qquad
 \sup_j X_j[K_j(1)K_j(3)/K_j(2)^2-1]<\infty .
\]
令 \(l=8d\)，\(\mathcal F_2\) 为读 \(3d,5d\) 两张空间片的实 Gauss 函数 \(F\)，\(|F|\le1,\ gF=-F\)。空间轴预先指定。若无严格初值，则每个固定 \(\tau>0\) 都满足
\[
 \boxed{\quad
  \liminf_{j\to\infty}X_j\,
      \underline{\lim}_{\rm orig}\sup_{F\in\mathcal F_2}
         \langle F,P^{\lfloor\tau m^2\rfloor}F\rangle >0 .
       \quad}                                                       \tag{20}
\]
所以对任一固定 \(\tau>0\)，若左端为零，就有严格初值。这是一次给定扫数的必要自相关，无需在本节放大谱窗或缩短 \(\tau\)。

确实 [#109 (B7)–(B10)](../../2026-12-14/physical-bath109/ODD.md) 和 [#109 (B4)](../../2026-12-14/physical-bath109/CHAIN.md) 在 \(H_w\) 上给出同一只原圆的 \(F\in\mathcal F_2\) 及整圆 \(h\)，
\[
 \Re\langle F,h\rangle\ge c/X_j,\quad
 \|F\|^2,\|h\|^2\le C/X_j,\quad \|h\|_\infty\le1,\quad
 m^2\langle h,H_w h\rangle\le C/X_j .
\]
这里 \(F\) 是给定两端后的奇根符号条件平均。由 (18)，固定 \(j\) 在充分晚的原格上也有 \(m^2\langle h,Dh\rangle\le C'/X_j\)。对固定充分大的 \(\Lambda\)，\(\Pi=\mathbf1_{[0,\Lambda/m^2]}(D)\) 满足 \(|\langle F,(1-\Pi)h\rangle|\le c/(2X_j)\)。故 \(\|\Pi F\|^2\ge c'/X_j\)，取 \(P^{\lfloor\tau m^2\rfloor}\) 给出下端 \(c'e^{-\tau\Lambda}/X_j\)。常数对 \(j\) 一致，达到误差要求的格距可以依赖 \(j\)。

在任一 \(X_j\to\infty\) 子列上，还可把 [#109 (B15)–(B18)](../../2026-12-14/physical-bath109/FLAT.md) 中的热浴换成 \(D\)。例如存在 \(\delta_j\downarrow0\) 使其 \([0,\delta_j/m^2]\) 谱窗秩至少 \((1-o(1))X_j\)。同样存在整圆有界实 Gauss 读数 \(h\)，\(\|h\|_\infty\le1,\ \operatorname{Var}h\to1,\ m^2\langle h,Dh\rangle\to0\)。逐项核对时，在 [#109 (B5)](../../2026-12-14/physical-bath109/CHAIN.md) 的平滑后只用 (18)，原输入的高斯符号或单位向量均有点态范数一，平滑保持此上端。额外项 \(C m^2\epsilon_a/\delta_j\) 在固定 \(j\) 先取原极限即消失。若 \(\langle h,Dh\rangle=o(m^{-2})\)，则任一固定 \(\tau\) 有 \(\langle h,P^{\lfloor\tau m^2\rfloor}h\rangle=\|h\|^2-o(1)\)，用 \(1-x^n\le n(1-x)\) 即可。

## 4　量词和反向核查

(19) 与 (20) 的原物理结论保留 [#109 的上游前提](../../2026-12-14/physical-bath109/README.md) 和 [#100 回传接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。先对齐有限组物理形状、缝、原精度和真裸轨道，固定原外盒加细，再沿同一提取扩原盒，最后才在同一实表放大 \(j\)。普通谱保留所有 Gauss 根、中心字符和重数。不得只用一张网的条件隙来证 \(P\) 的低端。一个两位核查是 \(\Pr\{x,y\}=(1+rxy)/4,\ x,y=\pm1,\ 0<r<1\)。两个单点条件重抽各自在给定补集后隙恒为一，整场两投影亏量之和的隙为 \(1-r\)，一次往返在非常数部分的最大本征值为 \(r^2\)。可令 \(1-r\) 任意小。这个反查只排除“每个块有隙即可”的推断，不充作原场反例。
