# 四个部分热流的一次平滑，保留方向的有限支撑

2026-12-17。TT37–43。这一页处理局部条件扩散。给定一只活动盒的外部后，盒内平滑不负责外部导数。若直接把这样的梯度放进 [RT27](../physical-return171/RETURN.md)，同伴的局部辅助字可能微分到外部。下面在保留散度的同时补足这些导数。

对任意边集 \(A\) 记 \(L_A=\sum_{i\in A}D_i^*D_i\)，指标包括每根边的三个方向。此页用有序正交右架 \(D_i=\beta^{-1/2}\partial_i\)，标量 \(f_i=D_iY\)，\(D_i^*=-D_i+f_i\)。在每个球上无权 Laplace 与右架对易。令
\[
 \mathscr P_A=e^{-L_A},\quad
 (B_A)_{ji}={\bf1}_{i\in A}
    \big[D_j f_i+\sum_{l\in A} c_{jl}^i f_l\big],\qquad
 [D_j,D_l]=\sum_i c_{jl}^iD_i .                                  \tag{TT37}
\]
非零 \(c_{jl}^i\) 仅在同球，绝对值至多 \(2/\sqrt\beta\)；不直接用普通 Hessian 代替整个括号。逐分量算得
\[
 D L_A=(L_A I+B_A)D,\qquad
 \mathscr U_A=e^{-(L_A I+B_A^\top)},\qquad
             \delta\mathscr U_A=\mathscr P_A\delta.               \tag{TT38}
\]
第二式的指数是一时间单位。第一式沿热方程得梯度交织，取原律伴随得末式。固定未动变量后活动球上是光滑椭圆系统加有界矩阵，或直接用有界扰动级数。\(B_A\) 各行、列只接同边或共面边，系数和固定阶指定缩放导数一致有界。若固定其中一个指标，其余非零指标和所有对系数的导数都只读固定邻域。

若输入向量只在 \(D_0\) 上有**分量**，\(\mathscr U_A\) 只会在这些边及其邻近的 \(A\) 边上产生分量；允许系数函数全场可测。这里取 \(A\) 为 [SC2](../physical-scales159/README.md) 的一整色。因为 \(B_A^\top\) 只产生 \(A\) 行且同色异边不共面，再次作用时不能继续扩张。逐分量 \(e^{-t L_A}\) 不改变分量指标。对任意边集 \(A\) 则只保留 TT38，不能声称一次部分热流只扩一格。

取四色各一次，预定次序 \(A_1,\dots,A_4\)，置
\[
 S_0=\mathscr P_{A_1}\cdots\mathscr P_{A_4},\qquad
 U_0=\mathscr U_{A_4}\cdots\mathscr U_{A_1}.
\]
对任意平方可积一形式 \(W\)，任意预定 \(d\)，有
\[
 \boxed{\qquad
     \mathcal N_0(U_0 W)\le C_d\|W\|^2,\qquad
     \delta U_0 W=S_0^*\delta W,\qquad
     \operatorname{supp}_{\rm 边} U_0 W
           \subseteq (\operatorname{supp}_{\rm 边}W)^{+4}.
 \qquad}                                                        \tag{TT39}
\]
第二式在 \(\delta W\in L^2\) 时为二范恒等式，或在光滑函数上按弱式读。右上标表示共面图邻层。\(S_0\) 仅作试验上的平滑，原核仍按原（29）的角向扫描。

## 有序右架上的导数总和

给一色 \(A\)，其余已经平滑的若干色并为 \(O\)，尚未经过的边作参数。对
\(z(t)=e^{-t(L_A I+B_A^\top)}z_0\)，
将 \(O\cup A\) 中长度至多 \(d\)、恰有 \(p\) 个 \(A\) 指标的有序字列为 \(\mathcal I_p\)。定义
\[
 E_p=\sum_{I\in\mathcal I_p}\|D^I z\|^2,\qquad
 F_p=\sum_{I\in\mathcal I_p}\sum_{i\in A}\|D_iD^I z\|^2 .
\]
对 \(1\le p\le d\)，最左侧的一个活跃字母可以与前面所有旧色字母交换。这里需计原排列的重数，准确地写为
\[
                         E_p\le (d+1)F_{p-1}.                    \tag{TT40}
\]
原字有至多 \(d\) 种插回位置。各旧色之间不必交换。逐个微分方程、与该字配对并求和，得
\[
                    E_p'+ F_p\le C_d\sum_{q\le p} E_q.           \tag{TT41}
\]
详细地，每次交换 \(D_j\) 与 \(L_A\) 产生 \(\sum_{i\in A}(B_A)_{ji}D_i\)。其余字母按乘积法则作用。若删除的字母中含活跃色，余字加回 \(D_i\) 后仍至多 \(p\) 个活跃指标。若全删旧色，则新增一个活跃指标，此时把它移至最左边。遇旧色对易，遇同色的交换子只在同球，将两个活跃指标并为一个，因而误差只付 \(E_p\)。主项是 \(F_p\) 中的字。对矩阵乘子 \(B_A^\top\) 求导也只需 \(E_q, q\le p\)。所有这些求和的次数上端独立于格数，因交换项保留了新的导数方向 \(i\)，被删掉的指标全在 \(i\) 固定邻域；矩阵乘法项则保留一个向量槽，同理。反向每项的非零配对数也有固定上端。故交换项平方和至多 \(C_d(F_p+\sum_{q\le p}E_q)\)。配对时用 Young 吸收一份 \(F_p\)，由 \(2\langle z_I,L_A z_I\rangle\) 原有两份，得 TT41。

取 \(a_0=1\)，逐次令 \(p(d+1)a_p\le a_{p-1}/2,\ a_p>0\)。对 \(0<t\le1\)，TT40 吸收 \(t^p\) 的导数后，
\[
 (\sum_p a_p t^p E_p)'\le C'_d \sum_p a_p t^p E_p,
 \qquad
              \sum_p E_p(1)\le C''_d E_0(0).                     \tag{TT42}
\]
先对光滑数据，再由稠密和弱导数闭性。四次依次取 \(O\) 为已有颜色即证 TT39。从 \(L^2\) 输入开始，固定有限格上可取任意高阶；不要求常数对阶数一致。

最后记 \(p_h(1)=\langle h,(1-e^{-H_0})h\rangle\)。逐色有
\[
 \|(I-\mathscr P_A)h\|^2\le
 \langle h,(1-e^{-L_A}) h\rangle\le
  2\langle h,R_1(H_0)h\rangle\le 2p_h(1),\qquad
 \|h-S_0h\|^2\le C p_h(1).                                      \tag{TT43}
\]
这里 \(R_t(x)=tx/(1+tx)\)，中间用 \(L_A\preceq H_0\) 的型序和预解式保序，再望远镜。未取指数的非交换保序。
