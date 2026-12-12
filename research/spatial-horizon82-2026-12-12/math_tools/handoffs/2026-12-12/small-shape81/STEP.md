# 有限 \(T=\tau M\) 的第一格修正与热迹的极限次序

采用 [SHAPE (1529)–(1533)](SHAPE.md)，令 \(L_i=M r_i\) 为整数，\(r_i\) 与 \(\tau\) 均在固定正紧区间内。以下 \(M\to\infty\)，不要求 \(r_i\) 逐格恒定。用 \(\theta=(r,\tau)\) 表形状与缩放时间。本页的势均按真实单位背景扣除真空。

## 1　统一的路径空间与两个系数

先固定 \(\zeta\)。可指定全部分支或任意非空分支子集，在其中只保留满足 [COMPONENT (1477)](COMPONENT.md) 的分支。每个保留分支上取全部
\(H^1([0,1],\mathfrak a^3)\) 路及 [SPEED (1483)](SPEED.md) 的全部对应 \(n,\gamma\)，记这些路的带标号并为 \(\mathcal P\)。若没有保留分支，定时作用按 \(+\infty\) 处理，下面的极值公式只对 \(\mathcal P\ne\varnothing\) 使用。单位分支总保持。每条路用它自己的 \(A\) 和 \(K\)，令
\[
 \begin{split}
 |v|_r^2&=R\sum_i |v_i|^2/r_i^2,\qquad R=\prod_i r_i,\\
 F_\theta(x)&=\frac1{2\tau}\int_0^1|x'(s)|_r^2\,ds+
                        \tau\int_0^1 W_{0,A,r}(x(s))\,ds,\\
 J_\theta(x)&=\tau\int_0^1 W_{2,A,r}(x(s))\,ds,\qquad
 I_\theta=\min_{\mathcal P} F_\theta,\quad
               \mathcal M_\theta=\arg\min_{\mathcal P} F_\theta .
 \end{split}                                                       \tag{1534}
\]
记 \(I^{\rm lat}_{M,\theta}\) 为同一批分支的 (1485) 在时长 \(\tau M\) 的最小值。令 \(\epsilon=M^{-2}\)。因 \(|dx|_a^2=M|dx|_r^2\)，以 \(s=t/(\tau M)\) 改时间，得到
\[
      I^{\rm lat}_{M,\theta}
         =\min_{\mathcal P}\big(F_\theta+\epsilon J_\theta\big)
                                              +O(\epsilon^2).       \tag{1535}
\]
事实上 (1530) 给任一竞争路的作用一致误差 \(C\epsilon^2\int\delta_A(x)^2\,ds\)。动能无修正，(1535) 已包含可能的标号和分支改变。

对上述任何能量有统一上界的路族，把起点平移到紧基本域并按 (1478) 改标号，便可同时限制在有限个 \(A,n,\gamma\) 内。理由与 (1510) 一样，此处 \(\|x'\|_2\le C\) 且形状与时间紧。每份可取弱 \(H^1\)、强一致收敛的子列，极限保末标号。势和 \(J_\theta\) 在该收敛及参数收敛下连续，动能下半连续。用匀速最近终点路给出统一上界，故 (1534)–(1535) 中的各极小值都取到。若
\(\theta_j\to\theta_0\) 且 \(F_{\theta_j}(x_j)-I_{\theta_j}\to0\)，则任一收敛子列极限属于 \(\mathcal M_{\theta_0}\)，并有 \(I_{\theta_j}\to I_{\theta_0}\)。上极限用任一 \(\theta_0\) 极小路即可。动能也收敛，所以实提升甚至在 \(H^1\) 中强收敛。

## 2　固定形状的系数及并列分支

对固定 \(\theta\)，沿保持该形状的整数格子
\[
 \boxed{\quad
   \lim_{M\to\infty} M^2\big(I^{\rm lat}_{M,\theta}-I_\theta\big)
                           =\min_{x\in\mathcal M_\theta}J_\theta(x).
 \quad}                                                            \tag{1536}
\]
右端在**全体并列最优路**上取小，包括同时最优的不同分支、不同末标号。取该右端的极小路作格上竞争给上极限。反过来，任意格上极小路族有
\(0\le F_\theta(x_M)-I_\theta\le C\epsilon\)。
取收敛子列，极限是 \(\mathcal M_\theta\) 的元素。用 (1535) 的逐路版本、非负的主项亏损和 \(J_\theta\) 连续性得下极限。这个证明也说明任意格上极小路的极限均在 \(\mathcal M_\theta\) 中使 \(J_\theta\) 最小。

由 (1531)，\(J_\theta(x)=0\) 当且仅当整条路在中心三元组。中心有限，故商路恒定，属于单位分支并且 \(\zeta=1\)。于是仅在**保留了单位分支且 \(\zeta=1\)** 时，\(I^{\rm lat}_{M,\theta}=I_\theta=0\)，格修正也为零。其余所有非空情形中，包括 \(\zeta=1\) 但只看非单位分支，均有
\[
 I_\theta\ge c>0,\qquad
   c M^{-2}\le I^{\rm lat}_{M,\theta}-I_\theta\le C M^{-2}
                      \qquad(M\text{ 充分大}).                      \tag{1537}
\]
常数可在给定正紧参数集上一致选取。若 \(I_\theta\) 或主项亏损趋零的路上的 \(J_\theta\) 没有正下端，用第 1 节紧性取子列即产生一份允许的零成本常中心路，矛盾。这给统一下端，(1535) 与势上界给上端。

## 3　形状交替和小幅漂移

若形状或时间随 \(M\) 变，先按当次 \(\theta\) 计算 \(I_\theta\)。取固定 \(B>1+\sup_{\theta,x}J_\theta(x)\)，则一致有
\[
 \begin{split}
 I^{\rm lat}_{M,\theta}
    &= I_\theta+\epsilon\, C_{M,\theta}+O(\epsilon^2),\\
 C_{M,\theta}
    &= \min_{\substack{x\in\mathcal P\\ F_\theta(x)\le I_\theta+B\epsilon}}
          \left[J_\theta(x)+
                       \frac{F_\theta(x)-I_\theta}{\epsilon}\right].
 \end{split}                                                       \tag{1538}
\]
这是 (1535) 和 \(J_\theta\ge0\) 的直接结论。它允许主项差仅 \(O(\epsilon)\) 的另一个分支在格上胜出。若 \(\theta_M\to\theta_0\)，(1538) 的一切系数聚点都位于 \(J_{\theta_0}\) 在 \(\mathcal M_{\theta_0}\) 上的最小值和最大值之间。下端用 (1538) 的极小路子列，上端用当次主项极小路的子列。若 \(J_{\theta_0}\) 在所有并列路上相同，便无需指定参数收敛速度。

更精确地，若 \(\theta_M=\theta_0+\epsilon b+o(\epsilon)\)，记
\(\dot F_b=\partial_\theta F_{\theta_0}[b]\)，则
\[
 \begin{split}
 \lim M^2\big(I^{\rm lat}_{M,\theta_M}-I_{\theta_0}\big)
       &=\min_{\mathcal M_{\theta_0}}(\dot F_b+J_{\theta_0}),\\
 \lim M^2\big(I^{\rm lat}_{M,\theta_M}-I_{\theta_M}\big)
       &=\min_{\mathcal M_{\theta_0}}(\dot F_b+J_{\theta_0})
                           -\min_{\mathcal M_{\theta_0}}\dot F_b .
 \end{split}                                                       \tag{1539}
\]
由 (1533) 和动能的显式参数，\(F_{\theta_M}=F_{\theta_0}+\epsilon\dot F_b+o(\epsilon)\) 在动能有界的路族上一致。近极小路沿子列强 \(H^1\) 收敛，故 \(\dot F_b\) 也沿子列收敛。对 (1535) 和单独的 \(I_{\theta_M}\) 各用 (1536) 的两侧论证，得 (1539)。若整数化形状带来 \(O(M^{-1})\) 漂移，一般应使用 (1538)，不能直接删去主项形状变化。

## 4　与实际弱耦合热迹的极限顺序

使用 [ACTION (A1)–(A5)](../spatial-action81/ACTION.md) 的
\(Y_n(\zeta)=\operatorname{Tr}(U_\zeta T^n)\)，保留原 Gauss 投影、原首值归一和全部末规变。这里 \(T\) 在该链接中表示转移算子。取 \(h=\beta^{-1/2}\)，\(n\) 为满足 \(|nh-\tau M|\le h\) 的整数。对全迹，或将其正路径积分的初片限在所选分支的 \(h^{1/8}\) 管并至少有一个保持分支时，有
\[
 -h\log Y_n(\zeta)=I^{\rm lat}_{M,\theta}
                         +O_*(h^{1/8})+O(h/M).                     \tag{1540}
\]
限制时左端按同一限制读取。第一份误差取自 (A2) 和 [LOWER (W1)](../small-bridge81/LOWER.md)。按 (A5) 其余有效路径的初片至指定真平坦分支至多 \(P_*h^{1/4}\)，各分支间距至少 \(1/P_*\)，故管限制只保留对应近似分支。下端的随动小管在这个初片管内。第二份误差来自把 \(nh/M\) 移回 \(\tau\)，在有界作用路上动能及势积分的时间系数相对变化至多 \(C h/M\)。\(O_*\) 允许 \(L,1+|\log h|\) 的固定多项式。

若所选分支一个也不保持，(A5) 的有效路径为空。对任何预定的 \(B_0>0\)，在 (A4) 的减半价格估计中取多项式阈值足够大，即有该限制积分 \(\le e^{-B_0/h}\)，从而 \(-h\log\) 趋于 \(+\infty\)。这是分支约束下的结论。未经限制的全迹始终有单位分支候选。

先固定整数格 \(L_i\)，取 \(h\downarrow0\) 得 (1540) 的定时格作用，再令 \(M\to\infty\)，即可使用 (1536) 或 (1538)。也可取共同极限 \(M\to\infty,\ L=h^{-o(1)}\)，此时 (1540) 的误差对任意固定 \(k>0\) 都是 \(o(M^{-k})\)。因此 (1536)–(1539) 全部可用于同一 \(-h\log\) 量。在零成本情形，零是定时格作用及其形状修正的值，有限 \(h\) 的 \(-h\log Y_n\) 本身未断言精确为零。本页不将该受控尺度外推到固定物理边长的格距细化。
