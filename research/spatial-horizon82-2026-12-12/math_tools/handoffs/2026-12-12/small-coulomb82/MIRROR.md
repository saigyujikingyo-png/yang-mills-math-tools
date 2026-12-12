# 奇自旋群和辛群的真实临界时间，两侧都在原格

本页取 \(B_r,C_r,\ r\ge2\)。非平凡中心特征的情形即单连通群，\(4\le L_i\le L=h^{-o(1)}\)。用 [CIRCLE](CIRCLE.md) 的 \(S,\delta_\chi\) 与步数窗。引入 [CRITICAL (D54)–(D58)](../small-coulomb81/CRITICAL.md) 的真实平坦作用 \(I_\chi(u)\) 和从此领先作用恒等于 \(S\) 的起点 \(T^\sharp_\chi\)。简记 \(T^\sharp=T^\sharp_\chi\)。
则有
\[
 \begin{array}{rl}
 nh\ge (1+h^\tau)T^\sharp,\quad 0<\tau<1/30
    &\displaystyle\Longrightarrow\
     \frac{Z_\chi(B_h)}{Z_0(B_h)}
               =n\delta_\chi(1+O_D(h^D))\qquad(D>0),\\
 1/P_0'\le nh\le(1-h^\tau)T^\sharp,\quad 0<\tau<2/9
    &\displaystyle\Longrightarrow\
     h\log\!\left(\frac{Z_\chi(B_h)/Z_0(B_h)}{n\delta_\chi}\right)
                       \ \ge h^{3\tau}/P .
 \end{array}                                                       \tag{E36}
\]
\(P_0'\ge1\) 是任一固定的 \(L,1+|\log h|\) 多项式，\(P\) 是可逐式增大的同类多项式。结论在两侧均不假定闭室极小路是单一直线或恒定轨道。\(nh=T^\sharp\) 本身的次阶竞争未由本页判定。

## 1　半路的末端完全自由

取公共半室或闭室
\(\mathcal C=\{\pi\ge x_1\ge\cdots\ge x_r\ge0\}\)。在每条检测轴上，\(\gamma\) 为坐标欧氏平方到原平方的度量因子，\(m=L_i,\ \mu_i=\gamma V/m^2\)。
两族用不同的固定集 \(\Gamma\)。

* 对 \(B_r\)，闭室为
\(x_1\ge\cdots\ge x_r\ge0,\ x_1+x_2\le2\pi\)。唯一非单位中心元以
\(x_1\mapsto2\pi-x_1\) 作用，其他坐标不动。固定壁为 \(\Gamma=\{x_1=\pi\}\)，\(\mathcal C\) 取其一侧。
* 对 \(C_r\)，闭室已经是 \(\mathcal C\)。非单位中心元以 \(x_j\mapsto\pi-x_{r+1-j}\) 作用。固定集 \(\Gamma=\{x_j+x_{r+1-j}=\pi,\ 1\le j\le r\}\) 可以有大于一的余维。

定义
\[
 \begin{split}
 U_i(x)&=2\sum_a\Phi_i(k x_a)
                +2\sum_{a<b}\{\Phi_i(x_a+x_b)+\Phi_i(x_a-x_b)\},
             \qquad k=\begin{cases}1&B_r,\\2&C_r,\end{cases}\\
 A_i(t)&=\inf_{\substack{x\in H^1([0,t];\mathcal C)\\ x(0)\in\Gamma}}
       \int_0^t\{\tfrac12\mu_i|\dot x|^2+U_i(x)\}\,ds .
 \end{split}
\]
则
\[
        \boxed{\qquad I_\chi(u)=2\min_{i:\chi_i\ne1} A_i(u/2)
                              =2 A_{i_*}(u/2),
          \qquad L_{i_*}=\max_{\chi_i\ne1} L_i .
                                     \qquad}                       \tag{E37}
\]
确实按 (D54) 可先投影到一条被检测轴，即使真实三条绕圈并不共环面也成立。\(B_r\) 的任意扭转角路必经固定壁，将一个周期从碰壁时刻切开，其起止点相同。再在半个周期处分段，后段倒向，两段均从壁出发。折到半室不增动能，势不变。\(C_r\) 先按 [ORDER 第 3 节](ORDER.md) 重排，重排后的两段均可从中间固定集出发，合计作用不增。两种情形的原作用都至少为 \(2A_i(u/2)\)。反之，任一半室路和自身的反向接起，其起点为中心作用的固定点，已是所需的一条完整扭转路。每个下确界皆可达，因角域紧，动能有界给一致收敛子列，动能下半连续且势连续。第二个等号用 [ORDER (O5)](../small-coulomb76/ORDER.md) 的 \(\Phi_{i_*}\le\Phi_i\) 和 \(\mu_{i_*}\le\mu_i\)，逐路代入即可。

\(A_i\) 非减，在任意时间区间的增量至多为区间长度乘 \(\sup U_i\)，由截短和在终点等待两种操作得到。由 (E37)、(D57)、[RANK](RANK.md) 和 [OUTSIDE 第 4 节](OUTSIDE.md)，
\[
 \begin{gathered}
      T_{\rm req}\le T^\sharp\le b\,T_{\rm req},
       \qquad b=\begin{cases}2-1/r&B_r,\\1+1/r&C_r,\end{cases}\\
       I_\chi(u)<S\quad(0<u<T^\sharp),\qquad
       I_\chi(u)=S\quad(u\ge T^\sharp).                            \tag{E38}
\]
这里同一群的检测轴有共同的 \(Q_i\)，故 \(T_{\rm req}=T_{i_*}\) 且 \(S_{i_*}=S\)。沿该轴的中心直路及等待给 \(I_\chi(u)\le S\) 对充分大 \(u\) 成立。单调性排除平台前的孤立等号。特别地，(E37) 把求 \(T^\sharp\) 变成单调的半室极小问题。它给出的是所有被检测真缝合并后的阈值。对单一检测轴，直接取该轴特征亦给同一轴的阈值。这里不把这个数赋给每个多轴扭转。

## 2　严格低于临界时的立方亏量

任意 \(0<u<T^\sharp\)，令
\[
 v=(u+T^\sharp)/2,\quad d=(T^\sharp-u)/4,\quad
             \sigma_i=\frac{\pi^2\mu_i}{64 S}.
\]
有显式下端
\[
 \boxed{\quad
  S-I_\chi(u)\ge
   \min_{i:\chi_i\ne1}
     \frac{2}{m\sqrt r}
          \min\left\{\frac{d^3}{24m\mu_i},
                        \frac\pi8\min(d,\sigma_i)\right\},
                       \qquad m=L_i .
 \quad}                                                            \tag{E39}
\]
取 (E37) 对 \(v\) 的极小半路 \(x\)，其总作用严格小于 \(S/2\)。这条路不可能碰中心。若碰到，将从固定集至该中心的子段反向，再接上该子段经非单位中心平移后的像，便是一条连接两个不同中心的路，作用小于 \(S\)。而这种路至少付 \(S_i\ge S\)，由 [PRICE (D4)](../small-coulomb81/PRICE.md) 令 \(q\downarrow0\)，并用动势平方完成即得。

对 \(B_r\) 写 \(\rho=|x|\)，对 \(C_r\) 写 \(\rho=\min(|x|,|\pi{\bf1}-x|)\)，在本条极小路上处处为正。由 [CONVEX (C8)](../small-coulomb78/CONVEX.md)，\(0\le t\le\pi\) 时
\(\Phi_i(t)\ge t/(2m)\)，且 \(0\le t\le\pi/2\) 有右导数 \(\Phi_i'(t)\ge1/(2m)\)。有
\[
          U_i(x)\ge \rho/(m\sqrt r),\qquad
          \partial_\rho U_i(x)\ge 1/m
                                     \quad(0<\rho\le\pi/4).
\]
在 \(B_r\) 第一式只取 \(x_1\) 短根，在 \(C_r\) 取 \(x_1+x_r\) 根，因 \(\rho\le\sqrt r\min(x_1+x_r,2\pi-x_1-x_r)\)。第二式可先把附近的中心移至零。用单角根之和 \(\sum_a k x_a\ge\rho\)，其余根在此区间沿射线非减。零根角在射线上恒零。

现在删掉末尾长 \(d\) 的一段。若整段 \(\rho\le\pi/4\)，由连续性该段全在同一中心附近，将该中心移至零。在段内部作
\(x\mapsto(\rho+\varepsilon f)x/\rho\) 的双向变分，其中 \(f\) 光滑紧支。与半室原点相交的各壁条件均被保持，\(x_1=\pi\) 等远壁不被触及。写 \(e=x/\rho\)，第一变分给分布等式
\[
        \mu_i\rho''=\mu_i\rho|\dot e|^2+\partial_\rho U_i(x)
                          \ge 1/m .
\]
故 \(\rho-s^2/(2m\mu_i)\) 凸，用中点 Jensen 得
\(\int_{\rm 删段}\rho\ge d^3/(24m\mu_i)\)。若一点 \(\rho>\pi/4\)，由
\(\int|\dot x|^2\le S/\mu_i\) 和 Cauchy，距此处时长不超过 \(\sigma_i\) 有 \(\rho\ge\pi/8\)，在删段中覆盖的长度至少 \(\min(d,\sigma_i)\)。两种情形均可对删段只计势。截余的半路恰好长 \(u/2\)，再用 (E37)，得到 (E39)。由 [UPPER (U17)](../small-bridge82/UPPER.md) 的 \(O_*(h^{2/3})\) 真实定时误差，对有限个被检测标号取正和，得 \(-h\log(Z_\chi/Z_0)=I_\chi(u)+O_*(h^{2/3})\)。分母在单位标号的作用为零。再用 \(-h\log(n\delta_\chi)=S+O_*(h^{2/3})\)，得到 (E36) 第二行，因为 \(3\tau<2/3\)。若只用 [CRITICAL (D55)](../small-coulomb81/CRITICAL.md)，则该行仍可取 \(0<\tau<1/24\)。

## 3　严格越过临界时的正补迹

若 \(u\ge b T_{\rm req}\)，(E13) 或 (E35) 已给结论。余下 \(u\) 有 \(1/P\le u\le P\)。在 (E24) 取 \(\alpha=1/10\)，由 (E38) 可直接使用 (E25)。对补迹的平坦插值路 \(x\)，按 [OUTSIDE 第 3 节](OUTSIDE.md) 有
\[
             m_R(x)\le P h^{1/4}/R^2,\qquad R=h^{9/100}.
\]
仍对每个被检测扭转取一条被检测轴。对 \(B_r\)，在该轴的角路上找到固定壁，将全平坦路在同时刻重切。真实的势和动能按扭转延长时周期不变，\(\mathfrak d\) 亦不变。角路分出的两个半路均只保留从壁出发的首段 \(T^\sharp/2\)。这是两份真正的半室试路，所以保留的全表作用至少为 \(2A_i(T^\sharp/2)\ge S\)，由单轴投影下端和 (E37)。被删去的时段共长 \(u-T^\sharp\)，用全表势 \(D\) 付费。

对 \(C_r\)，在单轴投影之后，先保留原路上的非负余量 \(D-U_i\)。将余下的角路重排，也仅保留从固定集出发的两份首段 \(T^\sharp/2\)，同样给出 \(S\)。记原角路在 [ORDER (E44)](ORDER.md) 中 \(N_\varepsilon\) 的占用时间为 \(b_\varepsilon\)，取 \(\varepsilon=R/P_1\)，其中 \(P_1\) 充分大。原路在此集上有 \(U_i\le P\varepsilon\)，故在同时 \(\mathfrak d\ge R/2\) 时由 [OUTSIDE 第 2 节](OUTSIDE.md) 有 \(D-U_i\ge R/P'\)。再看重排后删去的部分，在 \(N_\varepsilon\) 外必有 \(\rho\ge\varepsilon\)，故 \(U_i\ge R/P''\)。这两种贡献可加，按 (E44) 计入的时间合计至少为
\[
          (b_\varepsilon-m_R(x))_+
                +(u-T^\sharp-b_\varepsilon)_+
                  \ge (u-T^\sharp-m_R(x))_+ .
\]
所用余量来自原始全表，重排后的角路不必再提升到同一平坦分支。

因此两族都有
\[
  \int_0^u(\tfrac12|\dot x|_Q^2+D(x))\,dt
     \ge S+\frac R P (u-T^\sharp-m_R(x))_+
     \ge S+h^{9/100+\tau}/P'
\]
在 (E36) 第一行条件下成立。因为 \(1/4-18/100>1/30\)，短暂进入小井的部分不影响主余量。由 \(9/100+1/30<1/8\)，[ACTION (A9)](../spatial-action81/ACTION.md) 的费可吸收。故补迹相对 \(n\delta_\chi\) 超幂小。与 (E25) 合并即证 (E36) 第一行。若 \(u=T^\sharp\)，被删时段为零，此处没有相同的严格余量。
