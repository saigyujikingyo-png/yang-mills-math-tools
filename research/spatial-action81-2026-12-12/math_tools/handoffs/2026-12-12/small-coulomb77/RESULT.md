# \(SU(N)\) 的原转移上界

固定 \(N\ge2\)，取 \(SU(N)\) 的任一固定忠实酉表示给出的真实 Wilson 价格。按 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 归一，取
\[
 h=\beta^{-1/2},\quad
 4\le L_i\le L=h^{-o(1)},\quad V=\prod_i L_i,\quad
 \kappa=(h^2/V)^{1/3}.
\]
包括固定空间周期，未要求长宽比一致。取非平凡的中心特征标
\(\chi=\prod_i\chi_i\) 作用在三根中心缝。令 \(\lambda_\chi\) 为相应 Gauss 不变空间的首值，\(\lambda_0\) 是全场真空首值。\(\Lambda=e^{-F_0}\) 为 [TRANSFER (1003)](../small-flat71/TRANSFER.md) 的普通频率首值。

按 [ALCOVE](ALCOVE.md)，令 \(Q=2(N-1)\)，\(c_i=\sqrt V/(L_i\sqrt{C_{\rm ad}})\)，且
\[
 S_i=c_i Q\int_0^{2\pi}\sqrt{2\Phi_i(t)}\,dt,\qquad
 T_i^*=c_i\int_0^{2\pi}\frac{dt}{\sqrt{2\Phi_i(t)}} .
\]
在 \(\chi_i\ne1\) 的轴中选最长的一条 \(i_*\)。令 \(S_\chi=S_{i_*},\ T_\chi^*=T_{i_*}^*\)。令 \(E_0\) 是相同度量下的慢真空，按 [第 72 轮 (12)](../spatial-shape72/REDUCE.md) 取
\[
          -\log(\lambda_0/\Lambda)=
               E+O(P(L)\kappa^2),\qquad E=\kappa E_0 .
\]
则原物理中心隙满足
\[
 \boxed{\quad
      -h\log(1-\lambda_\chi/\lambda_0)
            \ge S_\chi-\kappa E_0T_\chi^* - C(1+L)^C h^{7/10}.
 \quad}                                                            \tag{R1}
\]
特别 \(7/10>2/3\)。本式是对隙的上界。对重根的非阿贝尔中心化子未向作用中加入可能的正慢能量，故本式本身不确定隙的精确次系数。对 \(N=2\)，[第 76 轮 LITERATURE (L1)–(L3)](../small-coulomb76/LITERATURE.md) 给出了角参数和耦合换算。

## 1　各中心与势能积分

对 \(z=e^{2\pi i k/N}I\)，最短对数的实角可以取 \(N-k\) 个 \(2\pi k/N\) 和 \(k\) 个 \(2\pi(k/N-1)\)。确实总和为零，若两个原提升相差超过一期，向彼此各移一期可降低平方和。故
\[
          C_{\rm ad}|a_z|^2/(4\pi^2)=2k(N-k).
\]
沿 [AXIS (6)](../spatial-flux76/AXIS.md) 的精确最短直线，角 \(t\) 从零到 \(2\pi\)，其势为 \(2k(N-k)\Phi_i(t)\)，弧元为 \(c_i\sqrt{2k(N-k)}\,dt\)。每个非平凡中心特征标都检测 \(k=1\) 和 \(k=N-1\)。故轴内最小作用恰为 \(S_i\)，相应的 \(\int dl/\sqrt{2{\cal D}}\) 正是 \(T_i^*\)。

令 \(A_i\) 为 [ALCOVE (A2)](ALCOVE.md) 的权预算。对每个轴
\[
                    A_i=S_i-E T_i^*+O(P(L)h^{7/10}).             \tag{R2}
\]
证明。只在 \(d(t)=\operatorname{dist}(t,2\pi\mathbb Z)\ge2r_0\) 对
\(\sqrt{2(\Phi_i(t)-p(t))}\) 按 \(p\) 取一次 Taylor，因 \(p/\Phi_i=o(1)\)。去掉的两端以及截断带对未减项与线性 \(E\) 项的合计误差不超过
\(P(L)(r_0^{3/2}+h^{2/3}\sqrt{r_0})\)。在剩余部分，除 \(E/Q\) 以外的线性项合计至多
\(P(L)(h^{7/10}+h^{47/50} r_0^{-1/2})\)。Taylor 二次余量至多
\[
     P(L)\int_{2r_0}^\pi
        (h^{4/3}+h^{47/25}/t^2)t^{-3/2}\,dt
     \le P(L)(h^{4/3}r_0^{-1/2}+h^{47/25} r_0^{-5/2}).
\]
因 \(r_0=h^{7/15}\)，所有项均为 (R2) 所列误差以内。各根的 \(E/Q\) 加总给 \(E T_i^*\)。

若两轴同长，单角势全同。若 \(L_i>L_j\)，由 [ORDER (O5)](../small-coulomb76/ORDER.md) 的严格比较，
\(S_j-S_i\ge S_j(1-(L_j/L_i)^{3/2})\ge1/P(L)\)。
这里还用 \(S_j\ge1/P(L)\)，这由 \(\Phi_j(t)\ge c d(t)/L_j\) 直接得到。而 \(T_i^*\le P(L)\)。因此在 \(h\) 充分小时，对所有检测到的方向取最小 \(A_i\) 仍可选择 \(i_*\)，不存在轴差与次项同阶的未决分支。

## 2　加权真空

对每个检测到的轴，取 [ALCOVE (A5)](ALCOVE.md) 的 \(\phi_i\)。先省去轴指标，写
\(F=e^{\phi/h}\psi\)，其中 \(\psi>0\) 为二范数一的真实首态。令 \(K\) 为 [CURVATURE](CURVATURE.md) 中的对称核。由 \(B_h\psi=\lambda_0\psi\) 及原核对称性，
\[
                 \lambda_0\|F\|_2^2=\langle F,KF\rangle .
\]
在 \({\cal A}=\{\phi>0\}\) 外 \(F=\psi\)，故这部分二范数至多一。令 \(x=\|1_{\cal A}F\|_2\)。用 (A8)、\(\|K\|\le e^{P(L)}\) 和真空展开，
\[
      c\Lambda h^{7/10} x^2\le e^{P(L)}(2x+1),\qquad
                     \|F\|_2\le h^{-1}e^{P(L)}.                   \tag{R3}
\]
这里 \(P(L)\kappa^2=o(h^{7/10})\)。真正使用的只有 \(\Lambda^{-1}\le e^{CV}\) 和每一行足以支付的裕量。各轴的真空权分别估计，不相乘。

## 3　试特征与切口

对每个检测到的轴，令 \(p_i(X)\) 为所有达到 \(\min_z b_z(X)\) 的中心元的 \(\overline{\chi_i(z)}\) 均值。其余 \(p_i=1\)。令 \(p=\prod_i p_i\)。每个 \(b_z\) 都是平均整圈类函数，中心缝乘 \(z'\) 只把所选中心整体乘 \(z'\)。故 \(p\psi\) 是真正的 Gauss 不变函数，按 \(\mathcal U_z f(X)=f(z^{-1}X)\) 属于 \(\chi\) 等型空间。若某一轴出现并列，则由 (A3) 必有
\(\phi_i=A_i/2-h^{4/5}\)。由 (R3) 和 \(A_i\ge1/P(L)\)，并列区域的真空平方质量趋零。因此 \(\|p\psi\|_2^2=1-o(1)\)。

若 \(p(X)\ne p(Y)\)，必有一轴的 \(p_i\) 改变。在该轴两端任选一对不相同的最小中心。由 (A3) 对同一点的两个中心和下端，再用 \(b_z\) 的 Lipschitz 界，得
\[
   \phi_i(X)+\phi_i(Y)
         \ge A_i-2h^{4/5}-P(L)\operatorname{dist}(X,Y).
\]
具体地，两端未截顶的最小值之和至少为 \(A_i-P(L)\operatorname{dist}(X,Y)\)，而这两个最小值的差也受同样的距离上控，故各自至少为 \(A_i/2-P(L)\operatorname{dist}(X,Y)\)。这一步包括并列和跨多条缝，不需要限制两场的面强度。

最后用原转移的真空变换
\[
 1-\lambda_\chi/\lambda_0\le
 \frac{\iint \psi(X) B_h(X,Y)\psi(Y)|p(X)-p(Y)|^2\,dX\,dY}
                       {2\lambda_0\|p\psi\|_2^2}.
\]
按至多三条轴放大正积分，对每一条以 \(F_i=e^{\phi_i/h}\psi\) 表示两端。距离误差用电价吸收，
\(\|B_h(X,Y)e^{P(L)\operatorname{dist}(X,Y)/h}\|_{2\to2}\le e^{P(L)}\)。
于是由 (R3) 右端至多
\[
         h^{-2}e^{P(L)}
         \sum_{i:\chi_i\ne1}\exp\!\left(-\frac{A_i-2h^{4/5}}h\right).
\]
代入 (R2) 即得 (R1)。
