# 全历史的一根源边传到末格的列与反向测试

取 [SIGNAL (358)–(364)](../bulk-two62/SIGNAL.md) 原 Run 和 [REPAIR §1](REPAIR.md) 的抽法。允许原层 \(i=0\) 或任一末步前的噪声层 \(0<i<r\)。置
\[
     p=T/T_i,\quad \mathcal A^{[i]}=\mathcal A_{r:i+1},\quad
      \kappa=b_0\beta_{r-1}\asymp\beta,\quad
       \delta=C K^2 T a\le C' K^{-7},\qquad a=C_*\ell^3/\sqrt\beta .
\]
固定根附近所需的整份原输入有 \(Ca\) 小规，所需各级噪声在 \(\ell/\sqrt\beta\) 球内。涉及最后预测时末噪不作要求。用逐级 \(p_s^{-1}\) 选规，不作另外的共同左乘。输入速度在第 \(i\) 层选定代表内计算，当变化的是噪声本身时，左速度与该层输出的左速度相同。固定所有随后噪声在相应代表内的值。

## 1　按列的绝对误差

第 \(j\) 步记 \(l=L_j,\ k=J_j,\ H=(k+3)l,\ d=H\max_e|U_e^{(j-1)}-I|\)，噪声球半径 \(\rho=\ell/\sqrt\beta\)。从上一层左速度到本层左速度的算子为 \(D_j\)。颜色分量按 Euclidean 模计。对局部受扰动行，按 [DIRECTION (313)](../bulk-two62/DIRECTION.md)、[REPLICA §1](../bulk-loop61/REPLICA.md) 有
\[
 \begin{split}
 |((D_j-\mathcal A_j)u)_{s,h}|
   &\le C(d+\rho)(\mathcal A_j |u|)_{s,h}
                   + C d(B_s+B_{s+\hat h}),\\
 B_s&=\sum_x\omega_j(x)e_s(x)+\operatorname{avg}_x e_s(x),\\
 e_s(x)&=\operatorname{avg}_{y,\pi}
      \sum_{f\in{\rm route}(ls+x,ls+y,\pi)}|u_f|.
 \end{split}
\]
确实 (222) 的直段项更换旋转的误差逐项为 \(O(d)\)，(223) 的端点残差与 \(p_s\) 微分留下的 \(\dot p_s p_s^{-1}-\bar\eta_s\) 分别受 \(Cd B_s\) 控制。新噪声的伴随旋转距恒等为 \(O(\rho)\)。特别没有单独用一条从站点中心出发的轴序线支付站点导数。

平坦矩阵非负。其任一列在全部输出求和恰为 \(l^{-3}\)，因为每一平行步求和都留下模 \(l\) 的一项余类质量 \(l^{-4}\)。\(B_s\) 的各路线分四段。对于一轴，段起点各坐标按固定轴序来自相应的 \(x\) 或 \(y\)。在两种平均中它们独立，模 \(l\) 任一余数的概率均至多 \(C/l\)。将有条件的经过边之和放宽到该起点沿此轴正反 \(2H+1\) 步之和。每一步在 \(s\) 上求和，相应列和至多 \(C l^{-4}\)。因此 \(\sum_s B_s\le C k l^{-3}\sum_f |u_f|\)。结论为
\[
  \|\mathcal A_j\|_{1\to1}=l^{-3},\qquad
       \|D_j-\mathcal A_j\|_{1\to1}
                       \le C(k d+\rho)l^{-3} .                     \tag{583}
\]
平坦等号取整表，限制到局部只需上端。由 (336)、(359)，\(k d+\rho\) 沿历史求和至多 \(C\delta\)。从受扰动边向前扩张至全部可能改变行，再向后扩大所需输入域，见 [INNOVATION §2](../bulk-two62/INNOVATION.md)。用 (583) 逐层乘积及望远镜差得
\[
                 \|D_{r:i+1}-\mathcal A^{[i]}\|_{1\to1}
                                   \le C\delta\,p^{-3}.            \tag{584}
\]
可在受扰动的列上逐层补零，因真实和平坦的非零支撑都在相应影响域内。最后一步取到预测或含球限制噪声的输出均可。若先从小对数变成左速度，增加 \(O(a+\rho)\) 的相对误差，仍可吸收。

## 2　平坦列峰值及任一余类的反向测试

令 \(\omega_*\) 为 (339) 的尾段偏移律，至少含 \(K\) 份 \(\mu_p\) 的卷积。因 \(p\ge L_r\to\infty\)，在无绕圈提升上有
\[
 \|\omega_*\|_\infty\le \frac{C}{p^4K^2},\qquad
 \sup_{|h|_\infty\le p}\|\omega_*(\,\cdot+h)-\omega_*\|_\infty
                                      \le \frac{C}{p^4 K^{5/2}} .
\]
在 Fourier 反演中用 [REPAIR §1](REPAIR.md) 的一维估计。更明确地，令 \(b_p(u)=|\sin(pu/2)/(p\sin(u/2))|\)。对 \(m=0,1\) 有
\[
   \int_{-\pi}^{\pi}(p|u|)^m b_p(u)^K\,du
                             \le C p^{-1} K^{-(1+m)/2}.
\]
\(|u|\le 4\pi/p\) 内按 \(e^{-cK p^2 u^2}\) 积分，其外用 \((\pi/(p|u|))^K\) 直接积分。取四维乘积，平移差另乘 \(p\sum |u_j|\)，余偏移概率无损。平坦列的每项为 \(p\) 个峰值之和。配 (583) 的列和及 (584)，对任一单根源 \(e\) 有
\[
 \|\mathcal A^{[i]}\mathbf1_e\|_\infty\le \frac C{K^2 p^3},\qquad
 \|\mathcal A^{[i]}\mathbf1_e\|_2+
               \|D_{r:i+1}\mathbf1_e\|_2\le \frac C{K p^3}.        \tag{585}
\]
后一项按任一单位颜色输入计算。

令 \(s=\lfloor c_0\sqrt K\rfloor\)，\(c_0>0\) 固定。用 [THRESHOLD (293)](../bulk-loop61/THRESHOLD.md) 在末格边长 \(s\) 盒的实单位最小势 \(b\)，只含某个所选面向的两个边分量，且 \(d_0^* b=0\)。给定任意源正边 \(e\)，可以确定选取包含它轴向的面向、末格盒角点及 \(b\) 的整体符号，使
\[
      c_e=\langle b,\mathcal A^{[i]}\mathbf1_e\rangle
                \ge\frac c{K p^3} .                                 \tag{586}
\]
盒角点到 \(e\) 的距离用源层步计至多 \(C p\sqrt K\)。

证明在暂定角点置 \(a_b=(\mathcal A^{[i]})^* b\)。[SIGNAL (364)](../bulk-two62/SIGNAL.md) 的平坦部分对 \(i=0\) 同样成立。在半宽 \(D p\sqrt K\) 的源盒内它的二范数至少 \(c/p\)。交换面向的两轴，平坦核对称，最小势只交换分量并变号，因此所需的轴自身已有固定倍的下端。盒内边数 \(O(p^4 K^2)\)，有某个基点对应的系数模至少 \(c/(K p^3)\)。必须使此点与实际源边的基点模 \(p\) 同余。为此可移动至多 \(p\) 步的无穷范数距离。由上面的平移差及 \(\|b\|_1\le C s^2\)，系数改变量至多
\(C s^2 p/(p^4 K^{5/2})\le C/(K^{3/2}p^3)\)。再整移输出盒角点、调整符号即证。此过程预先进行，不使用随机场。

## 3　树读数沿单列的导数

用 [SIGNAL §3](../bulk-two62/SIGNAL.md) 在上述盒的实际树读数
\[
        \mathcal Y(W)=\sqrt\kappa \sum_{f=(x,y)} b_f
             \Pi\big(R_x W_f R_y^{-1}-I\big),
\]
\(R_x\) 为盒角点至 \(x\) 的轴序积。向量用所选代表，模只依 \([W]\)。令第 \(i\) 层源边变化为 \(e^{x/\sqrt\beta}U_e^\circ\)，其中 \(U_e^\circ\) 固定，\(x\) 是 Lie 坐标，\(|x|\le C a\sqrt\beta\)，其余源层输入不变。那么
\[
  \left\|D_x\mathcal Y-\sqrt{\kappa/\beta}\,c_e I_{\mathfrak g}\right\|
                 \le C\delta p^{-3}=o(1/(K p^3)).
                                                                    \tag{587}
\]
同样允许在第 \(i>0\) 层取噪声为 \(e^{x/\sqrt\beta}\) 左乘给定预测。由 (362) 证明中的树增量抵消，去掉 \(\sqrt\kappa\) 后从末层左速度到树读数的导数与 \(b^*\) 之差的二算子范数至多 \(C s^4 T a\le C\delta\)。配上 (585)，剩余的平坦误差按 (584) 用二范数不超过一范数。输入指数微分经 \(\sqrt\beta\) 缩放后与恒等相差至多 \(C a\)，由 (585) 吸收。这一步需要按列估计。仅把 (362) 的 \(C\delta/p\) 用于单列无法在所有允许的 \(p\) 上支持 (586)。
