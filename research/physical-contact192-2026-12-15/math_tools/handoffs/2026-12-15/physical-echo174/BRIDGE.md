# 切口的外权可以同时保留全部号

2026-12-17，EC10–15。见[工作圆和几何 EC1–9](SETUP.md)。本页可把 \(B_h\) 换成任意读本组内层的点规不变有限号。允许留一个不参加试验的零号。与 \(B_h\) 比较的其他组必须在切口外。

## 1　一次带权热积分

按 [EX100–102](../physical-press169/TRIPLE.md)，空间边的层号为到 \(t_h\) 的时间环距，时间键取两端较小的层号。内侧收 \(\le k\) 层。一张跨面切为同起终点的三边内弧 \(x\) 与单边外弧 \(y\)，逆向处取逆。单位四元数给 \(|x-y|^2/2=1-\operatorname{Re}P\)。给定原场，在每张跨面插入独立标准四维高斯
\[
 Z_p=(1-\theta)x+\theta y+\sqrt{\theta(1-\theta)/\beta}\,N_p,\qquad
 \pi_j=\Pr(J_{hj}=1\mid Z),\qquad 0<\theta<1 .
 \tag{EC10}
\]
固定组、层、\(\theta\) 后，全部号共用所有 \(Z_p\)。原面因子乘条件密度等于两段热核的积乘常数，故给 \(Z\) 后内外独立。两弧在端点规变下同作正交变换，积去噪声后仍点规不变。\(E_*\) 表示给原场后均匀取 \(k,\theta\) 及所需高斯，\(E\) 再含原场。

置 \(P_{k,j}=E[J_{hj}\mid U_{t_h-k},U_{t_h+k}]\)。这是给第 \(k\) 层全部边时的内号预测，向外时间键不更改它。设 \(Y\ge0\) 为有界外权，仅读该组外壁带之外。对非负有界 Borel \(g\)，
\[
 \begin{aligned}
 n E\,Y g(\pi_j)\beta^{-1}|\nabla_Z\pi_j|^2
 &\le 2\int_0^1 g(t) E_\rho Y[(P_{i,j}-t)_+-(P_{o,j}-t)_+]\,dt\\
 &\le 2 E_\rho[YJ_{hj}]\int_0^1(1-t)g(t)\,dt .
 \end{aligned}
 \tag{EC11}
\]
为核对先验，固定 \(k\)，内热卷积 \(u_\theta\)，外热卷积 \(v_{1-\theta}\) 直接含 \(Y\)，仍用原归一。内号商为 \(\pi_j=u_{\theta,j}/u_\theta\)。令 \(H(r)=\int_0^1(r-t)_+g(t)\,dt\)，热方程与分部给
\[
 -2\beta\,\partial_\theta\int u_\theta v_{1-\theta} H(\pi_j)
       =\int u_\theta v_{1-\theta} g(\pi_j)|\nabla_Z\pi_j|^2 .
\]
条件 Jensen 将左边原函数夹在 \(E_\rho YH(P_{k,j})\) 和 \(E_\rho YH(P_{k+1,j})\) 之间。给相邻层后外权不更改内源预测。先在闭内段对连续 \(g\) 用上式，再取全开段，按 \(k\) 望远镜，最后按有限测度比较扩至 Borel 权。第二个不等式只用 \((P-t)_+\le(1-t)P\) 及 \(E_\rho YP_{i,j}=E_\rho YJ_{hj}\)。没有在选出错号事件后更换内侧先验。

## 2　同组任意外部系数

固定 \(\gamma>0,\ \epsilon=X^{-\gamma}/2,\ l=\log(1/(2\epsilon))=\gamma\ell\)，取
\[
 \psi(r)=\int_0^r\frac{{\bf1}_{(1/2,1-\epsilon)}(t)}{l(1-t)}\,dt,
 \qquad w_{hj}=E_*\psi(\pi_j),\qquad 0\le\sum_{j\ge1}w_{hj}\le1 .
 \tag{EC12}
\]
\(\psi\le2r\)。若 \(c_j\) 为只读本组外壁带之外的实有界系数，则
\[
 \boxed{\quad
 L^2\ell E_\rho\left|\sum_j c_j{\cal D}w_{hj}\right|^2
          \le C_\gamma E_\rho\sum_j c_j^2 J_{hj},\qquad
 E_\rho[Y w_{hj}]\le2 E_\rho[YJ_{hj}].
 \quad}
 \tag{EC13}
\]
系数在左边不微分。每根原边只进入有界多个 \(k\) 的跨面，每个路径积沿单边的导数范数至多一。先逐边对这些 \(k\) 用 Cauchy，再对其余平均用 Jensen，得梯度平方上界
\[
 {C\over n} E\,\beta^{-1}\left|\sum_j c_j\psi'(\pi_j)\nabla_Z\pi_j\right|^2.
\]
平均以前至多一个 \(\pi_j>1/2\)，故交叉项为零。逐号代 EC11 的 \(Y=c_j^2,\ g=|\psi'|^2\)，用 \(\int(1-t)|\psi'(t)|^2dt=1/l\) 得第一式。先截 \(\theta\) 端点再取弱型域极限即可，标量水平集上的角点不影响弱导数。第二式用给 \(Z\) 后的内外独立。EC13 对同一组只用了一次热积分。

任何外部组的 \(J_{kj}\) 都可作预测比较。由给 \(Z\) 后的条件独立和条件方差最小性，
\[
 E\pi_j(1-\pi_j)\le E|J_{hj}-J_{kj}|^2\le d_j,\qquad
 E_\rho[J_{hj}(1-w_{hj})^2]\le d_j/\epsilon,\quad
 E_\rho[(1-J_{hj})w_{hj}^2]\le2d_j .
 \tag{EC14}
\]
后两项分别在 \(\pi_j<1-\epsilon\)、\(\pi_j>1/2\) 上计算。

## 3　只剩一组报同号时的费用

取 \(\gamma=\eta/2\)，在 EC8 的 \(J_*\) 上置
\[
 F_j=1-\prod_{h=0}^{m-1}(1-w_{hj}),\qquad
 Y_{hj}=J_{hj}(1-w_{hj})^2 .
\]
EC3、EC8、EC14 给 \(\|K_{Y_{hj}}\|_{\mathrm{HS}}^2\le C X^{-\eta/2}\)，插在最外壁的宽 \(z\) 上。任意 \(r\ge2\) 个不同组的乘积由真迹收下，
\[
 X_c E_\rho\prod_{l\in S}Y_{lj}\le C X^{-r\eta/4}\qquad(|S|=r).
\]
取两个因子用 Hilbert–Schmidt 配对，其他用算子范数。空隙有固定正距，未以独立近似替代原迹。选 \(D\ge1,\ r\eta/4\ge D+2,\ m>r\)。有
\[
 \begin{aligned}
 \sum_{j\in J_*}\|F_j-I_j\|^2&\le C/X,\\
 L^2\ell\|{\cal D}F_j\|^2
 &\le C\sum_h E_\rho J_{hj}\prod_{l\ne h}(1-w_{lj})^2\\
 &\le C X^{-1-D-2}
       +C\sum_h\Pr_\rho\{B_h=j,\ \#\{l\ne h:B_l=j\}<r\}.
 \end{aligned}
 \tag{EC15}
\]
第一行按 \(I_j,J_{0j},\ldots,J_{m-1,j}\) 是否一致分开。不一致的概率由 \(d_j\) 收，全零时由 EC14 最后一项收，全一时用上述 \(r\) 因子乘积。第二行每组微分的支撑互不相交，别组乘积均为真外权。最后一行若还有 \(r\) 个同号，按这 \(r\) 处取并即可。余下是原圆上完全无切口、无后验的事件。
