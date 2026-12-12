# 有界单一本征慢波及固定耦合的版本

接 [SPECTRAL](SPECTRAL.md)。这里 \(\lambda\in[2/3,3/4]\) 始终表示先验势的系数，\(p_\beta\) 表示条件算子的非平凡本征值。记两端电作用 \(E(X,Y)=\sum_i(1-X_i\cdot Y_i)\)。本稿证明对整个 \(\lambda\) 区间一致成立的结论
\[
 \begin{gathered}
          P e_\beta=p_\beta e_\beta,\qquad E_\pi e_\beta=0,\quad
          \|e_\beta\|_2=1,\qquad \|e_\beta\|_\infty\le1+C e^{-c\beta},\\
          1-p_\beta\asymp F_\beta,\qquad
        \beta^{-1}\|\nabla P e_\beta\|_2^2
                            \asymp\beta(1-p_\beta^2).                 \tag{10}
 \end{gathered}
\]
\(F_\beta\asymp\sqrt\beta\,e^{-2\beta b_\lambda}\) 是 [SPECTRAL (4)](SPECTRAL.md) 的异号概率。一张两条自环的有限图就有该泄漏。用独立积叠加可在**固定耦合**下指定任一有限正物理能量极限。

## 1　排除第三个慢方向

令
\[
      m(X)=\min_Y[V_\lambda(Y)+E(X,Y)],\qquad
      \delta(X)=V_\lambda(X)-m(X)\ge0 .
\]
断言 \(\delta\) 只在两点 \(X=(1,1),\,(-1,-1)\) 为零。若 \(\delta(X)=0\)，则 \(Y=X\) 为全局最小点，故 \(\nabla V_\lambda(X)=0\)。若两条边夹角 \(\theta\ge\pi/2\)，在 \(Y\) 中把第一条边改成第二条，损失至多 \(\lambda\) 的单边势及 \(1-\cos\theta\) 的电作用，却省 \(2(1-\cos\theta)\)，矛盾。若 \(0<\theta<\pi/2\)，记 \(v(q)=\lambda(1-(\operatorname{Re}q)^2)\)。驻点方程给两端 \(\nabla v(X_i)\) 沿连线测地线分别指向另一端，长度都是 \(2\sin\theta\)。平行移动后两者相差 \(4\sin\theta\)，但 \(\|\nabla^2 v\|\le2\lambda\)，故差不超过 \(2\lambda\theta\)，矛盾。若 \(X_1=X_2=q\)，驻点只允许 \(q=\pm1\) 或 \(q\) 为纯虚。对纯虚 \(q\)，把两条边同时改为 \(\cos t\,q+\sin t\,\mathbf1\)，总变动为
\(-2\lambda\sin^2t+2(1-\cos t)<0\) 对充分小非零 \(t\) 成立。断言得证。

端点 \(p\) 附近取 \(Y=p\) 就有
\(\delta(X)\ge V_\lambda(X)-E(X,p)\ge c\,\mathrm{dist}(X,p)^2\)，因为
\(\lambda>1/2\)。结合紧性得 \(\delta\) 在全域不小于到两端点距离平方的统一正倍。

记 \(B(X)=\int e^{-\beta(V_\lambda(Y)+E(X,Y))}\,dY\)。在任一极小点的小球作 Taylor 下界，有 \(B(X)\ge C^{-1}\beta^{-3}e^{-\beta m(X)}\)。这里用的是相位 Hessian 的统一上端，球半径取 \(\beta^{-1/2}\)，无需该点非退化。用 \(\sqrt{d\pi/dX}\) 将 \(P\) 共轭到 \(L^2(dX)\)，核
\[
  K_\beta(X,Y)=
      \frac{e^{-\beta[(V_\lambda(X)+V_\lambda(Y))/2+E(X,Y)]}}
                                      {\sqrt{B(X)B(Y)}}
\]
满足
\[
       |K_\beta(X,Y)|^2
          \le C\beta^6 e^{-\beta[\delta(X)+\delta(Y)+2E(X,Y)]}.      \tag{11}
\]
因此离开两组同号端点小邻域的 Hilbert–Schmidt 质量趋零。

沿任意 \(\lambda\to\lambda_0\) 子列，在每个端点小图取
\(u_i=\sqrt\beta\,\operatorname{Im}X_i\)，\(v_i=\sqrt\beta\,\operatorname{Im}Y_i\)。用坐标体积密度的平方根共轭到 Lebesgue 空间，延零到两份 \(\mathbb R^6\)。在同号小图上有
\[
 \beta V_\lambda(X)\to q(u)
       =\lambda_0(|u_1|^2+|u_2|^2)+|u_1-u_2|^2,\qquad
 \beta E(X,Y)\to |u-v|^2/2 .
\]
对 \(B(X)\) 在固定 \(u\) 时作相同换元，主项为端点 Haar 密度常数乘 \(\beta^{-3}\int e^{-q(v)-|u-v|^2/2}dv\)。另一端点及图外指数小，同图用高斯支配。因此缩放核逐点趋于密度正比于
\(e^{-q(u)-q(v)-|u-v|^2/2}\) 的对称高斯两端模型的归一化核。(11) 给平方可积的共同支配，故是两份直和的 Hilbert–Schmidt 收敛。各份高斯模型严格正，常数方向唯一，紧算子在其正交补上的范数严格小于一。由算子范数控制特征值及参数紧性，原 \(P\) 的第三大特征值对充分大 \(\beta\) 统一小于某个 \(\rho<1\)。

## 2　从符号源到有界本征函数

\(s\) 在常数正交补中且 \(\mathcal E(s)=2F_\beta\)。所以第二个本征值 \(p_\beta\ge1-2F_\beta\)，对充分大 \(\beta\) 单重。其单位实本征向量 \(e_\beta\) 取与 \(s\) 正配对的符号。因为 \(P\) 与同时取负对易，\(e_\beta\) 为奇函数。由第三个本征值的统一上端，
\[
            \|e_\beta-s\|_2^2\le C F_\beta,\qquad
            \mathcal E(e_\beta)\le2F_\beta .
\]
故 [SPECTRAL (7)–(9)](SPECTRAL.md) 的证明直接给
\(Q(e_\beta)\gtrsim\beta F_\beta\)。通用上界 \(Q\le2\beta D\) 给出 \(1-p_\beta\gtrsim F_\beta\)，得 (10) 的能量结论。先验及核光滑，非零本征函数有光滑代表。由于两条边同时共轭保持 \(s\) 和算子，简单谱投影给 \(e_\beta\) 的规范不变性。

还需统一上确界。取两个端点的充分小固定邻域 \(K\)，使在其中 \(m(X)\le \min_\lambda b_\lambda/2\)。条件律与边缘之比的平方积分满足
\[
 \int\left(\frac{dP(X,\cdot)}{d\pi}\right)^2d\pi
  =\frac{\mathcal Z}{B(X)^2}
       \int \frac{e^{-\beta[V_\lambda(Y)+2E(X,Y)]}}{B(Y)}\,dY
  \le C\,\beta^C e^{2\beta m(X)} .
\]
末步用 \(m(Y)\le V_\lambda(Y)\) 和第一节的 \(B\) 下端。于是 \(X\in K\) 时 \(P|e_\beta-s|(X)\le C e^{-c\beta}\)，故 \(\sup_K|e_\beta|\le1+C e^{-c\beta}\)。

在 \(K\) 之外，\(\delta(X)\ge\delta_0>0\)。给定 \(X\) 时
\[
   P(X,\{Y:V_\lambda(Y)> V_\lambda(X)-\delta_0/2\})
                                      \le C\beta^3e^{-\beta\delta_0/2}.
\]
因此从任一点步进，未进入 \(K\) 时每步除指数小概率外至少下降 \(\delta_0/2\)。取固定 \(N>2\sup V_\lambda/\delta_0\)，首次进入 \(K\) 的时刻 \(\tau\) 有
\(\sup_X\Pr_X(\tau>N)\le C e^{-c\beta}\)。对鞅 \(p_\beta^{-j}e_\beta(X_j)\) 停在 \(\tau\wedge N\)，
\[
   \|e_\beta\|_\infty
       \le p_\beta^{-N}\big(\sup_K|e_\beta|+
                               C e^{-c\beta}\|e_\beta\|_\infty\big).
\]
固定 \(\beta\) 的上确界有限，末项可吸收。这证明 (10) 的第一行。所有指数余量可在整个 \(\lambda\) 区间统一取正。

## 3　固定势和给定正物理频率

设 \(\gamma=3\pi^2/11=\lim\log(1/a)/\beta\)。记 \(c>0\) 为 (10) 的统一上确界余量指数。取一个**固定** \(\lambda\in[2/3,3/4]\)，使
\[
      0<\eta=2b_\lambda-\gamma<\min(c,\,\gamma).
\]
存在性由连续严格单调和区间两端夹住 \(\gamma\) 得到。取任一 \(g>0\)，令
\[
      k_\beta=\left\lfloor \frac{g a}{-\log p_\beta}\right\rfloor .
\]
则 \(k_\beta=e^{\eta\beta+o(\beta)}\to\infty\)。用 \(k_\beta\) 份同模型的独立积，记真实电核为 \(P^{\otimes k_\beta}\)。这仍是原来的逐边电面，同侧先验势为各单元之和。取
\(F=e_\beta^{\otimes k_\beta}\)，则
\[
 \begin{split}
   EF&=0,\qquad\|F\|_2=1,\qquad
   \|F\|_\infty\le (1+C e^{-c\beta})^{k_\beta}=1+o(1),\\
   P^{\otimes k_\beta}F&=p_\beta^{k_\beta}F,\qquad
             -a^{-1}\log p_\beta^{k_\beta}\to g,\\
   D(F)&=1-p_\beta^{2k_\beta}\sim2ga,\qquad
   Q(F)=k_\beta p_\beta^{2(k_\beta-1)}Q(e_\beta)\asymp\beta a .
 \end{split}
\]
符号积 \(s^{\otimes k_\beta}\) 本身也有上确界一，与 \(F\) 的二范数差平方至多 \(C k_\beta F_\beta=O(a)\)。在此链上把 \(F\) 的源移至任何固定正物理时距 \(d\)，取 \(\lfloor d/a\rfloor\) 步条件均值，仍得到同一方向，系数趋于 \(e^{-dg}\)。

## 4　先验的图上含义和限制

每个单元可视为一顶点上的两条有向自环。于是 \(X_i\) 同时共轭正是该图上的完整顶点规范作用。势写成
\[
      V_\lambda(X)
      =\frac\lambda2\sum_{i=1}^2(1-\operatorname{Re}X_i^2)
                              +2(1-\operatorname{Re}X_1 X_2^{-1}) .
\]
它是两个类型的闭走线正耦合 Wilson 项。原电面若含时间键，可按同时共轭在一端换框，保持所有这些预测和内禀梯度范数。多单元还可对称地排在周期位置上，先验和积源在单元置换下不变。尽管如此，自环、双绕闭走线、独立单元和指定端点势均与四维各向同性方格中的真实半弧积分有区别。此处证明的是同先验、紧群、正电核、该图的规范对称和严格低频这几项合用仍不够。
