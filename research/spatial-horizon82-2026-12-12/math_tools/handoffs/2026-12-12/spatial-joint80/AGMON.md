# 给每个混合标号单独上控首返

沿用 [JOINT (G1)–(G9)](JOINT.md)。\(\mathcal Z=Z(G)^3\)，\(S(\zeta)\) 是三轴共同的加权距离。令 \(\lambda_0\) 为未投影原转移 \(B_h\) 的真空首值，也就是 Gauss 投影后的首值。以下 \(T=B_h/\lambda_0\) 可取在全表或物理空间。记 \(d=\min(1,\min_\eta d_\eta)\)，
\[
   A_\eta=\{d_\eta\le h^{1/10}\},\quad A=\bigcup_{\eta\in\mathcal Z}A_\eta,
   \quad B=A^c,\quad
   R(t)=T_{AA}+T_{AB}(t-T_{BB})^{-1}T_{BA}.
\]
用 \(A_\eta\) 作为压缩下标，\(t\) 可为复数。对每对井有
\[
 \boxed{\quad
 \sup_{|t-1|\le h^2}\|R(t)_{A_{\eta'},A_\eta}\|
   \le\exp\left\{\frac{-S(\eta'\eta^{-1})+O_*(h^{1/10})}{h}\right\}.
 \quad}                                                            \tag{G10}
\]
与单轴不同，这里不要求相对标号只有一个分量。由于 \(1/10>3/50\)，余项也可写成 \(O(h^{3/50})\)，常数统一于所用的慢增格族。

## 1　倾斜补空间

用 (G7) 的 \(\phi\)。在 \(B\) 上有
\[
 \left\|1_B e^{\pm\phi/h} T e^{\mp\phi/h}1_B\right\|
                         \le 1-c h^{1/5}/L .                     \tag{G11}
\]
详述各项费用。取 \(a_0=h^{4/5}\)，按 [TRANSFER (1004)](../small-flat71/TRANSFER.md) 用逐边直径 \(a_0\) 的乘积图，平方和为一。任一与 \(B\) 相交的图，取交集中一点 \(X_0\)。若某张面弦距超过 \(C a_0\)，整图由磁权及电半价给
\[
  \|1_{\rm 图}e^{\pm\phi/h}Te^{\mp\phi/h}1_{\rm 图}\|
                  \le \exp(P-c h^{-2/5}).
\]
这用了 \(\phi\) 全局 \(P\)-Lipschitz 及电弦平方与测地距平方等价。否则 (G8) 适用。由 [ROOTS (1020)](../small-flat71/ROOTS.md) 及 [SPECTRAL (1014)](../small-flat71/SPECTRAL.md) 的整圈比较，
\[
           {\cal D}(X_0)\ge c h^{1/10}/L.
\]
此处可直接用 (G8) 的近平坦表 \(X^0\)。其 \(d\ge h^{1/10}/2\)，若绕圈非环面型亦有某一轴远离中心，用 [AXIS (2)](../spatial-flux76/AXIS.md) 的单轴下端即可。两表的 \(\mathcal D\) 相差至多 \(P h^{2/5}\)。

逐图用 [BARRIER §2](../spatial-flux76/BARRIER.md) 的高斯核比较。把 \(\exp(\pm\phi/h)\) 在 \(X_0\) 处线性化，误差进对数为 \(O(P a_0^2/(hs))\)，此处 \(s=h^{3/8}\)。真实电磁二次型和协变频率误差同该节，为
\(O(P(a_0^3/h^2+\sqrt{a_0}+a_0^2+h^2))\)。线性斜率对核范数的对数贡献为梯度平方的一半。由 (G8) 及 [GAP (1035)](../small-flat71/GAP.md)，总对数至多
\[
 \begin{split}
  -{\cal D}(X_0)+\tfrac12|\nabla\phi(X_0)|^2+
                    O(P(h^{9/40}+h^{2/5}+h^{2/3}))
    &\le -c h^{1/10+1/10}/L + O(P h^{17/80})\\
    &\le -c' h^{1/5}/L .
 \end{split}
\]
\(17/80>1/5\)，用了 \(L=h^{-o(1)}\)。所有局部上界取双侧范数，无需倾斜算子自伴。

为合并，取两份非负单位测试，记与倾斜核的配对为 \(b\)。\(b<1/2\) 时已够。否则以此积归一，记原电价为 \(E(X,Y)\)。乘 \(\exp(E/(4h^2))\) 后核范数至多 \(e^P\)，用 Jensen 得其平均 \(E\le Ph^2\)。因此平方分块的重叠损失相对至多 \(P h^2/a_0^2=P h^{2/5}\)。各局部上端按 Cauchy 及平方和合并，吸收这一误差证 (G11)。复测试可先取模。Gauss 投影与支架和权相容。

## 2　撤去权重

由 (G11)，\((t-T_{BB})^{-1}\) 的倾斜范数至多 \(C L h^{-1/5}\)。全表上倾斜核范数至多 \(e^P\)，故
\(\|e^{\phi/h}R(t)e^{-\phi/h}\|\le e^{P(1+|\log h|)}\)。
同时平移两井至 \(1,\eta'\eta^{-1}\)，用 (G9) 从两端撤权给 (G10)。没有对含磁阻碍的非环面部分引入任何新的井。

## 3　较低谱阈值的版本

这个估计也能在小的正能量 \(w\) 下使用。取 \(b\ge h^{1/10}\)，至多为群常数，仍保持各井不交。改取井宽 \(b\)，把 \(\phi\) 乘 \(1-\theta\)，其中 \(\theta=C L w/b\le1/2\)。计算 (G11) 时在 \({\cal D}\ge cb/L\) 处多留至少 \(2w\) 的范数对数，故
\[
 \begin{split}
   \|1_B e^{\pm(1-\theta)\phi/h} T e^{\mp(1-\theta)\phi/h}1_B\|
                  &\le e^{-2w-c h^{1/5}/L},\\
   \|R(t)_{A_{\eta'},A_\eta}\|
     &\le \exp\left\{\frac{-S(\eta'\eta^{-1})
                 +P(h^{1/10}+b+w/b)}h\right\},\quad |t|\ge e^{-w}.
 \end{split}                                                       \tag{G12}
\]
两井之间的振幅损失用 (G6) 与全局 Lipschitz。首返的直接项与绕行项的 Hilbert–Schmidt 范数也有第二式的上端，绕行项及其一次导数可换成迹范数，乘 \(e^{O_*(1)}\) 可吸收。证明是两端带权块全局 Hilbert–Schmidt 范数 \(\le e^{O_*(1)}\)，在中间插入同一个带权逆或其负平方。较低阈值并不改变核，只改变所用的分区和倾斜权。
