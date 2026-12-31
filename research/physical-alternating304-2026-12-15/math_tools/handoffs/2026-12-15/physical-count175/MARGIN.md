# 留出两端空弧后的算子估计

## 1　同时控制任意许多有符号系数

在 [PC3–5](COUNT.md) 的几何里，令 \(M_j=W_\sigma \widetilde M_j W_\sigma\)。按原事件去掉两端空步即可，且
\(0\le \widetilde M_j\le W_{s-2\sigma}\) 逐点成立。设 \(B'\) 的列为
\[
    b'_j=(W_{s-2\sigma}-\widetilde M_j)W_\sigma f_j\ge0,\qquad
    W_\sigma B'=(W_s-I)\Phi-\Phi\,\mathrm{diag}(\theta_j-1).
 \tag{PC30}
\]
这里不需要无界逆热核。对每个非负单位系数 \(z\)，令 \(h=\Phi z\)。由逐点比较，
\[
 \begin{split}
 \|B'z\|^2
 &\le\langle B'z,W_{s-\sigma}h\rangle
    =\langle W_\sigma B'z,W_{s-2\sigma} h\rangle\\
 &\le\langle (W_s-I)h,W_{s-2\sigma}h\rangle+C X^{-1/2}
    \le C(c+X^{-1/2}).
 \end{split}\tag{PC31}
\]
前两步使用非负插入，最后一步在同一物理谱上舍去负偏移。因为 \(B'\) 的每列逐点非负，\(|B'z|\le B'|z|\) 对任意实系数也成立。由 \(\|(W_s-I)W_\sigma\|_{\rm HS}\le C\) 和 PC4，
\[
 \boxed{\begin{split}
 \|B'\|_{\rm op}^2+\|(W_s-I)\Phi\|_{\rm op}^2&\le C(c+X^{-1/2}),\\
 \|(W_s-I)^2\Phi\|_{\rm HS}^2+\sum_j\|(W_s-I)b_j\|^2
              &\le C(c+X^{-1/2}).
 \end{split}}\tag{PC32}
\]
第二行第一项在 PC30 左乘 \(W_s-I\)，误差为
\(\|(W_s-I)\Phi\|_{\rm HS}^2\max_j|\theta_j-1|^2=O(1/X)\)；
第二项再按 PC14 前的分解。因此 PC15 可直接改成
\[
       |D_{\rm run}|\le C(c+X^{-1/2}) .
 \tag{PC33}
\]
此处所有 \(C\) 可依赖固定删号比例。PC32 也说明即使每个 \(v_j\) 同阶为 \(1/X\)，各号的额外物理方向仍需有足够大的有效秩。若 PC16 成立，\(b_j\) 排成的矩阵之 Hilbert–Schmidt 范数平方除以算子范数平方至少
\(c_0/(c+X^{-1/2})\)，因为它等于
\((W_s-I)\Phi-\Phi\,\mathrm{diag}(a_j-1)\)。

在 \(c\) 未趋零时仍可加强 PC14。令 \(z=X^{-1/2}{\bf1}_J\)，PC31 的最后一行可换成 \(C(U_++X^{-1/2})\)。对 PC10 使用 PC30 的非负列，有
\[
 \begin{split}
 X^{-1/2}\sum_j |w_{ij}|
 &\le e^{\sigma\lambda_i}\|B'z\|
       +C X^{-1/2}\|\Phi^*e_i\|\\
 &\le C e^{\sigma\lambda_i}\big((U_++X^{-1/2})^{1/2}+X^{-1/2}\big).
 \end{split}\tag{PC34}
\]
最后依次用 PC13 的最大值和 EC2 在 \(\sigma\) 的二差。故
\[
         |D_{\rm run}|\le C(U_++X^{-1/2})^{1/2}.
 \tag{PC35}
\]
用固定下端时可直接由 PC35 走向 PC11。

## 2　直接用原表查出固定正偏移

回到 [PC18](LIST.md)，同一几何下取 \(J\) 如 PC4，允许把四胞组换成 EC16 的 \(2N\) 胞组。此时 \(M_j=H_j^{2N},\theta_j=\nu_j^{2N}\)，PC4 中的迹余项改为 \(C_\omega X^{-N}\)。记
\[
   h=M^{-1/2}\sum_{j\in J}\nu_j^N f_j .
\]
PC19–21 给去掉 \(\omega X\) 个号后的主表尾误差。若 PC29 成立，先选固定足够小的 \(\omega\)，使跨越删号集的总量小于 PC29 下端一半。具体说，\(G^0\) 在删号两条矩形上的总和至多 \(2e^{c/2}\sqrt{\omega X M}\)，余下的逐项平方根误差合计 \(O(\sqrt X)\)。保留表的对角和至少
\(M-O(1)-e^{c/2}\omega X\)。
于是有 \(\zeta>0\) 使
\[
                  \langle h,W_g h\rangle\ge 1+\zeta .
 \tag{PC36}
\]
若 \(\|h\|^2\le 1+\zeta/2\)，谱分解直接给出 PC11。否则用逐点非负以及
\[
 \langle h,W_s h\rangle
 \ge\sum_{j\in J}\theta_j|\langle f_j,h\rangle|^2
 \ge {M\over|J|}\,\|h\|^4 .
 \tag{PC37}
\]
首项按逐点比较 \(W_s\ge\sum_{j\in J}M_j\) 作用于非负 \(h\)，再用每个 \(R_j\succeq0\)。第二项为 Cauchy。故 \(W_s-I\) 也必须有固定的正贡献，从而强制 PC11。两次取得 PC11 的最后一步相同，\(h\) 的各系数至多 \(C/\sqrt X\)，小正偏移至多付 \(C h_0\)，正偏移至少 \(h_0\) 的根只有有界个。

## 3　回到可数的两种检验

反向也成立。PC11 若在某一固定保留集上成立，取 \(G^0\) 的对应主子阵 \(A\)。注意 \(A\) 是 \(W_g\) 在列 \(v_j=\nu_j^N f_j\) 上的 Gram。偏移正根的投影可能在不同号上变号，故不直接用常数方向求和。在 PC11 那一批号中只取同符号的一半，单列 \(v_j\) 仍非负。用均方归一的等系数，令 \(h'=|S|^{-1/2}\sum_{j\in S}v_j\)。则
\[
 \langle h',W_g h'\rangle-\|h'\|^2
       \ge c_1>0\qquad(g>s).
 \tag{PC38}
\]
确实 \(\|h'\|^2\ge 1-O(X^{-1/2})\)，且 \(W_s h'\ge (\min_{j\in J}\theta_j) h'\) 逐点。因此
\(\langle h',(W_s-I)h'\rangle\ge -C/\sqrt X\)。
在谱上对 \(x=e^{s\lambda}\) 用
\(x^{g/s}\ge1+(g/s)(x-1)\)，在 PC11 对应的根上余项有固定正下端。这里 \(g>s\) 有固定余量，\(h'\) 在该根的系数也有固定正下端。由 PC4 和 EC18，
\(G^0_{jj}=\theta_j\langle f_j,W_g f_j\rangle\le1+C/\sqrt X\)。
在这一块扣去对角即得 PC29。

综上，对 PC3 的 64 胞几何，PC29 与**某一**固定精度的保留集上 PC11 等价，也与该精度的 PC12 正下端等价。可以先定 PC29 的正余量再定删号精度，不能把任一整表的小正下端推到一个事先删去更大比例的子表。EC16 同样适用 PC29 和 PC11 的双向比较，但与小几何的三项率跨表比较须另作论证。
