# 不同方向的时间合并

沿用 [LEVEL (D41)](LEVEL.md)。对检测到的轴再定义
\[
   S=\min_i S_i,\qquad
   T_{\rm req}=\max_i\frac{S}{S_i}T_i
                   =\frac{S}{\min_i(S_i/T_i)} .
                                                                    \tag{D50}
\]
有 \(1/P\le T_{\rm req}\le T_{\max}\)。[LEVEL (D43)–(D44)](LEVEL.md) 的全部结论保持成立，只须
\[
   nh\ge
      \begin{cases}
          b\,T_{\rm req},& b>1,\\
          (1+h^\tau) T_{\rm req},& b=1,\quad 0<\tau<1/30 .
      \end{cases}                                                  \tag{D51}
\]
这里 \(b\) 取 [FIELD (D28)](FIELD.md) 的相应行，也可统一取二。

## 1　配对中的相对系数

高能段 \(h^{1/8}\le w\le W\) 可以逐轴使用
\[
          \max(0,S_i-bwT_i+w^2/P)+u w,\qquad u=nh,
\]
作为合入幂因子后的作用下端，另扣 \(hW\)。这是因为 (D36) 中各轴取最小，并且补有平凡界 \(|p_j-q_j|\le1\)。若 \(T_i\le T_{\rm req}\)，此下端至少为 \(S+w^2/P\)。否则用
\(\max(0,x)\ge (T_{\rm req}/T_i)x\)，由 (D50) 得下端至少为
\[
        (T_{\rm req}/T_i)(S_i+w^2/P)
                                 \ge S+w^2/P'
\]
且 \(P'\) 仍是允许的多项式。\(w>W\) 的尾表也有足够余量，因为取一条 \(S_i=S\) 的轴可得
\(W T_{\rm req}\ge S+T_{\rm req}\)。

低能段只须在 (D45) 的证明中保留各井对原本给出的
\(A_{i,J}-w T_i\)，再取最小。设 \(\eta=b-1>0\) 或在 \(b=1\) 时取 \(h^\tau\)。若
\(T_i\le(1+\eta/2)T_{\rm req}\)，则
\[
       A_{i,J}+(u-T_i)w
                         \ge A_\chi+\eta T_{\rm req}w/2 .
\]
若 \(T_i>(1+\eta/2)T_{\rm req}\)，则 (D50) 给
\(S_i>(1+\eta/2)S\)。这个差大于任意 \(P(\kappa+h^{1/8})\)，足以支付全部低能段的 \(w T_i\)、半单能量的比较及所需余量。故 (D49) 保持成立，式中的 \(T_{\max}\) 换成 \(T_{\rm req}\) 并可减小常数。余下论证不变。

## 2　实际只留一条或两条轴

若两条轴的 \(Q_i\) 相同且 \(L_i\ge L_j\)，由 [第 76 轮 ORDER (O5)](../small-coulomb76/ORDER.md) 有 \(\Phi_i\le (L_j/L_i)\Phi_j\)。由 (D1)，
\[
     S_i\le (L_j/L_i)^{3/2}S_j,\qquad
     \frac{S_i}{T_i}
        =2Q_i\,\frac{\int_0^{2\pi}\sqrt{\Phi_i(t)}\,dt}
                       {\int_0^{2\pi}\Phi_i(t)^{-1/2}\,dt}
                   \le \frac{L_j}{L_i}\frac{S_j}{T_j}.             \tag{D52}
\]
所以 (D50) 中两个最小值在同一 \(Q\) 组内都取最长的被检测轴。若只有一组，\(T_{\rm req}=T_{i_*}\)，即最长检测轴的原直路时间。特别地，这同时保持 [第 80 轮 CORE (B34)](../small-coulomb80/CORE.md) 的 \(SU(N)\) 时间，并把该时间推广到任一有对应特征的有限中心商。

只有 \(D_r,\ r>4\) 可能需要两组，先区分 \(\widehat\chi_i(z_v)\ne1\) 的向量组和 \(\widehat\chi_i(z_v)=1,\ \widehat\chi_i\ne1\) 的自旋组。取各自最长轴，在这至多两条轴中按 (D50) 分别求两个最小值。若两组作用接近，不用假设其差远大于 \(\kappa\)。低能分裂的 \(A_\chi\) 仍按 (D41) 保留半单中心化子能量。
