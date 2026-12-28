# 连续漏报的中间究竟报了什么

沿 [PC1–17](COUNT.md)。本篇只用 64 个胞的原方盒。\(J\) 是预先筛出的同一批号。记
\[
    Y=(y_j)_{j\in J},\quad y_j=D_j f_j,\qquad
    \eta=\|Y\|_{\rm op}+X^{-1/2}.
\]
以下所有小量由 \(\eta\) 控制。PC4、PC6 和 [PC32](MARGIN.md) 给
\[
 \begin{split}
       \|Y\|_{\rm HS}&\le C,\qquad \eta\le C(c+X^{-1/2})^{1/2},\\
       \eta&\le C\big((|D_{\rm run}|+C X^{-1/2})^{1/4}+X^{-1/2}\big).
 \end{split}\tag{PC39}
\]
第二行由 PC12、PC14 前的分解及
\(\|(W_s-I)\Phi\|^2\le\|\Phi\|\|(W_s-I)^2\Phi\|\) 得到。故本篇可在 \(c\to0\) 下用，也可只要求原圈三项差趋零。

## 1　两端接住同一段事件

取 \(1\le r\le13\)。在 \(r+2\) 个连续失败组的事件中，检测中间 \(r\) 组是否全部一致报某个 \(k\ne j\)。不要求两端失败组报这个 \(k\)。记检测失败的原概率乘 \(X_c\) 为 \(E_{j,r}\)，检测到 \(k\ne j\) 的同量为 \(P_{jk,r}\)。其余 \(14-r\) 个组均成功，余弧仍按 PC7 放在末端。则
\[
 \begin{split}
 0\le\sum_{j\in J} E_{j,r}&\le C\eta,\\
 \sum_{j\in J,\,k\ne j}
 \left|P_{jk,r}-\langle y_j,M_k^r y_j\rangle\right|
                     &\le C/\sqrt X .
 \end{split} \tag{PC40}
\]
实质是第一行。\(C_r=W_{rs}-\sum_k M_k^r\) 是中间 \(4r\) 个胞没有全体同号的真插入。EC4 的有限并给该事件普通圆概率至多 \(C/X\)，EC3 从而给 \(\|C_r\|_{\rm HS}\le C\)。失败事件的实际中段核逐点受 \(C_r\) 支配，因所有组都已不报 \(j\)。保留前后 \(D_j\)，成功长段只换一次主项，有
\[
     \sum_{j\in J}E_{j,r}
       \le C\operatorname{Tr}(C_r YY^*)+O(X^{-1})
       \le C\|C_r\|_{\rm HS}\|Y\|_{\rm op}\|Y\|_{\rm HS}+O(X^{-1}).
 \tag{PC41}
\]
第一步原核逐点比较只作用于非负 \(y_j\)。第二步用 Hilbert–Schmidt 内积，没要求 \(C_r\succeq0\)。换主项时实际中段及所有子事件的核范数均有上端，故每号付 PC4 的 \(O(X^{-2})\) 和余弧误差。第二行要保留绝对值时，对每个 \(j\) 先取任意一组符号再求和。中段有符号插入逐点绝对值至多 \(W_{rs}\)，其算子范数仍有界。最后换掉成功段标量幂只损失 \(O(X^{-1/2})\) 乘有界总质量，得 PC40。

若 \(m_A\le C_0 XL^2\log X,\ \eta\to0\)，PC16、17 和 PC40 说明，对至少 \(a X\) 个原号，**给定一段指定的连续漏报且两边其余组全部同号，去掉漏报段首尾各一组，内部全部一致报同一个别号的条件概率趋一**。同一批号可同时用于所有 \(3\) 至 \(15\) 组的连续漏报。这里给定事件每号的概率是 \(X^{-2}\) 阶。只在先有逐号下端的集合内按总误差删去 \(o(X)\) 个号。

## 2　原对手频率和不同时长

以下以 \(\eta\to0\) 表述。可将 \(J\) 扩大为 \(\widehat J\) 使
\[
        |[M]\setminus\widehat J|\le C/\eta,\qquad
  \max_{k\in\widehat J} (|\theta_k-1|+\|H_k(I-P_k)\|_{\rm HS})
                \le C\sqrt{\eta},\qquad
  \sum_{k\in\widehat J}\operatorname{Tr}R_k\le C\eta .
 \tag{PC42}
\]
在 EC8 把阈值改成 \(\eta\) 的固定大常数倍，另将每号 \(\|(W_{1/2}-I)f_k\|^2\) 也筛到同阶。总和界及 EC67 的证明仍适用，若没有近一主根，则 \(H_k^4\) 的迹 \(O(\eta^2)\) 与 \(X_c\Pr(B_0=k)\ge c_0\) 矛盾。PC4 的 Bessel 上端对新集合照用，因近一根仍有固定正下端。次根平方和的最大值 \(O(\eta)\) 乘总和 \(O(1)\) 给最后一式。

在任一保留 \(j\in J\) 与 \(k\in\widehat J,\ k\ne j\) 上定义
\[
 F_{kj}=\langle f_k,f_j\rangle,\qquad
 T_{kj}=\langle f_k,(W_s-I)f_j\rangle .
\]
对角全部填零，以下 \(\|\cdot\|_{\rm F}\) 是该矩形的 Frobenius 范数。则
\[
 \begin{split}
 \|F\|_{\rm F}+\|T\|_{\rm F}&\le C,\\
 \sum_{j\in J,\,k\ne j}\left|P_{jk,r}-{\bf1}_{k\in\widehat J}T_{kj}^2\right|
       &\le C\sqrt\eta,\qquad 1\le r\le13 .
 \end{split}\tag{PC43}
\]
第一行对 \(T\) 用 Bessel 与 PC4 对源列求和。对 \(F\) 用
\(\sum_{k\ne j} M_k\le D_j\) 逐点，夹非负 \(f_j\) 得
\(\sum_{k\in\widehat J,\ k\ne j}\theta_k F_{kj}^2\le l_j\)。
第二行对被删对手用
\[
  \sum_{j\in J}\langle y_j,M_k^r y_j\rangle\le
       \|Y\|^2\operatorname{Tr}M_k^r\le C\eta^2 .
\]
对保留对手，PC42 允许把 \(M_k^r\) 换成 \(P_k\)。次项迹直接求和，主根误差 \(O(\sqrt\eta)\) 要乘
\(\sum_{jk}|\langle f_k,y_j\rangle|^2=O(1)\)。
最后 \(\langle f_k,y_j\rangle=T_{kj}+(1-\theta_j)F_{kj}\)。在平方差上用 Cauchy 即得。PC43 给的向量分布不随中段长度改变。双方都在 \(J\) 时，领先项还是对称的。

## 3　不同时间距的同一张表

两组中心之间取整数格距 \(s+g\)，余隙 \(g'=1-2s-g\)，允许 \(g\) 或 \(g'\) 恰为零，否则取固定正长或其邻近实际步。分别令 \(Z_{jk}(g)=X_c\Pr(B_0=j,B_{s+g}=k)\)。对 \(j\in J,\ k\in\widehat J,\ k\ne j\)，
\[
 \boxed{\quad
 \sum_{j,k}\left| Z_{jk}(g)-
          (F_{kj}+gT_{kj}/s)(F_{kj}+g'T_{kj}/s)\right|
        \le C\sqrt\eta .
 \quad}\tag{PC44}
\]
这里只需这张保留表，未给被删对手补零。证明先换 \(M_j,M_k\) 的主项，迹为
\(\operatorname{Tr}(M_j W_g M_k W_{g'})\)。
对含次项 \(R_j\) 的部分，在 \(j\) 固定时对 \(k\) 取任意符号相加，核的绝对值至多 \(W_s\)，再用 PC4 的迹范数上端。\(R_k\) 部分同理，留下的 \(\sum_j\pm\theta_jP_j\) 用 Bessel 即足够。其余项的 \(\theta_j\theta_k\) 与 1 差至多 \(C\sqrt\eta\)。在端点间使用
\[
 \begin{split}
 \|[W_g-I-(g/s)(W_s-I)]\Phi\|_{\rm HS}
           &\le C_g\|(W_s-I)^2\Phi\|_{\rm HS}
             \le C_g\sqrt\eta .
 \end{split}\tag{PC45}
\]
第一步在 \(x=e^{s\lambda}\) 上用有界的
\((x^{g/s}-1-(g/s)(x-1))/(x-1)^2\)，\(g=0\) 时该项全消。第二步可由 PC30、PC34 改进，亦可如下直接证明。写
\[
 Z=(W_s-I)\Phi,\qquad
 \|Z\|\le C\eta,\qquad
 \|(W_s-I)Z\|_{\rm HS}^2
 \le C\sum_i(e^{s\lambda_i}-1)^2 e^{\sigma\lambda_i}\|Z\| .
\]
因为 \(\|Z^*e_i\|\le C e^{\sigma\lambda_i}\) 且 \(\|Z^*e_i\|\le\|Z\|\)，取二者的几何平均即可。最后将各列与 \(f_k\) 配对，按 PC43、Bessel 和 Cauchy 展开两个因子，得 PC44。

现在按中心间距 \(t\) 写 \(Z_{jk}[t]=Z_{jk}(t-s)\)，只取 \(s\le t\le1-s\)。相减使未知的 \(F\) 和交叉项全部消失，
\[
 \boxed{\quad
 \sum_{j\in J,\ k\in\widehat J,\ k\ne j}
 \left| Z_{jk}[t]- Z_{jk}[s]
       - { (t-s)(1-s-t)\over s^2} P_{jk,r}\right|
            \le C\sqrt\eta .
 \quad}\tag{PC46}
\]
这是一条定量的时间形状条件。PC43–46 对每个固定几何成立，取有限多个几何可同时删坏号。若只需平方表，不必把 \(F\) 当作能测得的量。

也能用一胞非负性给 \(F\) 设上端。对 \(k\ne j\)，
\[
  (\nu_j+\nu_k) F_{kj}\le\langle f_k,W_d f_j\rangle .
\]
保留 \(H_j,H_k\) 两项即可。因此 PC45 与 PC43 给
\[
         \big\|(F-T/4)_+\big\|_{\rm F}\le C\sqrt\eta .
 \tag{PC47}
\]
这是单侧界。两个接合胞可以把分歧票报成第三个号，不宜从逐点正性写成 \(F=T/4\)。由 \(F\ge0\)、PC47 也有 \(\|T_-\|_{\rm F}\le C\sqrt\eta\)。

当 \(m_A\le C_0 XL^2\ell\)，固定 \(\omega\) 足够小，PC16、17 和 PC40、43 给 \(\sum_{j\in J,k\in\widehat J,\ k\ne j} T_{kj}^2\gtrsim1\)。因此在 \(\eta\to0\) 的分支上，仅用这 64 个胞就有正比例的原号，其相对组的异号质量在原概率中是 \(X^{-2}\) 阶。下端用 PC46 在半周处取值，并用 \(Z_{jk}[s]\ge0\)。上端用 \(\Pr(B_0=j,B_{\rm opp}\ne j)\le C/X^2\)。由 PC25，它们在 \(c\to0\) 时也具有 PC28 的短名单。这里仍未给任意预定固定对手集合外的下端，那一条按 EC26–34 的几何使用。
