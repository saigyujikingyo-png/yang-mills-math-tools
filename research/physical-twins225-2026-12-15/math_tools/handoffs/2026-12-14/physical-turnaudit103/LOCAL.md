# 有限区间内的纯度与压强

这个引理只用 [第 102 轮证书](../physical-affine102/PROOF.md)、[补点](../physical-coldpose102/README.md) 和原来的严格初值接口。沿用 [GRID](GRID.md) 的 \(Q_n,A_n,B_n,\ell_n=A_n+B_n\)，特别地 \(B_n\) 为压力证书的正组合，和 [ONE](ONE.md) 的短圆累计费用分开。记 \(f_n(\mathbf z)=\log Z(u_n\mathbf z)\)，\(y_n=\log L_n(1)\)。

**引理。** 存在绝对的 \(\delta_0>0,\ C<\infty\)。在一条有限整数区间 \([a,b]\) 上，若有某个固定正整数 \(m\) 使
\[
             |y_n-\log m|+A_n\le\delta_0/m ,
             \qquad a\le n\le b,                                    \tag{29}
\]
那么没有严格初值时 \(b-a+1\le C(1+\log m)\)。对区间外的纯度或 \(A_n\) 不加假设。

## 1　末层的贡献只依赖本段

令 \(L=1+\log m,\ v=\delta_0/m\le1,\ I=[a+5,b]\)。固定短区间可增大最终常数直接覆盖。按 [GRID §2](GRID.md) 的压强比较，对 \(j\in I\) 有
\[
               F_j+|Q_j|\le C L .
\]
确实 \(F_j\le C y_{j-5}\) 且 \(Q_j\) 中所有有限轴均至少为 \(u_j\)。

在 \(a+12\le n\le b-12\) 令
\[
 \epsilon_n=\sup_{\mathbf z\in[1,4]^4}|f_n(\mathbf z)-Q_n|.
\]
按 [GRID §1](GRID.md) 的有限插值及第 102 轮 (12)–(13)，有
\[
  |y_n-Q_n|+\epsilon_n\le C_0\left[
       \sum_{i=n-7}^{b-1}2^{n-i}\ell_i+2^{n-b}L\right].              \tag{30}
\]
这里具体取插值最末层 \(l=b-4\)，终端费用只用 \(F_l\)。所有基础网格使用 \(n-2,\ldots,n+6\) 且 \(n+6<l\)，基础曲率最多到 \(l-1\)，其闭包最多调用 \(l+2=b-2\) 的 \(\ell_i\)。左端最小下标为 \(n-7\ge a+5\)。三步补点只用 \(n-6,\ldots,n+6\)。实块继续用该卷的凸插值。故 (30) 的常数不依赖区间外的压力值。

## 2　从两端向内的定量估计

对 \(j\in I\) 置 \(d_j=\min(j-a-5,b-j)\)，取一个稍后固定的 \(\theta\in[3/4,1)\)，令
\[
              W_j=v+L\theta^{d_j},\qquad
              R=\max_{j\in I}\frac{|Q_j-\log m|}{W_j}.
\]
有 \(W_i\le\theta^{-|i-j|}W_j\)。下证 \(R\) 一致有界。

固定整数 \(K\ge24\)，在达到最大比的点 \(j\)，若 \(d_j\le K+20\)，则
\(R\le C\theta^{-K-20}\)。否则考虑以下两种取法。
\[
 \begin{array}{c|c|c}
        &c& n=c+7\\\hline
 Q_j\ge\log m&j-K&j-K+7\\
 Q_j<\log m&j&j+7
 \end{array}
\]
两者均满足 (30) 的范围。由 \(Q_{i+1}=Q_i+A_i-B_i\) 和 \(0\le A_i\le v\)，高点时 \(Q_j\le Q_n+Kv\)，低点时 \(Q_j\ge Q_n-7v\)。故
\[
              R W_j\le (K+1)v+|y_n-Q_n| .
\]
在前 \(K\) 项，两种取法均有
\[
 \sum_{i=c}^{c+K-1}\ell_i
  =2\sum_{i=c}^{c+K-1}A_i+Q_c-Q_{c+K}
  \le 2Kv+(\theta^{-K}-1)R W_j .
\]
这里高点扣掉 \(Q_j=\log m+R W_j\)，低点保留 \(Q_j=\log m-R W_j\)，因此小因子为 \(\theta^{-K}-1\)。这 \(K\) 项在 (30) 中的权至多 \(2^7\)。

余项 \(i=c+K+s,\ s\ge0,\ i\le b-1\)，有
\[
 \ell_i=2A_i+Q_i-Q_{i+1}
        \le 2v+2R\theta^{-K-s-1}W_j .
\]
相应权 \(2^{7-K-s}\)。又 \(2^{n-b}L\le2^7 W_j\)。把这些估计代入 (30)，除以 \(W_j\)，得到
\[
 R\le C_K+
  2^7 C_0\left[\theta^{-K}-1+
    \frac{2^{1-K}\theta^{-K-1}}{1-1/(2\theta)}\right]R .             \tag{31}
\]
先在 \(\theta=1\) 选定 \(K\)，使 \(R\) 的系数小于 \(1/4\)，再由连续性取固定 \(\theta<1\) 使该系数仍小于 \(1/2\)。故所需 \(R\le C\)，没有把峰位先假定在远离端点的地方。

## 3　恢复连续合格串

现在 \(\ell_i\le 2v+C(W_i+W_{i+1})\)。在 (30) 中用 \(W_i\le\theta^{-|i-n|} W_n\)，向前只有七项，向后因 \(2\theta>1\) 可求和，末层项也至多 \(W_n\)。因此在该范围
\[
            |Q_n-\log m|+\epsilon_n\le C_1(v+L\theta^{d_n}).
\]
先选 \(\delta_0\) 充分小，再从两端各去掉 \(C_2L\) 个点，剩余的各点都满足
\(Q_n\le L,\ \epsilon_n\le\eta e^{-L}\)。这里 \(\eta\) 是 [第 102 轮 §4](../physical-affine102/PROOF.md) 的固定门槛，因为 \(e^{-L}=1/(em)\)，并可使 \(L\theta^{C_2L}\le \eta e^{-L}/(2C_1)\)。若已删完整段，引理立即成立。否则没有严格初值时，所余连续串长至多 \(C_3(1+L)\)。加回两端即得断言。
