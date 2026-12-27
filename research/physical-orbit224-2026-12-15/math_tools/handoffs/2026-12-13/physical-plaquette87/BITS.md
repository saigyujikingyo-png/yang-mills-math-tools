# 普通双倍圆上逐位出现的非负协方差

沿用 [COINCIDENCE (57)](COINCIDENCE.md) 的两张对径片 \(X,Y\)，时间总长 \(2n\)。给每张片一串有限的二进制读数。可以确定性地编码，也可以在给定原场后独立地用随机数。分别在两片上运行同一读法。首 \(i\) 位字码记为 \(h\)，两片都读到它的概率为 \(q_i(h,h)\)，只限非零项。写
\[
          W^{(i)}=\sum_h\sqrt{q_i(h,h)},\qquad
          \omega_i(h)=\sqrt{q_i(h,h)}/W^{(i)} .
\]
在零位时 \(W^{(0)}=1\)，末位 \(J\) 时 \(W^{(J)}=W_2\)。记 \(E_h\) 为在**原双倍圆**上给定两片的首 \(i\) 位同为 \(h\) 后的条件期望。新位允许依赖 \(h\)，两片各用相同规则。

## 1　确定性量化，逐个二进制划分

令新位为 \(\pm1\)，条件均值 \(a_h\)，两片新位的条件协方差 \(c_h\)。有
\[
  0\le c_h\le1-a_h^2,\qquad
  \Pr_h\{+,+\}=\frac{(1+a_h)^2+c_h}{4},\quad
  \Pr_h\{-,-\}=\frac{(1-a_h)^2+c_h}{4}.
\]
上下两位的 \(2\times2\) 条件概率表是 Gram 表。事实上两片各读到 \(h\sigma,h\tau\) 的联合权与 \(\operatorname{Tr}(A_{h\sigma} A_{h\tau})\) 成比例。故表的行列式非负，也就是 \(c_h\ge0\)。同一个理由对任意同名的实标量给非负条件协方差。这里条件是**两边同一前缀**，不能换成任意不同的前缀或仅给一边。

置
\[
 d(a,c)=\tfrac12\big(\sqrt{(1+a)^2+c}+\sqrt{(1-a)^2+c}\big)-1 ,
 \qquad r(a,c)=\frac{c}{1-|a|+\sqrt c},
\]
分母为零取值零。于是
\[
 \begin{split}
   \log W_2&=\sum_{i=0}^{J-1}
                    \log(1+E_{\omega_i}d(a_h,c_h)),\\
  \tfrac16\sum_{i=0}^{J-1}E_{\omega_i}r(a_h,c_h)
          &\le\log W_2\le
                  \sum_{i=0}^{J-1}E_{\omega_i}r(a_h,c_h).         \tag{63}
 \end{split}
\]
第一行由两种新位同码概率分别开平方相加，再除 \(W^{(i)}\) 得到。为证第二行，对 \(c>0\) 有
\[
   d(a,c)=\frac c2\sum_{\sigma=\pm1}
        \frac1{\sqrt{(1+\sigma a)^2+c}+1+\sigma a}.
\]
较小的分母介于 \(1-|a|+\sqrt c\) 与它的两倍之间，故 \(r/4\le d\le r\)。又由条件表的两对角之和至多一，得 \(d\le\sqrt2-1<1/2\)，所以对每次对数用 \(2x/3\le\log(1+x)\le x\) 即可。所有取整和编码次序都可以固定。每个标量只用 \(O_G(\log n)\) 位的确定性方案享有原 (57) 的误差。

## 2　直接取实 Wilson 闭路之间的协方差

若希望每步的协方差只涉及一个原实迹 \(f\in[-1,1]\)，令新位在各自片上以概率
\[
             \Pr\{\sigma\mid X,h\}
                      =\tfrac12(1+\sigma f(X)/2)
\]
独立生成。设
\[
       m_h=E_h f(X),\qquad
       C_h=E_h[f(X)f(Y)]-m_h^2 .
\]
由同一 Gram 论证 \(0\le C_h\le1-m_h^2\)。公式 (63) 第一行取
\(a_h=m_h/2,\ c_h=C_h/4\)。有
\[
 \boxed{\quad
   \tfrac1{15}\sum_i E_{\omega_i} C_h
          \le\log W_2\le \tfrac14\sum_i E_{\omega_i} C_h .
 \quad}                                                            \tag{64}
\]
因为此时两个有理化分母均在 \([1,3]\)，故 \(C_h/12\le d\le C_h/4\)，再用 \(4x/5\le\log(1+x)\le x\) 于 \(x\le1/4\)。各个原实迹固定重复 \(J_0=\lceil n^{2E+100}\rceil\) 次，用各自符号均值的两倍估计它。每项方差至多 \(4/J_0\)，总项数至多 \(C_G V^2\)，Chebyshev 及并集给全部误差在 \(\epsilon/2\) 内的失败概率 \(\le C_G n^{-64}\)，所以 (57) 仍适用。重复次数只为给出一条确定方案，可以很大。

(64) 的每项在实际未改动双倍圆上定义，不需一张裸层核的谱分解。把 \(\omega_i\) 改为给定两片恰好同码以后的自然字码律会把根号丢掉，通常改变右端。仅抽中几种常见的字码而不付剩余质量也不能给上端。

## 3　用一张普通短圆选前缀，正项减一个相对熵

仍用第 2 节的有噪二进制读法。令 \(p_i(h)\) 为**普通短圆**上的前缀概率，\(z_h=E_{n,L}[f(X)\mid h]\)。对 \(b\in[-1,1]\) 写
\(\pi_b(\sigma)=(1+\sigma b/2)/2\)。设
\[
 \begin{split}
 \mathcal L_i &=\sum_h p_i(h)\log\frac{\sqrt{q_i(h,h)}}{p_i(h)},\\
 B_h &=\frac12\sum_{\sigma=\pm1}\pi_{z_h}(\sigma)
        \log\!\left(1+\frac{C_h}{4(1+\sigma m_h/2)^2}\right).
 \end{split}
\]
由两种条件概率的链式法则，
\[
   \mathcal L_{i+1}-\mathcal L_i
      =E_{p_i}\{B_h-D_{\rm KL}(\pi_{z_h}\Vert\pi_{m_h})\},\qquad
     C_h/18\le B_h\le C_h/2 .                                     \tag{65}
\]
下端用 \(\log(1+x)\ge x/(1+x)\) 及
\((1+\sigma m_h/2)^2+C_h/4\le 9/4\)。上端用 \(\log(1+x)\le x\)。由 (58)、(59) 末端有
\[
 0\le\log W_2-\mathcal L_J=D_{\rm KL}(p_J\Vert\omega_J),\qquad
 0\le D_2-\mathcal L_J=\sum_h p_J(h)(-\log\alpha_h)\le r_n .
\]
从 \(\mathcal L_0=0\) 求和，直接得到不需 \(\omega_i\) 的充分上端
\[
               D_2(n,L)\le r_n+\tfrac12\sum_i E_{p_i} C_h .      \tag{66}
\]
(65) 的逐步增加量没有预设符号。保留相对熵项还给一条有符号的精确恢复途径，末端损失同 (57)。这可和连续高斯的 [ELECTRIC (8)](ELECTRIC.md) 比较。两种正上端的真实三维总和估计均待支付。
