# 同一中墙上的两臂怎样付费

本页的结论同时适用于 [CF7](Transfer.md) 和轴向两根边都有短侧壁的方柱。先固定有限格与实际短侧壁 \(Z\)，下文所有 \(p\) 都给了这份记录。中央私变量 \(A\)，两端 \(B=(B_-,B_+)\)。半磁权如 CF7，臂开核 \(K_\sigma(A,B_\sigma)\)，\(\sigma=\pm\)。设
\[
    D(B)=\int K_-(A,B_-)K_+(A,B_+)\,dA ,\qquad
    p(A\mid B)=K_-K_+/D(B).
\]
各端底均为概率 Haar。外部 \(W(B)\) 已从这个条件分布中消掉，\(p_B\propto WD\) 仍用原外部。只在远处再钉一张整墙，一般不能截断两条臂从短侧壁外面绕行的通道。

## 1　任意两套臂分解

以任何方式写出
\[
 K_\sigma(A,B_\sigma)=\langle x_{\sigma,A},y_{\sigma,B_\sigma}\rangle,\qquad
 l_\sigma(A)=\|x_{\sigma,A}\|,\qquad
 r_\sigma(B_\sigma)=\|y_{\sigma,B_\sigma}\|.
\]
可用不同的实 Hilbert 空间，允许有符号分量。暂取有界正范数并有依格正下界。对实际两端只读一个量
\[
   e(B)=\log\frac{r_-(B_-)r_+(B_+)\int l_-l_+\,dA}{D(B)}
        \ \ge0 .                                                  \tag{CA1}
\]
以 \(q(A)=l_-l_+/\int l_-l_+\) 作参考，逐点 \(p(A\mid B)\le e^{e(B)}q(A)\)。因此
\[
 \begin{split}
 I(A:B\mid Z=z)+D_{\rm KL}(p_A\Vert q)&\le E_{p_B}e(B),\\
 E_p S^{[b]}(A:B\mid Z)&\le E_{p_B}\min\{b,e(B)\}+1.              \tag{CA2}
 \end{split}
\]
第一式用 KL 链式，第二式因 \(\log(q/p_A)\) 的正尾至多 \(e^{-v}\)，且交换不超过单份正截断。如有 \(n\) 对预列分解，可以先看 \(B\) 再选使 \(e\) 最小的一对，第二行右端另加 \(\log n\)。用等权平均的 \(q\) 即可。分解表和选择规则都可依赖 \(Z\)。

也可按分解把积分上端的余量写尽。令
\(d_\sigma=\log(l_\sigma(A)r_\sigma(B_\sigma)/K_\sigma(A,B_\sigma))\ge0\)，则逐点
\[
 i(A:B\mid Z)=e(B)-d_--d_++\log(q(A)/p_A(A)).                     \tag{CA3}
\]
在同一极限上若候选上端过大，检验这三项可确定是两臂的向量三角界过松，还是参考中墙边缘失配。不能将它们当成三份独立读数。

## 2　实得端点加权的两只谱

取 \(h=h(A)>0\)，有依格上下界，允许依赖 \(Z\)。把负臂乘 \(h\)，正臂除 \(h\)，分别按列归一，
\[
 n_\sigma(y)^2=\int(h^{-\sigma}K_\sigma)(A,y)^2\,dA,\qquad
 k_\sigma(A,y)=h^{-\sigma}K_\sigma(A,y)/n_\sigma(y),\qquad
 a_h(B)=\int k_-(A,B_-)k_+(A,B_+)\,dA .
\]
两张单臂平方律 \(q_{\sigma,y}=k_\sigma(\cdot,y)^2\) 对同一中墙。用**真实**单端边缘 \(p_{B_\sigma}\) 作列底。记
\[
 N_\sigma=\|k_\sigma:L^2(p_{B_\sigma})\longrightarrow L^2(dA)\|_1,
 \qquad \|k_\sigma\|_{\rm HS}=1,\qquad
 d_h(B)=-\log a_h(B).
\]
\(N_\sigma\) 是迹范数。若该臂至少两步，真核可切成两个 HS 因子，故有限，列归一和换底不破坏有限性。下列两个上端都无需 CF13 的最坏密度比。
\[
 \boxed{\quad
 \begin{split}
 I(A:B\mid Z=z)&\le \log(N_-N_+)+E_{p_B}d_h,\\
 E_p S^{[b]}&\le
   E_{p_B}\min\{b,\log(N_-N_+)+d_h(B)\}+2.
 \end{split}\quad}                                                \tag{CA4}
\]
有限格上的 \(d_h\) **正是**中墙后验到两套平方律的平均 KL。具体地，任一概率密度 \(v\) 满足
\[
 \tfrac12\sum_\sigma D_{\rm KL}(v\Vert q_{\sigma,B_\sigma})
       =d_h(B)+D_{\rm KL}(v\Vert p(\cdot\mid B)).                  \tag{CA5}
\]
因平方根相乘后两只 \(h\) 抵消。不能在 \(B\) 揭晓后自由选取 \(h\)，否则可强行令 \(a_h=1\)。

**证明。** 对 \(k_\sigma\) 作奇异分解，把每个奇异值平方根各给一端，向量记作 \(x_{\sigma,A},y_{\sigma,B_\sigma}\)。两端平方范数积分均为 \(N_\sigma\)。分解在相应乘积底下几乎处处成立，有限格上的真律绝对连续。CA1–3 只需向量范数几乎处处有限、不为零且相应一阶矩有限。此处有依格下界，例如 \(k_\sigma\) 有正下界，另一端范数的平方可积。无需逐点收敛于异常端点。还原 \(K_\sigma\) 时行乘子互消，列乘子之积除 \(D\) 给 \(1/a_h\)，于是
\[
 e(B)\le \log (N_-N_+)+d_h(B)+
             \tfrac12\sum_\sigma\log(\|y_{\sigma,B_\sigma}\|^2/N_\sigma).
\]
最后两项各自对数内变量的均值为一。取均值并用 Jensen，或只对两条正尾积分，得到 CA4。若不丢弃行范数间的亲和度和 Jensen 差，第一行另可直接扣去
\[
 -\log\int\frac{\|x_{-,A}\|\|x_{+,A}\|}{\sqrt{N_-N_+}}\,dA
   +\tfrac12\sum_\sigma D_{\rm KL}\left(p_{B_\sigma}\middle\|
        \frac{\|y_{\sigma,\cdot}\|^2}{N_\sigma}p_{B_\sigma}\right)
   +D_{\rm KL}(p_A\Vert q).
\]
\(q\) 用上述分解在 CA2 的行底。奇异值、列向量范数与行向量范数平方作为各自 Gram 算子正平方根的迹或对角测度，随 \(Z\) 可测。也可固定可数基压缩 Gram 算子，以递增有限秩迹与正谱函数逼近求出对角测度。

## 3　列亲和度的最小值和剩余量

在本节优化的是 \(E d_h\)，不同时优化奇异值。令 \(\nu_\sigma=p_{B_\sigma}\)。对每个真侧壁有
\[
 \begin{split}
 E d_h
 =\tfrac12\sum_{\sigma=\pm}\big[
 I(A:B_{-\sigma}\mid B_\sigma,Z=z)
   + E_{\nu_\sigma}D_{\rm KL}(p(A\mid B_\sigma)\Vert q_{\sigma,B_\sigma})
 \big] .                                                         \tag{CA6}
 \end{split}
\]
取 CA5 中的 \(v=p(\cdot\mid B)\)，先按各自一端条件平均，链式即得。两只 KL 使用单臂平方律与**真实单端后验**。若另一根独自补足很多信息，直接用 CA4 仍会付出这份损失。

令 \(g=\log h^2\)，\(L_\sigma=K_\sigma^2\)，
\[
 u_\sigma(g)(a)=\int
   \frac{L_\sigma(a,y)}
   {\int e^{-\sigma g(x)}L_\sigma(x,y)\,dx}\,d\nu_\sigma(y).
\]
最小值由唯一模常数的 \(g_*\) 取到。其条件为
\[
 e^g u_-(g)=e^{-g}u_+(g),\qquad
 g=\tfrac12(\log u_+(g)-\log u_-(g)).                             \tag{CA7}
\]
这是两套单臂平方律按各自真端边缘平均后中墙一致。左式两边均是归一密度。只需求解一张中墙的函数。

**有限格证明。** 右端给出连续函数空间模常数上的自映射，取振幅范数。若 \(m_0\le L_\sigma\le M_0\) 同时成立且 \(m_0>0\)，每个 \(q_{\sigma,y}\) 都有公共部分
\((m_0/M_0)e^{-\sigma g}/\int e^{-\sigma g}\)。右端沿方向 \(v\) 的导数是两组 \(\int v q_{\sigma,y}\) 各按依赖 \(a\) 的概率配重后的均值。每组的振幅均至多 \((1-m_0/M_0)\operatorname{osc}v\)。沿两函数间线段积分，得严格压缩，故迭代模常数收敛。\(E d_h\) 关于 \(g\) 凸，一阶条件正是左式。更精确，记 \(h_*=\exp(g_*/2)\)，
\[
 E d_h-E d_{h_*}
   =\tfrac12\sum_\sigma E_{\nu_\sigma}
                 D_{\rm KL}(q_{\sigma,y}^{h_*}\Vert q_{\sigma,y}^h).
                                                                  \tag{CA8}
\]
展开归一比，由 CA7 抵消两项势函数即得。压缩速率允许在细化中趋于一，没有算法成本一致性结论。

## 4　单靠两只谱仍有反例

以下取计数底。各端和中墙的字母均为 \((i,s)\)，\(1\le i\le n,\ s=\pm1\)。两臂用同一个对称核 \(K\)，置 \(\epsilon=n^{-5}\)，取
\[
 K((i,s),(j,t))
 ={\bf1}_{s=t}+(1-\epsilon){\bf1}_{i=j}
     +\epsilon{\bf1}_{s\ne t}+\epsilon{\bf1}_{(i,s)=(j,t)} .
\]
核逐点严格正且正定。头尾中间两态坐标的核可写成对角 \(1\)、非对角 \(\epsilon\) 的二阶阵张量全一阵，另加 \((1-\epsilon)I_n\) 张量全一二阶阵与 \(\epsilon I\)。用 \(W(x,y)=1\) 当 \(x=(i,s),y=(i,-s)\)，其余取 \(n^{-8}\)。这个外部积分只是正权，没有假设它作矩阵也半正定。两端均匀。CA7 的最优 \(h=1\)，因两核两边缘完全相同。

各列平方和 \(c_n=n+4+(n-1)\epsilon^2\)。两只 \(N_\sigma=4n/\sqrt{2nc_n}<3\)，直接用正定核的迹。两个匹配端的内积 \(D=4+2(n-1)\epsilon\)，未匹配的总概率至多 \(2n c_n n^{-8}/4=O(n^{-6})\)。匹配时中墙的第一坐标为相同 \(i\)，例外率 \(O(n^{-4})\)。给两端后中墙的符号在匹配时仍均匀。于是
\[
 I(A:B)=\log n+o(1),\qquad
 \inf_h E d_h=\log(n/4)+o(1).                                    \tag{CA9}
\]
第二式中未匹配端至多付 \(O(\log n)\)，因正核各元均至少 \(\epsilon\)。第一式由两侧熵差或 Fano 直接得到。每个固定的匹配样本能取到 \(d_h=0\)，但 CA9 说明不可以按两端私值选不同的 \(h\)。两臂谱本身在最优配平时都很小，仍然不能从 CA4 中删去亲和度一项。

另有连外部也正定的例子。取 \(n\times n\) 字母格，负臂核为同行指示、正臂为同列指示，各加 \(\epsilon(I+\mathbf1\mathbf1^\top)\)。取 \(W=I+n^{-10}\mathbf1\mathbf1^\top\)。由置换对称两端边缘均匀，由两侧行列范数和相等仍有 \(h_*=1\)。各列平方和 \(n+O(n\epsilon)\)，对角端的内积 \(1+O(n\epsilon)\)。同样计算给出
\[
     I(A:B)=2\log n+o(1),\quad
     \log(N_-N_+)=\log n+o(1),\quad E d_{h_*}=\log n+o(1).         \tag{CA10}
\]
这时 CA4 两项都必需，常数同时达到。反例只针对分解与压缩，不给四维 Wilson 的反例。
