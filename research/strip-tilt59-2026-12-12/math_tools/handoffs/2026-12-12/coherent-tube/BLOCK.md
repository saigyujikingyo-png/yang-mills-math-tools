# 多层共同传播，保留真实末端的四分之一常数

沿用[第 53 轮的原格、切口及预测](../seam-order/NECESSITY.md)。两道切口向外以一格一步扩张。可取 \(b=\lceil\beta\rceil\)，也允许任何 \(b\to\infty,\ ba\to0\) 的预设整数日程，此时用 [TUBES (5)](TUBES.md)。分成不交的 \(b\) 步块，丢弃最末不足 \(b\) 步的部分。下文的 \(j=0,\ldots,b\) 从各块起点重新计时。估计对任意给定紧矩阵群有效。

## 1　每个块的精确比较

取真实有界中心化源 \(U\)，位于块的第一对切口之内。给定第 \(j\) 对内片 \(X_j\)，写
\[
 f_j=E[U\mid X_j],\quad C_j=\|f_j\|_2^2 .
\]
这些条件期望是反向鞅在各个切口上的值。严格地说，取两切口所夹外弧连同边界片的递减信息，局部条件独立令该大信息的预测只依赖 \(X_j\)。所以 \(E[f_i\mid X_j]=f_j\) 对 \(i\le j\) 成立。令 \(Y_j\) 是下一片沿时间键运到本片的链接表，\(w_j=X_j+Y_j\)。各步用独立标准高斯
\[
 G_j=\sqrt\beta\, w_j+\xi_j,\qquad
 H_j=E[f_j\mid G_j],\qquad h_j=E_{\xi_j}H_j .
\]
其中 \(H_j\) 表示 \(G_j\) 的函数，\(h_j\) 是将该函数在 \(\sqrt\beta w_j\) 处作高斯平滑的结果。固定时间规后，给定 \(G_j\) 时内外片独立。反变换回原场时 \(H_j\) 取共同框架下不变的版本，\(f_{j+1}(Y_j)=f_{j+1}(X_{j+1})\)。

令 \(T_j=\|H_j\|_2^2\)。由条件独立
\[
 E[h_j\mid X_{j+1}]=f_{j+1},\quad
 \langle h_j,f_j\rangle=T_j,\quad C_{j+1}\le T_j\le C_j.
\]
于是对 \(F=b^{-1}\sum_{j=0}^{b-1}h_j\)，有
\[
 E[F\mid X_b]=f_b,\quad
 \|F\|_2^2\ge C_b,\quad
 E|H_j-f_b|^2=T_j-C_b,\quad
 {1\over b}\sum_j\|h_j-f_b\|_2^2\le C_0-C_b.                         \tag{1}
\]
这里后续切口的条件信息可对给定第 \(j+1\) 对片后的原外弧继续取条件期望，因为 \(H_j\) 的辅助噪声在整个原场外独立。

将 \(h_j\) 在原概率空间投到正交的 \(f_{j+1}\)、\(f_j-f_{j+1}\) 上。若 \(C_j>C_{j+1}\)，有
\[
 D_j:=E\operatorname{Var}_{\xi_j}H_j
       =T_j-\|h_j\|_2^2
    \le (T_j-C_{j+1})-
          {(T_j-C_{j+1})^2\over C_j-C_{j+1}}
    \le (C_j-C_{j+1})/4.                                            \tag{2}
\]
若两数相等，则 \(D_j=0\)。此处和下文允许 \(C_{j+1}=0\)。从而
\[
               {1\over b}\sum_j D_j\le {C_0-C_b\over4b}.             \tag{3}
\]
逐点的一阶 Hermite 不等式是
\[
       \beta^{-1}\sum_{\sigma,e}|\partial_{\sigma,e}h_j|^2
            \le \operatorname{Var}_{\xi_j}H_j .
                                                                         \tag{4}
\]
右端在原场上至多 \(\|U\|_\infty^2\)。归一化对每个 \(G_j\) 的独立实正交坐标，不能引入额外的表示维数因子。

## 2　共同转动与可调的方向

固定列 \((\sigma,e)\)。将这 \(b+1\) 张片的时间键定为一，按同一套框架读取该列的 \(X_0,\ldots,X_b\)。这里只固定时间方向的一组不闭合路径。方向 \(A\) 是 Lie 代数中单位向量，采用归一 Frobenius 内积。共同变化 \(X_{i,e}\mapsto e^{tA}X_{i,e}\)，时间键及其他空间链接不动。单步 \(j\) 的输入变化为
\(Aw_{j,e}\)，范数至多 2。这个界由
\(\|A X_{i,e}\|=\|A\|\)
和三角不等式给出。记各片的左旋梯度为 \(\nabla_{i,\sigma,e}\)。对于复值函数，取实部和虚部导数的平方和。

两个不同的平方量为
\[
 \begin{split}
 E_{\rm same}(F)&={1\over4\beta} E\sum_{\sigma,e}
           \left|\sum_{i=0}^b\nabla_{i,\sigma,e}F\right|^2,\\
 E_{\rm abs}(F)&={1\over4\beta} E\sum_{\sigma,e}
           \left(\sum_{i=0}^b|\nabla_{i,\sigma,e}F|\right)^2 .
 \end{split}
\]
对第二式可以在每层按实际梯度选择不同方向。第一个量要求同一列在时间上同向，取两个实分量的范数。共同框架的变化只给同一个伴随旋转。由每个 \(h_j\) 只出现于两层及 (3)–(4)，
\[
       E_{\rm same}(F)\le E_{\rm abs}(F)
              \le {1\over b}\sum_j D_j\le {C_0-C_b\over4b}.          \tag{5}
\]
证明中先在每列用三角不等式把端点贡献合计为
\(2b^{-1}\sum_j|\partial_{\sigma,e} h_j|\)，再用 Cauchy。也可把绝对值和平方换成 \(b\sum_{i=0}^b|\nabla_{i,\sigma,e} F|^2\)，由每层只有两个相邻项得同一上界，但不能再用下节的稀疏损失结论。

## 3　坏层的梯度与全体梯度

取[短管事件](TUBES.md)中的 \(r,\delta\)，使 \(\phi\to0\)。令 \(\mathcal G_{i,\sigma,e}\) 表示接触第 \(i\) 片的块内相邻小盒作用全部不超过 \(\delta\)。分别在两个式子的时间和中只取 \(\mathcal G_{i,\sigma,e}\) 成立的项，记为 \(E_{\rm same}^\circ,E_{\rm abs}^\circ\)。指示函数只选择才算好的**导数**，不对指示函数求导。式 (5) 仍直接成立，两个受限量之间的次序也不变。更强地，对两种量均有
\[
 \left|\sqrt{E_\bullet(F)}-\sqrt{E_\bullet^\circ(F)}\right|
       \le\sqrt{3\phi\,{C_0-C_b\over4b}+
                            \|U\|_\infty^2 o_R(a^p)} .                \tag{6}
\]
因为删去第 \(i\) 片时，相关的第 \(j\) 对片至多距一个坏小盒一个时阶。用 [TUBES (4)](TUBES.md) 及 (4) 就得到所删部分的模长和平方上界。最后在全体列和场上用 Hilbert 空间逆三角。更直接的 \(E^\circ\) 上界甚至不需要稀疏性。式 (6) 表明在 \(C_0-C_b=O_R(ba)\) 的真实块上，**归一到 \(a\) 的两种时间和平方，删前删后之差都趋于零**。这里先固定 \(p>1\)，再取细化。没有对 \(E_{\rm same}\) 与 \(E_{\rm abs}\) 之间的差作小量假设。

## 4　一个避免除以小范数的版本

令 \(T_L\) 是复平面闭圆盘半径 \(L\) 的投影。将 \(H_j\) 全部替成 \(T_L H_j-E T_L H_j\)，相应改为 \(\widetilde h_j,\widetilde F\)。对 \(f_b\) 作同样的截断中心化得到 \(g_b\)。逐个独立噪声用半差平方，因投影非扩张，式 (2) 的最右端、(3)、(5)、(6) 的右端保持不变，式 (6) 中逐场成本还可用 \(L^2\) 取代 \(\|U\|_\infty^2\)。由 (1) 和中心化不增二范数，
\[
 \|\widetilde h_j-g_b\|_2^2\le T_j-C_b,\qquad
 \|\widetilde F\|_2\ge\sqrt{C_b}-\|f_b-T_Lf_b\|_2-\sqrt{C_0-C_b}.      \tag{7}
\]
不要求截断后的预测等于同一个传递算子的输出。若 \(C_b=1,\ C_0-C_b=O(ba)\)，只需在末端把一次截断误差控制到很小，就能在整个时间管使用这些界。
