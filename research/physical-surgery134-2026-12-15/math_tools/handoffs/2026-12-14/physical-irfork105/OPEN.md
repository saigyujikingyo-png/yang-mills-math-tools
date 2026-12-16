# 原有限圆上任意非负近真空试函数的路径亲和度

这是 [ALL](ALL.md) 所需的算子步骤。沿 [GAP](GAP.md)，\(L=2d\)，\(T\) 是首根归一的原转移，\(K=T^d\)，
\(A=\operatorname{Tr}K,\ B=\operatorname{Tr}K^2\)。以下先只用实对称、逐点正、半正定及紧性，不用特定作用。沿用 [SMALL §1](../../2026-12-13/physical-renorm91/SMALL.md) 的原路径分解，含内部时间边。

## 1　两个开链的比较

设 \(u\ge0\)，\(\|u\|_2=1\)，
\(\langle u,(I-K)u\rangle\le\delta=o(1)\)。取 \(0<a<d/2\) 为整数步，\(a(1+\log A)/d=o(1)\)。以 \(W_a(dw\mid x)\) 表示从 \(x\) 出发的路径权，其末端边缘为 \(T^a(x,x')\,dx'\)。把起点 \(dx\) 也并入时记 \(W_a(dw)\)。写
\[
    d\mu_u(w)=u(x)W_a(dw)u(x'),\qquad
    z_s=\langle u,T^su\rangle.
\]
对 \(0\le s\le 2d\)，有 \(1-2\delta\le z_s\le1\) 且
\(\|T^s u-u\|_2\le\sqrt{2\delta}\)，直接由谱定理。以 \(u\) 作两端的长 \(s\) 开链除以 \(z_s\) 后记 \(\mathbb Q_s\)。其中任一长 \(r\) 子段的边缘与 \(\mathbb Q_r\) 的总变差至多 \(C\sqrt\delta\)，因为两端只需分别把 \(u\) 换为 \(T^j u\)，逐端用 \(L^2\) 收缩即得。

取两段 \(w=(x,\ldots,x')\)、\(v=(y,\ldots,y')\) 以同一方向沿圆排列，起点相距 \(d\)。实际周期联合律为
\[
       dP(w,v)=B^{-1}W_a(dw)W_a(dv)
                           T^{d-a}(x',y)T^{d-a}(y',x).
\]
则
\[
        \boxed{\quad
         \sqrt B\int\sqrt{dP\,d(\mu_u\otimes\mu_u)}
                               \ \ge\ 1-o(1).
               \quad}                                              \tag{57}
\]
左侧的积分在任一共同支配测度下理解。特别是误差在乘 \(\sqrt B\) **以后**趋零，允许 \(B\) 发散。

证明时令 \(P_1\) 为 \(\mathbb Q_{d+a}\) 的首尾长 \(a\) 两段，其密度为
\[
 dP_1=z_{d+a}^{-1}u(x)W_a(dw)T^{d-a}(x',y)W_a(dv)u(y').
\]
\(P_2\) 交换 \(w,v\)。直接相乘，(57) 左侧为 \(z_{d+a}\int\sqrt{dP_1 dP_2}\)。只需证 \(P_1,P_2\) 总变差 \(o(1)\)。

令 \(X_j\) 为 \(\mathbb Q_{2d}\) 的片链，\(b=\lfloor d/(2a)\rfloor\)。它是可不平稳的 Markov 链。若两片相距 \(s\ge d/2\)，联合密度为
\(\alpha(x)T^s(x,y)\beta(y)/z_{2d}\)，其中 \(\alpha,\beta\) 为 \(u\) 的相应转移，\(L^2\) 范数至多一。以归一后的 \(\alpha^2,\beta^2\) 作积参考，用散度的二阶矩上端，有
\[
 I(X_i:X_{i+s})\le
      \log\left(\operatorname{Tr}T^{2s}/z_{2d}^2\right)
                      \le \log A+O(\delta).
\]
若某个权在一集合为零，二阶矩积分只在其正支集上计算，仍有同一上端。由 Markov 性和条件数据处理，
\[
 \begin{split}
 \sum_{j=1}^b I(X_{ja}:X_{d+(j-1)a}\mid X_{(j-1)a})
 &\le \sum_{j=1}^b I(X_{ja}:X_d\mid X_{(j-1)a})\\
 &= I(X_{ba}:X_d)-I(X_0:X_d)\le\log A+O(\delta).
 \end{split}
\]
故某个 \(j\) 对应的三片 \(x,x',y\) 在给定第一片后，两余片与其条件积的平均总变差为 \(o(1)\)。该结论可移到 \(\mathbb Q_d\) 的 \(0,a,d\) 三片上，因子段总变差 \(O(\sqrt\delta)\)。具体说，联合律变动 \(t\) 时，保留同一起点的两个条件边缘再取积，所得律变动至多 \(5t\)。这是逐个替换起点及两条件律并用两端边缘的总变差上端得到的。

在给定 \(x,x'\) 后用同一桥核补回首段内部。记
\[
  D_x(dw)=W_a(dw\mid x)\,u(x')/(T^a u)(x).
\]
这是 \(\mathbb Q_a\) 的给定起点条件律。由首段边缘与 \(\mathbb Q_a\) 的总变差上端，可将上一步的首段条件律换成 \(D_x\)，仍只损失 \(O(\sqrt\delta)\) 的平均费用。把 \(\mathbb Q_d\) 换为 \(\mathbb Q_{d+a}\) 的前 \(d\) 步也只付相同费用，最后一段给定 \(y\) 的条件律恰为 \(D_y\)。所以 \(P_1\) 与
\[
        z_d^{-1}u(x)T^d(x,y)u(y)\,dx\,dy\,D_x(dw)D_y(dv)
\]
的总变差趋零。该式交换两段不变，对 \(P_2\) 同样成立，由亲和度不小于重合质量证毕。

## 2　把观测上的范数损失转回原片

两段各自独立读同一观测，允许本侧随机数。观测在 \(P\) 下的联合密度逐点平方根记 \(H_{\rm obs}\)，相对同一参考测度。设观测空间分为 \(V,N\)，满足
\[
            \sqrt B\|1_N H_{\rm obs}1_N\|_{\rm op}
                                           \le1-c_*,\qquad c_*>0 . \tag{58}
\]
在每段内标同一位置的真实原片 \(X_*\)。设实际原片集合 \(D_u\) 有
\(\|1_{D_u^c}u\|_2\le\lambda\)，且
\(\sqrt B(\lambda+\sqrt\delta)=o(1)\)。则对充分大参数，
\[
          \boxed{\quad P(X_*\in D_u,\ \text{本段观测在 }V)
                             \ \ge\ c_*^2/(8B).\quad}             \tag{59}
\]
证明是把 (57) 的亲和度按三种情形上估，附加随机数取两律共同的同一核，故亲和度不变。

* 两观测均在 \(N\) 时，逐观测值用 Cauchy，等于将路径投影到观测后作上估。两端新试函数是 \(\mu_u\) 的观测边缘密度平方根，范数至多一，所得上端为 \((1-c_*)/\sqrt B\)。
* 至少一端观测落在 \(V\) 且其原片在 \(D_u\) 中，用 \(P\) 的这一事件概率和 \(\mu_u\otimes\mu_u\) 的总质量作 Cauchy。上端为 \(\sqrt{2P(X_*\in D_u,V)}\)。
* 余项至少一张原片落在 \(D_u^c\)。\(\mu_u\) 在这张片的边缘密度为 \((T^j u)(T^{a-j}u)\)，相应质量至多 \((\lambda+\sqrt{2\delta})^2\)。再取 Cauchy 给 \(o(1/\sqrt B)\)。

合并即 (59)。这里完全没有把试函数的开链律当成周期律。两测度之间的联系仅用 (57) 和正性。
