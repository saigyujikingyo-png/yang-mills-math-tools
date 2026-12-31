# 若物理宽度的大额费用留下，正交化后还能看到什么

2026-12-17，EF62–69。沿 [EF48](BOX.md) 的同一张表，扣除给 \(D^c\) 已知的全部信息。固定 \(D=D_R(x),\ q<R\le L/16,\ y=R/L\)，保留原号的正坐标，不混入补号。下面的格上二分给出一条将真实局部扩散和移网重抽同时检验的反向。它补充 [EF52](CONE.md) 的非线性判据。在固定物理比例上，若失败率有固定下端，两种反向读数的时间都多出 \(\log X\)。

## 1　从条件熵回到一个真实的平方差

写 \(h_j=\sqrt{w_j},\ V_j=\|Q_D h_j\|^2,\ B_j=e_j y^6\)。同一张表有
\[
 V_j\le d_D(w_j)\le
 C V_j\big[1+\log(1+C B_j y^2/V_j)\big],\qquad
                      V_j\le C B_j .                             \tag{EF62}
\]
零端连续补零。直接按 \(D^c\) 分纤维，记
\(v=\operatorname{Var}_D h,\ m=P_D h^2,\ B=\sup h,\ b=(\operatorname{osc}_D w^{1/8})^8\)。
若 \(v>0\)，则 \(m\ge v>0\)。对 \(z\ge0\)，在零点、一附近和无穷远分别比较，
\[
          z^2\log z^2-z^2+1\le C(z-1)^2(1+\log_+z).
\]
取 \(z=h/\sqrt m\)，用 \(P_D[(h-\sqrt m)^2]\le2v\)。\(B\le2\sqrt m\) 时右边只给 \(Cv\)。其余情形按 EF56 有 \(B^2\le C b\)，故对数因子至多 \(C[1+\log(1+C b/v)]\)。最后按权 \(v/Ev\) 用 Jensen 和 EF55 即为 EF62。也可将 \(y^2\) 换为任意先定 \(y^{k-6}\)，常数依赖 \(k\ge8\)。

固定 \(0<\delta\le1\)，允许依格而变。记
\[
  \mathcal I=\{j:d_D(w_j)\ge\delta B_j\},\quad n=|\mathcal I|,
  \qquad \theta=\frac{\delta}{1+\log(1+y^2/\delta)} .
\]
则
\[
                V_j\ge c \theta B_j\quad(j\in\mathcal I).         \tag{EF63}
\]
确实 \(u[1+\log(1+a/u)]\) 对 \(u>0\) 递增。取 \(u=c\theta,\ a=C y^2\)，上端至多 \(C'c(1+|\log c|)\delta\)，取 \(c\) 充分小即可。若前提只给 \(V_j\ge\delta B_j\)，下文直接用 \(\theta=\delta\)。固定物理 \(y\) 的小 \(\delta\) 有一份 \(1+\log(1/\delta)\) 的差，见 EF62 及 [EZ58–60](../physical-einstein170/LIMITS.md)。本页没有直接把 \(d_D(w_j)\) 换成等阶方差。

## 2　同一批原坐标上的两个算子

取 [EF49](CONE.md) 的五个网格，间距 \(s=q\)（充分细后 \(q\ge20\)）。以 \(P_i\) 表示第 \(i=1,\ldots,5\) 个网格的真条件投影。令
\[
 \mathscr L=I-\tfrac15\sum_{i=1}^5 P_i,\qquad
 \mathscr E_D(g)=\beta^{-1}E_\rho\sum_{e'\in D}|d_{e'}g|^2,\qquad
 \mathscr H_D\ \text{为该闭型的非负自伴算子}.
\]
在固定格上 \(\rho\) 的密度有正上下界，闭型按仅在 \(D\) 上的一阶 Sobolev 完备化。这是外场钉住的扩散。两类更新均固定所有外部函数，故保持 \({\rm ran}\,Q_D\)。用有界型和定义
\[
          \mathscr Y=R^2\mathscr H_D+(R/q)^2\mathscr L
                             \quad\text{在 }{\rm ran}\,Q_D .
\]
写 \(\Psi z=\sum_{j\in\mathcal I} z_j Q_Dh_j/\sqrt{V_j}\)。由互斥性，任一条件双根上的差向量至多涉及两个正号，故
\[
          {\rm tr}\,\Psi^*\Psi=n,\quad
           0\preceq\Psi^*\Psi\preceq 2I,\qquad
           \Psi^*\mathscr Y\Psi\preceq\frac C{\theta\ell}\,I .      \tag{EF64}
\]
末式作型读。证明中 \((1-P_i)Q_D h_j=(1-P_i)h_j\)，按 EF49 及方差不超过条件熵，每列的贡献至多 \(C B_j/\ell\) 再除 \(V_j\)。线性组合仍只损失因子二。对导数，\(P_D h_j\) 没有内导数，且不同正号的导数支集不交。全平移不变给
\[
 R^2\mathscr E_D(h_j)\le
     C R^2(R/L)^4\|{\cal D}h_j\|^2\le C B_j/\ell .
\]
这次真的用了同一个 \(h_j\) 在相同 \(D\) 上的两个性质。

取 Gram 本征值至少 \(1/2\) 的原系数子空间 \(Z\)，则
\[
 \dim Z\ge n/3,\qquad
 \tfrac12|z|^2\le\|\Psi z\|^2\le 2|z|^2,\qquad
 \langle\Psi z,\mathscr Y\Psi z\rangle\le
                       \frac{C'}{\theta\ell}\|\Psi z\|^2
                           \quad (z\in Z).                       \tag{EF65}
\]
即使各 \(V_j\) 很不均匀，维数也不再另损 \(\theta\)。谱定理给对每个这样的向量、每个 \(a>0\)，在 \(\mathscr Y>a/(\theta\ell)\) 的谱质量不超过 \(C'/a\) 倍自身。分别只看 \(R^2\mathscr H_D\) 或 \((R/q)^2\mathscr L\) 也同样。并未把两算子的谱投影当作可交换。所有范数仍是共同原律的平均，不能分拆成几乎每一条固定外场纤维上都有这批维数。

还有一个直接读反向的方式。两个时长 \(t,m\) 满足 \(t/R^2+m(q/R)^2\le c\theta\ell\)，\(m\) 为整数。由 \(1-e^{-x}\le x,\ 1-(1-x)^m\le mx\) 在对应谱域成立，有
\[
 \begin{split}
 &\langle\Psi z,(1-e^{-t\mathscr H_D})\Psi z\rangle
 +\langle\Psi z,[1-(I-\mathscr L)^m]\Psi z\rangle
                       \le\tfrac14\|\Psi z\|^2\qquad (z\in Z).
 \end{split}                                                       \tag{EF66}
\]
每项是对应原平衡双端点差平方的一半。第二项每次等可能选一张网，更新其余边。双端的 \(P_D h_j\) 完全相消，计算时只要读实际的 \(h_j\)。本式给两次独立实验的结论，不把两种时间接成长到任意程度的串行链。

## 3　只在稀疏分隔壁上的真实回路

\(P_1\) 留下 \(\Gamma_1\) 及外场，\(|\Gamma_1|\le C R^4/q\)。设 \(\Psi_1=P_1\Psi\) 及
\[
  \mathscr K_1=P_1(I-\mathscr L)P_1
     \quad\text{在 }{\rm ran}\,P_1\cap{\rm ran}\,Q_D .
\]
这是先填足原内场、再均匀换网、回到原壁读数的自伴正收缩，常值外场部分已删。记 \(\varepsilon=(q/R)^2/(\theta\ell)\)。由 EF64，
\[
 \|\Psi-\Psi_1\|_{\rm op}^2\le C\varepsilon,\qquad
             \Psi_1^*(I-\mathscr K_1)\Psi_1\preceq C\varepsilon I .\tag{EF67}
\]
首式用 \(I-P_1\preceq5\mathscr L\)，第二式对 \(\mathscr L^{1/2}P_1\Psi z\) 加减 \(\mathscr L^{1/2}\Psi z\)，用 \(\mathscr L\preceq I\)。若 \(\varepsilon\le c_*\) 充分小，则
\[
 \|\Psi_1 z\|^2\ge |z|^2/4,\qquad
 \langle\Psi_1 z,\mathscr K_1^m\Psi_1 z\rangle\ge
                     \tfrac12\|\Psi_1 z\|^2
       \quad (z\in Z,\ m\le c\theta\ell(R/q)^2).                   \tag{EF68}
\]
这是真壁上的重抽检验。若只用全空间维数，固定外场本身可提供无穷维，毫无排除力。这里的向量逐一指定为同一张表的去外场条件读数，且 EF68 要求该映射在整个原系数子空间下端有界。

**一个不另取系数的否证量。** 定义
\[
 A_D(m)=\sum_{j\in\mathcal J} B_j^{-1}\,
      \langle P_1Q_D h_j,\mathscr K_1^m P_1Q_D h_j\rangle .
\]
则
\[
 |\{j:d_D(w_j)\ge\delta B_j\}|\le C A_D(m)/\theta
                  \quad\big(m+1\le c\theta\ell(R/q)^2\big).        \tag{EF69}
\]
对每一失败列单独用 EF63、67 和 \(1-x^m\le m(1-x)\)，其自身贡献至少 \(c\theta\)，其余非负。可在 EF69 对应时长只作一项真壁回读，扣除给整盒外场的平方均值即是所用量。对于 \(R/L\ge y_0>0\) 的全部物理宽度，只需在最大允许 \(R=\lfloor L/16\rfloor\) 测一次，因 \(d_D\) 随盒包含单增，且 \(y^6\) 在此范围内有固定正下端。不同格心用平移。若 \(\delta\) 取 \(1/\ell\)，固定比例上的 \(\theta\ell\) 仅为 \(1/(1+\log(1+y^2\ell))\)，不能把它登记成常数。EF52 的交叉对数在这一精度能走得更久。

没有证明 EF69 的 \(A_D(m)\) 足够小。它检验的是同一张表在给外部后的真实剩余相关，并非全圆扩散的已知无条件留存，也不是物理正转移的激发能。
