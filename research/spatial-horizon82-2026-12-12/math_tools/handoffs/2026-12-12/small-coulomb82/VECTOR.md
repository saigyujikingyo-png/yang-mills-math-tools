# 偶自旋群向量类的中心球

取 \(D_r,\ r\ge5\)，实角、\(k=r-1\)、\(c\) 和 \(y_j\) 同 [PAIR](PAIR.md)。本页按所有正负根计
\(U=\sum_\alpha\Phi(\alpha(x))\)。被检测轴的特征在向量中心步
\(z_v=\exp(2\pi e_1)\) 上非平凡，故 \(Q_v=4(r-1)\) 是该轴最小 \(Q\)。令
\[
     t=\min\left\{\pi,\left(\sum y_j^2\right)^{1/2},
                           \left(\sum(\pi-y_j)^2\right)^{1/2}\right\}.
\]
这正是按坐标欧氏度量到最近中心的距离截在 \(\pi\)。闭室的四个中心顶点为 \(0,2\pi e_1,(\pi,\ldots,\pi,\pm\pi)\)。前一对取小给第一份平方和，后一对给第二份。每两个中心相距至少 \(2\pi\)。下证
\[
             \boxed{\quad U(x)\ge Q_v \Phi(t).\quad}              \tag{E22}
\]

## 1　球内

从最近中心平移，得欧氏长为 \(t\) 的向量 \(s\)。当 \(0<t<\pi\)，根角可取 \(v_\alpha=|\alpha(s)|\le\sqrt2\,t\)，因在中心处各根为 \(2\pi\) 的整数倍。直接对 \(\pm e_i\pm e_j\) 求和，
\[
 \sum v_\alpha^2=Q_v t^2,\qquad
 \sum v_\alpha^4=4(r-4)\sum s_j^4+12t^4\le Q_v t^4.
\]
由 [SUPPORT (B11)](../small-coulomb80/SUPPORT.md) 得 (E22)。\(t=0\) 显然。

## 2　球外

现在 \(t=\pi\)。必要时把所有 \(y_j\) 改为 \(\pi-y_j\)，使 \(\sum\cos y_j\ge0\)。此改动保持 \(U\)。令
\[
 d_j=1-\cos y_j,\quad B=\sum d_j,\quad H=\sum d_j^2 .
\]
由 \(\Phi(\theta)\ge P_0\sin^2(\theta/2)\) 和根表，
\[
 U/P_0\ge r(r-1)-(\sum\cos y_j)^2+\sum\cos^2 y_j
                       =2(r-1)B-B^2+H.                             \tag{E23}
\]
对 \(d=1-\cos y,\ 0\le y\le\pi\) 有
\[
     y^2\le 2d+\tfrac{\pi^2-4}4d^2\le \tfrac{\pi^2}2d .
\]
因为 \(y^2=4\arcsin^2\sqrt{d/2}\)，展开 \((1-x^2)^{-1/2}\) 后积分再平方，得到非负系数级数，线性项为 \(2d\)，余项除 \(d^2\) 后非减，可用 \(d=2\) 处的连续值上控。由 \(\sum y_j^2\ge\pi^2\)，
\[
         2\le B\le r,\qquad H\ge4-\frac8{\pi^2-4}(B-2).
\]
故 (E23) 减 \(4(r-1)\) 后至少为
\[
            (B-2)\left(2r-4-B-\frac8{\pi^2-4}\right).
\]
当 \(r\ge6\) 或 \(r=5,\ B\le3\) 时已非负。若 \(r=5,\ 3\le B\le5\)，用 \(H\ge B^2/5\)，得 (E23) 至少为 \(8B-4B^2/5\ge84/5>16\)。这证明球外部分。

## 3　相位与低秩同构

在 \(t<\pi\) 的四个开球内相位取各自中心标号的特征共轭值。中心乘法在闭室上等距，故置换各球。用
\[
 S_i=c Q_v J_0,\quad T_i=cT_0,\qquad
 H_i(q)=\left(\frac{S_i-qT_i}2+\epsilon_* q^2\right)_+,\quad
 a_q=\min\{H_i(q),cQ_v F_{q/Q_v}(t)\}
\]
于 \(q\le Q_v P_0\)。若 \(H_i>0\)，由 (E22)、\(t\) 的欧氏 Lipschitz 常数一和
\(C_{\rm ad}\gamma=Q_v\)，得到 [PRICE (D3)](../small-coulomb81/PRICE.md) 的局部界。由 [FIELD (D30)](../small-coulomb81/FIELD.md) 可选 \(\epsilon_*\ge1/P(L)\) 使 \(t=\pi\) 全部位于平台且 \(H_i(Q_vP_0)=0\)。这是 \(b=1\) 的 (D29)。本构造也适用于检测同一向量类的有限商特征。若每个被检测轴都是这一类，可直接使用 [DIRECTION (D51)](../small-coulomb81/DIRECTION.md)。

\(D_4\) 的三种中心步等长。可各轴独立将被检测特征送到在向量步上取一的类型，从而全部按 [PAIR](PAIR.md) 办理。具体地，最后坐标反号交换两自旋顶点，另一个正交变换
\[
       \frac12\begin{pmatrix}
        1&1&1&1\\ 1&1&-1&-1\\ 1&-1&1&-1\\1&-1&-1&1
       \end{pmatrix}
\]
交换 \(2\pi e_1\) 与 \((\pi,\pi,\pi,\pi)\)。该矩阵交换简单根 \(e_1-e_2,e_3+e_4\)，固定另两根和最高根，所以保持闭室、根表和动能。它也共轭中心在闭室上的作用，因折回所用的 Weyl 反射与余根平移均由其置换。任一非平凡特征的核包含且只包含一个非单位中心元。只对已提升的单轴角路做这组变换，无需它在下层商群上给出群自同构。
