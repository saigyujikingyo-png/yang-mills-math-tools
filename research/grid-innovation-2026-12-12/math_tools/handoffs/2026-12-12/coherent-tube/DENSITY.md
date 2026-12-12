# 共同时间段上的反向构造与正隙条件

取固定整数 \(l=1,2,4,\ldots\)。沿[第 53 轮多簇构造](../seam-order/DENSITY.md)的同一 Wilson 族及其支撑相。每盒先细化，随后按原提取使物理边长 \(R\to\infty\)，最后令固定物理扩张距离 \(A\to\infty\)。允许上述顺序中的共同子列。记格距为 \(a\)，\(n=A/a\)，取 \(b=b(a,R)\to\infty,\ ab\to0\)。从第零对切口开始每 \(b\) 步分一块，末尾少于 \(b\) 步的部分不计。

下面的正向假设只要求在一个确定的薄时间段函数类上证明能量下界。它容许按块选择约束，仍有无界阶、细化与体积一致性的要求。**这里证明的是充分性和无隙时的必要结构，尚未在弱耦合原作用下证明正向假设。**

## 1　同一个可检验的函数类

固定 \(C>0\)。块内标号重新记为 \(0,\ldots,b\)。两道切口均在每一步向外移一格。采用 [BLOCK](BLOCK.md) 的时间键框架和标准高斯。置 \(B_A=e^{A^2}\)。允许取任一如下构造
\[
 h_j=E_{\xi_j}H_j(\sqrt\beta(X_j+Y_j)+\xi_j),\qquad
 F=\frac1b\sum_{j=0}^{b-1}h_j.
\]
要求各 \(H_j\) 在共同框架变换下不变，\(|H_j|\le B_A\)，各 \(h_j\) 中心化，\(\|F\|_2=1\)。实值和复值均可。块的全部条件如下。
\[
 \begin{split}
 &b^{-1}\sum_j E\operatorname{Var}_{\xi_j} H_j \le C a,\\
 &\max_{0\le j<b,\,0\le i\le b}
              \|h_j-g_i(X_i)\|_2^2\le16C ab,\qquad |g_i|\le B_A,\\
 &\operatorname{Re}\langle U_*,F\rangle\ge1/2,\qquad
       |U_*|\le B_A,\quad EU_*=0 .                                  \tag{1}
 \end{split}
\]
这里 \(U_*\) 只能读第 53 轮用来放置源的物理支架内的原场。也可放宽为任意在初始内弧、距每个切口至少一个固定小正物理距离的原场读数。在空间上允许整个截面。\(g_i\) 是各自片上的函数。第二行可弱化为只用两端或只用末端。删去 (1) 中任意条件只会使下述正向证明的任务变强。

令 \(\mathcal E\) 是 [BLOCK (5)–(6)](BLOCK.md) 的 \(E_{\rm same}, E_{\rm abs}\) 或它们删去稀疏层后的版本。允许按块事先选定 \(k\) 个实连续奇约束，作用于 \(F\) 或连同 (1) 的整组见证。要求在 \(L^2\) 连续的有界球面参数族上连续，且每个固定 \(A\) 上有
\[
            \limsup_{R\to\infty}\limsup_{a\to0}
               {\max_{\rm 块} k\over R^{3l}}=0.                      \tag{2}
\]
对每一块，定义 \(c_{\rm 块}\) 为满足全部要求及奇约束等于零的输入上 \(\mathcal E/a\) 的下确界，取空集为无穷。记
\[
 \mathfrak c=\limsup_{A\to\infty}\limsup_{R\to\infty}
              \limsup_{a\to0}\frac{ab}{A}
                         \sum_{\rm 块}\min(C,c_{\rm 块}).
\]
则同一批支撑相有
\[
                  \boxed{\displaystyle\Delta_\xi\ge2\mathfrak c/l.} \tag{3}
\]
例如若有比例 \(\theta\) 的块能给 \(\mathcal E\ge ca\)，\(0<c\le C\)，便得 \(2\theta c/l\)。任一固定 \(l\) 可用。这个常数相对于一个源的能量计，每簇的反向成本要除以 \(l\)。

## 2　选取时段内增长最小的方向

假设某支撑相的物理能量区间 \((0,g)\) 有非零谱投影。由[第 53 轮第 2 节](../seam-order/DENSITY.md)可取 \(N\asymp_A R^{3l}\) 个原有界中心化输入组成表 \(\mathbf U\)。该论证先使用分离时空小盒的局域词及有界代理，借支撑连续性从指定相转到混合谱，才取有限圆多簇。设 \(C_i\) 为该表第 \(i\) 对原片的条件预测 Gram。存在与 \(a,R,A\) 无关的 \(C_0',c_0>0\)，及**所有块共用**的 \(r\) 维子空间，使其上
\[
   C_0'I\succeq E\mathbf U^*\mathbf U\succeq C_0\succeq\cdots
        \succeq C_n\succeq\rho I,\quad
   r\ge c_0\rho N,\qquad \rho=c_0 e^{-2lgA}.                         \tag{4}
\]
必要时减小 \(c_0\)。原表逐列有与 \(A,R,a\) 无关的上确界。各 Gram 只在此固定子空间中作行列式。

取 \(q=\lfloor r/A\rfloor\)，块起止记为 \(s,t=s+b\)。令 \(\theta\) 为 \((C_s,C_t)\) 的第 \(q\) 小广义特征值。若 \(\theta-1\le4Cab\)，在前 \(q\) 个方向上取 \(C_t\) 内积的标准正交基。其系数矩阵的算子范数至多 \(\rho^{-1/2}\)。每个单位实组合给出同一输入 \(U\) 和块内预测 \(f_j\)，满足
\[
             \|f_b\|_2=1,\qquad
             d=\|f_0\|_2^2-\|f_b\|_2^2\le\theta-1.                  \tag{5}
\]
这里的 \(f_0\) 是第 \(s\) 片预测。由 (4)，原表每行长度至多常数乘 \(\sqrt N\)，投影和换基后，两个读出 \(U,f_b\) 的相应上界均为 \(C'\sqrt{N/\rho}\)，算子范数至多 \(\sqrt{C_0'/\rho}\)。

取
\[
                  M=e^{3A^2/4},\qquad \eta=e^{-A^2/2}.
\]
对 \(U,f_b\) 同时用[球面截断引理 (D7)](../seam-order/DENSITY.md)。确实 \(q/N\ge c_0\rho/(2A)\)，所需 \(M\ge C'(1+1/\rho)A/(\rho\eta)\) 在充分大的 \(A\) 成立。于是可在一个维数至少 \(c_A N\) 的实子空间的**整个单位球面**上保证二者截断误差至多 \(\eta\)。\(c_A>0\) 与格距、体积和块位置无关。这里不要求所有 \(b\) 个中间预测同时通过一个维数随 \(b\) 恶化的浓缩试验。

## 3　裁剪和跨片精度

对这些参数取 [BLOCK](BLOCK.md) 的真预测 \(H_j^0\)，先在高斯平滑以前作半径 \(M\) 的圆盘投影并中心化。所得记作 \(\widetilde H_j\)，相应为 \(\widetilde h_j,\widetilde F\)。令 \(\widetilde f_i\) 是对 \(f_i\) 的同样截断中心化。由 BLOCK (7) 和反向鞅正交性，
\[
 \begin{split}
    t_*=\|\widetilde F\|_2 &\ge 1-\eta-\sqrt d,\\
    \max_{i,j}\|\widetilde h_j-\widetilde f_i\|_2
        &\le \sqrt d+\max_i\|f_b-f_i\|_2\le2\sqrt d,\\
    \frac1b\sum E\operatorname{Var}_{\xi_j}\widetilde H_j
        &\le d/(4b).
 \end{split}
\]
按 \(t_*\) 同时归一这些输出。取 \(U_*\) 为 \(U\) 的同样裁剪中心化，无须归一。由 \(\|\widetilde F-f_b\|_2\le\eta+\sqrt d\)、\(\langle U,f_b\rangle=1\)，有
\[
   \operatorname{Re}\langle U_*,\widetilde F\rangle
       \ge 1-\sqrt{C_0'/\rho}(\eta+\sqrt d)-\eta \|\widetilde F\|_2 .
\]
上界 \(\|\widetilde F\|_2\le1+\sqrt d\) 由与 \(\widetilde f_b\) 比较得到。于是归一后满足 (1) 最后一行，所有上确界均不超过 \(B_A\)。

若 \((\theta-1)/(4ab)\le C(1-\eta-\sqrt{4Cab})^2\)，(1) 前两行也满足，且用绝对值和、共同转动或删层版本均有
\[
       {\mathcal E\over a}\le
        {\theta-1\over4ab(1-\eta-\sqrt{4Cab})^2}.
\]
全过程是连续奇映射，给定格上高斯条件积分和各截断连续。由 (2) 和 Borsuk–Ulam，球面中可选一点使所有约束同时为零。右端可换为约束零集上的下确界的上端。若前述关于 \(\theta\) 的不等式失效，代以 \(\min(C,c_{\rm 块})\le C\)。两种情形合起来，对任意 \(\theta\ge1\) 均有
\[
        \min(C,c_{\rm 块})
        \le \frac{(1+4Cab)\log\theta}
                       {4ab(1-\eta-\sqrt{4Cab})^2}.                 \tag{6}
\]
对大 \(\theta\)，只需在阈值处用 \(\log(1+x)\ge x/(1+x)\) 后使用单调性。这个截断保留了坏块数目的量词，不将每块的纯加法误差累计到 \(1/(ab)\) 次。

## 4　相加和一个附加性质

因为所有广义特征值至少为一，
\[
 \sum_{\rm 块}\log\theta\le
        {1\over r-q+1}\log{\det C_0\over\det C_n}
       \le{r\over r-q+1}\big(2lgA+\log(C_0'/c_0)\big).
\]
代入 (6)，先去格距、再取体积、最后取 \(A\to\infty\)，得到 \(\mathfrak c\le lg/2\)。令 \(g\) 降至相的正谱底即得 (3)。使用其他支撑相时不换待证常数，也不把离散热圆的地态宣称为某个指定相。

还可给 (1) 加入一项小支架排除。若 \(Z\) 是[第 53 轮小字典](../pair53audit/README.md)中只读某一对相邻切口片的任意有界和，要求它满足该稿给出的上确界、盒数、距离及几何限制。因 \(U_*\) 有界且离开这对片一段固定正物理距离，有 \(|\langle U_*,Z\rangle|=o_A(1)\)。故上面构造的 \(F\) 另有
\[
                  \inf_Z\|F-Z\|_1\ge 1/(4 B_A).
\]
这只对原字典的指明支架有效。不能据此把横跨整个时间段或覆盖所有空间边的读数排除。
