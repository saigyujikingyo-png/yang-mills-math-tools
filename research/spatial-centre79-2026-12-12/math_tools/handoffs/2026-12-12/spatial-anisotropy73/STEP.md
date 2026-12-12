# 用有限盒原谱提取对数斜率

下文始终 \(L\to\infty,\ L=\beta^{o(1)}\)。取整数 \(L'\) 使 \(L'/L\to r\in(1,\infty)\)。按 [FINITE (20)](FINITE.md)，\(Y(L,\beta)=Y_{E,F}(L,\beta)\)，记
\(\Delta_L Y(\beta)=Y(L',\beta)-Y(L,\beta)\)。
下面的 \(3,-48,81\) 适用于这个 \(Y\) 已经含 \(L\) 的约定。

## 1　无需输入低阶系数

\[
 \boxed{\quad
 \lim_{\beta\to\infty}
   \beta^{4/3}
    \left[3\Delta_L Y(\beta)-48\Delta_L Y(8\beta)+81\Delta_L Y(27\beta)\right]
      =\frac{11 C_{\rm Ad}}{72\pi^2}(E-F)\log r .
 \quad}                                                            \tag{24}
\]
对三档都用同一对格尺寸。令 \(w=(3,-48,81)\)，则
\(\sum_{i=1}^3 w_i i^{-k}=0,0,1\) 分别对应 \(k=2,3,4\)。一次项在取盒差时已经消去。四次项中的裸常数也在盒差中消去。五阶余项在上述限序除以 \(t^4\) 后为 \(o(1)\)。这就证明了 (24)。

取 \(SU(2)\) 基本表示，\(Y=L\delta_{\rm E}\) 或 \(L\delta_{\rm T_2}\)。把 (24) 的 \(\beta^{4/3}\) 改成 \(\alpha^{-4}=(\beta/4)^{4/3}\)，则右边变为
\[
          \frac{11}{36\pi^2}(e_T-e_0)\log r ,
 \qquad 0.0407250505<\frac{11}{36\pi^2}(e_T-e_0)\log2<0.0407250508.
                                                                    \tag{25}
\]
因为 \(E-F=2^{2/3}(e_T-e_0),\ C_{\rm Ad}=8\)。由 [LOCAL (18)](LOCAL.md)，左边可用每盒、每耦合相应的一个局域词、两个时间读数。取 \(\mathrm E\) 时只需一枚基本面。所有读数取**原时间真空精确期望**。若有误差，须先在有限格将它付到同一线性组合。单个 \(Y\) 的绝对误差 \(o(\alpha^4)\) 足够，单个远时相关的此量级绝对误差并不自动够用。

## 2　扣除格形修正的同耦合比

若直接使用 [CUBE (14)](CUBE.md) 中的真低阶系数，定义
\[
 \begin{split}
 \widetilde Y(L,\beta)={}&Y(L,\beta)-[d_2(L)-d_2(\infty)]\alpha^2
                -[d_{3,\gamma}(L)-d_3(\infty)]\alpha^3,\\
 \alpha_{\rm box}(L,\beta)={}& \widetilde Y(L,\beta)/(e_T-e_0).
 \end{split}
\]
由 (20)，\(\alpha_{\rm box}=\alpha+O(\alpha^2)\)，
\[
 \begin{split}
 \frac{\alpha_{\rm box}(L',\beta)-\alpha_{\rm box}(L,\beta)}
                   {\alpha_{\rm box}(L,\beta)^4}
       &\longrightarrow \frac{11}{36\pi^2}\log r,\\
 \alpha_{\rm box}(L,\beta)^{-3}-\alpha_{\rm box}(L',\beta)^{-3}
       &\longrightarrow \frac{11}{12\pi^2}\log r .
 \end{split}                                                        \tag{26}
\]
这里减掉的量只用有限格与无限格**系数**之差。误差仍须经过同一个 \(\alpha^4\) 尺度，所以不能把固定有效位数的数表当成真系数来取极限。式 (24) 避开了这些外部输入。

一般群取 \(Y/(E-F)\)，同法用 (20) 中的 \(a_{E,F},b_{E,F},c_{E,F}\) 去掉二、三次格形差，再取负三次方，所得斜率为 \(11 C_{\rm Ad}/(24\pi^2)\)。这只描述裸参数极小且 \(\log L=o(\log\beta)\) 时固定倍比的变化。不能迭代到 \(\log L\) 与 \(\beta\) 同阶。

## 3　单档、五种尺寸与配准

在一档 \(\beta\) 下取 \(\mathbf L_j=2^j L,\ 0\le j\le4\)。记 \(w_j(L)\) 为满足
\[
 \sum_j w_j(L)\,(1,d_{\mathbf L_j},d_{\mathbf L_j}^2,
                       \mathbf L_j^{-2},j)=(0,0,0,0,1)              \tag{27}
\]
的五个实权。由 [RUN](../small-shape73/RUN.md) 的三项形状展开，充分大 \(L\) 时解唯一且一致有界。具体说若 \(d_L=\bar d+a/L^2+b/L^4+c/L^6+O(L^{-8})\)，在 \(s=L^{-2},\,v_j=4^{-j}\) 下先去掉常数和 \(v_j\) 分量，再把 \(d-\bar d-asv\) 和 \((d-\bar d)^2\) 展开至 \(s^3\)。后两行在 \(v^2,v^3\) 上的系数行列式提去 \(s^5\) 后趋于 \(a(2b^2-ac)\ne0\)。最终极限行 \(1,v,v^2,v^3,j\) 可逆，因 \(-\log v/\log4\) 对任意五个不同正节点的四阶差商非零。因此
\[
 \lim t^{-4}\sum_{j=0}^4 w_j(L)Y(\mathbf L_j,\beta)
       =\frac{11 C_{\rm Ad}}{72\pi^2}(E-F)\log2 .                     \tag{28}
\]
这里仅需五个尺寸的同一标量形状和，并不要求知道任何慢本征向量。(27) 不可在取极限前用极限权代替。左边按 (25) 改用 \(\alpha\) 与基本面，得到同一档的十个格点时间读数版本。

最后给 (26) 一个无导数表述。配准 \(\alpha_{\rm box}(L,\beta)=\alpha_{\rm box}(L',\beta')\)，固定 \(1<r<\infty\)。对所有充分大的 \(\beta\)，在
\[
 |\beta'-\beta-11\log r/(3\pi^2)|<1
\]
内至少有一解，且任一有界偏移的解均满足 \(\beta'-\beta\to 11\log r/(3\pi^2)\)。事实上把 \(\beta'=\beta+\eta\) 代入得到
\[
 \frac{\alpha_{\rm box}(L',\beta+\eta)-\alpha_{\rm box}(L,\beta)}
             {\alpha^4}=\frac{11}{36\pi^2}\log r-\frac{\eta}{12}+o(1)
\]
在有界 \(\eta\) 上一致成立，使用 \(\alpha=(4/\beta)^{1/3}\)。在给定有限格，核对参数连续，谱值按序连续，(15) 给所需稳定分支。由介值定理即可，无须假设有限格单调性。一般群按 \(t\) 的配准给 \(\beta'-\beta\to 11C_{\rm Ad}\log r/(24\pi^2)\)。
