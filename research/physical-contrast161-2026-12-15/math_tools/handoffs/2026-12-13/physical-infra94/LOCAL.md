# 局部支配、Ward 恒等式和十盒上的用法

沿用 [CUT](CUT.md) 的量，\(\mu\) 为原 Wilson 概率，
\(\nu\) 为 (1) 归一化后的概率。以下常数可依赖 \(A,J,\delta,G,c_G\)。

## 1　可删去任意指定的小盒截断

设非负 \(F\) 只读取边集 \(\Lambda\)，允许取任意可测函数。
\(I\) 是任意一批中心。则存在 \(c>0\) 使
\[
 \frac{\int F(Y)e^{-\beta S(Y)+\sum_x W_x(Y)}
                       \prod_{z\notin I}\chi_z(Y)\,dY}{Z_T^{\rm loc}}
  \le (1+O(n^{-A}))\,
       \exp\{(|I|+|\Lambda|) e^{-cbh}\}\ \mathbf E_\mu F .                 \tag{1}
\]
不要求 \(\Lambda\) 连通。取 \(I=\varnothing\)，可见任意分布在十盒内、
大小 \(\le e^{cbh/2}\) 的边集上，两边缘律的全变差距离
\(\le O(n^{-A}+e^{-cbh/2})\)。

**证明。** 以 [CUT (15)](CUT.md) 的一致尾界把 \(e^{\sum W_x}\) 换成
\(\Xi\)，代价相对 \(1+O(n^{-A})\)。删去所有距 \(\Lambda\) 或 \(I\)
不超过 \(L/2\) 的分支，用剩余分支的和记作 \(\Xi_{\rm far}\)。
因为各权非负，
\[
       \Xi\le\Xi_{\rm far}\prod_{\rm deleted}(1+w_D)
           \le \Xi_{\rm far}\exp\{(|I|+|\Lambda|)e^{-cbh}\}.
\]
最后一项由 [CUT (14)](CUT.md) 及计数得到。对剩余的每组分支和方案，
所有改动的边都不被 \(F\) 读取，需要约去的全部 \(\chi_z\) 都保留。
按 [CUT (11)–(12)](CUT.md) 将比值积分复原，得到原权乘 \(F\)，再乘
只在 \(I\) 外作的部分展开及各 \(\omega\) 权之和。每个原构型上这个额外因子
至多为一。分母由 [CUT (2)](CUT.md) 比较即可。

## 2　局部微分不用把支撑边界当作无代价

在 \(\nu\) 正密度处置
\(\mathcal R=\sum_x W_x+\sum_x\log\chi_x\)。
固定 \(1\le P<\infty\)，\(\partial\) 是任意固定正阶的边方向不变导数或
\(\beta\) 导数的有序乘积。则存在 \(c_P>0\) 使得，若**至少有一阶边导数**，
\[
                   \|\partial\mathcal R\|_{L^P(\nu)}
                                   \le e^{-c_P b h}.                       \tag{2}
\]
对 \(\mathcal R_x=W_x+\log\chi_x\) 的单项也成立，并允许只有
\(\beta\) 导数。常数和大 \(n\) 的起点可随阶数变化。

对 \(W\) 只须把 (3) 的上端按作用范围求和。对任一 \(\chi_z\)，
\(\chi_z|\partial\log\chi_z|^P\) 在正处至多为 \(b\) 的固定幂乘
\(\mathbf 1_{\{E(B_r(z))\ge h\}}\)，由平坦截断的显式公式或其任意接近一的
幂次导数界可见。用 (1) 去掉这个截断，再用 [CUT (5)](CUT.md)，事件原概率
至多
\(\exp(-\beta h+O(r^4\log b))\le\exp(-bh/3)\)，因为 (8)。
凡含某根边导数时只用 \(O((r+1)^4)\) 份截断。这证明了 (2)，也给出任意固定
\(P\) 上对应的未归一化原分数项估计。

由 Haar 分部积分，每根边的固定单位左或右不变导数 \(D_e\) 满足
\[
   \left|\mathbf E_\nu\left(D_e f-\beta f D_e S\right)\right|
             \le e^{-c_2 b h}\|f\|_{L^2(\nu)}.                             \tag{3}
\]
这里 \(f\) 可依赖**全盒**，取光滑函数即可。截断乘积光滑非负，
在零处一阶导数也为零，分部积分后在正处用 (2)。
同样可先对向量场求散度，再对各分量用 (3)。对无穷多个边求和必须显式付费。

## 3　原十盒的可替代量

沿 [第 93 轮 RAW](../physical-cold93/RAW.md) 的原有限格记号，
\(n\) 为 \(u_0\) 的偶数格步近似。在同一原历史的固定有界位移 \(s\) 上
\(\beta=B_{N,p}+s=(c_G+o(1))\log n\)。各盒的 \(b,h,r\) 与局部函数的构造
共用同一 \(n\)，\(s\) 改变时不重选几何量。置
\[
 \begin{split}
  a^{\rm loc}_{N,p}(s)&=\frac1{1296}\sum m_{ijk}\log Z^{\rm loc}_{ijk},\\
  t^{\rm loc}_{N,p}(s)&=-\frac1{1296}\sum m_{ijk}
               \mathbf E_{\nu_{ijk}}\Big(S-\sum_x\partial_\beta W_x\Big).
 \end{split}                                                               \tag{4}
\]
则 \(t^{\rm loc}=\partial_s a^{\rm loc}\)，取 \(J\ge1\) 有
\[
   |a^{\rm loc}-a_{N,p}|+|t^{\rm loc}-t_{N,p}|=O(n^{-A}).
\]
固定每个 \(R\) 后沿原限序，可把 [RAW (G1)–(G4)](../physical-cold93/RAW.md)
的读数直接换成 (4)，真实尺度律等前提不变。无尺度律时，也可在原中心
对每个固定 \(x\) 重取代表 \(u_0e^x\) 的偶数 \(n\)，在
[BOXES (X3)–(X4)](../physical-cold93/BOXES.md) 中使用 \(a^{\rm loc}\)
的同表极限。普通 \(a_{N,p}\ge0\)，这里只保证 \(a^{\rm loc}\ge-O(n^{-A})\)。

(1)–(3) 给出强的局部上端，但从这些式子逐边相加，费用仍可到
\(n^4\exp(-c b^{1-\kappa})\)。例如在 (4) 第二行忽略 \(\sum\partial_\beta W_x\)，
或在第一行直接以截断配分代 \(Z^{\rm loc}\)，都缺少跨形状误差估计。
真空体积项的代数抵消仅适用于共同体积密度。
若要从 Ward 恒等式闭合降幂，仍须控制十盒中低频部分的形状变化。
