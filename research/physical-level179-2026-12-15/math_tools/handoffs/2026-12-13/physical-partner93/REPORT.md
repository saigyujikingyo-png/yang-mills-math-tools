# 粗报告的后验允许遗漏有限信息

## 1　比较对象

允许粗带读两条真臂，沿用 [第 90 轮 POSTERIOR](../physical-superlinear90/POSTERIOR.md) 的条件与限序。
用 \(\mathsf X=(C,X),\ \mathsf Y=(D,Y)\) 表示两端加入完整端片的变量。
热迹只在 \((X,Y)\) 的真对径表中解释。
设 \(\mu,\nu\) 是两增广边缘，\(\Pi\) 是增广联合律，写
\[
   L=\frac{d\Pi}{d\mu d\nu},\quad L_c=\frac{d\Pi_{CD}}{d\mu_C d\nu_D},
   \quad
   \Delta(C,D)=D_{\rm KL}(\Pi_{XY|CD}\Vert\mu_{X|C}\otimes\nu_{Y|D}),
   \quad c=\int\Delta\,d\Pi_{CD}<\infty.                            \tag{12}
\]
可处处以可测核取代密度版本。单指粗标签时用下标 \(c\)。
在每端各忘掉一个变量，对逐点平方根核可用分块 Cauchy 将其非负试向量的范数保留，
配对只增。故
\[
       \frac1K\ge\|\sqrt L\|_{\rm op}^2\ge
       \int\mu(d\mathsf x)
           \left(\int\sqrt{L(\mathsf x,\mathsf y)}\,\nu(d\mathsf y)\right)^2 . \tag{13}
\]
这里 \(\sqrt L\) 是增广表的逐点根。
增广表本身未必是半核，单用粗报告的首根也不能直接下控 \(1/K\)。

对 \(n\) 个候选，记 \(e=1-p_n(C,D)\)，即只揭粗报告时的理想两抽异号概率。
若 \(e>0\)，则
\[
     \boxed{\qquad
       K\le \frac{n-1}{2e}\exp(c/e),\qquad
       1-p_n(\mathsf X,\mathsf Y)\ge e\,e^{-2c/e} .\qquad}           \tag{14}
\]
可以把 \(e\) 换成 [PARTNER (2)](PARTNER.md) 在给定粗报告的合法有限步异号率下端。
**两处都不需要 \(c<e\)**。只需一次信息费用 \(c\)，不乘候选数。
当 \(c\) 较小时，下节还有加性界。

## 2　由同根候选构成的二端权

在 \(\mu_C\nu_D^{\otimes n}\) 下令 \(\ell_i=L_c(C,D_i)\)，\(S_c=\sum_i\ell_i\)。
用
\[
          (n-1)\frac{\ell_1\ell_2}{S_c}                               \tag{15}
\]
改权，零分母处填零。总质量为 \(e\)，归一后取 \((C,D_1,D_2)\) 的律 \(\mathcal B\)。
它有两个在这里不可省略的性质。

* \((C,D_1)\) 的边缘被 \(\Pi_{CD}/e\) 支配。事实上对其它候选积分后，
  (15) 成为 \(\ell_1\,\mathbb E[1-\ell_1/S_c\mid C,D_1]\)。
* 给定 \(C\)，两列的联合是同一分布的条件独立双抽的混合。
  用 \(1/S_c=\int_0^\infty e^{-tS_c}\,dt\)，固定 \(C,t\) 时两列各按
  \(\ell_i e^{-t\ell_i}\nu_D\) 归一。其它 \(n-2\) 列只给共同正权。

定义
\[
   A(\mathsf x,D)=\int\sqrt{L(\mathsf x,\mathsf y)/L_c(C,D)}
                              \,\nu(dy|D),\qquad
   B(C,D_1,D_2)=\int A(\mathsf x,D_1)A(\mathsf x,D_2)\,\mu(dx|C).
\]
只在正分母处定义。给 \(C,D\) 积去 \(X\) 后的 \(A\) 是条件亲和度，
由 Jensen 至少为 \(e^{-\Delta(C,D)/2}\)。先保留同一个 \(\mathsf x\)，按第二性质取平方，
再用第一性质，得
\[
        \mathbb E_{\mathcal B}B
            \ge(\mathbb E_{\mathcal B}\mathbb E_{X|C}A(\mathsf x,D_1))^2
            \ge\exp(-\mathbb E_{\mathcal B}\Delta)
            \ge e^{-c/e}.                                          \tag{16}
\]
注意 \(\mathbb E_{\mathcal B}\Delta\) 只用单列边缘。

式 (13) 末项展开后等于 \(\mathbb E\sqrt{\ell_1\ell_2}\,B\)。
由 \(\sqrt{\ell_1\ell_2}\ge 2\ell_1\ell_2/S_c\) 及 (16) 得第一结论。
再在参考律给定全部粗值，写 \(S=\sum L_i\)。条件 Cauchy 给
\[
    \mathbb E[L_1L_2/S\mid C,D_1,\ldots,D_n]
       \ge\frac{(\mathbb E[\sqrt{L_1L_2}\mid C,D_1,\ldots,D_n])^2}
                  {\mathbb E[S\mid C,D_1,\ldots,D_n]}
       = \ell_1\ell_2 B^2/S_c .
\]
乘 \(n-1\) 积分，得到 \(1-p_n(\mathsf X,\mathsf Y)\ge e\,\mathbb E_{\mathcal B}B^2\)，
再用 (16)。这证明 (14)。两个结论也都可以直接用 (16) 中更小的加权平均费用。

## 3　小费用的加性形式

给参考律先取均匀编号 \(J\)，比较两张有编号的联合表。
真表相对参考的密度为 \(L_J\)，另一张为 \(\ell_J\)，后一张在增广读数上仍以
\(w_{c,i}=\ell_i/S_c\) 为编号后验。两张表的相对熵恰为 \(c\)。
用链式法则和离散概率的 Pinsker 不等式，
\[
   0\le p_n(\mathsf X,\mathsf Y)-p_n(C,D)
       =\mathbb E\|w-w_c\|_2^2
       \le \mathbb E D_{\rm KL}(w\Vert w_c)\le c .                   \tag{17}
\]
其中 \(\|w-w_c\|_2^2\le\|w-w_c\|_1^2/2\) 用到差的总和为零。
当 \(c<e\) 时，可将 \(p_n(\mathsf X,\mathsf Y)\le1-e+c\) 代入非线性 (4)，再用 (13)。

## 4　原格用途

在同一实表上若 \(n=m^{\gamma+o(1)}\)，且粗报告上的 \(e\) 有固定正下端，
\(\limsup c/(e\log m)<\rho_*-\gamma\)，则 (14) 已把普通热迹带到第 92 轮的幂次范围。
给定 \(m\) 时可以先选足够精细的固定粗层，以
[POSTERIOR (26)](../physical-superlinear90/POSTERIOR.md) 的合计上端选择 \(c\)，
条件包括保留同层已读胞和真实近带外部。粗层规模可依 \(m\) 而变。
若没有此输入，直接取完整锚片使 \(c=0\)，仍有 (4)–(5)。
实际粗层的异号概率和外根平衡均须独立支付。
