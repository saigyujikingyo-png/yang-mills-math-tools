# 从一只短圆的 64 胞频率恢复趋零谱窗

沿 [PC1–4](COUNT.md) 的同史工作方盒。这里允许 \(c\) 不趋零。**不需要假设辅助换号下端取到。** 对全部原号计算下列量，频率均指原律概率。

* \(p_j^\circ\) 是整圆 64 个胞都报 \(j\) 的概率。
* 对 \(k\ne j\)，\(p^\to_{jk}\) 是 16 组中第 2 组四胞都报 \(k\)，第 1、3 组各至少一次不报 \(j\)，第 4 到 16 组都报 \(j\) 的概率。短余弧留在圈末。正好是 [PC40](RUNS.md) 在 \(r=1\) 的事件，除去 \(X_c\) 的乘数。定义实对称阵
\[
  \mathcal C_{jj}=\frac{(M p_j^\circ)^{1/16}-1}{s},\qquad
  \mathcal C_{jk}=\frac{\sqrt{M p^\to_{jk}}+\sqrt{M p^\to_{kj}}}{2s}
                          \quad (j\ne k).
 \tag{PC50}
\]
\(M\) 是原号总数。即使某行很差或为零也照算。实表本征值列记 \(\mu\)。令 \(\lambda\) 是工作方盒 PC2 的**零空间动量、\(\lambda_i\ge-1\)** 的全部指数。首根保留。以 \(\operatorname{cl}_h(x)=\max(-h,\min(x,h))\) 截幅。两张谱均以零补足，正部、负部的绝对值分别降序。以 \(d_2\) 记两条正列的平方差和加上两条负列的平方差和后开根。则
\[
 \boxed{\quad d_2(\operatorname{cl}_h\mu,\operatorname{cl}_h\lambda)=o(1)
                   \quad\text{对任意 }h=h_X\longrightarrow0.\quad}
 \tag{PC51}
\]
同样可取先层限上极限再 \(h\downarrow0\)。若要读全部空间动量，\(\lambda_i\ge-1\) 的非零动量根只有 \(O(1)\) 条，结论不变。这里没有从一个指定读数猜测根的重数。以下按实际正整数重数匹配。

## 1　只在证明内筛号

固定小常数 \(0<\xi<1/10\)。在 EC8、EC67 的量及相同 14 组几何上，用 \(\xi^2\) 替换 \(C_\omega/X\)。再把
\(\|(W_{1/2}-I) f_j\|^2>\xi^2\) 的删去。仅删 \(O(\xi^{-2})\) 个号。其余记 \(J_\xi\)，依 PC4 的证明，在该集合上有
\[
 \begin{gathered}
 \max_j (|\theta_j-1|+\|(W_s-I)f_j\|)\le C\xi,\qquad
 \sum_j [(\theta_j-1)^2+\|(W_s-I) f_j\|^2]\le C,\\
 \sum_j\operatorname{Tr}R_j\le C\xi^2,\quad
 \sum_j l_j\le C,\quad
 \Phi\Phi^*\preceq C P_0 W_{2\sigma},\quad
 \|Y\|_{\rm op}\le C(c+\xi)^{1/2}.
 \end{gathered}\tag{PC52}
\]
从这里到 PC55 常数统一于充分小的 \(\xi\)。主根存在因 \(X_c\Pr(B_0=j)\ge 1/2\)，若没有近一根则 \(\operatorname{Tr}M_j=O(\xi^4)\)。第二行第三个结论沿用 EC9。总 \(l_j\) 用 PC6 的证明，对径错号迹之和 \(O(1)\)，两项替换余量按第一行及 EC17 求和。最后一式是 PC30–31 以 \(C\xi\) 代 \(C/\sqrt X\)，再左乘 \(W_\sigma\)，列 \(Y_j=D_j f_j\)。

将 PC50 限制在 \(J_\xi\) 的主子阵，记为 \(\mathcal C^\xi\)，令 \(\Phi\) 也只用这些列。则
\[
         \|s\mathcal C^\xi-\Phi^*(W_s-I)\Phi\|_{\rm HS}^2
                     \le C(\xi+X^{-1}) .
 \tag{PC53}
\]
对角用 \(X_c p_j^\circ=\theta_j^{16}+O(\operatorname{Tr}R_j+L^{-1})\)。
在此范围十六次根一致 Lipschitz，再扣 \(l_j\)，用 \(\max l_j\le C\xi,\ \sum l_j\le C\)。
非对角可在换主项前先用 \(X_c\) 替换 \(M\)，相对误差 \(O(1/X)\)。回到 PC40 第二行的证明，取所有 \(k\in J_\xi\setminus\{j\}\) 的任意符号。现在余项总量至多
\[
   C\sum_j\operatorname{Tr}R_j+C X/L+C\xi\|Y\|_{\rm HS}^2\le C(\xi+X^{-1}).
\]
换掉 \(M_k\) 中的 \(R_k\) 同样成立，剩下的主项是
\(\theta_k\langle f_k,Y_j\rangle^2\)。直接用 \(\langle f_k,Y_j\rangle\ge0\) 和
\((\sqrt a-\sqrt b)^2\le |a-b|\)。
再将 \(\langle f_k,Y_j\rangle\) 换成 \(\langle f_k,(W_s-I)f_j\rangle\)，平方误差总量至多
\(C\xi^2 \sum_{j\ne k}|\langle f_k,f_j\rangle|^2\le C\xi^2\)
因 PC43 首行仍适用。这条路只用 \(D_j f_j\) 的正性，允许 \(\Phi^*(W_s-I)\Phi\) 的非对角有负号。对称化是正交投影，不会放大误差。

## 2　保留公共谱空间

令 \(P\) 是上文 \(\lambda\) 的投影，秩 \(X+O(1)\)，由 [B1](../physical-bands140/README.md) 和 EC2 的平移动量估计。我们有
\[
 \|\Phi^*\Phi-I\|_{\rm HS}^2\le C,\qquad
 \|(I-P)\Phi\|_{\rm HS}^2\le C,\qquad
 \|P-\Phi\Phi^*\|_{\rm HS}^2\le C(1+\xi^{-2}).
 \tag{PC54}
\]
第一式已在 PC53 用过。第二式用 PC52 和
\(|1-e^{s\lambda}|\gtrsim1\) 于 \(\lambda<-1\)，\(P_0 f_j=f_j\)。末式按迹展开。因此可在源和像各补零维，以等维的正交矩阵 \(O\) 代 \(P\Phi\)，使
\[
                   \|\Phi-O\|_{\rm HS}\le C(1+\xi^{-1}).
 \tag{PC55}
\]
具体作法为在 \(P\) 的像与 \(\mathbb R^{J_\xi}\) 中较小者补到同维，补处的传递差算子取零。对 \(P\Phi\) 用奇异值分解，
\(\sum_i(1-s_i)^2\le\sum_i(1-s_i^2)^2\)。
PC54 和秩差给右端。将 \(O\) 的像嵌入扩充的物理空间后，加上 \((I-P)\Phi\) 的误差。这里没有对许多接近奇异的列直接求逆。

以下两个有限矩阵事实用来避免交换限序。对于自伴阵 \(D,D'\)，可先补零至同维。
\[
 \begin{split}
 d_2(\mathrm{cl}_h\operatorname{spec} D,\mathrm{cl}_h\operatorname{spec}D')
       &\le\|D-D'\|_{\rm HS},\\
 d_2(\mathrm{cl}_h\operatorname{spec} D,\mathrm{cl}_h\operatorname{spec}D')
       &\le h\sqrt{2\,\mathrm{rank}(D-D')} .
 \end{split}\tag{PC56}
\]
第一式按本征向量重叠的平方组成双随机表，同序排列使配对乘积和最大，最后用截幅与正负部的平方距离收缩。第二式逐号正负分别用秩交错，等价于每个阈值上的计数差至多秩。绝对差之和为这些计数差绝对值在 \([0,h]\) 的积分。再乘 \(h\) 即得平方差界。零填补允许把两种符号独立处理。

## 3　证明 PC51

记 \(D=(W_s-I)/s\)。先删 \([M]\setminus J_\xi\) 的行列，改动秩 \(O(\xi^{-2})\)，再用 PC53，误差合计 \(O(h/\xi+\sqrt\xi+X^{-1/2})\)。
取固定 \(R>1\) 及 \(0<r<1\)。在 \(\Phi^*D\Phi\) 中，

* \(\lambda<-R\) 的贡献按 PC4 的 Bessel 估计和 EC2 二差，Hilbert–Schmidt 范数 \(\le C e^{-\sigma_0 R/2}\)。核的零根与 \(\Phi\) 正交。
* \(-R\le\lambda,\ |\lambda|\ge r\) 的贡献至多秩 \(C_R/r^2\)。将目标谱同一范围也去掉，PC56 的总损失 \(\le C_R h/r\)。
* 对 \(|\lambda|<r\) 的部分 \(D_r\)，有 \(\|D_r\|\le C r\)。PC55 允许将 \(\Phi^*D_r\Phi\) 换成 \(O^*D_r O\)，付 \(C r(1+\xi^{-1})\)。再用
\(|(e^{s\lambda}-1)/s-\lambda|\le C r|\lambda|\)，B1 的有界二阶和只多付 \(Cr\)。

于是
\[
 d_2\le C(h/\xi+\sqrt\xi+X^{-1/2}+e^{-\sigma_0R/2}+r/\xi)
                      +C_R h/r .
 \tag{PC57}
\]
先给误差再定 \(\xi,R,r\) 即得 PC51。实际上只须 PC53 和 PC54，该部分甚至没有用 \(c\to0\)。**因此 PC51 适用于 PC1 的整个无界支**，包括高热峰层。在取 \(h\) 与 \(X\) 的关系时，若需显式估计，\(C_R\le C_\alpha e^{\alpha R}\) 可取任意固定充分小 \(\alpha>0\)，按 PC14 的二差。取 \(R=2\log(1/h)/\sigma_0,\ \xi=h^{1/2},\ r=h^{3/4}\)，有 \(d_2\le C(h^{1/5}+X^{-1/2})\)。这一步没有使用趋零的物理时刻。

## 4　计数与二阶质量

用完整零动量热表沿同一子列取谱窗的二阶聚点。PC51 给
\[
 \lim_{h\downarrow0}\limsup_X\left|
       \sum_{\mu_i}\min(h^2,\mu_i^2)
           -\sum_{\lambda_i}\min(h^2,\lambda_i^2)\right|=0 .
 \tag{PC58}
\]
两端平方和有界，差用一次 Cauchy。第二项对 \(\lambda_i^2\) 的权为
\(\min(1,h^2/\lambda_i^2)\)，在零连续补为一。故其迭代极限恰读到二阶测度在零点的原子。若使用 [S133.5](../physical-spectral133/README.md) 的小首指数局部列且长度按本圆换单位，这个量是对应的 \(2 A_G\) 乘时间单位的平方。共同校准差 \(O(1/X)\) 对 PC58 无影响。没有把该局部列的压强结论用于一般峰列。

更强，若 \(\rho_X\downarrow0\)，则对任意固定有界 Lipschitz 函数 \(f\) 有
\[
 \sum_{\mu_i}\mu_i^2 f(\mu_i/\rho_X)
  -\sum_{\lambda_i}\lambda_i^2 f(\lambda_i/\rho_X)\longrightarrow0
                         \qquad(\operatorname{supp} f\subset[-A,A]).
 \tag{PC59}
\]
在 \((A+1)\rho_X\) 处截幅，再用
\(|x^2 f(x/\rho_X)-y^2 f(y/\rho_X)|\le C_f (|x|+|y|)|x-y|\)
即可。亦可取 \(f(0)=0\) 且在零邻域恒为零以读窄环。若计全部根而非零动量，PC56 后的固定秩误差仍消失。该结论允许在非连续窗边界留任意固定相对缓冲，不承诺精确复原指定的一条极近根。

尤其取 \(\rho_X=X^{-1/2}\)，对于任意有界 Lipschitz \(g\)，
\[
 X^{-1}\left[\sum_{\mu_i}g(\sqrt X\mu_i)
                    -\sum_{\lambda_i}g(\sqrt X\lambda_i)\right]\to0 .
 \tag{PC60}
\]
可在 \(h_X=A/\sqrt X\) 截幅，Cauchy 给归一平均误差 \(O_g(d_2)\)，对零阶常项用两列长度差 \(O(1)\)。截幅外的比例在真实谱一侧 \(\le C/A^2\)，频率表一侧同样可用 PC51 控制。最后放开 \(A\)。使用的是 \(O(X)\) 份等权根。不能由 PC60 推算长度远大于 \(\sqrt X\) 时指数放大的极少根。

以上均为概率表定理。没有给出这些极稀事件在粗报告或有限经验表上被保留的统一保证。
