# 三个中心位和逐面符号的熵

本页对基本 \(SU(2)\) 证明一个有限格不等式。只用一方的条件密度和两方的边缘，无须两份带之间独立。可在 [THERMAL (4)](THERMAL.md) 的第 \(k\) 层真噪声带使用。也可以直接用在原 Wilson 空间片。

## 1　保留同一边缘的两份场

带图 \(\Gamma=(\mathbb Z/n)^3\times\{0,\ldots,h-1\}\)，\(n\ge4,\ h\ge1\)。取所有内部正向链接和所有正向基本面，分别有
\[
 M=(4h-1)n^3,\qquad P=(6h-3)n^3,\qquad 1\le P/M\le3/2.
\]
\(Y\) 表本页的**报告带**，\(X\) 表远处原整片。给定 \(X=x\) 后，\(Y\) 相对乘积概率 Haar 的正密度 \(f_x\) 对带图任意顶点规变不变，且
\[
 |\log f_x(y)-\log f_x(y')|
            \le L\sum_e |y_e-y'_e| .                             \tag{6}
\]
四元数按 \(\mathbb R^4\) 欧氏范数处理。对 (4) 的真报告有
\[
 f_x(y)=E\left[\prod_e
     e^{\gamma Q_e\cdot y_e}/a(\gamma)\,\middle|\,X=x\right],
 \qquad
 a(\gamma)=\int_{S^3} e^{\gamma u_0}\,du,\qquad
 \gamma=\kappa\beta(N,p,k+1).
                                                                    \tag{7}
\]
\(Q_e\) 是加最后一次独立噪声以前、已经包含选路和标签的真预测器。每份混合分量逐边比较得 \(L=\gamma\)。规变不变性在**平均以后**成立。带图顶点的规变可提升到相应嵌入细点，不动 \(X\)，再用原 Wilson 规变和各核协变。读锥与 \(X\) 分离使这一操作可在短圆用同一局部公式完成。无须给定全部标签时仍然规变不变。

直接取原整片 \(h=1\)，远片 \(X\) 与它不交时，(6) 可用 \(L=6\beta\)。每边接六面，对每面用群乘法的等距性，固定隐藏原变量比较后取积分。若 \(X\) 恰为普通对径片，则在同一有限格
\[
                         S_s\le I(X:Y)                            \tag{8}
\]
直接由 (1) 之前的 \(h_{s/2}\ge S_s\) 得到，免用任何粗层输入。

取任意联合律 \((X,Y,Z)\)，只要求 \((X,Y)\) 正确且 \(Z\) 与 \(Y\) 有相同边缘，记 \(B=I(X:Z)\)。[配对](COUPLING.md) 可使 \(B=0\)。更一般地，取离散有限号 \(A\)，各号预定逐边中心符号 \(\varsigma_A\in\{\pm1\}^M\)。取任意顶点规变 \(g\)，号和规变都允许依赖全样本。置
\[
 d_e=|Y_e-g_v(\varsigma_{A,e} Z_e)g_w^{-1}|,\quad e=(v,w).
\]
则
\[
       \boxed{\displaystyle I(X:Y)\le B+H(A)+L E\sum_e d_e .}     \tag{9}
\]
事实上，\(I(X:Y)=\mathsf h(Y)+E\log f_X(Y)\)，\(\mathsf h\) 指相对概率 Haar 的微分熵。由 (6) 和规变不变性，右端至多
\(\mathsf h(Z)+E\log f_X(\varsigma_A Z)+L E\sum d_e\)。
固定 \(X,A\) 后 \(f_X(\varsigma_A\,\cdot)\) 是概率密度。相对熵非负把期望对数上控为 \(-\mathsf h(Z\mid X,A)\)。所以实付
\(I(Z:X,A)\le B+H(A)\)。规变从未用作带场依赖的换元。若 \(B=\infty\) 结论平凡，其余熵由正有界密度及有限的额外信息保证存在。

在 (7) 下，(9) 最后一项还可换成
\[
        \sqrt{3\gamma r_\gamma M D}
                  +\tfrac12\gamma D,\quad
  D=E\sum_e d_e^2,\qquad r_\gamma=(\log a)'(\gamma).               \tag{10}
\]
确实对于任意新配置 \(Y'\)，Jensen 给
\[
  \log f_X(Y')-\log f_X(Y)
       \ge \gamma\sum_e (Y'_e-Y_e)\cdot E[Q_e\mid X,Y].
\]
法向分量只付 \(\gamma d_e^2/2\)，切向分量用 Cauchy。得分的期望平方和至多 \(3\gamma r_\gamma M\)，因为条件 Jensen 后每边用球上
\(\Delta(Q\cdot y)=-3Q\cdot y\)，
\(\int\Delta e^{\gamma Q\cdot y}=0\)。
这给首项。\(Y'\) 可以取 (9) 中已转框和改号的配置。

## 2　局部框架归一化

对每个顶点 \(v\)，选择两个从 \(v\) 起的闭路乘积 \(U,V\)。令
\[
 a_v=\operatorname{Im} U,\quad b_v=\operatorname{Im} V,\quad
 F_v=[a_v,b_v,a_v\times b_v],\qquad
 R_v=F_v(F_v^\top F_v)^{-1/2}\in SO(3).
\]
例如两张空间面用两个不同的私边，绝对连续性给出几乎必然非退化。也可从几个候选中按 \(|a_v\times b_v|\) 取最大。零测集上可测补足。\(R_v\) 随共同共轭作相同的左旋转。对有向边和选定起点的基本面取
\[
 A_e=R_v^\top\operatorname{Ad}_{Y_e}R_w,\qquad
 B_p=(\operatorname{Re}Y_p,\ R_v^\top\operatorname{Im}Y_p).
\]
每根框架分别用本场构造时这两份均为局部规不变量。在两份场中使用同一候选编号但让编号依赖两份场时，下文逐点估计也成立。

令
\[
 a_0=M^{-1}E\sum_e\|A_e(Y)-A_e(Z)\|_F^2,\qquad
 b_0=P^{-1}E\sum_p|B_p(Y)-B_p(Z)|^2 .
\]
定义 \(h_2(t)=-t\log t-(1-t)\log(1-t)\)，端点取连续值。得到
\[
 \begin{split}
 \rho &=\min\left\{\tfrac12,\ 
                \tfrac54\!\left(b_0+\tfrac{3M}{2P}a_0\right)\right\},\\
 \boxed{\displaystyle I(X:Y)
       \ \le\ B+3\log 2+P h_2(\rho)+\tfrac12 L M\sqrt{a_0}.}      \tag{11}
 \end{split}
\]
在 (7) 下最后一项也可换成 (10) 取 \(D=M a_0/4\)。
这一步对所有大场统一，未删去任何有限概率的退化邻域。

证明。分别以 \(R_v^\top\) 任一可测的 \(SU(2)\) 提升转到局部框架，记两场的边为 \(u_e,v_e\)。取逐边最短的号 \(\sigma_e\) 使
\[
 d_e=|u_e-\sigma_e v_e|,\qquad
 d_e^2=2(1-|u_e\cdot v_e|)
 \le \tfrac14\|\operatorname{Ad}_{u_e}-\operatorname{Ad}_{v_e}\|_F^2 .
\]
因为旋转矩阵差的平方为 \(8(1-(u_e\cdot v_e)^2)\)。对面 \(p\) 令 \(c_p=\prod_{\partial p}\sigma_e\)。若 \(c_p=-1\)，沿四根边相加有
\[
        2\le |B_p(Y)-B_p(Z)|+\sum_{e\in\partial p}d_e .           \tag{12}
\]
这里读了整个四元数。只看实部会漏掉半迹接近零的面。平方后用五项 Cauchy 及每边最多六面，得
\[
     \sum_p\Pr(c_p=-1)\le\tfrac54(P b_0+6M a_0/4).
\]
故全部 \(c\) 的熵至多为 \(P h_2(\rho)\)，只用了链式法则和凹性。

在三空间周期及开时间段上，另报沿三个指定空间绕圈的符号积。固定 \(c\) 和三个符号后，任意两份可行的 \(\sigma\) 相差一份顶点中心规变。确实，商在每一面和三个基本绕圈上乘积为一，从一个根沿路径积分就给单值顶点号。给每种可行数据预定任一代表 \(\varsigma_A\)。把其余顶点号与原有框架一起吸收成 (9) 的 \(g\)。这一步只花三个全局位，不按中心缺陷延展成的整片面积计费。若已知三个符号的更小条件熵，也可直接代入。于是 (9) 给 (11)。

[WORDS](WORDS.md) 把有除法的局部框架改成长度至多 18 的原始闭路半迹。若只用归一化读数，(11) 中 \(a_0,b_0\) 分别是选一根边或面所得的一项有界数的平均。每次先生成整份合法联合样本，才独立选取测试位置。

