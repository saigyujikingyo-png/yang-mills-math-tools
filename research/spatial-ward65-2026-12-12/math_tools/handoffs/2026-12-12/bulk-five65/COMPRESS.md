# 对全部有界慢方向的确定性再压缩

本页先给一个概率空间引理，再在 [DYNAMICS (531)–(536)](DYNAMICS.md) 的真实平稳原场上重复使用。只需两个时刻的联合分布。\(h_2(p)=-p\log p-(1-p)\log(1-p)\) 采用自然对数。

## 1　可由另一个变量预测的有限划分

取标准 Borel 随机变量 \(Y,W\)，设 \(I=I(Y;W)<\infty\)。给任意实函数族 \(\mathcal G\)，只假设逐个
\[
    |g(Y)|\le M,\qquad
      E\operatorname{Var}(g(Y)\mid W)\le \Delta .
\]
不需对族设可数性或路径连续性。取 \(\delta>0\) 使
\[
          \eta=16\sqrt{\Delta/\delta}\le 1/16,\qquad
          \theta=\eta(1+\log(1/\eta)/\log2)<1 .
\]
\(\eta=0\) 时令 \(\theta=0\)。存在 \(Y\) 的一个确定有限二分树划分 \(C\)，满足
\[
 \boxed{\quad
   \sup_{g\in\mathcal G}E\operatorname{Var}(g\mid C)\le\delta,\qquad
   H(C\mid W)\le\theta H(C),\quad H(C)\le\frac{I}{1-\theta},
   \qquad
   \operatorname{depth}(C)\le
                \frac{C_0 M^2 I}{(1-\theta)\delta}.
 \quad}                                                            \tag{537}
\]
常数 \(C_0\) 为数值常数。\(M=0\) 或 \(\delta\ge M^2\) 时用平凡划分。划分依赖函数族和联合分布，生成结果只读 \(Y\)。以下即使写上确界也只取各个实数上端，无需选择依样本改变的函数。

**证明。** 从平凡划分开始，当前叶号为 \(C\)。若有一根 \(g\) 使
\(v=E\operatorname{Var}(g\mid C)>\delta\)，固定该 \(g\)。给 \(C,W\) 后重抽一份独立同律的 \(\tilde Y\)。写 \(G=g(Y),\tilde G=g(\tilde Y)\)，取每个叶上的条件中位数 \(m=m(C)\)。有
\[
 E(G-\tilde G)^2=2E\operatorname{Var}(G\mid C,W)\le2\Delta,\qquad
             v\le E(G-m)^2\le 3v .
\]
末上端来自 \(|m-E(G\mid C)|^2\le2\operatorname{Var}(G\mid C)\)，由中位数定义及 Chebyshev 即得。

对每个叶，令 \(z\in[-M,M]\) 变化。\(z\ge m\) 切出 \(G>z\)，\(z<m\) 切出 \(G<z\)，相应指示为 \(b_z\)。记
\(p_z=\Pr(b_z=1\mid C)\le1/2\)，
\(q_z=\Pr(b_z(Y)\ne b_z(\tilde Y)\mid C)\)。按距中位数加权积分
\[
 \begin{split}
     E\int |z-m|p_z\,dz &=\tfrac12E(G-m)^2\ge v/2,\\
     E\int |z-m|q_z\,dz
       &\le \tfrac12 E\{|G-\tilde G|(|G-m|+|\tilde G-m|)\}
                                       \le\sqrt{6v\Delta}.
 \end{split}                                                       \tag{538}
\]
第二行因逐样本过界区间就是两值之间，绝对值是凸函数。去掉 \(q_z>\eta p_z\) 的阈值，所损第一行至多 \(\sqrt{6v\Delta}/\eta\le v/4\)。当 \(\Delta=0\) 时无损。每个叶上 \(\int|z-m|\,dz\le2M^2\)，故可在各叶选一个留下的阈值使合计 \(E p_z\ge v/(16M^2)\)。具体可取各叶好阈值的 \(p_z\) 上确界一半以上，无贡献的叶保持不切。令本次新位为 \(b\)，由此
\(H(b\mid C)\ge 2\log2\,E p_z\ge c v/M^2\)。

在给定叶中，若 \(r=\Pr(b=1\mid C,W)\)，两次独立抽取的不同概率即 \(2r(1-r)\)，至少为 \(\min(r,1-r)\)。用条件最优预测和二元熵凹性，
\[
     H(b\mid C=c,W)\le h_2(q_z)
                    \le h_2(\eta p_z)\le\theta h_2(p_z).
\]
最后一式用 \(h_2(\eta p)\le\eta p\log(1/p)+\eta p\log(1/\eta)+\eta p\)，
由 \(h_2(p)\ge p\log(1/p)\) 和 \(h_2(p)\ge2p\log2\) 得
\[
  h_2(\eta p)\le
   \eta\left(1+\frac{1+\log(1/\eta)}{2\log 2}\right)h_2(p)
                           \le\theta h_2(p)
\]
因为 \(\eta\le1/16\)。只需这一末式。

于是每次 \(I(b;W\mid C)\ge (1-\theta)c\delta/M^2\)。把每位的条件信息及条件熵分别相加，信息总和不超过 \(I\)，故在 (537) 的深度以内必定终止，且满足全部熵界。整个划分为确定划分。证明中用于 \(q_z\) 的独立副本只在已给 \(C,W\) 后引入。

## 2　原缝上一次压缩

令 \(X_t\) 表实际平稳 Wilson 片，\(Y_t\) 表以它为中心的 [SPARSE](SPARSE.md) 报告，按 [DYNAMICS §1](DYNAMICS.md) 反射对称化。对全部 \(f\) 假设
\[
    |f(X_0)|\le M,\qquad
      \|f(X_t)-f(X_0)\|_2^2\le \Delta_t,\qquad t\ge 2d .
\]
令 \(g_f(Y_0)=\mathsf D f(Y_0)=E(f(X_0)\mid Y_0)\)。有
\[
 \begin{split}
  E\operatorname{Var}(f(X_0)\mid Y_0)&\le\Delta_t/2,\\
  E\operatorname{Var}(g_f(Y_0)\mid Y_t)
    &\le E|g_f(Y_0)-g_f(Y_t)|^2\\
    &=2\|\mathsf D f\|^2-2\langle f,P_t f\rangle\le\Delta_t.
 \end{split}                                                       \tag{539}
\]
第一式用 (532) 和正半群的单调性，第二式来自 (533)。后者没有逐盒误差。用 (537) 得到共同的确定有限号 \(C=C(Y_0)\)
\[
    \sup_f E\operatorname{Var}(f(X_0)\mid C)\le\Delta_t/2+\delta,
       \qquad H(C)\le I(Y_0;Y_t)/(1-\theta) .                     \tag{540}
\]
对 \(t>2d\)，可用
\[
         I(Y_0;Y_t)
          \le \min\{H(Y_0),\ \log\operatorname{Tr}Q_t^2\}
          \le \min\{H(Y_0),\ \log Z_{2(t-2d)}\}.                  \tag{541}
\]
第一项是基本信息上端。第二项在实际联合律下对密度比的对数用 Jensen，再用 (536)。若已知固定物理时距的 \(I\) 有共同上端，(540) 才给相应的物理层费用。仅用 (520) 的上端仍随截止发散。

## 3　嵌套压缩，当前尺度重新计费

这里给一套显式可重复的参数，数值未作优化。假设全部待测 \(f\) 有 \(|f|\le M\)，且在所用格步 \(v\) 有
\[
         E|f(X_v)-f(X_0)|^2\le L v .
\]
例如单位二范数、谱支撑于 \([0,E_*]\) 的有界族可取 \(L=2E_*\)。令 \(t_0=2d\)，\(t_j\) 逐次为整数格步，\(t_j\ge A t_{j-1}\)，取 \(A=2^{24}\)，\(L>0\)。初始 \(C_0=Y_0\) 为可数号。可递推有限划分 \(C_j=C_j(C_{j-1})\)，\(j\ge1\)，在其他时刻按同一规则取 \(C_j(v)\)，满足
\[
 \boxed{\quad
   e_j:=\sup_f E\operatorname{Var}(f(X_0)\mid C_j)
       \le A L t_j,\qquad
     H(C_j)\le2 I(C_{j-1}(0);C_{j-1}(t_j))
                            \le 2 I(Y_0;Y_{t_j}).
 \quad}                                                            \tag{542}
\]
在 \(j=0\) 仅用 \(e_0\le Lt_0/2\)。相邻报告在真实路径上的联合分布可以测量或积分，始终不以重启转移的分布代替。

证明设 \(g=E[f(X_0)\mid C_{j-1}]\)，另端的相同函数为 \(g'\)。则
\[
    E|g-g'|^2\le (2\sqrt{e_{j-1}}+\sqrt{L t_j})^2\le9 L t_j .
\]
以 \(Y=C_{j-1}(0), W=C_{j-1}(t_j)\) 应用 (537)，取
\(\delta=(A-1)Lt_j\)，\(\Delta=9 L t_j\)。此时 \(\eta\le 1/16,\theta<1/2\)。由塔式正交性 \(e_j\le e_{j-1}+\delta\le A L t_j\)。数据处理给 (542) 的最后上端。若 \(L=0\)，有限格严格正转移使全部这些读数为常数，可取单号。若 \(Lt_j\) 已大于目标误差，只在较短尺度上使用本式。

这些划分可作用在同一真实原带样本上。各尺度都可用之前保留的有限号继续粗分。因每次按当前联合律的信息重新付费，(542) 中的熵前因子没有按层数相乘。它不承诺给出计算划分所需的有效复杂度，也没有给出 \(I(Y_0;Y_t)\) 的固定物理层上端。

## 4　有限维约束的形式

若只知道 \(H(C)\le H_*\)，给定 \(0<\alpha<1\)，取
\(\mathcal A=\{c:\Pr(C=c)\ge e^{-H_*/\alpha}\}\)，则 \(|\mathcal A|\le e^{H_*/\alpha}\)，其外概率至多 \(\alpha\)。对归一实方向 \(f\)，加入 \(|\mathcal A|\) 个线性条件 \(E[f\,1_{C=c}]=0\) 即有
\[
            1=E f^2\le E\operatorname{Var}(f\mid C)+M^2\alpha .
                                                                    \tag{543}
\]
若右端严格小于一，这些条件同时排除整个有界慢族。条件本身可先对原片 \(X_0\) 取后验，故定义在原 \(L^2\) 上且为连续线性泛函。对只求连续奇映射零点的使用也适用。由 (543) 可见，把熵上端直接当成同阶的线性约束个数会少付指数因子。即使 \(H_*=O(R^3)\) 已达到物理体积量级，按本式仍可能需要指数多的条件。只许关于 \(R\) 的固定次幂时，要另有 \(H_*=O(\log R)\) 一类控制，或利用比全标签划分更强的结构。
