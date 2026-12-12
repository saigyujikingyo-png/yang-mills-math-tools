# 真平衡点给同阶双向比较

[COUNT](COUNT.md) 的同一普通圆上，一臂有 \(m\) 个互不共步的删除位置。预定对称计数先验 \(a_k=a_{m-k}\)，\(c=a_0=a_m>0\)。条件于计数时，子集分布任意预定。两臂使用互为反射的规则。记
\[
  u=E[K/m\mid\text{本臂场}],\qquad
  b=Eu-\tfrac12,\qquad v=\operatorname{Cov}(u,\Theta u),\qquad
  z(\lambda)=v+b^2,\quad t=\tanh(J/4),
\]
其中 \(J=F(R)+F(R-2ma)-2F(R-ma)\)。在唯一使 \(Eu=1/2\) 的配重 \(\lambda_0\) 处，
\[
 \boxed{\qquad c^2 t\le\inf_{\lambda\in\mathbb R} z(\lambda)
             \le v(\lambda_0)\le t/4 .\qquad}                        \tag{33}
\]
例如取两端各 \(1/4\)，余下的一半在全部中间计数上均分。此时 \(t/16\le v(\lambda_0)\le t/4\)。对 \(m=1\) 直接取两端各一半。式中常数与 \(m\)、格距、空间体积、群和作用参数无关。所有 \(Z\) 都按同一空间和原裸参数计算，删去整片后按剩余时长收费。

## 1　证明

用原热谱 \(\nu_{R-ma}\) 计期望 \(E_*\)，令
\[
 x=\tfrac m2(\lambda+aE),\quad T_k=2k/m-1,\quad
 A(x)=\sum_k a_k e^{T_k x},\quad D(\lambda)=E_* A(x)^2 .
\]
\(A\) 为对称双曲余弦混合。由 [COUNT (1)](COUNT.md) 的计数表，能量按 \(A^2/D\) 改权，给定能量后两次计数独立且同分布。于是
\[
         2b=\frac{E_* AA'}D,\qquad
         4z=\frac{E_* (A')^2}{D},\qquad
         (\log D)'(\lambda)=2mb .
\]
其中 \(A'\) 对 \(x\) 求导。两个端点都有正质量，故唯一真平衡点恰最小化 \(D\)。

设 \(M(\lambda)=E_* \cosh^2 x\)。对称性及 \(|T_k|\le1\) 给
\(A\le\cosh x,\ |A'|\ge2c|\sinh x|\)。另有
\[
 A^2-(A')^2=\sum_{i,j}a_i a_j
 \big[\cosh(T_i x)\cosh(T_j x)-T_iT_j\sinh(T_i x)\sinh(T_j x)\big]\ge1.
\]
这里可直接用 \(A=\sum a_i\cosh(T_i x)\) 和 \(A'=\sum a_i T_i\sinh(T_i x)\)，每项括号至少为 \(\cosh((|T_i|-|T_j|)x)\)。三条界合起来给
\[
     4c^2(1-1/M)\le4z\le1-1/D\le1-1/M.                              \tag{34}
\]
配平极端计数对应的谱斜率 \(\lambda_*=[F(R)-F(R-2ma)]/(2m)\)。直接算
\[
 M(\lambda)=\tfrac12[1+e^{J/2}\cosh(m(\lambda-\lambda_*))],\qquad
  \min M=(1-t)^{-1}.
\]
下端在任意配重成立。上端在 \(\lambda_0\) 用
\(D(\lambda_0)\le D(\lambda_*)\le\min M\)。只取两个端点时两界同时取等。若中间也有计数，\(\lambda_*\) 和 \(\lambda_0\) 一般不同。

## 2　有限校准误差

取 \(G=K/m\)，\(G'\) 为另一臂计数比例，\(\mu=EG\)。给能量时其均值为 \(g\)。按 \(\exp[m\lambda(G+G')]\) 的倾斜求导得
\[
 z'=2m E[(G-\tfrac12)(G-\mu)(g-\tfrac12)],
 \qquad |z'|\le(m/2)\sqrt z .
\]
用到 \(\operatorname{Var} G\le1/4\)。对于 \(z=0\) 先加任意正数再开根，故
\[
 |\sqrt{z(\lambda)}-\sqrt{z(\gamma)}|\le(m/4)|\lambda-\gamma|.
                                                                    \tag{35}
\]
若 \(|b|<\sqrt{c/2}\)，沿 [COUNT (6)](COUNT.md) 积分得
\[
 m|\lambda-\lambda_0|\le\sqrt{2/c}\,
                \operatorname{atanh}(\sqrt{2/c}\,|b|).
\]
这些估计明确区分调权与测量。欲辨别量级 \(t\) 的信号，足够把 \(\lambda\) 调到 \(O(\sqrt t/m)\)。不能从这里推出获得足够多有效样本的代价。用于上界时，直接以实测 \(z\) 的上端 \(U<c^2\) 代入 \(4\operatorname{atanh}(U/c^2)\)。不要求已调到精确根，也不要求对一个很小的平衡偏差作无误差点估。

## 3　相同上端如何接条件分支

设 \(Y\) 是两张完整端片，\(G_0=G-1/2\)。有
\[
    z(\lambda)=E\,|E[G_0\mid Y]|^2 .
\]
因此 [RETURN](RETURN.md) 的同根独立双分支可直接给 \(z\) 上端。这里用 \(1/2\) 作固定中心，免去对总体均值再作一次校正。已知条件只含 \(Y\)，若更新始终锁住某个额外切面，估出的上端会保留那个切面的预测。即使每个格点的有限检验都能吸收该项，也还需低温下的统一数量级。
