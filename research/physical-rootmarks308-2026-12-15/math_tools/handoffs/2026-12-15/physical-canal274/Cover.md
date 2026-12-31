# 把限制谱的对数能量换成短覆盖弧的统计量

沿 [CNL1–6](README.md)。假设 \(\mathcal E\) 不成立，取 [CHG4](Charge.md) 的固定非负单位本征列 \(g\)，换回 \(H[V]\) 的能量 \(\lambda\)。令 \(0<h\le1\)，由 [CWL10–11](Wall.md) 在整圈有
\[
 \begin{aligned}
  G(h)&=\varphi_R(M_{\mathbb S} L_{[h,4]}-J)\\
      &=K^{-1}\operatorname{Tr}_R S_V(4-h)(S_C(h)-S_V(h)).
 \end{aligned}                                                      \tag{CCV1}
\]
若 \(M_{\mathbb S}\) 缩成零，按 XMA14、10 已有等域，此处分支不会有这种情形。

在 \(V\) 的 \(R\) 内本征表上展开。每一列 \(g'\) 和对应能量 \(\lambda'\) 有
\(\sum_j\nu_j|\langle e_j,g'\rangle|^2=\lambda'\)，因为该列属于大域且两型一致。因此
\[
 KG(h)\ge e^{-4\lambda}\sum_j|\langle e_j,g\rangle|^2
     (e^{-h(\nu_j-\lambda)}-1+h(\nu_j-\lambda)).
                                                                     \tag{CCV2}
\]
证明先固定左热步的一列，用该列的一阶项和为零，补进指数后各项非负，方可丢去其余列。没有假定两个算子同时对角或差在二次型序非负。

当 \(\nu_j\ge\max(2\lambda,2)\)，且 \(h\ge 2/\nu_j\)，括号至少为 \(h\nu_j/(2e)\)，由 \(x\mapsto(e^{-x}-1+x)/x\) 单增且在一处值为 \(1/e\)。积分后用固定列的有限型能量吸收常数和小能量部分，得
\[
 F_g(t)\le C\left(1+\int_{1/t}^{1}G(h)\frac{dh}{h^2}\right).
                                                                     \tag{CCV3}
\]
例如 \(\nu_j\ge 2\) 的积分在对数尺度上付
\(\log\min(t,\nu_j/2)\)，与 CNL4 所用对数差至多 \(\log4\)。

\(M_{\mathbb S}\) 平移不变。按 [LCV16–17](../physical-latticearc272/Cover.md)，
\[
 \begin{aligned}
 4G(h)&=\varphi_R\big((M_{\mathbb S}-J)(h-W_*)_+\big),\\
 \int_{1/t}^1(h-W_*)_+\,\frac{dh}{h^2}
   &=\log(1/z)-W_*(1/z-1)\quad\text{若 }z=\max(1/t,W_*)<1 .
 \end{aligned}                                                      \tag{CCV4}
\]
否则积分为零。第一行直接数可容长 \(4-h\) 的空弧，它至多有一条，起点总余长为 \((h-W_*)_+\)。空集项因 \(J\le M_{\mathbb S}\) 被扣除。非空时 \(W_*>0\) 几乎处处，因为 LCV15 排除了孤立点。

所以 CCV3 的右边可用常数乘 CNL6 控制。结合 CNL5，
\[
 \boxed{\varphi_R\big((M_{\mathbb S}-J)\log^+(1/W_*)\big)=\infty .}
                                                                     \tag{CCV5}
\]
更一般，若对某个固定正长 \(B\)，沿无界列
\(N_B(t)=O((\log t)^{-\beta}),\ 0<\beta<1\)，则 CCV5 的对数改为其 \(1-\beta\) 次幂仍发散。因为若它可积，用
\(\min(y,L)\le y^{1-\beta}L^\beta\) 和逐点小量，取 \(y=\log^+(1/W_*),L=\log t\) 得 CNL6 是 \(o((\log t)^\beta)\)，矛盾。同样适用 CNL5 另两量。这里 \(\beta\) 只指尾幂，与裸耦合无关。

只求等域时，可用 \(P-J\) 代 \(M_{\mathbb S}-J\) 测有限性。反过来，零对数容量并不禁止无孤立点的闭集，有限总质量也不保证 CCV5 的对数可积，故尚不能据此认定等域。
