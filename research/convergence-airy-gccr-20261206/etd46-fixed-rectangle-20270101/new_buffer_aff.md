# BW4 · 用整盒插值费用验收两墙回抽

**PROVED-DRAFT**，接 BW1。固定所选普通段，$P$ 为真实的 $(B,X,Y)$ 联合律。容许任一概率律 $Q\ll P$，对几乎所有 $B$，其两墙联合密度的分离秩至多 $R$。无须匹配任一边缘，分离因子可带符号，完整 $Q$ 非负。以 $\mathcal A(P,Q)=\int\sqrt{dP\,dQ}$ 表示亲和度。有

$$
 \boxed{\mathbb E_{P_B,\nu}J_{\ell,s}
 \ge \left(\mathcal A(P,Q)-\sqrt{R/e^s}\right)_+^2 .}
$$

证明。给定 $B,x$，令 $r_x$ 是真行密度，$q_x$ 是试探的归一化行，均相对真实 $\nu_B$。试探无质量处令 $q_x=0$。用 BW1 的最大行列式基得到 $q_x\le h_B$，$\int h_B d\nu_B\le R$。设 $D_x=\{r_x>e^s\}$，由真边缘 $\mathbb E_{P_{B,X}}\int_{D_x}q_x d\nu_B\le R e^{-s}$。可先逐 $B$ 积分，不要求基的跨记录可测选取。把亲和度在 $D_x$ 与其补集分开，先逐行再对 $(B,X)$ 用 Cauchy，得

$$
 \mathcal A(P,Q)\le
 \left(\mathbb E_{P_{B,X}}\int_{D_x}q_x\,d\nu_B\right)^{1/2}
 +\sqrt{P(D^c)} .
$$

实际 $P(D^c)\le\mathbb E\min(r,e^s)$，右边期望按 $P_B\mu_B\nu_B$ 取。由 BW1 的末次截断即得。整个估计不需逐记录计算 $Z_B^{-1}$，也可把段索引并入 $B$。

**真实配分函数。** 若在全格上真实和试探未归一权为 $e^{U},e^{V}$，令 $\Phi(t)=\log\int\exp((1-t)U+tV)$，全程保留全部 Haar 变量。边缘化只增亲和度，因此可取

$$
 \mathcal A(P,Q)\ \ge\ e^{-\Gamma},\quad
 \Gamma=\tfrac12[\Phi(0)+\Phi(1)]-\Phi(1/2)
 =\tfrac12\int_0^1\min(t,1-t)\operatorname{Var}_t(V-U)\,dt .
$$

第二式假设可两次微分；有限格有界实作用满足。逐次把两半区间二阶余量相加即得。若试探切掉 $m$ 个原面，所有通路同时切断而令秩一，则 $V-U=-\beta\sum t_p$，粗界 $\Gamma\le\beta^2m^2/8$。故 $J$ 至少为 $(e^{-\beta^2m^2/8}-e^{-s/2})_+^2$，但它在原先加细的次序没有用。无物理速率主张。

**更便宜的目标。** 在相同外载下先积掉内部，取正核 $K_B,Q_B$，把插值直接放到两墙有效作用 $\log K_B,\log Q_B$。这时亲和度公式取等号，且 Jensen 费用只会下降，试探秩仍须核对。若能在 $R e^{-s}\to0$ 时将此**整盒**费用压在固定常数内（不必趋零），就可反驳 R3 原分支。旧分支反过来要求每个这样的低秩替代律与原律的边缘亲和度都趋零。尚未证明这条有效作用的费用上界。

来源核对为 [Nielsen，Chernoff information of exponential families，PDF 第 3–4 页](https://arxiv.org/pdf/1102.2684#page=3) 的归一常数几何插值。上面的两墙判据保留真实扫描和真实冻结权，未把试探扫描当作原扫描。
