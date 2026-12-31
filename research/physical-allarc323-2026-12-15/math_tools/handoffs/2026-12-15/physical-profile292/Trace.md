# 同圈多个不交时段的标号联合律

沿[本目录的同史前件](Traces.md)和 [SR4–6](../physical-relay290/Time.md)。本页对主峰空号支作闭圆计算。不同试验可相隔半周，不要求同放进 SR5 的开窗。全篇 \(O_\infty\) 表示比 \(L\) 的每个固定负幂还小。所有位置、时距和分母预置，算子均在本格。

## 1　缩短每次试验，把腾出的时间归到同一道缝

在细网上取固定 \(k\ge1\) 个按圆周排列、内部不交的时段 \(t_j=l_ja\)，\(l_j\ge8\)，相邻空隙 \(r_j\) 可为零。把最大空隙排在末尾 \(r_k\)，破平手预定。令
\[
 d_*=8a,\quad \tau=\sum_jt_j,\quad D=\tau-kd_*,\qquad
 H_j(i)=\{\text{第 }j\text{ 段全部 }l_j\text{ 条细弧同报 }i\in K\}.
\]
新布局保持第一个起点和 \(r_1,\ldots,r_{k-1}\)，把全部 \(t_j\) 缩成 \(d_*\)，末隙改成 \(r_k+D\)。用 \(H_j^*(i)\) 表新事件。细网空号支 \(P\) 上，
\[
 \boxed{\quad
 \sum_{\boldsymbol i\in K^k}
 \left|P\left(\bigcap_jH_j(i_j)\right)-
      e^{-cD}P\left(\bigcap_j H_j^*(i_j)\right)\right|
 \ \le\ C_k\,m^2/L+O_\infty .\quad}                              \tag{TP7}
\]
这是两份次概率表的一范数界，任一份都只在所有试验成功时留行。可乘**任意**依格变化的联合号表测试 \(|f(i_1,\ldots,i_k)|\le1\)。若直接给定很罕见的成功事件，必须另除该事件质量。换原空号只多付 \(X^{-1+o(1)}\)。新旧布局用的是同一条圆上的两个联合分布，TP7 不断言同一份路径的两个成功指示逐点成比例。

## 2　带全部标号扣除整圈非空项

记 \(u=e^{-ca}\)，\(\mathsf G:\ell^2(K)\to L^2(dx)\) 的列为 \(g_i\)，\(G_i=g_i\otimes g_i\)，\(B_r=\mathsf G^* U_r \mathsf G\)，\(U_0=I\)。\(B_r\) 逐元非负且算子范数 \(O(1)\)。记
\[
 \Pi'=\mathbf1_{\log y>1/T},\qquad
 \Pi=\mathbf1_{\log y\ge c/2},\qquad
 Z_P=\mu(E)\operatorname{Tr}U_T,\quad Z_h=\operatorname{Tr}\Pi U_T .
\]
由 [F277.2](../physical-peakrelay277/Four.md)、[A277.9–11](../physical-peakrelay277/README.md)，
\[
 \operatorname{rank}\Pi'=O(T^2),\quad R=\operatorname{rank}\Pi=O(m^2),
 \qquad Z_P/Z_h=1+O(X^{-1/2+o(1)}),\quad 1\le Z_h=O(m^2).
\]
以下“误差”对整张 \(\boldsymbol i\) 表取绝对值求和。先计算未筛选真迹
\[
 \operatorname{Tr}\prod_{j=1}^k\big((uQ_{i_j})^{l_j} U_{r_j}\big).
\]
把每段核换成 \((u\rho_i)^{l_j}G_i\)，合计误差 \(O_\infty\)。为核实这个一范数，记 \(Q_i=\rho_iG_i+Z_i\)。对第 \(j\) 处误差核逐点取模，按号求和后的 HS 范数至多 \(e^{-ct_j}\sum_i d_i^{l_j}=e^{-ct_j}O_\infty\)。其余尚未替换处按号求和逐点受 \(U_{t_b}\) 控制。已替换处各受 \(U_{t_b}\) 加同样的非负 HS 误差核控制。因此补弧的 HS 范数至多
\[
       \|U_{T-t_j}\|_2+O_\infty
\]
当补弧时长为正，混合项用一个 HS 因子和其余算子范数。若 \(t_j\le T/2\)，首项至多 \(\sqrt{\operatorname{Tr}U_T}=O(m)\)。若 \(T/2<t_j<T\)，因 \(T-t_j\ge a\)，
\(e^{-ct_j}\|U_{T-t_j}\|_2=e^{-cT}\sqrt{F(2(T-t_j))}=X^{-1/2+o(1)}\)。
若 \(t_j=T\) 则 \(k=1\)，直接按 \(\sum_i|\operatorname{Tr} Z_i^n|\le\sum_i d_i^n\) 计。换后真迹表成为
\[
 e^{-c\tau}\prod_j\rho_{i_j}^{l_j}
             \prod_j (B_{r_j})_{i_j i_{j+1}},\qquad i_{k+1}=i_1.   \tag{TP8}
\]

分解 \(B_r=L_r+H_r\)，其中 \(L_r=\mathsf G^*(1-\Pi')U_r\mathsf G\)，\(H_r=\mathsf G^*\Pi' U_r\mathsf G\)。记 \(|M|_{\mathrm{ent}}\) 为逐元绝对值。对任一整网时长 \(0\le r\le T\)，
\[
 \begin{split}
 L_r&= e^{-cr}(I+D_r), &\|D_r\|_2&\le X^{o(1)},\\
 \|\,|L_r|_{\mathrm{ent}}\,\|&\le e^{-cr}X^{o(1)},&
 |H_r|_{\mathrm{ent}}&\le\sum_{p\in\Pi'} e^{-rw_p}|b_p||b_p|^*,
 \qquad b_p=\mathsf G^*\xi_p .                                  \tag{TP9}
 \end{split}
\]
最后不等式逐元取，右端正算子迹为 \(O(T^2)\)，也可限到 \(\Pi'\) 的任意一组谱根。首行的证明是
\[
 \|\mathsf G^*\mathsf G-I\|_2^2=\sum_{i\ne j}\langle g_i,g_j\rangle^2
 \le X^{o(1)},\qquad
 \|(W_a-I)\mathsf G\|_2^2\le C\sum_i\alpha_i^2\le X^{o(1)}.
\]
在 \(1-\Pi'\) 上有 \(\|W_a^b\|\le e\) 对 \(0\le b\le n\) 成立。故对 \((1-\Pi')(W_r-I)\mathsf G\) 展开幂差至多多付 \(en\)。删 \(\Pi'\mathsf G\) 只付 \(O(T)\) HS 范数。零时也适用。

TP8 中全取 \(L_{r_j}\) 的表换成
\[
 e^{-cT}\mathbf1_{\{i_1=\cdots=i_k\}}\rho_{i_1}^{\sum l_j}
\]
的一范误差至多 \(e^{-cT}\sqrt{|K|}X^{o(1)}=X^{-1/2+o(1)}\)。展开含至少一个 \(D_r\) 的项，所有矩阵先逐元取模。一个因子用 HS 范数，余因子作算子范数，迹只再付 \(\sqrt{|K|}\)。各 \(\rho_i^{l_j}\) 一致为 \(1+O_\infty\)。真非空支在同一事件表中贡献恰为
\[
       \mathbf1_{\{i_1=\cdots=i_k\}}\operatorname{Tr}(uQ_{i_1})^n .
\]
两张对角表相差 \(O_\infty\)，因为 \(e^{-cT}|K|=O(m^2)\)。这样在除 \(Z_P\) 前已扣完真正的非空支。没有给带符号的 \(L_r,H_r\) 赋概率意义。

## 3　一个长空隙足以保留所有其它间隙

若 \(\tau>T/2\)，每项至少有一个 \(H_r\) 的剩余展开绝对和至多 \(e^{-c\tau}X^{o(1)}=O_\infty\)。确实在该处用 TP9 的秩一上端作迹，其他因子的逐元模算子范数至多 \(X^{o(1)}\)。此时 TP7 两项都可丢弃。

若 \(\tau\le T/2\)，则 \(r_k\ge T/(2k)\)。含 \(H_r\) 但末隙取 \(L_{r_k}\) 的项多得 \(e^{-cr_k}\)，合计 \(O_\infty\)。其余项在末隙取 \(H_{r_k}\)，其余各隙合并回 \(B_r\)。末隙内再去掉 \(\Pi'-\Pi\)，费用至多 \(C_kT^2 e^{-cr_k/2}=O_\infty\)，用 TP9 及 \(B_r\) 的逐元非负性。去掉各 \(\rho_i^{l_j}\) 仍只付 \(O_\infty\)，因为最后一隙的逐元上端迹至多 \(C R\)。由此
\[
 \boxed{
 Z_P\,P(\cap H_j(i_j))
 =
 e^{-c\tau}
  (\mathsf G^*\Pi U_{r_k}\mathsf G)_{i_k i_1}
  \prod_{j<k}(B_{r_j})_{i_j i_{j+1}}+\varepsilon_{\boldsymbol i},
 \quad \sum_{\boldsymbol i}|\varepsilon_{\boldsymbol i}|=O_\infty .
 }                                                                  \tag{TP10}
\]
若有别的空隙也达到 \(\delta T\)，可在那些位置同时插入 \(\Pi\)，\(\delta>0\) 固定。证明沿同一展开，将任一指定空隙的低部或中部丢弃，各上端的多项式秩由 \(e^{-c\delta T/2}\) 吸收。

在新布局用同一式，乘 \(e^{-cD}\)。只剩末隙的两份峰头核不同。按 TP9 逐元支配，该差的迹费用至多
\[
 C_k e^{-c\tau}\sum_{p\in\Pi} e^{-r_k w_p}(1-e^{-D w_p})
 \le C_k e^{-c\tau} R\,D/(e r_k)\le C_k m^2/L .
\]
用 \(xe^{-x}\le e^{-1}\)，\(D\le\tau\) 及 \(cT\sim L\)。除 \(Z_P\) 得 TP7。整个估计不用把 \(p_i\) 当作均匀先验。

## 4　消掉隐号后的联合分布检验

取一对预定对径片并置
\[
 F=[i_\mu(X_0:X_{T/2})]_0^L/L,\qquad
 A(v,t)=\big([i_\mu(X_v:X_{v+t})]_0^L/L-F\big)_+ .
\]
所有片均可改读各自四、六步环。PI1–3 给 \(F=\mathbf1_{E^c}+o_{L^1}(1)\)，而 \(A\) 只留空号段的权。取上述不交布局且每段 \(8a\le t_j\le T/2\)。原位置可不对齐网点，先把每个端点向下取整到细网，时段长仍至少 \(8a\)，各隙非负，再作 TP7 缩短。记新位置 \(v_j^*\)。若 \(\phi_j:[0,1]\to[-1,1]\) 为一致 Lipschitz、\(\phi_j(0)=0\)，则
\[
 \boxed{\quad
 E_\mu\prod_{j=1}^k \phi_j(A(v_j,t_j))
 = e^{-c\sum_j(t_j-d_*)}
   E_\mu\prod_{j=1}^k \phi_j(A(v_j^*,d_*))+o(1).
 \quad}                                                             \tag{TP11}
\]
取整只变 \(O_k(ca)\) 的指数，包络多或少的端弧按 [Path §1](Path.md) 计。PI1 在单份 \(A\) 上换成 \(\mathbf1_E\sum_i (\ell_i/L)\mathbf1_{H_j(i)}\)，再用 TP7。误差对原位置一致。若一段宽于半周，反向两片分数会读到短补弧，TP11 未在该范围作此替换。

特别地，所有正整数混合矩都归到短距布局。某个幂为零则跳过那一段，按正幂的子布局缩短。各子布局通常不同。对 \([0,1]^k\) 上固定连续联合测试，可用多项式一致近似。此法保留标号之间可能存在的相关，不把短距读数改成独立副本。

## 5　一个边界上的完整有限维分布

当 \(\theta=\sum_K p_i\to1\) 时，任何固定个短段在 \(P\) 下同时成功的概率趋一，由 SR6 逐段求并。于是对每个子集 \(B\)，
\[
 P\{\forall j\in B,\ \cup_i H_j(i)\}
         =\prod_{j\in B} e^{-ct_j}+o(1).
\]
TP7 对 \(B\) 重新排末隙即可。固定维二值表用容斥得出延续指示到独立 \(\operatorname{Bernoulli}(e^{-ct_j})\) 的 TV 趋零。相邻段、相隔半周或若干相距很远的段都允许。这里指是否仍在同一连续段内。没有推出跳入哪个号也独立。

若更强地 \(\mathcal H/L\to1\)，则 \(\theta\to1\)，\(\sum p_i(1-\ell_i/L)=o(1)\)。SR6 和远距前缀界使每个成功段的权除以 \(L\) 可在绝对均值中改成一。此时对 [TP2–5](Path.md) 的任意固定菜单，所有实得密度除 \(L\) 后的联合律，有下面的可见预测，按有界 Lipschitz 测试误差 \(o(1)\)。

* 概率 \(1/2\) 取一个含全部位置的单位权块。
* 另 \(1/2\) 沿每条相邻有向边独立以 \(e^{-cd}\) 连通两端，取所得连通分量为单位权块。由 TP3–5 的计数式输出整组分数。

最长间隔 \(d\ge T/N\) 的成功概率为 \(o(1)\)。在细网交界处，端点多算或少算一弧的误差已由 SR6 付清。故去掉最长边后稠密一段跨过半周也不会另添连接。该预测在 \(\mathcal H/L\to1\) 的边界无需再读短段的联合分布。若某种实际上测到的固定混排违背这一联合律，则该边界不能成立。没有反过来以该预测验证主峰前件。
