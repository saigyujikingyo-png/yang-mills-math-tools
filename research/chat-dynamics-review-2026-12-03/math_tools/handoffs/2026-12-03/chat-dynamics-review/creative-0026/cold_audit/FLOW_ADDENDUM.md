# 有限维流接口补充冷审

日期：2026-12-04

本稿只核查题面给出的两个有限维数学构造，不读取上游证明，不新增生产计算，也不追加测试。**两个接口均成立，但 Jacobian 必须相对于所用体积形式定义，正反流必须互为精确逆映射。** 本稿不提供 Ward 响应、纤维连通性、均匀效率或质量隙结论。

## 1. 明确前提与记号

设 \(M\) 为 \(d=k+r\) 维紧定向光滑流形，\(\Omega\) 为处处非零的正光滑体积形式。以下假定 \(M\) 无边界；有边界时，必须另保证向量场切向边界、流不出界且具有全局逆。也可直接把所需流的完备性作为前提。

\(B_1,\ldots,B_k,R_1,\ldots,R_r\) 为全局光滑实函数。定义联合 Jacobian 标量
\[
dB_1\wedge\cdots\wedge dB_k\wedge dR_1\wedge\cdots\wedge dR_r
=J_{\rm joint}\,\Omega.
\]
“在一点满秩”即该点 \(J_{\rm joint}\ne0\)，并由连续性给出一个满秩邻域。

目标概率为
\[
\mu(dx)=Z^{-1}\rho(x)\Omega(dx),\qquad
0<Z=\int_M\rho\,\Omega<\infty.
\]
可先取 \(0<\rho<\infty\) 几乎处处；允许密度零点的补定义见第 6 节。光滑正密度已满足所需条件。局部支持、冻结的外部背景以及“全部旧信息”确由这些不变量覆盖，依照任务要求作为上游输入，不在本稿重证。

## 2. 余因子场：严格保体积、保旧函数

令
\[
\alpha_i=
dB_1\wedge\cdots\wedge dB_k\wedge
dR_1\wedge\cdots\widehat{dR_i}\cdots\wedge dR_r,
\qquad
\iota_{V_i}\Omega=\alpha_i.
\]
体积形式给出的映射 \(v\mapsto\iota_v\Omega\) 逐点为线性同构，因此 \(V_i\) 是唯一的全局光滑向量场。即使联合 Jacobian 退化，该定义仍然光滑。

各个一形式均为闭形式，故 \(d\alpha_i=0\)。由 Cartan 公式，
\[
\mathcal L_{V_i}\Omega
=d(\iota_{V_i}\Omega)+\iota_{V_i}d\Omega
=d\alpha_i=0,
\qquad
\boxed{\operatorname{div}_\Omega V_i=0.}
\]
这里 \(d\Omega=0\) 因为 \(\Omega\) 已为最高次形式。

对任意光滑 \(F\)，有恒等式
\[
dF\wedge\iota_{V_i}\Omega=(V_iF)\Omega.
\]
若 \(F=B_\ell\) 或 \(F=R_j,\ j\ne i\)，左侧含重复一形式，故
\[
\boxed{V_iB_\ell=0,\qquad V_iR_j=0\quad(j\ne i).}
\]
若 \(F=R_i\)，把首位的 \(dR_i\) 移回其原位置，得到精确符号
\[
\boxed{V_iR_i=(-1)^{k+i-1}J_{\rm joint}.}
\]

在任一满秩点，\(DB\) 的秩为 \(k\)，故 \(\dim\ker DB=r\)。矩阵
\[
\bigl(dR_j(V_i)\bigr)_{j,i}
=\operatorname{diag}\!\left((-1)^{k+i-1}J_{\rm joint}\right)
\]
可逆，所以 \(V_1,\ldots,V_r\) 在该点构成 \(\ker DB\) 的一组基。这一结论限于满秩区域；临界点处允许退化。

紧且无边界保证这些光滑场完备。其精确流 \(\Phi_{i,t}\) 满足
\[
\Phi_{i,t}^*\Omega=\Omega,\qquad
B_\ell\circ\Phi_{i,t}=B_\ell,\qquad
R_j\circ\Phi_{i,t}=R_j\quad(j\ne i).
\]

## 3. 通用精确流的 Metropolis 平衡公式

先统一处理任意完备光滑场 \(V\)，不要求其散度为零。令 \(\Phi_t\) 为精确流，定义相对于 \(\Omega\) 的拉回 Jacobian：
\[
\boxed{\Phi_t^*\Omega=J_t\Omega.}
\]
它满足
\[
J_t(x)=\exp\!\left(\int_0^t
\operatorname{div}_\Omega V(\Phi_sx)\,ds\right)>0,
\qquad
J_{-t}(\Phi_tx)=J_t(x)^{-1}.
\]

固定步长 \(\tau\)，以各 \(1/2\) 的概率提议 \(\Phi_\tau x\) 或 \(\Phi_{-\tau}x\)。定义
\[
a_\sigma(x)=\min\!\left\{
1,\frac{\rho(\Phi_{\sigma\tau}x)J_{\sigma\tau}(x)}{\rho(x)}
\right\},\qquad \sigma\in\{+,-\},
\]
\[
Kg(x)=\frac12\sum_{\sigma=\pm}
\left[a_\sigma(x)g(\Phi_{\sigma\tau}x)
+(1-a_\sigma(x))g(x)\right].
\]

记 \(T=\Phi_\tau\)。正反接受量满足
\[
\begin{aligned}
\rho(x)a_+(x)
&=\min\{\rho(x),\rho(Tx)J_\tau(x)\}\\
&=\rho(Tx)J_\tau(x)a_-(Tx).
\end{aligned}
\tag{3.1}
\]
以 \(y=Tx\) 换元，(3.1) 正好说明正向已接受转移测度
\[
\mu(dx)\,\tfrac12a_+(x)\delta_{Tx}(dy)
\]
等于负向已接受转移测度的转置。拒绝项位于对角线上，本身对称。因此
\[
\boxed{\mu(dx)K(x,dy)=\mu(dy)K(y,dx).}
\]
即 \(K\) 满足原目标概率 \(\rho\Omega/Z\) 的详细平衡，特别地保持该概率。固定点或正反提议重合不影响上述配对。

对第 2 节的 \(V_i\)，\(J_t\equiv1\)，所以接受率严格简化为
\[
\boxed{a_\sigma(x)=\min\{1,\rho(\Phi_{i,\sigma\tau}x)/\rho(x)\}.}
\]
因此第一个接口无需额外 Jacobian 因子。对一般保持 \(B\) 而散度非零的场，使用本节完整的 \(J_t\) 因子，第二个接口同样成立。

## 4. Jacobian 记号中的实质性注意点

若局部坐标中
\[
\Omega=w(x)\,dx^1\wedge\cdots\wedge dx^d,
\]
则正确的量为
\[
\boxed{
J_t(x)=\frac{w(\Phi_tx)}{w(x)}
\left|\det D\Phi_t(x)\right|.
}
\]
因此题面的 \(J=|\det D\Phi|\) 只有在“行列式相对于 \(\Omega\) 的体积标架计算”，或所用坐标使体积密度为常数时，才可直接使用。任意坐标中的裸行列式通常少一个 \(w(\Phi_tx)/w(x)\) 因子，会破坏 (3.1)。也不能把拉回 Jacobian 与推前密度混用：本稿接受比中乘的是拉回 Jacobian。

## 5. 条件中心化与有界差分

设全部旧信息为 \(\mathcal B\)，并假设每个 \(\mathcal B\)-可测函数在提议映射下不变。若 \(\mathcal B=\sigma(B_1,\ldots,B_k)\)，第 2 节已经证明该条件；对更大的旧信息域，仍需上游提供全部不变性。

提议与拒绝均保持旧信息，所以对有界 \(\mathcal B\)-可测 \(h\)，
\[
K(hg)=hKg.
\]
再利用 \(\mu\) 不变性，
\[
\int hKg\,d\mu=\int K(hg)\,d\mu=\int hg\,d\mu.
\]
因此对 \(S=(I-K)g\)，
\[
\boxed{\mathbb E_\mu[S\mid\mathcal B]=0.}
\]
这条证明不需要另行写出光滑纤维上的条件密度，不遗漏 coarea 因子，也适用于临界纤维。若在固定外部背景上进行更新，可逐背景使用该证明，并把被冻结背景并入旧信息。

因为 \(K\) 是 Markov 核，对 \(g\in L^\infty(\mu)\)，
\[
\boxed{|S|=|g-Kg|\le2\|g\|_\infty\quad\mu\text{-几乎处处}.}
\]
这只给出条件中心化的有界差分候选。完整 Ward 恒等式、跨时间得分协方差及目标的非零响应均不是该结论的自动推论。

## 6. 必须保留的边界说明

- **边界与精确逆：**紧性须配合无边界，或另给出边界切向性及完备性。正负提议必须使用互逆映射，且此处各取概率 \(1/2\)；单向流不能直接沿用上述证明。
- **局部截止：**余因子场本身严格保 \(\Omega\)，但再乘任意截止 \(\chi\) 后，
  \[
  \operatorname{div}_\Omega(\chi V_i)=V_i\chi.
  \]
  所以任意局部化并不自动保体积。若上游已经保证支持则无需额外操作；若依赖截止，须满足 \(V_i\chi=0\)，否则使用带 Jacobian 的第二接口。
- **零密度点：**从正密度点提议到零密度点应拒绝；零密度起点可任意补定义，例如设为原地不动，不影响目标测度下的结论。可积密度在零测集上的无穷取值可先修改代表。
- **数值映射：**正负步长的数值近似一般不互为逆。若以数值映射 \(F\) 代替精确流，需要与其真实逆 \(F^{-1}\) 配对，并使用该映射自身的准确 Jacobian；近似逆或近似 Jacobian 不提供本稿证明的精确平衡。
- **局部满秩的范围：**一点满秩保证一个邻域内的切向基，不保证所有纤维连通、任意点可达、接受率下界、统一步长效率或非零 Ward 响应。辅助更新核 \(K\) 也不能据此与物理转移 \(P\) 混同。

**最终判断：**在上述明确条件下，两项数学接口均通过核查。第一项可用原密度比，第二项应使用相对于 Haar 体积的正确 Jacobian。局部支持和全部旧信息保持依照题意由上游承担；本文不增加 Ward 响应、纤维连通性、均匀效率或 Wilson/质量隙结论。至此停止，不追加测试。

