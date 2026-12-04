# 双端规范信息的差额与可实施的扫描修补

## 命题的范围

有限普通各向同性 SU(2) Wilson 时间真空，空间普通周期盒各边至少 4。用正时间规范代表 \(T=MKM\) 的 Perron 变换 \(P\)，仅对规范不变中央源作物理结论。源及源表均为同一个 \(L^2(\pi)\) 对象。固定整数半宽 \(R\ge2\)，取真实平稳有限段 \([-R,R]\) 的路径律。以下不自动识别有限热圆、扭曲接缝或选定的连续相。

## 1. 两个端域一般不等价

规范群作用同时保 \(P\) 及 \(\pi\)，因此轨道过程 \([X_t]\) 是 Markov，转移是物理限制。单端预测 \(P^sf(X_s)\) 对规范不变 \(f\) 也是不变函数。

双端时令
\[
Q_r=E[\cdot\mid X_{-R},X_R],\qquad
Q_o=E[\cdot\mid [X_{-R}],[X_R]],\qquad \mathsf Jf=f(X_0).
\]
因 \(Q_oQ_r=Q_o\)，对任一有限源列算子 \(W\)，
\[
W^*\mathsf J^*(I-Q_o)\mathsf JW
=
W^*\mathsf J^*(I-Q_r)\mathsf JW+
[(Q_r-Q_o)\mathsf JW]^*[(Q_r-Q_o)\mathsf JW].
\tag{1}
\]
最后一项是完整正半定预测差 Gram，不能从单端规范不变性中省略。

四态控制的真实核、原始与物理预测、正本征值和全部有理结果见 [检查代码](check_interface.py) 与 [冻结结果](interface_results.json)。同一中心化 \(f=a\) 上，
\[
V_o=15/17,\quad V_r=412563/468160,\quad
V_o-V_r=8829/7958720>0.
\]
这是严格正自伴链，物理配对与原表示相同。它否定的是免费识别两个条件域；没有提供 Wilson 反例或无隙模型。

## 2. 原始整色扫描为何停在错误的端域

将空间链接按共空间基本面的冲突图着色，至多 13 色。每个 \(Q_c\) 对所选颜色的全部内部时间列作原条件更新，固定其他变量及两端原始片。

给定外部后，每列密度为
\[
\exp\!\left[\beta\sum_tq_t\cdot q_{t+1}+
\sum_t h_t\cdot q_t\right]\prod_t dq_t,\qquad |h_t|\le4\beta.
\]
同色各列条件独立。任意正后续消息下，单臂的最大相关至多 \(\tanh\beta\)。张量化给对任意中央物理源的原始算子比较
\[
D_2=I-P^2\succeq c_\beta\,\mathsf J^*(I-Q_c)\mathsf J,\qquad
c_\beta=\operatorname{sech}^2\beta.
\tag{2}
\]
此处省去的是活动链接数量的损失，不是不同颜色之间的相关性。

\(K=\sum p_cQ_c\) 固定原双端，所以 \(\mathsf J^*(I-K^m)\mathsf J\preceq\mathsf J^*(I-Q_r)\mathsf J\)，即使 \(m\) 无限大也不恢复式 (1) 的差额。引用物理桥的下端时，必须修改扫描或另估差额。

## 3. 端点规范热浴不需要 Perron 输入

有限段的平稳密度相对片 Haar 为
\[
\rho(x_{-R:R})\propto
\psi(x_{-R})\psi(x_R)
\prod_{t=-R}^{R-1}M(x_t)K(x_t,x_{t+1})M(x_{t+1}).
\]
在任一端片对单顶点做规范变换。端 \(\psi,M\) 不变，唯一变化的是最近内片的电核。每条入射边对群元的四元数坐标实线性，最多六条边，故真条件密度为
\[
d\nu(g)\propto e^{h\cdot g}\,dg,\qquad |h|\le6\beta.
\tag{3}
\]
该更新只移动端片，在中央片没有任何变化。不同端的更新可在给定内部后分开进行。空间顶点无共边时，群元的条件律分解；偶周期图用两种顶点颜色即可。

精确定义无需选择规范截面。令 \(\mathcal H\) 为某端单顶点或独立顶点色的紧子群，参考 Haar 在其作用下不变。定义
\[
Q_{g,\mathcal H}F(x)=
\frac{\int_{\mathcal H}F(hx)\rho(hx)\,dh}
{\int_{\mathcal H}\rho(hx)\,dh}.
\tag{4}
\]
右移 Haar 说明它在 \(\mathcal H\) 轨道上恒定；向任意轨道不变测试积分得到原 \(\rho\) 配对。这正是原路径 \(L^2(\rho)\) 的条件期望，因而正、自伴且幂等。稳定子由 Haar 推前自动计入。

例如从 Haar 提议 \(g\)，以 \(e^{h\cdot g-|h|}\) 接受给式 (3) 的精确样本。接受率有正下端 \(e^{-|h|}\)。该简单存在性实现可能昂贵；可采用任何已认证的精确 vMF 算法。不能把这个正接受率当作整个 slab 的共同混合率。

## 4. 修补后的扫描定理

让 \(\widetilde K\) 为全部内部 \(Q_c\) 与足以生成两端规范群的 \(Q_{g,\mathcal H}\) 的固定正概率混合。有限段正密度与乘积 Haar 等价。内部全部色更新的共同固定空间是原双端信息；再与端点规范更新的固定空间相交，恰为双端轨道信息。因此
\[
\ker(I-\widetilde K)=\operatorname{ran}Q_o,\qquad
\widetilde K^m\to Q_o\quad\text{强收敛}.
\]
这是正自伴收缩的谱定理，不给收敛率。这里一项扫描步指按冻结概率选择并执行一个整色内部更新或一个端点顶点色更新；固定次序的整轮更新不能未经证明替换成同一个正自伴混合。对
\(T_m=\mathsf J^*(I-\widetilde K^m)\mathsf J\)，
\[
0\preceq T_m\preceq V_o,\quad
T_m\preceq mT_1,\quad
T_m\uparrow V_o.
\tag{5}
\]
端点投影满足 \(Q_g\mathsf J=\mathsf J\)，所以 \(T_1\) 中只有颜色项，总权至多 1。由 (2)，
\[
D_2\succeq c_\beta T_1\succeq(c_\beta/m)T_m.
\]
当 \(b\ge2\) 时，
\[
\boxed{D_b\succeq k_{b/2}((c_\beta/m)T_m)
\succeq k_{b/2}(c_\beta/m)\,T_m.}
\tag{6}
\]
第一步在全物理空间使用算子单调分式，第二步对 \(0\le T_m\le I\) 使用标量功能演算。这里无有限压缩 Jensen 偷换。

四态有理控制中，中心、左端规范、右端规范各以 \(1/3\) 更新。\(T_{32}=0.8823507931389847\ldots\)，超过旧固定原始端点的极限 \(V_r=0.8812435919\ldots\)，趋向 \(15/17\)。检查只说明接口差额和修补确实可辨别。

## 5. 相对误差及需要的速度

同一真实外样本出发，若每步实际实现的全条件核相对精确核有密度比 \(e^{\pm\epsilon_j}\)，则完整轨迹和端点的概率律比值在 \(e^{\pm\sum\epsilon_j}\) 内。以非负的同源差平方测量 \(\widehat T_m\)，就有
\[
T_m\succeq e^{-\sum_j\epsilon_j}\widehat T_m.
\]
不需假定近似链保真实平稳律；\(\widehat T_m\) 只是该平方差的二次型，不冒充 \(I-\widehat K^m\)。外样本、未来均值与统计误差分别支付。只控制某一中央边际的密度不能替代后续扫描需要的全更新窗口密度。

若同一源族上 \(V_o\succeq\eta D\)、\(T_m\succeq\gamma V_o\)，且 \(m\le Cbc_\beta\)，式 (6) 给
\[
W^*D_bW\succeq\frac{\eta\gamma}{1+2C}D.
\tag{7}
\]
此为条件定理。现在可明确研究 \(\widetilde K\) 在实际晚态上的源加权恢复速度，而无需一开始证明整个辅助链的全 \(L^2\) 谱隙。所有源若只给固定两列表，依旧没有覆盖任意晚阶。

普通无限时间真空的两条外半路径在给定各自端点后，对轨道的条件律只依赖端点轨道。有限热圆的外弧连接两个端点，可能继续携带相对规范取向；其接缝与外域不能借本节自动消去。

证明由根、两名 Sol 交叉重推；更细的独立解释见 [UV 冷审](sol_uv_buffer/SAME_BRIDGE_AUDIT.md) 和 [时间列冷审](sol_fisher/COLUMN_AUDIT.md)。
