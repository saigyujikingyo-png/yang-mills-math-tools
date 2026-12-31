# 多张整片、完整时间臂与逐点非负的长缝

沿 [主峰列](../physical-profile292/Traces.md) 和 [Price](Price.md)。本页**不要求**任一固定份数覆盖峰头。所有核在实际有限格上使用真实整步，沿一份原历史取限。用 [SR4–6](../physical-relay290/Time.md) 的固定二幂 \(q\)，\(a=s/q,\ n=T/a\)。为免混淆，写 \(P\) 表整圈空号律，\(\Pi={\bf1}_{w\le c/2},\ R=\operatorname{rank}\Pi\)，
\[
 U_t=e^{-ct}W_t,\quad H_t=\Pi U_t,\quad
 Z_h=\operatorname{Tr}H_T\ge1,\quad
 Z_P=\Pr_\mu(E)\operatorname{Tr}U_T,\qquad
 Z_P/Z_h=1+O(X^{-1/2+o(1)}).
\]
这里 \(H_t\) 比 [PI8](../physical-profile292/Profile.md) 的同名核多乘 \(e^{-ct}\)。\(W_1\) 的根为 \(y=e^{c-w}\)，故 \(\|U_t\|=1\)，\(R\le C m^2,\ c\sim 1/m\)，\(K\) 是 SR4 保留号表。

## 1　每条缝自己决定暂时多扣哪些同号路径

固定长度 \(t=ja,\ 1\le j\le n\)，只在细网点起止。用短弧的 \(Q_i=W_a\circ h_i\) 和 [SR4 前](../physical-relay290/Time.md) 的 \(I_0,f_i,d_i\)。置
\[
 I(j)=\{i\in I_0:d_i\le1/(4j)\},\qquad
 D_t=e^{-ct}\left(W_t-\sum_{i\in I(j)} Q_i^j\right).
\]
\(I(j)\) 包含 \(K\)。每项对应缝内全部 \(j\) 弧同报一个 \(i\) 的真实路径，事件互斥，故逐点 \(0\le D_t\le U_t\)，\(\|D_t\|\le1\)。不需要 \(D_t\) 有非负算子谱。对 \(1\le t\le T\) 有
\[
 \boxed{\quad\|D_t-H_t\|_{\rm HS}\le
       C_q\big((1+m)e^{-ct/2}+(1+t)e^{-ct}\big)
              \le C'_q m e^{-ct/2}=:\delta_t .\quad}                 \tag{SC1}
\]
这也上控 \(H_t\) 的逐点负部的 HS 范数。

**谱部分。** 对 \(e^{-1}\le y<e^{c/2}\)，
\[
 |y^t-y^a|\le C_q(1+c^{-1})e^{ct/2}|1-y|.
\]
当 \(y\le1\) 用 \(t\le C c^{-1}e^{ct/2}\)；当 \(y>1\)，变量 \(z=\log y\) 上的 \((e^{tz}-1)/z\) 单增。平方求和用 \(\sum y(y-1)^2=O(1)\)。更小的 \(y\) 用固定短时 \(2a\) 的尾和 \(O_q(1)\)，见 [B1](../physical-bands140/README.md) 或 SR4 前。删去头部的 \(W_a\) 只付 \(O(\sqrt R)\)。因而
\[
 \|(1-\Pi)W_t-W_a\|_{\rm HS}\le C_q m e^{ct/2}.
\]

**同号部分。** 记 \(F\) 为列 \(f_i\) 的矩阵，\(S=FF^*\)。[A277.16 第一项](../physical-peakrelay277/README.md) 的证明给
\(\|S-W_{1/4}\|_{\rm HS}\le C\)，\(\|F\|\le C\)。这里只用未做动量压缩的首项，同 [PI8–9](../physical-profile292/Profile.md)。SR4 前有 \(\|W_a-W_{1/4}\|_{\rm HS}\le C_q,\ \sum_{I_0}d_i^2\le C_q\)。删掉 \(I_0\setminus I(j)\) 的列数至多 \(C_q j^2\)，对列矩阵的 HS 误差 \(O_q(j)\)。逐个保留列取 \(Q_i\) 的非负首向量 \(g_i\)，记
\[
 Q_i=\rho_i g_i\otimes g_i+Z_i,\qquad Z_i g_i=0,\quad
 |\rho_i-1|\le d_i,\quad\|Z_i\|_{\rm HS}\le d_i .
\]
这是到 \(f_i\otimes f_i\) 的二范误差定义及最佳一阶逼近。首向量取正向，\(\|g_i-f_i\|\le C d_i\)，可把本征式投到 \(f_i^\perp\)。保留列组成 \(G\) 后有 \(\|G\|\le C_q\)。由 \(jd_i\le1/4\)，\(\sum_{I(j)}|\rho_i^j-1|^2\le C_q j^2\)。对 \(j\ge2\)，\(\sum_i\|Z_i^j\|_{\rm HS}\le\sum_i d_i^2\le C_q\)。故
\[
 \left\|\sum_{I(j)}Q_i^j-W_a\right\|_{\rm HS}\le C_q(1+j).
\]
\(j=1\) 若用到，直接按互斥划分，未保留标签的核平方和 \(O_q(1)\)。综合并乘 \(e^{-ct}\) 得 SC1。最后一步用 \(\sup_{x\ge0}x e^{-x/2}<\infty\)。增加的删号只服务每道缝的证明，整圈 \(P\) 与原 \(K\) 均未改变。

## 2　所有原片和整段原场的联合一范数

把圆分成 \(k\ge2\) 段长缝和 \(k\) 段保留臂，交替排列。缝 \(t_j\ge1\)，臂 \(b_j\ge0\)，共长 \(T\)，端点对齐细网。臂长零表示保留一张完整空间片。保留臂允许读取内部全部原边和时间键，任意联合检验及独立附加币。先设每条缝不长于 \(T/2\)。记
\[
 \sigma(d\text{记录})=
 Z_h^{-1}\prod_{j=1}^k H_{t_j}(y_{j-1},x_j)\,
               U_{b_j}(x_j,d\text{原内臂},y_j).                     \tag{SC2}
\]
按圆序积分端点。\(U_{b_j}\) 表积分后为归首核的正原桥权，零臂只认同端点。该表总质量为一，可能有负值。若 \(\mathcal A=\sum_j\delta_{t_j}\le1\)，则
\[
 \boxed{\quad\|P_{\rm 记录}-\sigma\|_1
              \le C(\mathcal A+X^{-1/2+o(1)}).\quad}                \tag{SC3}
\]
特别可先将 \(\sigma\) 中长缝逐项取正部、取绝对值或换成 \(D_{t_j}\)，各自归一，\(\mathcal A=o(1)\) 时误差同阶。没有对逆号的条件后验作任何近似。

**证明。** 以 \(D\) 替换 SC2 中的 \(H\) 得正表 \(\sigma_D\)，暂保留 \(Z_h\)。其未归一版本就是在**每条缝**排除 \(I(j)\) 的全同号事件，至少有一道这样的缝就已保证整个圈报空。故 \(\sigma_D\le(Z_P/Z_h)P_{\rm 记录}\)。余下只须一次一范估计，便同时控制漏掉的空号质量。

令 \(p_t=T/t\)。每条缝 \(p_t\ge2\) 有
\[
 \|H_t\|_{S_{p_t}}=Z_h^{t/T},\quad
 \|D_t\|_{S_{p_t}}\le Z_h^{t/T}+\delta_t,\quad
 \||H_t|_{\rm ent}\|_{S_{p_t}}\le Z_h^{t/T}+2\delta_t .
\]
最后一项由 \(\||H_t|_{\rm ent}-D_t\|_{\rm HS}\le\delta_t\) 得到，不能把 Schatten 范数当作逐元单调。正部同理。保留臂按 \(\|U_b\|_{S_{T/b}}=(\operatorname{Tr}U_T)^{b/T}\)，\(b=0\) 用算子范数一。逐缝替换，把当前差逐点取绝对值，积分臂内全部原场，逐项对完整闭迹用 Schatten Hölder。每一保留缝的比率至多 \(1+2\delta_t\)，所有保留臂合计比率至多 \(\max(1,\operatorname{Tr}U_T/Z_h)=O(1)\)。当前缝的逐点绝对差只需 HS，除以 \(Z_h^{t/T}\ge1\)。故
\[
 \|\sigma_D-\sigma\|_1\le C\mathcal A e^{2\mathcal A}.
\]
\(H_t\) 的闭迹用同一 \(\Pi\) 及半群性恰为 \(Z_h\)。由正表的支配与 \(Z_P/Z_h\) 估计，补回遗漏事件即得 SC3。在一条缝长过 \(T/2\) 或只有一条长缝时，可在该缝近中点另设零臂再积分掉，必要时改为三等分使每份至多 \(T/2\)。按分开后各段计 \(\mathcal A\)，原 SC2 按半群性恢复。

**可增长的同时性。** 令全部空隙最小值为 \(t_0\)，只需
\[
          ct_0\ \ge\ 2\log(km)+\zeta,\qquad \zeta\to\infty .         \tag{SC4}
\]
一整张网可含 \(\asymp L/\log L\) 个时位。例如用近等长空隙、相容细网向下取整，取 \(k=\lfloor L/(3\log L)\rfloor\)，\(m\le(\log L)/5\)，零臂时 \(ct_0\sim3\log L\)。也可给每臂留 \(O(1/c)\) 时间。这里是总误差趋零，无须按记录基数计费。若要求误差 \(o(1/L)\) 可换成 \(k=\lfloor L/(5\log L)\rfloor\)。给定一份趋罕见的事件还须除以其真概率。

**不用逐点恢复空号。** 若只取相应网的原始联合数据，按 [SP1](Price.md) 用权 \(2(1-F)\) 读取，额外总误差 \(o(1)\)，与菜单规模无关。定量版保留 \(E_\mu|F-\mathbf1_{E^c}|\) 和 \(|1-2\mu(E)|\)。读取 \(F\) 只需加一对对径片，无须把它们插为 SC2 中新的无缝节点。
