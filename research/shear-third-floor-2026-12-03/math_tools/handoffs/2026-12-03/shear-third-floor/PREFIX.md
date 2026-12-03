# 保留公共噪声消去的原 Wilson 调和前缀

沿用 [wall-cycles 第五节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/992f30816d5fd3ca1429ac3e61ab82c4dc7a7aa9/research/propagated-inner-arms-2026-12-03/scalar/shear_wall_cycles.md)。将墙揭示到单根原链接，交换两种拼法的先验各半。固定一个真前缀 \(x\)，标签后验为 \(t,1-t\)。以下公式在标签内保持全部未读场的积分。可用于未作规范商的普通墙，或在接缝以正混合实现的中性墙。若选择不是单根链接，或一根链接在同一作用项中出现两次，须重做核。

## 1. 交叉平方

令 \(a=6\beta,\ Z(v)=\int_{S^3}e^{v\cdot u}d\sigma(u)=2I_1(|v|)/|v|\)，零点取一。固定其余场时本边热浴为 \(R_v(u)=e^{v\cdot u}/Z(v)\)，\(|v|\le a\)。各标签按真前缀给定、把本边积分掉以后，取剩余场产生的钉向量分布 \(\lambda_\pm\)。特别地，余场的未归一作用权须含已积分的 \(Z(v)\)。若有缝或其他潜在标签，按同样后验积分。令
\[
 f=E_{\lambda_+}R_v,\quad g=E_{\lambda_-}R_v,\quad
 p=tf+(1-t)g,\quad \nu=\lambda_+-\lambda_- .
\]
有限 \(\beta\) 下令 \(m=e^{-a}/Z(a),\ M=e^a/Z(a)\)，其中标量参数表示模。因 \(|(\log Z)'|\le1\)，\(m\le f,g,p\le M\)。于是
\[
 D_x=\int(f-g)^2d\sigma=
 \iint {Z(v+w)\over Z(v)Z(w)}\,d\nu(v)d\nu(w).                         \tag{P1}
\]
这里两个同标签项各需相互独立的条件余场，交叉项带负号。先对标签各自积分再作差，保留公有混合成分的一切抵消。方向均匀、模固定的钉和零钉都给 \(f=g=1\)，式 (P1) 严格为零。两者逐样本热浴比较会得到严格正成本。

按上游的调和权 \(\omega\) 取前缀。由 \(\int p=1\) 和
\(fg=p^2+(1-2t)p(f-g)-t(1-t)(f-g)^2\)，有
\[
 \alpha_i=E_\omega t(1-t) I_x,\quad
 I_x=\int{(f-g)^2\over p}\,d\sigma\in[D_x/M,D_x/m].                   \tag{P2}
\]
若改用 [wall-chord](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f3c98533540930ac289023f89b0d8e27ba855287/research/propagated-inner-arms-2026-12-03/scalar/shear_wall_chord.md) 的单侧链，单个条件 \(H^2\) 则在 \([D_x/(8M), D_x/(8m)]\)。两个前缀权不能混用。

## 2. 给分母加精度，界宽可控

令 \(B=1-p/M\)，\(D_j=\int(f-g)^2 B^j\,d\sigma\)。对每个 \(k\ge0\)，
\[
 M^{-1}\sum_{j=0}^kD_j+D_{k+1}/M\le I_x
 \le M^{-1}\sum_{j=0}^kD_j+D_{k+1}/m .                                \tag{P3}
\]
这是几何余项的点态界。上端单调下降，下端单调上升，宽度至多
\((1/m-1/M)(1-m/M)^{k+1}D_x\)。
\(D_j\) 只需两个带符号的独立标签副本，以及 \(j\) 个按 \(t,1-t\) 混合的独立余场。用
\(\int\prod R_{v_i}=Z(\sum v_i)/\prod Z(v_i)\)
展开。每个 \(1-R_v/M\) 非负，实测宜先把同一对照中的差和乘积合成，再用有控制的球积分或有理区间核。高阶展开会有抵消，未经控制的浮点差不能充当严格上端。全局 \(m/M=e^{-12\beta}\) 很小，(P3) 有收敛性，生产效率还需更紧的**混合密度**局部下端。

另有对数振幅上端。用 \(e^{v\cdot u}\) 的 \(n\) 次 Taylor 截断，单密度一致误差至多 \(\epsilon=e^a a^{n+1}/(n+1)!\)，因 \(Z\ge1\)。球面次数至多 \(n\) 的空间维数 \(d_n=\sum_{j=0}^n(j+1)^2\)，再生核对角由旋转不变和迹等于 \(d_n\)。故
\[
 \|f-g\|_\infty\le B_n=\sqrt{d_nD_x}+2(1+\sqrt{d_n})\epsilon,\qquad
 \operatorname{osc}\log(f/g)\le2\log(1+B_n/m).
\]
同一个球谐近似还给可算的 \(m_x\)。若网格覆盖弦半径 \(\delta\)，则 \(|\nabla\log p|\le a\) 在单位球内成立，故可用
\(\max(m,e^{-a\delta}\min_{\rm 网格}p)\) 作 (P3) 的分母下端。若改估 \(\min(f,g)\)，可同样改进振幅界。网格上先用真实余场积掉未读变量。仅根据少数经验样本的最小值会漏掉统计误差。

## 3. 原场验收与真正缺口

若逐步有联合上端 \(u_i<1\) 控制 (P2)，则 \(\sum_i-\log(1-u_i)\) 是直接的充分预算。要在物理盒边长参数 \(L\) 上达到 \(O(\log L)\)，仍需原 Wilson 真前缀上的这些带符号积分。次序可事先固定，在每一步依已读信息改变顺序时，两标签须用同一可预测规则。绕行时间圆、中心扇区和邻圆位移照原文另验。

第 265 阶段原 24 根、八库、72 份档案的旧工作上端仍为弦预算的 20.91174246 倍。逐对热浴在固定经验边际的障碍仍为超过 3.8127 倍。两数均不是 (P2) 的测定值。原八库同一臂的自配也不能替代 (P1) 的独立同标签副本。最小补测为同一真前缀的正负两种拼法各两份独立余场，先报 \(D_x\) 的两侧误差，再确定是否值得新增分母副本。
