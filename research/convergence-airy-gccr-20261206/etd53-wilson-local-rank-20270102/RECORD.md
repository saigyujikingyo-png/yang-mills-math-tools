# RC · 在同一删键记录上同时读取加倍正变差和低能计数

**PROVED-DRAFT / CONDITIONAL**。合并 [FL2–5](FLOW.md)、[CC2–3](CAUSAL.md) 与 [ETD52 MC3](../etd52-dyadic-wilson-spectrum-20270101/COUNT.md)。只用普通周期、全部扇区。新步骤是对**同一档的一个记录相关算子取二次和四次迹**，避免逐根误差乘未知秩。没有假设连续极限、空间关联衰减或能级分离。

## RC1 · 算子与精确的有限格比较

记 P 为归一后的可逆 Markov 传递（可逆指满足细致平衡，不要求算子存在有界逆），$\pi$ 为平稳律。$F(u)=\log\operatorname{Tr}P^u$。选整链的一档 s 为 4 的倍数，令 $m=s/4$。取 [FL4](FLOW.md) 长度 t 的删键记录，$Cf=\mathbb E[f(X_0)\mid A]$，记录律为 $\nu$，J 将记录时间反射。记
$$
 H=C P^m C^*,\qquad G=C^*C,\qquad B=C^*JC .
$$
H 是两份向外记录的相关核，正半定、保持常数、核非负。这里用真正平稳记录，计算时需要真空，不能用普通有限圆的单片边缘直接代换。令 $D(A)$ 为各隐藏管的对数交叉比上端之和。对 $k=2,4$ 有
$$
 F(k(m+t))-k\,\mathbb E_{\text{圆 }k(m+t)}D(A_1)
 \le \log\operatorname{Tr}H^k\le F(km). \tag{RC1}
$$
圆期望是**原 Wilson 周期场**上任一指定 t 段的读数。可直接把下端改成减去 k 段期望之和。

证明。上端由收缩性和 Schatten 理想不等式。下端令 $Y=CP^{m/2}$，$Y^\ast JY=P^{m/2}BP^{m/2}$，有
$$
 \|Y^\ast JY\|_k\le\|Y\|_{2k}^2=\|H\|_k .
$$
因为 k 偶，左端 k 次方是 $\operatorname{Tr}(BP^m)^k$。按 [FL4](FLOW.md) 的条件边缘重抽，B 是给定同一条记录后将两端独立抽取的转移。固定记录时，重抽联合律相对于原联合律的密度在 $[e^{-D},e^D]$。两侧的已知坐标保持相同，比较只对余下的端点。将 k 条这样的边与 k 条正的 m 步边交替闭合，原来的权重为 $e^{F(k(m+t))}$，归一后恰为原场圆律，因为首根因子消去、真空向量沿圆望远镜抵消。故比值至少为该圆上 $\mathbb E\exp(-\sum_a D(A_a))$，用 Jensen 即得。

这里的迹积分可先在固定格用有界 m 步核连接各段。对 k 个独立的平稳端点对 $(X_a,Y_a)$，积分 $\prod_a P^m(Y_a,X_{a+1})$，核相对于 $\pi$，下标循环。各对取原联合律时给 $\operatorname{Tr}P^{k(m+t)}$，取重抽联合律时给 $\operatorname{Tr}(BP^m)^k$。每个端点的边缘为 $\pi$，段内并不独立。先把连续的 m 步核一致逼近为有限分离和并直接相乘，随后取极限。一致收敛也给 Hilbert–Schmidt 收敛，因 $k\ge2$ 且 B 有界，乘积迹收敛。没有将奇异的条件律按全空间点密度处理。

## RC2 · 一致可和的误差，无须先证热迹有界

取 [FL1](FLOW.md) 几何，$s_0\asymp H_+$ 为 4 的倍数，$s_i=2^i s_0$ 到 $s_M\asymp n$，$w_s=V/s^3$，$q_s=F(s)/w_s$。令 $t=\lceil C_p\log s\rceil$，$p>0$ 固定，常数可依赖裸参数与 $\log n$ 的上下比。单段由 LS4 和 FL2 的标记估计
$$
 \mathbb E_{\text{圆 }k(m+t)}D
 \le C V(e^{-ct}+\beta e^{-c\beta\lfloor t/(m_0+1)\rfloor})
 \le C_p w_s s^{-p},\qquad m_0=\lceil C_0\log(e\beta)\rceil .
$$
因 $s\ge\beta^{1/13}$ 最终成立，可令段数统一足够大。这里仅需**一阶矩**。F 是正指数和的对数，凸且非增，故 $F(u)-F(u+h)\le 2h F(u/2)/u$。令
$$
 z_i=\frac{\log\operatorname{Tr}H_i^4}{w_{s_i}},\quad
 y_i=\frac{\log\operatorname{Tr}H_i^2}{8w_{s_i}},\quad
 \eta_i=64t_i/s_i .
$$
则
$$
 0\le q_{s_i}-z_i\le \eta_i q_{s_i/2}+C_p s_i^{-p},\qquad
 0\le q_{s_i/2}-y_i\le\eta_i q_{s_i/4}+C_p s_i^{-p}. \tag{RC2}
$$
量级 $\sum_i\eta_i=O(\log s_0/s_0)$，不随档数累计。锚点及向前两档 q 由 MC1 有界或另行核验。每个 $H_i$ 可不同；不能将两个档的核当成同一个热半群。

**结论一。** 在上述锚点下，
$$
 \mathcal P(A)=O(1)
 \iff \mathcal P(z)=O(1)
 \iff \sum_{i=1}^M [z_i-y_i]_+=O(1).\tag{RC3}
$$
由 MC3 只需处理 q。若 q 的正变差有界，则 q 有界，RC2 的两组绝对误差可和且为 $o(1)$。若 z 的正变差有界，z 有界，由 RC2 第一式和最终 $\eta_i<1/2$ 先得 q 有界。最后，令 $b_i=[z_i-y_i]_+$，则
$$
 q_{s_i}\le(1+\eta_i)q_{s_{i-1}}+b_i+C_p s_i^{-p}.
$$
若 b 的和有界，乘积 $\prod_i(1+\eta_i)$ 一致有界，因此 q 一致有界，再对同一式的上跳求和。两路均无循环假设。RC3 的最后一项用**档内**同一个核的二、四次迹，直接比较两个温度。

**结论二。** 若还需保留固定物理末档的总量，$q$ 有界时 $F(s_M)-\log\operatorname{Tr}H_M^4=o(1)$。对 $E=O(1/n)$，只在末档加大 $C_p$ 使 FL5 的 $\delta=O(n^{-2})$。右侧阈值为正时，
$$
 \#\{\lambda(H)\ge e^{-mE}\}\le N_P(E)
 \le\#\{\lambda(H)\ge e^{-mE}(e^{-tE}-\delta)\}.
$$
故不用假定能级分离即可夹住重数。若只需上端，RC2 与 $\log N(E)\le sE+F(s)$ 已够。

## RC3 · 有限窗口只看删键后的谱投影

各档在 $L^2(\nu_i)$ 中令 $D_i(x)=\#\{\lambda(H_i)\ge e^{-x/4}\}$，$Q_{16,i}(x)$ 依 CC2 用该投影和记录概率定义。注意常数方向也计入。令
$$
 X_i=\max(1,2\log\operatorname{Tr}H_i^2),\qquad
 I_i=\int_0^{X_i}[D_i(x)^6Q_{16,i}(x)]^{1/8}\,dx .
$$
把 CC2 的核换为 H，幂 m 在该引理中取 1，能量阈值取 $x/4$。于是
$$
 [z_i-y_i]_+\le \frac{\log(2+I_i)}{w_{s_i}}.\tag{RC4}
$$
理由是 $e^{-x}D_i(x)$ 在窗内由 CC2 控制，窗外用 $D_i(x)\le e^{x/2}\operatorname{Tr}H_i^2$，尾积分至多 2。只需 H 的量，不需找回被删键的特征函数，也没有以小的逐根扰动去估计指数多的能级。

例如若整个窗口 $D_i^6Q_{16,i}\le C$，则 $I_i\le C^{1/8}(1+16w_{s_i}q_{s_{i-1}})$。故 $b_i$ 上端至多
$[\log(C'(1+w_{s_i}))+q_{s_{i-1}}]/w_{s_i}$。代入 RC2 后用 $\sum_i(1+\log(1+w_{s_i}))/w_{s_i}=O(1)$ 先得 q 有界，再得 RC3。此条件只是充分的。CC4 的临界反推针对原投影，不能移植为已证明的记录秩估计。

**检验边界。** 记录仍包含大量连续变量。尚无对全部记录核的统一上跳界或 CC 型有效秩下界。在原 Wilson 上只用了一次独立管选择。重复多色删除会改变条件律。RC1–4 的有限核验证见 [record.py](record.py)，包含有非正特征值的反射压缩和不能直接假定记录可分辨的对照。
