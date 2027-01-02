# FL · 一对共同时间边界，及累计响应在空间键上的分配

**PROVED-DRAFT。** [FR7](FAR.md) 的近场代价至多一个对数。下文把这一个对数换成**先沿观测过程积分，再在键上取相对熵**。要检查的分配只读左切口和一对较近的时间边界，未读取 W。在固定格上不作混合假设。跨截止的近场分散性和远层条件仍待证。

## FL1 · 共同边界的二阶信息预算

沿用 [SL1](SLAB.md) 的 $V=(a,b),X=(x,y),\ell=h-2d-1$，但本节始终在**原始周期律** $\mathbb P$ 上测量。把 W 积掉，联合密度相对 J 为 $P^\ell(a,b)/Z_h$。取 $f^2=\operatorname{diag}P^\ell,\ k^2=\operatorname{diag}P^{2d}$，$N_X=\langle k,P_0 k\rangle\le Z_{2d}$。按 SL3 取 $R_X$ 和 $R_V$，此处 u 取 $\ell$。正核的 Cauchy 界 $P^\ell(a,b)\le f(a)f(b)$ 给
$$
 \int\left(\frac{d\mathbb P_{X,V}}{d(R_XR_V)}\right)^2d(R_XR_V)
 \le\left(\frac{N_X Z_\ell}{Z_h}\right)^2\le e^{2H},
 \qquad H=\log\frac{Z_{2d}Z_\ell}{Z_h}.
$$
直接消去两个 f，再对 a,b 各积一次 $P^d$ 的平方即得。若 $h\ge2s+2,\ 4\mid s$，可取 $2d=s$。同一裸参数 $C_s=O(1)$ 和有界长宽比由 [SC4](../etd60-wilson-cubes-20270102/SCORE.md) 给 $H=O(1)$。这一步比 SL3 要求的时间余量小。

任给只由 X 加噪得到的观察 O，记 $\ell_O=\log[p(O|V)/p(O)]$。对联合及独立参照施加相同通道，二次密度比积分由 Jensen 不增。再将真实密度比拆为对独立参照的密度比乘两个边缘反比，用三因子 Hölder，
$$
 I(O;V)\le I(X;V)\le2H,\qquad
 E e^{\ell_O/3}\le e^{2H/3},\quad E e^{-\ell_O}\le1. \tag{FL1}
$$
第一式用 KL 链式法则。末两式给 $E\ell_O^2\le C_H$，可取 $C_H=36e^{2H/3}+4$。这里没有对真实边缘乘积假定二阶信息有界。

## FL2 · 沿同一布朗路径积分

用独立标准布朗运动 B 耦合 $z_t=tY+B_t$，取 $T=(1+1/h)\beta$。历史 $\mathcal F_t$ 对 Y,V 的充分统计量是 $z_t$。令
$$
 f_t=E[Y|\mathcal F_t,V]-E[Y|\mathcal F_t],\quad
 A_e(t)=E[|f_{t,e}|^2|\mathcal F_t],\quad
 L_e=\int_{c\beta}^T A_e(t)\,dt,\quad L=\sum_e L_e .
$$
每个 $A_e$ 是**条件均值差**的给定源二次矩。由 [I–MMSE](https://arxiv.org/abs/cs/0412108)，$E L\le4H$。还可控制 $E L^2$，避免把同一时间点上的极大值拉到积分外。

参照 [Venkat–Weissman 的逐样本高斯信息恒等式](https://arxiv.org/abs/1110.6654)。相对于零漂移布朗律，条件在 V 时路径密度为 $E[\exp(z_t\cdot Y-t\|Y\|^2/2)|V]$，这里将 $z_t$ 当作积分函数的实参。不条件 V 同理。对两者的对数用 Itô 公式相减，得
$$
 \ell_{z_T}=\int_0^T f_t\cdot dM_t+\tfrac12 J_T,\qquad
 M_t=z_t-\int_0^t E[Y|\mathcal F_s,V]\,ds,\quad
 J_T=\int_0^T\|f_t\|^2dt.
$$
M 在带 V 的过滤下是连续鞅，二次变差矩阵为 $tI$。有限格信号有界。由等距性，$EJ_T^2\le8(C_H+4H)$。记 $L(t)$ 为将 L 的上限截到 t 的非负适应过程。在 $L^2=2\int L(t)\sum_e A_e(t)dt$ 中先取期望再去条件，得 $E L^2\le2 E[L J_T]$。所以
$$
 \boxed{ E L^2\le32(C_H+4H).} \tag{FL2}
$$
这里只用固定物理时间余量的一个早时热迹。V 未经再次 Gaussian 观测。

## FL3 · 用一次空间选键代替每时每刻的最大值

沿用 FR6 的 $S,R,b_e,Q_*,W_F$ 和每键近邻数上界 D。给定 V 后 W 与左侧条件独立。因而 $R_{AA}\preceq t\operatorname{Cov}(E[Y_A|z_t,V]|z_t)$，所有 A 共用 V。在 FR6 远层的 $W_F$ 中可用这一个上界替代每个 $D_A^*$，或对两个迹上界分别取小。旧的薄壳上界仍然有效。

定义 $\pi_e=L_e/L$，$L=0$ 时均匀。记
$$
 \mathscr S=E\left[L\sum_e\pi_e\log(m\pi_e)\right]\in[0,4H\log m].
$$
约定 $0\log0=0$。下面证明
$$
 \boxed{\int_c^{1+1/h} E\sum_e b_e\operatorname{tr}R_{ee}\,\frac{dv}{v^2}
 \le C_{c,D,H}(1+\mathscr S),\qquad t=v\beta .} \tag{FL3}
$$
设置 $U_e=\sup_{c\beta\le t\le T}\max_{j\sim e}|B_{t,j}|^2/t$，邻接含自身，只取 FR 近块。由 FR7 及给定 z 后布朗桥不再提供 Y 的信息，
$$
 b_e\le D E[U_e|\mathcal F_t],\qquad
 \operatorname{tr}R_{ee}\le t A_e(t).
$$
$U_e$ 不是可观测量，只作证明。把 $dv/v^2$ 改写成 $\beta\,dt/t^2$，去掉条件得左侧至多 $(D/c)E\sum_e L_e U_e$。不能把系数改成各自的边缘平均。

按[自适应选择偏差的熵方法](https://arxiv.org/abs/1511.05219)，取 $\lambda=c/32$。四维向量的范数超过 r 意味着某坐标绝对值超过 $r/2$。布朗反射和 $T\le2\beta$ 给 $P(U_e>y)\le 16D e^{-cy/16}$，故 $E e^{\lambda U_e}\le1+16D$。令 $Z=m^{-1}\sum_e e^{\lambda U_e}$，则 $E\log^2 Z\le E Z\le1+16D$。逐路径对指数重加权的均匀分布取非负 KL，
$$
 \lambda\sum_e L_e U_e\le L\sum_e\pi_e\log(m\pi_e)+L\log Z .
$$
末项由 FL2 与 Cauchy 即付，得到 FL3。若取 $\pi'_e=E[L_e|U_1,\ldots,U_m]/E[L|U_1,\ldots,U_m]$，同理也可将 $\mathscr S$ 换成 $E[L\sum\pi'_e\log(m\pi'_e)]$。这是按局部噪声极值能预测的响应位置收费。凸性确保不劣于原式。

将 FR6 的 $-M'$ 上界直接积分，再用 [EX2](../etd61-wilson-response-20270102/EXTEND.md) 的右端平均，有
$$
 \sup_{[c\beta,\beta]}\beta m g(t)\le4h\Delta+
 \frac2{1-Q_*}\left[C_{c,D,H}(1+\mathscr S)
 +\int_c^{1+1/h} E W_F\,\frac{dv}{v^2}\right].
$$
若 $\mathscr S=O(1)$ 且远层积分一致有界，即达所求。没有要求逐读数或逐时刻的近邻协方差都小。即使每条路径每时只有一根键响应，只要积分后均匀分摊，该路径的选键费用就是零。

## FL4 · 只需一个固定键的累计量

平移及轴对称使各 $L_e$ 同分布，不要求独立。故
$$
 \mathscr S=m E[L_e\log(m L_e)]-E[L\log L].
$$
第二项由 FL2 控制。于是检验 $\mathscr S=O(1)$ 等价于固定 e 的 $E[(m L_e)\log_+(m L_e)]=O(1)$，负部总量至多 $1/e_{\rm Euler}$。任意固定 $\delta>0$ 的 $E[(mL_e)^{1+\delta}]=O(1)$ 足够。仅有 $m E L_e\le4H$ 不足，若一次均匀选一个键承担全部费用，则 $\mathscr S=E L\log m$。这也是对平移对称性单独使用的反查。现场应沿同一布朗观测路径累计同一根键，先对给定读数的 V 取条件均值方差，不能把每个强度独立抽样的结果串成随机路径。

[flow.py](flow.py) 核验归一化、条件信息矩、布朗创新与选键不等式。未证 $\mathscr S$ 在实际弱耦合轨道有界。
