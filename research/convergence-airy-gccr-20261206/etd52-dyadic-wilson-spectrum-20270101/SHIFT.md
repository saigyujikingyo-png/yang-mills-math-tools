# SH · 在原 Wilson 圆柱上用换元控制三次项

**研究草稿，需独立复核。** 这里使用 [ETD51 CU1–3](../etd51-cycle-distinguishability-20270101/CUBIC.md) 的树坐标、三次展开、熵分解和奇异值计数，另证所需的带矩、扭转补偿及熵比较。对象为各向同性四维周期 SU(2) Wilson，概率 Haar，完整 Gauss 平均。$V$ 是空间点数，$j$ 是完整时间格数，$\mathcal D(j)=2\log\mathcal Z_j-\log\mathcal Z_{2j}$。

取 $\beta\to\infty$，$\ell=\log(e\beta)$，
$$
 R=\lfloor(\beta\ell)^{1/3}\rfloor,\quad H_+=\beta^{1/12}\ell^{-1/6},\quad
 \delta=H_+^{-4}=\beta^{-1/3}\ell^{2/3}.
$$
空间三个周期均至少 $2R$。沿 [CH2](../etd51-cycle-distinguishability-20270101/CHANNEL.md) 将空间切成边长在 $[R,2R]$ 的开块，时间保持整圆。令 $G_\Lambda(m)$ 为 CH3 的无扭转高斯积分。下文给出
$$
 \boxed{\quad
 \left|\log \mathcal Z_m-\sum_\Lambda\log G_\Lambda(m)\right|\le C m V \delta
 \quad(4\le m\le R).\quad} \tag{SH1}
$$
由 [CH5](../etd51-cycle-distinguishability-20270101/CHANNEL.md) 的两倍周长行列式式 (7)，在 $4\le j\le R/2$ 有
$$
 \mathcal D(j)=3\sum_{\Lambda,k}(d(k)-1)_+\log\coth(j\omega_k/2)+O(jV\delta), \tag{SH2}
$$
和只取 $d(k)\ge2$，$\omega_k=2\operatorname{arsinh}(\sqrt{\sum_i\sin^2(\pi k_i/(2r_i))})$，$0\le k_i<r_i$，$r_i$ 为块边长。详见 [DY](DYAD.md)。未采用配分极限与体积极限的交换。

## SH1 · 先扩展真律的薄带矩

[ETD51 W2](../etd51-cycle-distinguishability-20270101/RIBBON.md) 中 $X,Y$ 为相邻两层运输后的一对空间场，$Z=(X+Y)/2+\xi$，$\xi\sim N(0,(2\beta)^{-1}I)$ 独立。固定任一轴作层方向，周期至少 4。条件于 Z，任意 Z 可测的向量 t 满足
$$
 \mathbb E[e^{t\cdot(X-Y)}\mid Z]\le e^{\|t\|^2/\beta}.
$$
这里要用同一分解处理多条路径上的**单条**带矩，不要求它们联合条件独立。取不重键路径长 $l\le C_0R$，$f(x)=x_1\cdots x_l$ 为四元数积，反向时先共轭对应坐标。对固定 $2\le p\le 2\ell+8$，有
$$
 \|f(X)-f(Y)\|_{L^p}\le C\sqrt{pl/\beta}.\tag{SH3}
$$
证明用独立噪声及多重线性得到
$$
 f(X)-f(Y)=\mathbb E_\xi[f(Z+w)-f(Z-w)\mid X,Y],\qquad w=(X-Y)/2 .
$$
对右侧先用条件 Jensen。在 Z 处作二阶 Taylor，两项的二阶项抵消。记 $B=\prod_i(1+|\xi_i|)$，沿 $Z+tw$、$|t|\le1$ 每个因子模不超过 $1+|\xi_i|$。故合计余项不超过 $CB(\sum_i|w_i|)^3$。由高斯坐标尾和各噪声独立，直接得到
$\|B\|_{2p}=\prod_i\|1+|\xi_i|\|_{2p}\le\exp(C l\sqrt{p/\beta})\le C$。
由 W2 逐分量去条件有 $\||w_i|\|_{6p}\le C\sqrt{p/\beta}$。故余项 $L^p$ 范数至多 $Cl^3(p/\beta)^{3/2}$，相对于目标为 $O(l^{5/2}p/\beta)=o(1)$。一次项 $df_Z(X-Y)$ 的逐输出系数二范数至多 $\sqrt l\prod_i\max(1,|Z_i|)$。此上界对 Z 可测，且乘积逐点不超过 B。条件 W2 和去条件即给一次项目标界。

使用 [C2](../etd51-cycle-distinguishability-20270101/CYLINDER.md) 相同树，每个空间余键及末步相对根值的时间余键都由这种带给出。取主对数乘 $\sqrt\beta$ 为 x，$|\log U|\le(\pi/2)|1-U|$，有
$$
 \|x_e\|_{L^p}\le C\sqrt{pR},\qquad
 \mathbb P(|x_e|>A)\le\beta^{-32},\qquad A=C_1\sqrt{R\ell}.\tag{SH4}
$$
尾界令 $p=\lceil\ell\rceil$，固定 $C_1$ 足够大即得。只在真律平均下断言，**不要求所有键同时小**。

## SH2 · 将扭转的颜色误差交给行列式

每块根的末步时间键为 h，其合集为 $\mathbf h$。令 $M=mV$，$d=L_{\mathbf h}x$ 为带末步运输的线性旋度，$E_{\mathbf h}=\operatorname{im}L_{\mathbf h}$，$\Pi_{\mathbf h}$ 为像上的正交投影。保留非负费用
$$
 W(\mathbf h)=\sum_\Lambda\log[G_\Lambda(m)/G_\Lambda(m;h)].
$$
取投影的面坐标，分为各层的空间面及指向下一层的时间面。对 $a=0,\pm1$，跨时间闭合处的一侧作相应颜色运输，则
$$
 \sum_{t,a}\| (\Pi_{\mathbf h})_{t,t+a}^{\rm transported}-(\Pi_1)_{t,t+a}\|_{\rm HS}^2\le C W(\mathbf h).\tag{SH5}
$$
具体地，[CU3](../etd51-cycle-distinguishability-20270101/CUBIC.md) 分解中梯度像与扭转无关。对每个横向 $\lambda=4\sinh^2(\omega/2)>0$ 和每个颜色相位 $\alpha\in[-\pi,\pi]$，差取自
$$
 f_a(\theta)=e^{ia\theta}\frac{v v^*}{\lambda+4\sin^2(\theta/2)},\qquad
 v=(\sqrt\lambda,e^{i\theta}-1)^T,
$$
在 $\theta=(2\pi k+\alpha)/m$ 与 $2\pi k/m$ 各自的平均。跨闭合处的运输把指数中的步数还原为 a。该模对 W 的贡献为
$$
 w=\tfrac12\log\left(1+\frac{1-\cos\alpha}{\cosh(m\omega)-1}\right).
$$
实颜色的共轭相位均计入。若 $m\omega\le1$，$w\ge c\min(1,\alpha^2/(m\omega)^2)$。被积矩阵有界，且导数范数至多 $C(1+1/\omega)$。单独用导数会丢失 m 倍。取模 $2\pi$ 离零最近的网格点，变化不超过 $C\min(1,|\alpha|/(m\omega))$。其余点按离零网格序号 $q\ge1$ 分组，每组至多两项，沿偏移弧的导数至多 $Cm/q$，变化至多 $C|\alpha|/q$。合并后平均差的平方乘 m 至多
$C[\min(1,\alpha^2/(m\omega)^2)+\alpha^2\log^2(em)]/m\le Cw$。

若 $m\omega\ge1$，用
$$
 (\lambda+4\sin^2(\theta/2))^{-1}
 =\sum_{q\in\mathbb Z}\frac{e^{-|q|\omega}}{2\sinh\omega}e^{iq\theta}.
$$
对 $|q|\ge 3$，$f_a$ 的 q 次傅里叶系数范数至多 $C\omega e^{-|q|\omega}$。左上角因子为 $\lambda/(2\sinh\omega)$，右下角用投影迹 1，非对角为 $\sqrt\lambda$ 乘相邻系数差，平移至多两格且 $\omega$ 有绝对上界。平均差只保留非零 m 倍数，因 $m\ge4$，用 $|1-e^{il\alpha}|\le |l\alpha|$ 得范数至多 $C|\alpha|\omega e^{-m\omega}$。平方乘 m 至多 $C\alpha^2e^{-m\omega}\le Cw$。对所有模和步差求和即得 (SH5)。

## SH3 · 保留一半熵，另一半换元

写 $\varepsilon=\beta^{-1/2}$，令 $K$ 为给定 $\mathbf h$ 后 d 的真分布对 $E_{\mathbf h}$ 上标准高斯的相对熵，再按真根分布平均。以 $Q_p(x)=\sum_{i<k}x_i\times x_k$ 记每个面上已运输、有号的四键二次项。由 CU1 式 (2) 的同一变分，不删 W，用 (SH4) 付四阶余项，得
$$
 \log\mathcal Z_m-\sum_\Lambda\log G_\Lambda(m)
 \le -\mathbb EW-K-\varepsilon\mathbb E\langle d,Q(x)\rangle+CMR^2/\beta.\tag{SH6}
$$
令 $T:E_{\mathbf h}\to\{x\}$ 为 [CU2](../etd51-cycle-distinguishability-20270101/CUBIC.md) 的树路径读取，$x=Td$。其环境空间延拓每标量行范数至多 $C\sqrt R$，同层且不混颜色。令 $P$ 为 T 限制到像后的右奇异值不超过 S 的投影，$P_>=\Pi_{\mathbf h}-P$。取
$$
 S=c_0\sqrt\beta/A,\quad \operatorname{rank} P_>\le CM/S,\quad \|TP\|\le S.
$$
秩界用 CU2 的一维前缀分解。由熵变分对 $\|P_>d\|^2/4$ 及标准高斯平方矩，$\mathbb E\|P_>d\|^2\le C(M/S+K)$。由 (SH4) 及有限重数，$\mathbb E\|Q(x)\|^2\le CMR^2$。因此
$$
 \varepsilon |\mathbb E\langle P_>d,Q(x)\rangle|
 \le K/4+CM(\varepsilon^2R^2+\varepsilon R/\sqrt S).\tag{SH7}
$$

取径向光滑截断 $\chi_A(x)=x$ 于 $|x|\le A$、$\chi_A=0$ 于 $|x|\ge2A$，范数不增且导数范数有界。$Q^c$ 逐键先用此截断。因 $|x_e|\le\pi\sqrt\beta$、每面只含四键且尾界为逐键的 $\beta^{-32}$，
$\mathbb E\|Q-Q^c\|^2\le CM\beta^{-30}$。又 $\|d\|^2\le CM\beta$，所以在 P 项中作此截断的损失至多 $CM\beta^{-15}$。

给定 $\mathbf h,P_>d$，在 $\operatorname{im}P$ 上取
$$
 d_\le\mapsto d_\le+2\varepsilon P Q^c(T(d_\le+P_>d)),\qquad
 B=P(DQ^c)(x)TP\big|_{\operatorname{im}P}.
$$
每行每列面键重数有界，$\|DQ^c\|\le CA$，故 $\|2\varepsilon B\|\le1/2$，其中 $c_0$ 取充分小。由压缩映射逆和局部逆定理，这是全空间光滑双射。保留高方向不变的总变换具有块三角 Jacobian。变换后相对熵非负，展开高斯平方和行列式，得
$$
 -K/2-\varepsilon\mathbb E\langle Pd,Q^c\rangle
 \le\varepsilon^2\mathbb E\|PQ^c\|^2-\tfrac12\mathbb E\log\det(I+2\varepsilon B).\tag{SH8}
$$
这里先对全 d 的条件律换元，再平均根，未把高方向的真实边缘当成高斯。相对熵有限可由固定格上的紧支撑、有界密度、可逆的树坐标和有限维高斯正密度看出。

## SH4 · 行列式中的一阶和二阶项

对非对称 B 也有
$|\log\det(I+2\varepsilon B)-2\varepsilon\operatorname{Tr}B|\le C\varepsilon^2\|B\|_{\rm HS}^2$，因为各阶 $k\ge2$ 的迹按 $\|B\|^{k-2}\|B\|_{\rm HS}^2$ 控制，沿实路行列式为正。每行 $DQ^c$ 只有有界个键，系数逐项受同面键模长常数倍之和控制。T 的行平方范数至多 $CR$，两边投影不增 Hilbert–Schmidt 范数，故 $\mathbb E\|B\|_{\rm HS}^2\le CMR^2$。

迹可按环境空间的 $\operatorname{Tr}[(DQ^c)TP]$ 求。换回 $DQ$ 时，逐面差只在某键超 A 时出现；每项绝对值至多 $C\sqrt{\beta R}$，故期望差至多 $CM\sqrt{\beta R}\,\beta^{-32}$。取 $P=\Pi_{\mathbf h}-P_>$ 分解。对于普通 $DQ$，每个面 p 与入射键 e 的三色导数块是叉积反对称矩阵乘以相应符号运输。因而 $TP$ 中按该方向运输到 p 后的颜色标量矩阵贡献严格为零。无扭转基准 $T\Pi_1$ 的对应块正具有此性质。由 (SH5)，所有所用局部块相对基准之差的平方和至多
$$
 C R\big(W(\mathbf h)+M/S\big).
$$
确实，按 p 取同层或相邻层投影块的一行，先运输再与 T 的同层行点乘，代价为 $CR$ 乘行范数平方，且每面只用四个键。越过闭合处时运输与 T 交换。$P_>$ 部分同理直接付 $CR\|P_>\|_{\rm HS}^2$，不要求它的颜色可分。由 $\mathbb E\|DQ\|_{\rm HS}^2\le CMR$ 和 Cauchy，
$$
 \varepsilon|\mathbb E\operatorname{Tr}B|\le\tfrac12\mathbb E W+CM(\varepsilon^2R^2+\varepsilon R/\sqrt S+\beta^{-15}).
$$
这里正是保留 W 的用途，未把长程扭转误差逐模取最大。

合并 (SH6)–(SH8)，上端每时空点至多
$$
 C(R^2/\beta+R/\sqrt{\beta S}+\beta^{-15})\le C\delta.
$$
下端直接用 [CU5](../etd51-cycle-distinguishability-20270101/CUBIC.md) 的根球、边界秩及高斯中心对称截断，费用每时空点 $O(\ell/R+R^2/\beta)$。其中 $m\le R$、高斯单坐标方差 $O(R)$、$R\log R=o(\beta)$ 足以保证每块截断概率至少一半，下端不用真律旧带长限制。故 (SH1) 成立。

**待核点。** (SH3) 的噪声需逐键独立且路径不重键，(SH5) 的跨闭合步需运输，(SH8) 的有界算子范数只施于低方向，迹二阶预算按行平方而非最大奇异值。此稿未将升阶推广到接缝的非均匀耦合，也未给出中等裸参数的有效起点。
