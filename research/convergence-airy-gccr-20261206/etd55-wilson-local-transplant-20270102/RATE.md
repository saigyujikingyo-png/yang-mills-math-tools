# IR · 立方盒差的衰减率与第一非真空根

**PROVED-DRAFT / 条件等式。** 这是对实际正周期 Wilson 传递的判据。这里的间隙始终指**先加细后扩盒的有限体积全谱下极限**。没有将它识别为某个选定的无限体积连续真空的 Hamiltonian 间隙。只需同一裸参数序列及每个固定物理尺度的立方差一致有界，不要求 [UV1](LIMIT.md) 的全列极限，更不需要长方盒上的 RG 构造。

## IR1 · 定义与尺度

令 $j=\lfloor nR\rfloor$，取同一截止 N 上的时间正传递，空间截面为 $j^3$。按重数去掉**一个**首根，第二根的相对格能记 $E_1^N(j)$，若仍有真空副本则为零。约定 $-\log0=+\infty$。定义
$$
 \begin{aligned}
 m(R)&=\liminf_{N\to\infty} nE_1^N(j),&
 m_*&=\liminf_{R\to\infty} m(R),\\
 Q^+(R)&=\limsup_N Q_N(R),&
 S^+(R)&=\limsup_N S_j^N,\qquad
 C^+(R)=\limsup_N C_j^N.
 \end{aligned}
$$
这里 $Q_N$ 是 [UV3](LIMIT.md) 的同裸作用无限压力差，$S_j^N$ 是 [EN](ENTROPY.md) 的熵，$C_j^N=16\log Z(j^4)-\log Z((2j)^4)$。假设每个固定 R 有 $C^+(R)<\infty$。这可来自 [SP4](SPLICE.md) 的来源条件式，也可用别的证明。由 CB1，
$$
 R^4Q^+(R)\le C^+(R)\le16R^4Q^+(R).
$$
固定一个较小物理边，逐轴延长即有 $Q^+(R)=O(1/R)$。UV3 的等连续证明只需每个紧集有一个更小的固定参考边，故任何截止子列仍能抽取一条在所有正物理边局部一致收敛的子列。

记 $\sigma(f)=\liminf_{R\to\infty}[-\log f(R)]/R$，允许取无穷。结论分成两层。
$$
 \boxed{\sigma(C^+)=\sigma(Q^+)=\sigma(S^+)\ \le\ m_* .} \tag{IR1}
$$
若再有
$$
 R^3 Q^+(R)\longrightarrow0\qquad
 \text{等价于}\qquad C^+(R)=o(R), \tag{L}
$$
则 **IR1 三个率都等于 $m_*$**。L 是新增的红外条件，固定 R 可加细并不蕴含它。若 $m_*=0$，由下面的非负性，等式无需 L。

## IR2 · 三个率，无需唯一截止极限

第一对由 CB1 立即得。为避免把不同 N 的上极限当作一条可微曲线，对每个固定 R，沿实现 $Q^+(R)$ 的子列再作局部一致抽取。按 EN4，其极限 Q 与对应 S 满足积分式，且 $S(v)\le S^+(v)$。因此
$$
 Q^+(R)\le4\int_R^\infty S^+(v)v^{-5}\,dv.
$$
右侧可积，见下一个估计。不能在这里对 $Q^+$ 直接求导。

对任一 $0<\epsilon<1$ 取 $t=\lfloor\epsilon j\rfloor$。同一空间截面的 F 关于时间凸，故
$$
 S_j^N\le\frac{F(t)-(t/j)F(j)}{1-t/j}\le\frac{F(t)}{1-t/j}.
$$
由正传递沿时间延长及三条空间轴单调性，
$$
 0\le F(t)\le t j^3[\pi_N(t^4)-\pi_{N,\infty}],\qquad
 S^+(R)\le\frac{\epsilon R^4}{1-\epsilon}Q^+(\epsilon R).
$$
取整误差用 UV3 的等连续性消去，故 $S^+=O(R^3)$。两率非负。积分不等式给 $\sigma(Q^+)\ge\sigma(S^+)$，割线界给 $\sigma(S^+)\ge\epsilon\sigma(Q^+)$。令 $\epsilon\uparrow1$。无穷率逐个有限指数处理。

## IR3 · 缺口恰在何处

写 $x_i=jE_i^N(j)$。对任何 $0<\delta<1-\epsilon$，
$$
 \tfrac12 e^{-x_1}
 \le F(j)\le S_j^N
 \le \sum_{i\ge1}(1+x_i)e^{-x_i}
 \le C_\delta e^{F(t)-(1-\epsilon-\delta)x_1}.
$$
下界用 $\log(1+z)\ge z/2$，上界用 $(1+x)e^{-\delta x}\le C_\delta$ 并按各个实际副本求和。沿实现最低能量下极限的子列取下界，上界用全部截止，得到
$$
 \tfrac12 e^{-R m(R)}\le S^+(R)
 \le C_\delta\exp\{\epsilon R^4Q^+(\epsilon R)-(1-\epsilon-\delta)R m(R)\}.
$$
左侧给 $\sigma(S^+)\le m_*$。在 L 下，对每个固定 $\epsilon>0$，上界中的正项是 $o(R)$。先取 R 的下极限，后令 $\epsilon,\delta\downarrow0$，得到反向不等式。与 IR2 的 $\epsilon\uparrow1$ 是两次不同的估计。 若已测得严格正的第一率，L 随即成立，因而三个率都等于间隙下极限。唯一可能出现严格不等号的情形是第一率为零且 L 失败。

**可用于回攻的两种验收方式。**

* 只要证明存在 $c>0$，对全部充分大的物理 R 有 $C^+(R)\le e^{-cR}$，即可得 $m_*\ge c$，无需另查 L。此方向也直接由 $F(j)\le K_j$ 得到。
* 若仅证明 L，仍不能报出正间隙。它只排除了早些物理时间的总热迹在上述估计里消耗线性指数的可能性。此时若有任意趋向无穷的 R 序列上 $C^+(R)\ge e^{-o(R)}$，可反证这个全谱间隙为零。单组有限盒、单个看似稳定的斜率或某个不耦合到慢模的算符均不足以判定。

## IR4 · 反例的地位

只用单盒正热迹时，取一条固定物理能量 m 的激发，重复 $\lceil e^{mR}\rceil$ 次。在时间 R，激发总权接近一，熵却约为 $mR/2$，即使最小正能量没有降低。这个随 R 变化的谱族不宣称与四轴 Wilson 配分相容，只用来反驳“有间隙就能省略总热迹估计”的单截面推论。另取两个权 $1,e^{-1/R}$，则计数为二且熵趋于 $\log2$，对应物理能量 $1/R^2$。这说明早先的固定物理盒计数也不能替代 IR 的衰减检验。

[rate.py](rate.py) 检查含重数估计、早时割线和两个失败对照。下一步要在真实同裸参数 Wilson 场上检验 L 或直接估计指数上界。还需独立处理物理场覆盖、极限态和 Hilbert 空间识别。

## IR5 · 必须保留的对照

- 在无质量光子对照中，仅取周期立方空间的非零横向自由振子，不宣称等于完整紧 U(1) Wilson 理论。每个 $\mathbf k\ne0$ 的 $R E_{\mathbf k}=2\pi|\mathbf k|$，两个极化给出常数
$$
 S_0=2\sum_{\mathbf k\ne0}
 \left[-\log(1-e^{-x_{\mathbf k}})+\frac{x_{\mathbf k}}{e^{x_{\mathbf k}}-1}\right]\in(0,\infty).
$$
按最大范数分壳，每壳 $24l^2+2$ 点，故级数绝对收敛。若以这条熵曲线代入 EN4，得到 $Q_0(R)=S_0/R^4$，满足 L 但两率都为零。完整紧模型的零模、通量、中心扇区及相互作用不可藉此省略。
- 大质量自由标量取 $x_{\mathbf k}=\sqrt{(mR)^2+4\pi^2|\mathbf k|^2}$，包括零动量。上式改为一个极化。零模给指数率上端 m。用 $x_{\mathbf k}\ge(1-\eta)mR+\eta 2\pi|\mathbf k|$，固定小 $\eta>0$，求和后让 $\eta\downarrow0$，熵率恰为 m。由积分式同样得到压力率 m。这里 m 是预设的模型参数。
- 对极少数局域探针不可见的电荷或隧穿慢模，实际热迹中的权重仍为一份 $e^{-jE}$，IR3 下界继续适用。若改成带符号扭转、中心投影或仅限探针生成子空间，可能正好丢掉这一份。先前 [ETD51 慢模控制](../etd51-cycle-distinguishability-20270101/LIMIT.md) 仍保留，不推广本轮正周期结论。

