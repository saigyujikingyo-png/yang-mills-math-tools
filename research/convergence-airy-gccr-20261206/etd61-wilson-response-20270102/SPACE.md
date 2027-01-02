# SP · 用左切口两侧的真实协方差控制同步预测差

**PROVED-DRAFT。** 下列等式与带余量界在真实有限 Wilson 律上成立。最后的跨截止速率是 **CONDITIONAL**。全程同步观测，单根键不先从观测中删掉，不用不同噪声次序替换给定历史。主要结论有两个。

* 满强度的单键预测差**恰等于**本切口同一根空间键两侧给定带噪观测后的交叉协方差迹的期望乘四。它可由一侧整片去噪误差扣掉一个时间面矩得到，不必读取远端。
* 整个中高区间的上界只需该端点与左侧后验的一项空间谱尾。保留点态协方差的方向、局部规范旋转和同一时间面的两侧后，可以将整条观测历史的最大特征值停时条件改成确定时间的加权谱积分。若谱尾足够小，给出同步闭区间 $O(1/(m\beta))$ 逐点界。

## SP1 · 满强度识别，及中段不能直接照搬的项

用 [ETD60 NS1](../etd60-wilson-cubes-20270102/NOISE.md) 的四维各向同性纯 SU(2) Wilson 完整周期迹。空间边 L，$m=3L^3$，偶周期 $h\ge4$，$\beta>0$。左切口的两个端片 $x,y$ 已经用真实时间键运输到共同标架并共同 Haar 旋转。$Y=x+y$，$U_t=\sqrt tY+G$，全部 $4m$ 个坐标同时加噪。$v$ 是独立标架的远端满强度观测，和左端来自同一只 h 圆。记 $z=\sqrt t U_t$，以 z 为固定源，对正 t 它与 $U_t$ 生成相同信息。写
$$
 d=E[Y|z,v]-E[Y|z],\quad D=E[dd^\top|z],\qquad
 C=\operatorname{Cov}(Y|z),\quad B=\operatorname{Cov}(Y|z,v),\quad
 R=\operatorname{Cov}(x,y|z),\quad R_v=\operatorname{Cov}(x,y|z,v).
$$
协方差均在实四元数坐标中。$M(t)=E\operatorname{Tr}D=m g(t)$，其中 g 是 [SC1](../etd60-wilson-cubes-20270102/SCORE.md) 的固定一根正向空间键均方影响。

由 NS1 的未投影 $D_0$ 及有投影的余弧 H，先对满强度虚变量积分恢复原时间面，再乘入真实 t 观测的似然。给定 z,v 时，两端密度正比于
$$
 a_v(x)\,a_v(y)\exp[(\beta-t)x\cdot y],\qquad
 a_v(x)=W(x)H(x,v)\exp(z\cdot x)
$$
其中 W 为片内空间半权。用到了 $\|x\|^2=\|y\|^2=m$。参考 [Jaffe–Janssens §IX 的 Wilson 正核](https://arxiv.org/pdf/1607.07126#page=41)，此处直接验证带噪反射。$0\le t\le\beta$ 时把剩余指数写作
$$
 e^{-(\beta-t)m} E_\xi
 \exp\big(\sqrt{\beta-t}\,\xi\cdot x\big)
 \exp\big(\sqrt{\beta-t}\,\xi\cdot y\big)
$$
其中 $\xi$ 为标准高斯。归一化后按两份单端积分的乘积重加权 $\xi$，再给定它，两端独立同分布。故 $R_v$ 是一个条件均值的协方差，特别是对称半正定。$t=\beta$ 时 $R_v=0$。由两侧交换对称及全协方差恒等式，
$$
 \boxed{0\preceq D=4(R-E[R_v|z])\preceq 4R,\qquad D\big|_{t=\beta}=4R\big|_{t=\beta}.} \tag{SP1}
$$
另有 $C-4R=\operatorname{Cov}(x-y|z)\succeq0$。故 $4R$ 总不劣于直接取 C。令 $e$ 是指定键，$R_{ee}$ 是其四阶对角块。$E[x-y|z]=0$ 给出
$$
 g(\beta)=4E\operatorname{tr}R_{ee}
 =E\|Y_e-E[Y_e|U_\beta]\|^2
 -2E\left[1-\tfrac12\operatorname{ReTr}U_{p(e)}\right].
$$
$p(e)$ 是该键跨过的真实时间面。至此只需本切口。两项单独可能远大于差，有限精度不可先截负值。在一般 t，上式右端要再减 $4E\operatorname{tr}(R_v)_{ee}$。丢掉这项只能得上界。$t=0$ 用无信息源 $z=0$，独立共同标架使 $g(0)=0$，剩余交叉项未必为零。

## SP2 · 端点的首根归一化加权界

SP1 给测量等式，还需要控制差值。沿用 [SC3](../etd60-wilson-cubes-20270102/SCORE.md)，只在本节取 $t=\beta,\ u=U_\beta$。记 $P=T/\lambda_0,\ Z_h=\operatorname{Tr}P^h,\ \Delta=\log(Z_{h-1}/Z_h)$，$H=P^{h/2-1}D_{\rm G}$，$D_{\rm G}$ 是 NS1 中经 Gauss 投影的 D，$K=D_0^*H$。写
$$
 f_x=\|H_x\|_2,\quad k_u=\|K_u\|_2,\quad c_u=(D_0^*f)(u),\quad
 a(u)=c_u^2/k_u^2,\quad
 Q_0(dx|u)=D_0(x,u) f_x\,dx/c_u.
$$
$Q_v$ 表示给定 u,v 的真实 x 后验，$b_v(x)=dQ_v/dQ_0=c_u H(x,v)/(f_x K(u,v))$。给定 u 时 v 的密度为 $K(u,v)^2/k_u^2$。故
$$
 E[\chi^2(Q_v\Vert Q_0)|u]=a(u)-1,\qquad
 E[a(u)-1]\le e^\Delta-1
$$
第二步用 $\|D_0\|_{\rm op}=1$。参考 [Hammersley–Chapman–Robbins 不等式](https://www.mdpi.com/1099-4300/24/2/188) 的均值差对照，这里把标架自由度先积分。对空间顶点规范群的 x 轨道 $\mathcal O_x$，定义
$$
 \Gamma_0(u)=\operatorname{Cov}_{Q_0}\big(E_{Q_0}[x\mid\mathcal O_x,u]\big).
$$
$H(x,v)$ 和 $f_x$ 对 x 规范不变，故 $b_v$ 只依赖 $\mathcal O_x$。任意实向量 l 下，$l^\top(E_{Q_v}x-E_{Q_0}x)$ 对应的内积是 $b_v-1$ 与轨道条件均值的中心化投影。用 Cauchy（固定 v 时沿均值差自身的单位方向取 l，可直接控制该向量范数平方），再用 $l^\top E_{Q_0}x$ 代替最优常数上界 v 上的方差，得
$$
 R= \operatorname{Cov}_{v|u}(E_{Q_v}x)
 \preceq (a(u)-1)\Gamma_0(u),\qquad
 \boxed{M(\beta)\le4 E[(a(u)-1)\|\Gamma_0(u)\|_{\rm op}].} \tag{SP2}
$$
实际上还有**全谱只付一次**的界。对固定 u，沿 $\Gamma_0$ 的正本征方向取轨道条件均值，减去 $Q_0$ 均值再除以相应本征值的平方根，得 $L^2(Q_0)$ 正交归一族。将 $b_v-1$ 同时投影至这些方向，用 Bessel 而非逐向 Cauchy，再对 v 取平均并去均值，
$$
 \operatorname{Tr}(\Gamma_0^+ R)\le a(u)-1,\qquad
 E\operatorname{Tr}(\Gamma_0^+R)\le e^\Delta-1 . \tag{SP2a}
$$
这里矩阵上标 $+$ 为 Moore–Penrose 逆，零空间中 R 也为零。即使 $\Gamma_0$ 满秩，也不必再乘秩数。这个结果限制了标准化响应的总重数，但不能将标准化前的迹直接以同一个常数控制。

特别令 $\chi_0$ 为以 $a-1$ 归一加权的 $\|\Gamma_0\|_{\rm op}$ 平均，分母零时取零。若 $\Delta=O(1/h)$，要使 $M(\beta)=O(1/\beta)$，仅需 $\chi_0=O(h/\beta)$。两项不能各取无权平均再相乘。若只读谱尾，对 $k_0>0$ 有
$$
 M(\beta)\le4k_0(e^\Delta-1)+4E\operatorname{Tr}
 [\mathbf1_{\{\Gamma_0>k_0\}} R] .
$$
按 $\Gamma_0$ 的低、高谱投影分别套用 SP2a 和 SP1 即得。$f_x^2=P^{h-1}(x,x)$，参照只用同一截面的闭合弧，不假设首态函数已知。若不用参照律，直接以 SP1 左切口等式为端点输入。


## SP3 · 同步预测差的空间谱尾

[Payaró–Palomar，定理 5](https://arxiv.org/pdf/0903.1945#page=11) 分别用于无 v 和有 v 的历史，所有功率沿 t 同向变化。有限格输入有界，因此
$$
 M'(t)=E\operatorname{Tr}(B^2-C^2)
 =E\|B-C\|_F^2-2E\operatorname{Tr}(CD). \tag{1}
$$
此式已经容许保留贡献方向。$D$ 的范围还可由规范自由度直接限制。设 $\mathcal O=(\mathcal O_x,\mathcal O_y)$ 为两端片**各自**的轨道对。根据 SP1，$v$ 给定 x,y,z 的密度只含 $H(x,v)H(y,v)$ 及相应积分，给定 $\mathcal O,z$ 已足够。故
$$
 D\preceq\Gamma:=\operatorname{Cov}(E[Y\mid z,\mathcal O]\mid z)\preceq C .
$$
取轨道条件均值时仍要保留 $e^{(\beta-t)x\cdot y}$ 和源，不能将两侧标架独立按 Haar 平均。

还可用 [局部 Ward 恒等式的变换方法](https://s3.cern.ch/inspire-prod-files-9/9080f1a1fa422e67650e966c927519e5#page=23) 收回 (1) 中的一项。定义 $T_p$ 为顶点李代数到空间键实向量的矩阵，
$$
 (T_p\xi)_{ij}=\xi_i p_{ij}-p_{ij}\xi_j ,
$$
其中 $\xi_i$ 为纯虚四元数。对任意共同旋转 G，在固定 v 下同时变换两端和源，先验与余弧权不变，给定 v 的后验均值在源从 z 变到 Gz 时也被 G 旋转。无 v 时同理。两种均值关于 z 的导数分别是 B 和 C。两种对数归一函数在旋转下都不变，故
$$
 T_z^\top d=0,\qquad (B-C)T_z=T_d.
$$
令 $\Pi$ 为 $\ker T_z^\top$ 上的正交投影。第二式给
$$
 \|B-C\|_F^2\ge\|T_d T_z^+\|_F^2=d^\top J_z d,
$$
其中上标 $+$ 表 Moore–Penrose 逆，$J_z$ 由上式的二次型定义。因为 $T_z T_z^+$ 是正交投影，不需要满秩。这些恒等式也可在不形成逆时使用。令 $w_z=\max_i\sum_{e\ni i}|z_e|^2$。由 $\|T_z\|_{\rm op}^2\le2w_z$、$\|T_d\|_F^2=6\|d\|^2$ 得同一不等式可取 $J_z=(3/w_z)I$，$w_z=0$ 时取零。这给出无需逆的版本。也可直接用 $J_z=0$ 放宽。

令 $A=\Pi(C-J_z/2)\Pi$。对任意可积确定函数 $k(t)\ge0$，设单侧谱尾
$$
 E_k(t)=E\min\big\{
 4\operatorname{Tr}[(A-kI)_+ R],\
 \operatorname{Tr}[(A-kI)_+\Gamma]\big\}.
$$
正部按本征值取。允许去掉第二项，这时只需左侧同一后验的 C、R 和已知的源。因为 $D=\Pi D\Pi$ 且同时有 SP1 及 $D\preceq\Gamma$，(1) 给
$$
 M'(t)\ge-2k(t)M(t)-2E_k(t).
$$
这里未用两项的矩阵最小值，且不需要这些矩阵对易。对任意 $0<t\le b\le\beta$ 积分，
$$
 \boxed{\quad m g(t)\le
 e^{2\int_t^b k}M(b)+2\int_t^b e^{2\int_t^u k} E_k(u)\,du .\quad} \tag{SP3}
$$
它是同步逐点估计。与 [NS3](../etd60-wilson-cubes-20270102/NOISE.md) 的路径停时不同，只读确定强度上的左侧均值，仅收取高特征方向可承载的方差。若所有大特征值均与 $R$ 的范围正交，第一项谱尾严格为零。不能把 $E_k$ 中的乘积改成两个无条件均值的乘积。

## SP4 · 从尾判据回到物理时间

固定 $0<c<1$，取 $a=c\beta,\ k(t)=K/t$ 在 $[a,\beta]$ 上，K 为与截止无关的非负数，$\mathcal T=\int_a^\beta E_k(t)\,dt$。直接有
$$
 \sup_{[a,\beta]}m g(t)\le c^{-2K}\,[M(\beta)+2\mathcal T],\qquad
 m\int_a^\beta g(t)\,dt\le(1-c)c^{-2K}\beta[M(\beta)+2\mathcal T].
$$
若 $M(\beta)+2\mathcal T=O(1/\beta)$，则**同步闭区间**逐点 $g(t)=O(1/(m\beta))$；若它为 $o(1/\beta)$，则整段代价消失。反过来，若这段承担固定正份额且端点已证 $o(1/\beta)$，必有 $\liminf\beta\mathcal T>0$。小盒的三重电通量仅限制去掉收缩边带后的总贡献，不保证任一给定的 $c$ 都留下固定正份额。

没有端点界时，对 SP3 的 b 在 $[t,\beta]$ 平均。若 $0<c<c'<1$，用 [JT1](../etd60-wilson-cubes-20270102/JOIN.md) 的 $R_h=m\int_0^\beta g$ 得
$$
 \sup_{c\beta\le t\le c'\beta} m g(t)
 \le c^{-2K}\left[\frac{R_h}{(1-c')\beta}+2\mathcal T\right].
$$
即使首项仅 $O(1/\beta)$，在中段也可直接转成逐点体积阶。这里的尾界仍是输入。仅有 $C_s$ 立方盒差一致有界时，现有论证不能将 $\chi_0$ 或 $\mathcal T$ 当作已支付。尤其 $E\operatorname{Tr} C$ 的尺度是整片的，单独知道这项并不足够。

**可复核的单侧步骤。** 在原普通 h 圆上按给定 z 采两侧联合端片，读取 R、C 以及时间面。先核对 SP1 满强度等式，保留共同标架。用 $J_z=0$ 和仅含 R 的谱尾作基准，再用局部规范改进。候选 $k(t)$ 及积分误差须一并记录。谱正部及条件协方差的插值或抽样偏差不能默认为零。上述有限格恒等式没有假设生产抽样已完成。

[space.py](space.py) 检验同一周期正转移模型中满强度的消项、残余耦合、参考律二阶矩、同步导数及谱尾。另在随机四元数图上检验规范矩阵和 Ward 代数。没有证明真实弱耦合谱尾、链混合或连续极限。

