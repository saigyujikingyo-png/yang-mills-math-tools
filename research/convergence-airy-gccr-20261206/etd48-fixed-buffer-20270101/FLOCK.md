# FL · 积分任意层之后，真实面元仍付多少信息价

**有限格 PROVED-DRAFT。** 普通各向同性 SU(2) Wilson 周期圆，正作用指数 $\beta\sum_p\mathrm{Re\,Tr}U_p/2$，$\beta>0$，所有周期至少 4，三个空间周期均偶。记空间点数 $V_s$，时间周期 N，$1\le k\le N/2$。$X,Y$ 是真实时间相距 k 步的**完整空间片**，其他变量全部积掉，边缘同为 $\pi$，联合律 P。两份独立 P 的第二片交换亲和记 $A_k$。若额外保留远侧记录而不动这些记录，交换亲和只会更小。

取
$$
 m=3V_s/4,\quad v=\frac1{5+6\beta+(22/9)(6\beta)^2},
 \qquad B=\frac{(1+4/\beta)^4-1}4,\qquad
 \rho=\frac{v}{v+B}.
$$

主要结论如下。$K_N$ 指物理传递 T 用首根归一后的 N 步热迹。

$$
 K_N\ge(1+\rho^N)^m,\qquad
 \chi^2(P\Vert\pi\otimes\pi)\ge(1+\rho^{2k})^m-1 .
 \tag{FL1}
$$
$$
 I(X;Y)\ge \frac{m}{8}\left[v\left(\frac{v}{1+B}\right)^k\right]^2,\qquad
 1-A_k\ge \frac12 v \rho^{2k}.
 \tag{FL2}
$$

在 $N=2k$，有更强的 $-\log A_k\ge m\log(1+\rho^{2k})$。一般 k 时不能把 $\chi^2$ 或 KL 的增长直接当成亲和负对数的增长。以下给出单独检验尾部的办法。

## FL-A · 一层正 Gram，免去无界逆

写 $M$ 为一片半磁权，$K(x,y)=\exp(\beta\sum_e x_e\cdot y_e)$，$x_e$ 为单位四元数。$T$ 是 $MKM$ 在空间规范不变子空间的压缩。将跨时间的时间键逐顶点按 Haar 积分，正是作用到下一片的规范平均。因 $MKM$ 与同时规范变换对易，T 也可视为两侧加 Gauss 投影的全空间核，满足逐点正与算子正。没有去掉周期绕圈积分。记最大根 $\lambda$，单位正向量 $\Omega$。严格正连续核给单根。热片边缘由 $T^N$ 的对角归一给出。算子正也可由下列特征展开直接得到。

选一族不共边的空间面，令 $f_i$ 为面元半实迹，按群乘和取共轭在四元数坐标上作实多线性延拓。$F$ 为这些 $f_i$ 的实多线性多项式。写 $u(x)$ 为各实坐标的指数向量的张量积，单个分量用 $u(s)_j=(\sqrt\beta s)^j/\sqrt{j!}$，故 $\langle u(x),u(y)\rangle=K(x,y)$。对每个坐标令 $C e_j=\sqrt{j+1}\,e_{j+1}/\sqrt\beta$，则

$$
 C^*u(s)=s u(s),\qquad C^*C=CC^*+I/\beta .
$$

令 $w(x)=F(C)u(x)$。多项式次数有限，阶乘使全部范数在紧集上一致有界。于是
$$
 \langle w(x),u(y)\rangle=F(y)K(x,y),\qquad
 \langle w(x),w(y)\rangle=
 K(x,y)\,\mathbb E[F(x+\xi)F(y+\xi)],
$$
其中各实坐标噪声独立、均值零、方差 $1/\beta$，两边使用相同噪声。逐单项看，同一坐标在两边都出现时给 $x_r y_r+1/\beta$，只出现于一边时读到对侧坐标。因两因子相同，整体交换 x,y 无影响。这里 F 的输入写成原始坐标，噪声只用于代数恒等式。

面元噪声 $\zeta_i(x)=f_i(x+\xi)-f_i(x)$ 互相独立且均值零，方差恰为 B。确实，含 j 条噪声边的展开项互相正交，且在给定其余 j−1 条后，留下单噪声的条件平方均值为其余乘积模方除以 $\beta$。故每项贡献 $4^{j-1}/\beta^j$。由此上式中的期望等于
$$
 F(x)F(y)+\sum_{J\ne\varnothing}
    (\partial_J F)(x)(\partial_J F)(y)
    \prod_{i\in J}\mathbb E[\zeta_i(x)\zeta_i(y)],
$$
其中偏导对面元变量求，乘积绝对值至多 $B^{|J|}$。

将 $u,w$ 分别乘 M 后做规范平均。由这两组向量的 Gram 核，有
$$
 \begin{pmatrix}T&FT\\TF&Z_F\end{pmatrix}\succeq0,
$$
其中 $Z_F$ 是 $w,w$ 对应的核。这个构造无需定义 $T^{-1}$。对 $D=T^{N-1}$ 或 $D=|\Omega\rangle\langle\Omega|$，令 $\nu$ 为 TD 的归一对角律（$\pi$ 或 $\Omega^2$）。用正的 $M(x)K(x,y)M(y)D(y,x)/\mathrm{Tr}(TD)$ 作积分概率，两个端点边缘都是 $\nu$，D 已含规范投影。故
$$
 \frac{\mathrm{Tr}(DZ_F)}{\mathrm{Tr}(TD)}
 \le \sum_J B^{|J|}\mathbb E_\nu|\partial_J F|^2 .
 \tag{F3}
$$
对任意有界实规范不变乘子 g，用 $g\sqrt D,\sqrt D$ 作 Gram 测试并取迹，得到
$$
 (\mathbb E_\nu gF)^2\le
 \frac{\mathrm{Tr}(DgTg)}{\mathrm{Tr}(TD)}
 \,\frac{\mathrm{Tr}(DZ_F)}{\mathrm{Tr}(TD)}.
 \tag{F4}
$$

## FL-B · 面元分拆与乘积下界

选 xy 面基点 x,y 均偶，xz 面 x 奇 z 偶，yz 面 y,z 均奇。沿 x 的边按 x 坐标奇偶分给 xz、xy，沿 y 的边按 y 奇偶分给 yz、xy，沿 z 的边按 z 奇偶分给 yz、xz。每边只用一次。取 [SE1](../etd47-swap-projection-20270101/SEAM.md) 的代表键，沿 x 在 y,z 均偶处，沿 y 在 x 偶 z 奇处，沿 z 在 x,y 均奇处。每个空间面恰有一条代表，故 m 个所选面各有一条，所有代表不共面。

给定其余完整四维键，这些同片代表键条件独立，都是场长至多 $6\beta$ 的球面指数族。每个 $f_i$ 是其代表键的单位线性读数。由 SE2 逆协方差界，条件方差 $\sigma_i^2\ge v$。在这一条件乘积律下以中心化变量展开 $F=\sum_I a_I\prod_{i\in I}(f_i-\bar f_i)$。各项正交，故若总度至多 d，
$$
 \sum_J B^{|J|}\mathbb E|\partial_J F|^2
 =\sum_I a_I^2\prod_{i\in I}(\sigma_i^2+B)
 \le\rho^{-d}\mathbb E F^2 .
$$
这里期望先按条件取，再对真实场平均。对真空边缘用固定格上 $N\to\infty$ 的热边缘极限，因 T 紧且正首根单，谱幂迹归一后收敛；不需要一致隙。

在 F4 中取 $g=F$，给出一步相关至少 $\rho^d\mathbb E_\nu F^2$。真空情形等于 $\langle F\Omega,(T/\lambda)F\Omega\rangle$。多项式空间维数为 $\sum_{j\le d}\binom mj$，因条件乘积下每个代表均有正方差。故最小最大原理给相应数目的归一传递本征值至少 $\rho^d$。按 d 增序计每次新加入的维数，得 FL1 的热迹下界。

有限圆上，$C_g(j)=\mathbb E[g(X_0)g(X_j)]$ 是
$\sum_{p,q}\lambda_p^{N-j}\lambda_q^j|g_{pq}|^2/\mathrm{Tr}(T^N)$，取 T 在物理空间的谱基。K 指数展开在物理空间严格正定，因多项式稠密，故无零根；也可只用非负幂的 Cauchy。由对数凸性
$$
 C_g(k)\ge C_g(0)\big(C_g(1)/C_g(0)\big)^k.
$$
给定 X 预测 Y 的条件期望算子在 $L^2(\pi)$ 上正自伴且有限格为 Hilbert–Schmidt。作用到同一多项式空间，最小最大给至少相应数目的本征值 $\ge\rho^{kd}$，平方和减 1 即 FL1 的第二式。$N=2k$ 时完整交换亲和 $A_k=\mathrm{Tr}(T^{2N})/\mathrm{Tr}(T^N)^2\le1/K_N$。

## FL-C · 从自适应剩余量到实际信息费

令 $p_x(y)$ 为真条件密度，$b_x=\sqrt{p_x}$，$H=\mathbb E|b_X\rangle\langle b_X|$。交换亲和为 $\mathrm{Tr}(H^2)=\mathbb E\langle b_X,b_{X'}\rangle^2$；条件均值 $h(x)=\mathbb E[f_i(Y)|X=x]$ 满足
$|h(x)-h(x')|\le 2\sqrt{1-\langle b_x,b_{x'}\rangle^2}$，由平方根和差的 Cauchy。故 $2\operatorname{Var} h\le4(1-A_k)$。又 $\operatorname{Var} h\ge\rho^{2k}\operatorname{Var} f_i$。由此甚至得到 $1-A_k\ge v\rho^{2k}/2$。

把 m 个面元任意排序，令 $g_i=f_i-\mathbb E_\pi(f_i\mid f_1,\ldots,f_{i-1})$，$s_i=\mathbb E_\pi g_i^2\ge v$。F4 用 $g_i$ 测试，第二槽只插入 $F=f_i$，第一槽不需是有限次多项式。于是
$$
 C_{g_i}(1)\ge s_i^2/(1+B),\qquad
 C_{g_i}(k)\ge v[v/(1+B)]^k=:\delta.
$$

令 $S=\sum_i g_i(X)g_i(Y)$，则 $\mathbb E_P S\ge m\delta$。在独立边缘积下先定 Y，再按上述顺序看 X，逐项为条件均值零、条件振幅至多 4 的差，故
$\mathbb E_{\pi^2}e^{t S}\le e^{2mt^2}$。因为单个对数矩母函数二阶导是重加权方差，至多 $4^2/4$。对以 $e^{tS}$ 倾斜的积律取 KL 非负，得 $I(X;Y)\ge tm\delta-2mt^2$，取 $t=\delta/4$ 证 FL2。直配到错配的平均对数比恰为 $2D(P\Vert\pi^2)+2D(\pi^2\Vert P)$，方向不可反用到亲和。

**可核验的方差接口。** 门槛 $S\ge m\delta/2$ 在积律下概率至多 $\exp(-m\delta^2/32)$，真律下漏检概率至多 $4\operatorname{Var}_P S/(m\delta)^2$。以两副本中的第一对读数划分积分域、两侧分别 Cauchy 得
$$
 A_k\le e^{-m\delta^2/64}+2\sqrt{\operatorname{Var}_P S}/(m\delta).
$$
如有更好的同源均值下界，末两式都可调高 $\delta$。对固定裸参数及固定 k，若此方差是 $o(m^2)$，则亲和趋零。方差输入尚未支付。

**限序。** 对固定物理体积趋于加细，取 $k\sim a^{-1}$，若 $\beta$ 保持在正紧区间或趋无穷，则 $\rho$ 一致小于 1，FL1–2 的右边不能阻止物理尺度费用稳定。相反，在对径短圆 $N=2k$ 上，$m\rho^{2k}\to\infty$ 强制费用发散。固定 $\beta$ 时需至少对数级的层数避开这个障碍。两种时间几何不可互换。

**来源与复验。** [Bargmann 模型式 (5)–(7)](https://arxiv.org/pdf/quant-ph/9606035#page=3) 给坐标和微分的对偶；本稿直接以级数正 Gram 避开逆算子。参考 [Hoeffding 条件矩母函数证明](https://jhc.sjtu.edu.cn/~kuanyang/teaching/CS3341/notes/lec06.pdf#page=3)。传递与球面常数仅用 ETD47 的原律定义及 SE2。[Bhattacharjee 等 v3](https://www.preprints.org/manuscript/202611.1282/v3) 只核对到摘要，未用其结论，未检验优先权。[flock.py](flock.py) 验面分拆、条件乘积和有限 Gram 代数。没有生产数据或独立外审。
