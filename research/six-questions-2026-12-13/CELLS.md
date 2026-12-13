# 两张片的三个真实分布

[第 63 轮的单向报告](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/1ca7b6965f600d9870af1022d671d561d8373f6a/research/conditional-layer63-2026-12-12)与[第 85 轮 PREFIX](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/PREFIX.md)提供了两类端片读法。这里在相同的真实两片上保留二阶似然比，用短圆与倍圆下端夹住 [COVER](COVER.md) 的局部量。对径片指原完整片，末段才把它切成有限格。

## 1　局部的二阶量

以 $K_b$ 为同空间同裸作用的对称正点核，支撑上一致正，$K_bK_c=K_{b+c}$。三种联合概率均对相同乘积底写密度。令
$$
 P=K_b^2/Z_{2b},\qquad Q=K_bK_c/Z_{b+c},\qquad H=K_c^2/Z_{2c}.
$$
各分子在此式中用逐元积，不是算子乘积。$b,c$ 为正格步且 $c\ge b$。记 $D=\log Z_{2b}+\log Z_{2c}-2\log Z_{b+c}$，则
$$
 Q=e^{D/2}\sqrt{PH},\qquad
 e^D=\int Q^2/P=1+\chi^2(Q\Vert P),\qquad
 D=D_{\rm KL}(H\Vert P)-2D_{\rm KL}(H\Vert Q).                      \tag{26}
$$
最后一式需要有限积分，直接用前一等式代入对数即可。普通固定格 Wilson 成立。取 $2b=t,\ c=3b$，这是 $D=J(t)$。只需 $t$ 圆的对径读数和 $2t$ 圆相隔 $t/2$ 的两片。用 $b=s/2,\ c=R-s/2$ 也可直测长差。绝对连续性若不满足，等式中 $Q^2/P$ 漏去 $P=0,H>0$ 的部分，故本页不用于有硬零的标签支撑变动。

同一端片前缀 $\mathscr F_i$ 取 $L_i=E_P[Q/P\mid\mathscr F_i]$。按从空到满排列，写 $\nu_i$ 为相对 $P$ 前缀密度 $L_i^2/E_P L_i^2$ 的概率。得到
$$
 D=\sum_i\log\left(1+
 E_{\nu_{i-1}}\chi^2(Q_i(\cdot\mid\mathscr F_{i-1})\Vert
                         P_i(\cdot\mid\mathscr F_{i-1}))\right).  \tag{27}
$$
因为每项是 $E_PL_i^2/E_PL_{i-1}^2$ 的对数。末端 $\nu_{\rm end}=H$，中间 $\nu_i$ 通常不等于 $H$ 的真边缘。用 $P$ 的普通历史替代平方倾斜可能严重低估稀有行。亦可沿完备增细表用有界二阶鞅收敛。若直接转到 $H$ 的真实前缀，按 (26) 的两个 KL 链逐项相减，每项带符号，不能删掉正项。

## 2　只需有限表时的双边精度

取两片共同的有限乘积格 $\mathcal C$，$P_C,Q_C,H_C$ 表示格内质量。设在同一个格内前缀依次公开精细坐标。在任一共同历史下，新坐标的两个条件密度满足
$$
 \operatorname{osc}\log(P_i/H_i)\le\omega_i .
$$
这里是给定格与已公开精细坐标后的密度，未公开坐标先积分。令
$$
 L_{\cal C}=\sum_C Q_C^2/P_C,\qquad
 B=\sum_i 2\log\cosh(\omega_i/4)\le\sum_i\omega_i^2/16 .
$$
则
$$
             \log L_{\cal C}\le D\le\log L_{\cal C}+B .          \tag{28}
$$
分格使用 (26) 得 $L_{\cal C}=e^D\sum_C H_C\operatorname{Aff}(P|C,H|C)^2$。逐项条件亲和度至少是 $\mathrm{sech}(\omega_i/4)$，这是 [AXES (20)](AXES.md) 中对密度平方根的两端比较。对精细坐标自后向前积分即得 (28)。若已知每格各自的 $B_C$，还可改用
$$
             e^D\le\sum_C (Q_C^2/P_C)e^{B_C}.
$$
这是先逐格保留真实分母再求和的上端。粗表只给下端。频率上端须用 $P_C$ 的同时**正下端**和 $Q_C$ 的同时上端。零观测不能当零真概率。反过来若能量出任何单个事件 $E$，有
$$
        e^D-1\ge \frac{(Q(E)-P(E))^2}{P(E)(1-P(E))}.
$$
这一步只用两格，适合先排除不可能的小费用。

## 3　原 SU(2) 六钉怎样付费

普通各向同性，半迹作用，时空周期至少四。用两张未定规完整片，每根坐标为一条空间链接。取固定次序，各边所在球面格子的四元数弦直径为 $d_e$ 的上端。对边 $e$，$N_>(e)$ 是四个同片基本面上晚读的其它边，按出现计，共不超过 12 项。可取
$$
   \omega_e=\beta d_e\left(4+\sum_{f\in N_>(e)}d_f\right),\qquad
   \omega_e\le12\beta d_e\quad\text{可再取小}.                   \tag{29}
$$
证明时给定格与前缀，将当前原边从 $z$ 改成 $z'$。两种后验，各自的对数边缘增量是其未读外部下对数作用增量的指数平均再取对数，落在可能增量的区间内。每个场两张时间面的共同振幅上端为 $2\beta d_e$，两场相减最多 $4\beta d_e$。四张纯空间面在两个圆上有相同方向、相同系数及相同已公开边。对剩下的边逐个作望远镜，半迹的四元数多线性和单位范数给每次混合差至多 $d_e d_f$。取两种允许外部之间的最大差再进积分。若不保留共同空间项，逐场只用六面即得 $12\beta d_e$。这个论证不需把给端片后的两个未读内部场错误地视作相同。一般群以实际表示的乘法范数和面归一重新计算。若端点有树规、共边条件或非乘积的格，须另证条件振幅。

例取两张片共 $M$ 边、直径上端相同为 $d$，可直接用
$B\le M\beta^2 d^2\min(12,4+12d)^2/16$。有限格总能任意逼近，所需联合表可能随 $M$ 指数增长。即使 (29) 的微观误差很小，仍需原作用给出 $\log L_{\cal C}$ 的同时上端。代码 [cover.py](cover.py) 对有理 $P$ 下端、$Q$ 上端与这笔误差作定向计算。

## 4　只在一张短圆上做的替代

按 [GATE](GATE.md) 先取完整 $C$，再对两片分格写 $L_{ij}=\sqrt{p_{ij}}$，$p_{ij}$ 是真实格质量。置 $u_c=\operatorname{Tr}(LL^*)^2,\ v_c=\operatorname{Tr}(LL^*)^3,\ J_c=\log(v_c/u_c^2)$。则
$$
 u\le u_c,\qquad v\le v_c,\qquad
      J(t)\le J_c+2\log(u_c/u).                                  \tag{30}
$$
$u,v$ 分别是两份、三份原圆对第二片循环错配的亲和度，扔掉格内信息只会增大它。两份配对若给格后分别为 $P_\ell,Q_\ell$，则 $u/u_c$ 恰是按两配对格质量几何平均归一后的 $\operatorname{Aff}(P_\ell,Q_\ell)$ 期望。该平均不能用随意的经验同格率替代。用 [AXES (20)](AXES.md) 的压缩也给 $u\ge u_c e^{-2B_t}$、$v\ge v_c e^{-3B_t}$，因为先压缩再取 Schatten 范数只会减小，非负循环积可逐元比较。于是 $-3B_t\le J(t)-J_c\le4B_t$，可同 (28) 的独立布局比较。若用与轴交换不同的微观方向或不同起始律，不能拼接置信事件。
