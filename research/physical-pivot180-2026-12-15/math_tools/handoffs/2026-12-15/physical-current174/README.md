# 第 174 轮狄拉克路　从原 Wilson 作用值检验固定双份损失

2026-12-17。沿 [共用物理输入](../physical-stride168/INPUT.md)、[第 173 轮零模](../physical-zero173/README.md) 和 [轨道对偶](../physical-orbit173/DUAL.md)。研究对象为四维纯 \(SU(2)\) Wilson 同比四圆。实际核仍是原回文角扫描夹一层预定整色，每根只同另一份**同名根**重抽，给定外部和两根各自六钉内积之和。次数 \(m=m_A\) 为单份原辅助扩散中真硬号失配首次达到 \(1/4\) 的整数。该辅助时长与物理传递热长分开。

**主要结果为 [JC68](VALUES.md)。** 旧判据要在单份预解式的确定性流线上支付总作用 \(Y=\beta S\) 相对一个中心的大指数。本轮以真实双份换元证明，可把这个零格动量读数换成 \(R=P(H)Y\)。其余格动量可以全部使用原 Wilson 作用的有向局部端点差。每个固定允许的 \(P\) 各给一道必要障碍。尚未证明任何一道都有所需的正质量有界集，故没有给出无条件 \(\liminf(1-\Gamma_{m_A})>0\)。

## 一　可以逐项核对的下端

用 [JC1–10](INPUT.md) 的约定，\(V=L^4,\ M=V/256,\ H=D_\rho^*D,\ D=\beta^{-1/2}\nabla\)。每个真号取独立公平符号 \(b=\sigma_A\)，\(g=e^{-H}(1+mH)^{-1}b,\ W=\sqrt m Dg\)。沿 \(\dot X_t=\sqrt m W(X_t),\ 0\le t\le1\) 取原信号平方权 \(\mathbb P_*\)。它有统一密度上端，全部滤波共用一只权。允许下列固定乘子。

* 任意 \(P(x)=e^{-s x}\)，\(s>0\) 固定。
* 任意实多项式 \(P(0)=1\)，\(\langle P(2\lambda)^2\rangle_{\rm B}\le1\)，其中 \(\lambda(k)=4\sum_{\mu=0}^3\sin^2(k_\mu/2)\)，角括号为细格 Brillouin 区均值。例如 \(1-x/a,\ a\ge9\)，以及 [JC28](FILTER.md) 的有限多项式。\(P=1\) 用上轮抬升。

给定 \(0<\epsilon\le1\)，按 [JC65](VALUES.md) 的弧长与功积分分成 \(N=\lceil\epsilon\sqrt m\rceil\) 段，时长 \(d_i\)。每段两端的原场逐胞替换出边，记录替换一胞的 \(Y\) 变化为 \(\Delta_{i,x}\)。仅在零格动量扣去 \(z=(Y-R)/\sqrt M\) 的增量。令 \(\Pi_\epsilon\) 保留粗格 Laplace 根 \(\omega\le\epsilon^2\)，\(\bar e=\mathbf1/\sqrt M\)，
\[
 y_i=\Pi_\epsilon(\Delta_i-\bar e\,\Delta_i z)/\sqrt m,\qquad
 {\cal R}_\epsilon^P=
 \sup\frac{\left|\sum_i b_i\cdot y_i\right|}
 {m^{-1/2}\sum_{i=0}^N|b_i-b_{i+1}|+
    (\sum_i d_i|\nabla_{\rm lat}b_i|^2)^{1/2}} .
\]
取带内实向量 \(b_i,\ b_0=b_{N+1}=0\)，不全为零。单取零模得到所有网点 \(R(X_{t_i})/\sqrt M\) 极差的一半。记 \(\delta_0=\mathbb P_*\{{\cal R}_\epsilon^P\le D_0\}\)。则有
\[
 1-\Gamma_{m_A}\ \ge\
 \frac{c_P\delta_0\exp[-C_P(D_0^2+1/(\delta_0\epsilon^2))]}
        {1+D_0^2+1/(\delta_0\epsilon^2)}
                -C_P/X-C_Pe^{-c_P V}.
\]
这里 \(X\) 是原提取的有效号数尺度。若实际损失趋零，则对每个固定 \(P,\epsilon\)，该表必在同一 \(\mathbb P_*\) 下依概率发散。固定有限组的最小值也如此。**也可预定 \(N=\lceil\epsilon^2m\rceil\) 个等时段，略去段内积分，结论保持不变**，见 [JC78 后](VALUES.md)。给定这些端点后，多项式档的表值只需原作用值，可用 [JC69](VALUES.md) 逐根有限旋转。生成轨道仍要单份预解式。

## 二　为什么扣量仍能回到真实逐根守恒

| 正文 | 核心步骤 |
|---|---|
| [INPUT.md，JC1–10](INPUT.md) | 首达信号、固定核、原辅助生成元和已用距离矩。 |
| [FILTER.md，JC11–28](FILTER.md) | 令 \(Q=(1-P)/x,\ B=DQ(H)Y/\sqrt M,\ y=Y/\sqrt M\)。在体积指数小例外外，\(D_By,D_Bz,|DR|^2/M\) 趋近 \(1152\langle1-p\rangle,1152\langle(1-p)^2\rangle,2304\langle\lambda p^2\rangle\)，\(p=P(2\lambda)\)。对热流档第三量为 \(O((1+s)^{-3})\)，有限多项式例可达 \(O(n^{-6})\)。 |
| [MOVE.md，JC29–45](MOVE.md) | 一形式 Green 恒等式将扣量的逐胞功写成 \(H_1W\) 项、散度及反对称邻流。其非零格动量逆 Laplace 费用有界，零模均方至多 \(C_P/L^2\)。沿 \(B\) 变时换元达 \(y(FU)=y-(1-\eta)z\)。相对原律的雅可比下端 \(c_{P,K} e^{K\eta^2 z^2}\) 支付剩余总量。保留 \(\eta\) 允许退化边界和反向换元。 |
| [LIFT.md，JC46–64](LIFT.md) | 在第一份短热流前换元，第二份只用原储备。平滑后按原 \(Y\) 补足总量，再以共面字及相邻胞字回到每一只真实末投影。\(dF W-W(FU)\) 二范为 \(O_P(1/L)\)，刚好够付随行变化的储备乘子。 |
| [VALUES.md，JC65–80](VALUES.md) | 面上有向端点混合差的一阶误差消掉，剩余逐面和为零，故可花有界邻流费用代替连续功。JC78 给与原连续轨道最小费用的双向比较。只按面起点归胞会留下未经控制的一阶项。 |
| [EARLY.md，JC97–104](EARLY.md) | 若较短的辅助时长 \(u\) 已有固定信号，原真实次数仍取 \(m_A\)，空间费用可乘 \(u/m_A\)。只需低格动量和低辅助谱的交集。另给只看校正总量的一档及物理反查。 |

这里 \(O_P\) 表示常数可依赖固定乘子。换元并非真实核的一步。原律 \(M^{-1/2}Y\) 的点态尾或固定时长的梯度小，都不能直接乘上整个 \(\sqrt m W\) 的轨道长度。没有得到随格增长的滤波时间或次数的一致常数。

## 三　独立的原辅助扩散结果

[GAUSS.md，JC81–96](GAUSS.md) 给固定时长上的条件高斯逼近、\(\liminf \beta^2\operatorname{Var}_\rho(S)/V\ge9/2\) 及 \(|W|^2d\rho\) 改权下的作用卷积。后两页有两种互相独立的端点论证。

[SHARP.md，JC105–116](SHARP.md) 由加权谱测度矩、两参数分部和 Bernstein 多项式处理固定尖截。该证明保留两实槽时用有界 Lipschitz 测试。对首末总作用差可得全变差，真失配条件下捕捉固定宽度的正质量与截去任意固定高谱带后的相同问题等价。

[BANDS.md，JC117–130](BANDS.md) 以梯度矩阵在正定锥内局部求逆，得到更强的**联合全变差**。任取 \(0<\delta<32\)，\(Y_*=Y/\sqrt V,\ L_\delta=\mathbf1_{[0,\delta)}(H)Y_*,\ T_\delta=Y_*-L_\delta\)。记上标 \((2)\) 为平稳原辅助扩散两端 \(0,m_A\) 的读数。保留两端真硬号和整个 \([t_L,m_A-t_L]\) 路径为 \(\mathcal H\)，其中 \(t_L\to\infty,\ 2t_L\le m_A\)。则
\[
 \left\|\mathcal L(\mathcal H,L_\delta^{(2)},T_\delta^{(2)})
      -\mathcal L(\mathcal H,L_\delta^{(2)},\sigma_\delta G^{(2)})\right\|_{\rm TV}
       \longrightarrow0,\qquad
 \sigma_\delta^2=\tfrac92\langle\mathbf1_{2\lambda\ge\delta}\rangle_{\rm B}.
\]
两只标准高斯独立于全部原过程且彼此独立。任意固定有限分割可同时使用，方差按所占 Brillouin 比例分配。保留的低谱对及中段可作任意 Borel 测试，也可条件于真失配。这里 \(U_t\) 是随机辅助扩散，和第一节的确定性 \(X_t\) 分属不同试验。上式没有控制整条确定性流线，也没有给物理传递谱的下端。

## 四　复算和边界

从项目根运行

```bash
cd math_tools/handoffs/2026-12-15/physical-current174
python3 -IB check.py --lean
```

[check.py](check.py) 与 [wilson.py](wilson.py) 使用 Python 3、NumPy、固定种子和单线程矩阵运算。[Audit.lean](Audit.lean) 用已安装的 Lean 4.32.0 和本机只读 Mathlib 缓存。2026-12-17 已通过 JC1–130 编号和相对链接检查、45 条有限代数命题，以及矩、换元、热流、混合端点差、三对角逆、条件分部和物理反查。浮点恒等式最大缩放误差约 \(4.79\cdot10^{-12}\)。在 \(8^4\) 的 24,576 张真 \(SU(2)\) 面上核对三种次序和五个不等时段。另有一个六面合力为零的场，在 \(\beta=17\) 按面起点归胞的单根导数平方和仍为 34。有限检查不形式化连续估计、概率收敛、真实双份抬升或物理极限。

[物理反查](EARLY.md) 保留紧致 \(U(1)\)、单色与三色 Maxwell 方盒及固定横宽延柱、等边伴随物质与热边界共形、固定物理 Ising 临界、紫外双模。没有新增生产采样、外部数据或线上依赖。尚需真实 Wilson 标签的额外估计，使一只固定滤波在正信号质量上同时控制校正总量及非零格动量的相干轨道费用。
