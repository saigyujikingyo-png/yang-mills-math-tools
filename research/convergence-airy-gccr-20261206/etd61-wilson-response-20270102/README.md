# ETD61 · 同裸参数跨立方盒与单根键的同步响应

2027-01-02 · [ETD60](../etd60-wilson-cubes-20270102/README.md) 的后续。P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING 仍 **OPEN**。解析稿标作 **PROVED-DRAFT**，依赖未证输入的弱耦合结论标作 **CONDITIONAL**。先读 [LC2–4](LOCAL.md) 和 [EX1–2](EXTEND.md)。

## 两条线的共同量

四维纯 SU(2) Wilson，归一 Haar，正周期，完整 Gauss 迹和全部电通量。每个截止只取一个裸参数 $\beta$。立方差及归一热迹分别为
$$
 C_s=16\log Z(s^4)-\log Z((2s)^4),\qquad
 F(v)=\log\operatorname{Tr}(T/\lambda_0)^v,\qquad
 \Delta=F(h-1)-F(h).
$$
后两量在 $L^3$ 空间截面，$L=2j=4h,\ 4\mid j,\ j\ge8$。$s<h$。由 [SC4](../etd60-wilson-cubes-20270102/SCORE.md)，
$$
 0\le\Delta\le F(s)/(h-s)\le (L/s)^3 C_s/(h-s).
$$
故固定 $h/s>1$，只要 $C_s=O(1)$，即有 $\Delta=O(h^{-1})$。这一跳不使用连续极限或质量间隙。

## 立方差怎么付

1. **带局部解析输入。** [LC](LOCAL.md) 追到原稿 (10.30)、(13.4)–(13.13)。新豁免仿射消去的部分全是长支撑。线性主单项按锚点保留继承范数，其余项用第二份小因子。按 Pei Hypothesis 2.2 的局部读法，沿共同调度只在参考立方盒射击，取末层逆耦合 b、$\ell=\log b,\ 4\mid n_0,\ n_0\ge C\ell^2,\ s=n_0D_N$。则
$$
 |v_0^Q-v_0^R|\le2\sigma_* e^{-\kappa_*n_0/(2\ell^2)},\quad
 0\le C_s\le16n_0^4(C_++C_-+2\sigma_*e^{-\kappa_*n_0/(2\ell^2)})+\tfrac{147}2\ell .
$$
前者是末层单位场未归一对数密度的每点差。后者才是完整配分差。取最低边长量级时，后者随 b 的上界由 $O(\ell^{12})$ 降到 $O(\ell^8)$。固定 b 和参考边长后才对深度一致。未证明完整差趋零，也未认证原稿全部假设。
2. **独立的整数圆路线。** [SM](SEAM.md) 在四个截面分别比较两种整数周期相邻读数的边缘。弱缝先积掉时间键，交换一缝扣去所有单侧项。首项从两侧空间面乘积开始。截面体积 V、$\beta=o(\sqrt V)$ 下，入口可从 $O(V^{-1/4})$ 提到 $u_0=\min(\beta,c_0\sqrt\beta V^{-1/4})$，代价 $\le9c_0^4/8+o(1)$。强缝仍需 SM1 或 SM2 的单向条件均值矩积分。仅有弱缝结果无权推断 $C_s$ 已有界。

## 单键量如何从平均推进到逐点

在同一个 h 圆上按 [NS1](../etd60-wilson-cubes-20270102/NOISE.md) 生成左切口 $Y=x+y$ 和远端满强度 W，两个左端片运输到同一标架。$m=3L^3,\ U_t=\sqrt tY+G$，G 是外加独立标准高斯。全部键同步。对固定一根正向键 e，
$$
 g(t)=E\|E[Y_e|U_t,W]-E[Y_e|U_t]\|^2 .
$$
这是均方量。$C(t)=\operatorname{Cov}(Y|U_t)$ 为给定**整片**读数的联合后验协方差。以下渐近式取 $m\asymp h^3,\ \Delta=O(1/h)$。

|已得到的控制|所需条件或限制|
|---|---|
|[SP1](SPACE.md) 满强度恰为本切口单键去噪误差减两倍时间面亏损|实际有限格恒等式，无需远端数据。中段须保留额外项|
|[KT1](TILT.md) $\beta g(\beta)=O(h^{-5/2}\sqrt{\log h})$|旧界为 $O(h^{-2})$。尚差 $\sqrt{h\log h}$ 才到体积倒数阶|
|[KT2](TILT.md) $\sup t g(t)=O(h^{-\zeta}\sqrt{\log h/m})$|$1\le\beta/t\le1+\sqrt{a\log h/(4m)}$，固定 $0<a<4$，$\zeta=(1-\sqrt a/2)^2$|
|[EX2](EXTEND.md) 闭区间 $[c\beta,\beta]$ 上 $g(t)=O(1/(m\beta))$|需要下列单侧高谱尾一致有界，尚未证成|
|[PK](SPIKE.md) 正传递、规范对称、热迹和小总信息同时成立仍允许 $g(t_m)\gtrsim m^{-1/2}$|固定正强度附近，非局部对照模型，不能外推到真实场|

最简版取固定 $0<c<1,\ K\ge0$。以下界只用本切口，
$$
 \boxed{\sup_{c\beta\le t\le\beta}\beta m g(t)
 \le\left(\frac{1+1/h}{c}\right)^{2K}
 \left[4h\Delta+
 \int_c^{1+1/h} E\sum_i(v\beta\lambda_i(C(v\beta))-K)_+^2\,\frac{dv}{v^2}\right].}
$$
超过 1 的部分只改变读数，不动场。$\lambda_i$ 为协方差本征值，不是传递矩阵本征值。证明保留了均方误差微分中的平方项。更紧版本可投影掉规范方向。若不愿延伸，可用 [SP2–4](SPACE.md) 的端点加权界和方向谱尾。

## 交给现场 Codex

1. 在 [LC](LOCAL.md) 逐个检查 C.4 的带标记项、强制旗标合并和末次谓词。若找到长项暗用仿射消去，记录首个原页、因子和实际尺度损失，停止使用本轮的对数平方结论。不得对大盒重新选裸参数。
2. 在实际场优先用 [SP1](SPACE.md) 检验共同标架和两项相消，报告同样本协方差及偏差。再用 [EX3](EXTEND.md) 保留距离截断外全部块的平方和、截断内行和超限及原始谱尾。先固定 c、K，记录 $t>\beta$ 的统计延伸。不得以样本协方差最大根或每键平均直接替代整片积分。
3. 并行保留 [SM2](SEAM.md) 的四截面检验。交换的是一条缝，需估条件均值的负向尾，原始面和的高阶波动不等价。依旧保留 [WM](../etd59-wilson-thermal-20270102/WIND.md) 的电通量检查。即使此处两项均有界，仍须独立支付物理尺度上的收缩常数和无限体积桥接。

## 复算和证据等级

用 Python 3、NumPy 运行 `python3 -I -B replay.py`，与 [REPLAY.json](REPLAY.json) 比较。六个脚本各自在两个干净临时目录中执行，整个记录另做一次逐字节比较。ETD60 七程序记录已复算一致。有限模型、算术和求积仅复核中间步骤。没有生产 Wilson 采样、形式化证明或外部独立认证。[回攻记录](EVENT-LEDGER.md) 去重 14/20，缺 6。
