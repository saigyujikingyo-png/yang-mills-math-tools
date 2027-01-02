# ETD57 · Wilson 周期谱的两种限序与低能计数

2027-01-02 · [逐项来源和核查](EVENT-LEDGER.md) · [双次重放](REPLAY.json) · [前轮](../etd56-wilson-dilation-20270102/README.md)

**P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING 仍 OPEN。** 最需要复核的新结论是 [CN2–7](COUNT.md)。若有一个固定物理起点通过，则在周期全谱层面可以交换扩盒与加细的下极限，并给出低能简并度随物理体积的幂次。现在仍缺目标轨道上这个起点的证明。以下均为 PROVED-DRAFT，包含明确条件或有限格推论。

## 先分清三个层次

在每个截止 N 用同一裸参数、四维各向同性普通周期 SU(2) Wilson，概率 Haar 与完整 Gauss 迹。设 $n=1/a_N$，$j_N/n\to R_0>0$，记
$$
 A_j=-\log\frac{Z(2j,(2j)^3)}{Z(j,(2j)^3)^2},\quad
 E_1^N(L)=-\log(\lambda_1/\lambda_0).
$$
三维空间盒 L 中只去一份真空。Y 表示指定盒的最长空间边。

1. **不用纯度假设。** [PL](PLAQUETTE.md) 在所有固定 $\beta>0$ 上用单张面给与空间体积无关的无量纲格能上界。$\beta=2.299188$ 得 $E_1<29.21$，过宽，无法作为 [ST](STRESS.md) 的软态证据。若另得 $Y E_1\le8.79865$，可排除所有 $4\le j\le\min L_i/2$ 的候选起点。
2. **需要严格余量。** 若所有足够细的截止都有 $A_{j_N}\le0.023e^{-\eta}$，同一 $\eta>0$，则 [CN](COUNT.md) 在每个固定物理上截断下证明任意长宽比的有限体积隙有统一收敛误差。写 $e_N^\infty=\lim_{\min L_i\to\infty}E_1^N(L)$，则
$$
 \lim_{R\to\infty}\liminf_N n E_1^N(\lfloor nR\rfloor^3)
 =\liminf_N n e_N^\infty=m_*\ge\eta/R_0.
$$
这里立方记号表示三条边均为 $\lfloor nR\rfloor$。固定 $E<2m_*$ 时，$nE_i\le E$ 的全部副本数至多为 $O(1+V/n^3)$，对充分大的最短物理边成立。[LS](LIMITS.md) 给出达到全率的独立割线论证以及不需预知正隙的真空概率判据。
3. **进入场论。** [PE](PERIODIC.md) 在同一通过条件下给固定格距的周期极限、半空间最大相关系数与反射空间谱隙。PL 保证该格距上有非平凡局域向量。沿加细仍须构造非平凡连续态，控制物理时间平移，并核对所需场族在真空表示的稠密性。不能把大盒带电态一概认作局域粒子。

## 给现场 Codex 的工作次序

|顺序|要做的检验|出现什么情况便停下|
|---|---|---|
|1|用同一盒的原始 $\log Z$ 分别按两轴计算 [CN2](COUNT.md) 的 D，在额外长时间 K 消去三个首根。独立核对 [CN3–6](COUNT.md) 的非负滤波、整数误差和最长边平分。|若只在相近边长成立，保留失效盒的四条整数边。不要以不一致的真空归一代替原始配分。|
|2|按 [DL6](../etd56-wilson-dilation-20270102/DILATION.md) 和 [ST3](STRESS.md) 重新审查既有区间。记录作用、时间单位、空间三边和联合覆盖方式。|旧版有五份畸形 JSON 可误过。禁止把截断的第一面改接或未经校准的统计误差当联合区间。|
|3|选同一物理起点。可交完整纯度下端，或 [SC](SECTORS.md) 所需八个电通量质量上界与一次中性碰撞下界。另可用 [CH](CONDITIONAL.md) 的条件硬币，逐项保留未决和近似抽样误差。|缺失带电扇区、条件历史未按真实场抽取或余量被误差吃掉时保持无判定。|
|4|用 [BR](BRIDGE.md) 先检验参考截止的纯度，再分开报告粗片联合 KL 和同一细盒上未保留的两端信息。一个可复算的充分目标是参考纯度至少 0.99，两项之和至多 0.001。|这是目标，不是测量值。即使通过一对截止，也不能直接推广到所有更细截止。|

### 重放和回归

保留相邻 ETD56 目录。在本目录运行以下指令。需要 Python、NumPy 和 SciPy，ETD56 的两种四维试跑还需要 g++。

```sh
python3 -I -B replay.py
(cd ../etd56-wilson-dilation-20270102 && python3 -I -B replay.py)
```

修复前对照固定的 [ETD56 原始记录](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2bc312e58b6ca98f6c34045a874341e85dfb4039/research/convergence-airy-gccr-20261206/etd56-wilson-dilation-20270102/REPLAY.json) 逐字节复现。修复后仅 dilation.py 的摘要和输入拒绝数改变，两个 C++ 构建与试跑输出不变。[当前 ETD56 重放](../etd56-wilson-dilation-20270102/REPLAY.json) 和 [ETD57 重放](REPLAY.json) 均为两个全新临时目录各一次，含命令、版本、摘要和输出。新套件含八个本轮程序、修复后的 DL 以及两套解析器对五个反例与三个有效边界输入的交叉检查。脚本中的合成谱、链模型和数值核查只检验有限步骤。未增加真实弱耦合生产样本，未完成形式化。
