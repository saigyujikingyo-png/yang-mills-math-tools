# 第 83 轮　同一物理方体的热谱与三圆差

本稿研究十月指定 Wilson 构造的真实四方体。在物理整边 \(R\) 和原细格层 \(N\) 上固定时空格距、空间盒、Gauss 投影和裸耦合，只改变一根时间轴的长度。以 \(F(t)\) 记其对数配分，令
\[
 A_R=2F(R)-F(2R),\qquad J_R(t)=F(t)+F(2R-t)-2F(R).
\]
两项都消去每格共同的真空能。第二项还消去不随时间改变的截距。

**核心进展是对原物理周期 \(R\) 的控制。** 本轮给出纸面证明，在同一条满足十月时钟和层表示条件的历史上，对每个 \(\epsilon>0\)，
\[
 \sup_N A_R\le C_\epsilon R^{3+\epsilon}.
\]
这里上确界包括原盒任意深的细化。这允许从低谱见证推出三圆差的三维体积下界，去掉此前另列的斜环形状假设。原周期处还可以控制任意固定阶热谱矩。这些结论仍留有一项明确的动力学问题。需要在同一批盒子上，分别于固定物理时长或对数时长给 \(J_R(t)\) 足够低的上界。

## 原作用与谱的衔接

1. [逐层换带的证明入口](math_tools/handoffs/2026-12-12/physical-rg83/README.md)列出 (P1)–(P25)。相隔开的两个细带可以逐次换成同一原场推送出的粗带，条件信息误差随层可和。证明保留坏胞、粗场边缘及带符号展开的费用。[群上的填充](math_tools/handoffs/2026-12-12/physical-cone83/LIFT.md)补足紧群的局部修补。
2. [四分之一圆两片的比较](math_tools/handoffs/2026-12-12/physical-cone83/ENTROPY.md)以一次复插值将本圆热谱的熵上控到同一圆的两片互信息。[概率尾与固定阶矩](math_tools/handoffs/2026-12-12/physical-cone83/TAIL.md)进一步得到固定物理盒内谱权表的紧性，给出从此结论跨至短圆会失效的正核对照。
3. [全相低窗与三圆之差](math_tools/handoffs/2026-12-12/physical-cone83/CONE.md)复用第 61、62 轮。当一个支撑相在 \((0,g)\) 有非零谱时，对充分大盒及其充分细格，
\[
 J_R(t)\ge c_g R^3 e^{-gt}\qquad(0<t\le R/2).
\]
因此若 \(t_R\sim C\log R\) 且同一原提取的三圆差有上端 \(R^{\delta+o(1)}\)，\(\delta<3\)，各支撑相共同的正谱下端至少为 \((3-\delta)/C\)。这里先在固定盒细化，再扩盒。没有把低能级重数、某个剪切源的响应或中心扭转的代价用作全相上端。

## 两项独立核查

* [原 Ward 标签](math_tools/handoffs/2026-12-12/physical-ward83/LABELS.md)、[微块方差](math_tools/handoffs/2026-12-12/physical-ward83/NOISE.md)和[截断测试](math_tools/handoffs/2026-12-12/physical-cone83/SHELL-TEST.md)区分普通原场方差与分离后的反射配对。对 \(n\) 个独立紧支截断的 \(4n\) 个壳积分，给过渡区以外的原信息后，固定半径球的概率仍至多 \(C_{\epsilon,n,r}a^{8n-\epsilon}\)。据此，去掉接触项须在相应的分离读法内做。
* [第 265 阶段的分母](math_tools/handoffs/2026-12-12/physical-shape83/DENOMINATORS.md)、[三轴扩张](math_tools/handoffs/2026-12-12/physical-shape83/AXES.md)和[侧向收益](math_tools/handoffs/2026-12-12/physical-shape83/SIDE.md)给普通短圆的充分起点 \(p\ge0.93710\)。这里 \(p=Z(2n)/Z(n)^2\)，空间固定 \((2n)^3\)，起始物理时长 \(an\to\ell>0\)。满足文中同格及提取条件才给 \(4\,10^{-6}/\ell\) 的物理率。[同体积对比](math_tools/handoffs/2026-12-12/physical-shape83/SHAPE.md)另给 \(p\ge.750,\ D\le.024\) 的联合充分起点。两者均未由指定裸作用验证。[中心与朝向](math_tools/handoffs/2026-12-12/physical-shape83/CENTRE.md)、[谱的约束](math_tools/handoffs/2026-12-12/physical-shape83/SPECTRUM.md)、[仿射消去](math_tools/handoffs/2026-12-12/physical-shape83/AFFINE.md)及[扩张树](math_tools/handoffs/2026-12-12/physical-shape83/TREE.md)保留各自的条件。

## 复算与审计

完整 ZIP 解压后，在根目录执行

```sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
```

使用 Python 3、NumPy 和 mpmath。各篇的检查程序分别检验有限核、信息不等式、格几何和有理包围。它们不验证无限极限。十月源文件另按[版本与审计清单](math_tools/handoffs/2026-12-12/physical-cone83/AUDIT.md)核对。本轮没有新增原链，没有声称已证明四维质量隙。
