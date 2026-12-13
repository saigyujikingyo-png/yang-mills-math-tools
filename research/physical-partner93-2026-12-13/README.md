# 第 93 轮　把普通 Wilson 热迹上端改写成原圆上的换号概率

**主结果**　在两只独立的相同普通圆上，各固定一对对径片。
保留去程，只对回程在直连和交叉两票间作一次条件热浴。
若真的把两条回程积分掉，换号概率恰为普通热纯度的一半。
从正确的短圆根出发，改用任何保持两票条件律的自伴半正定有限步，
**两倍实测总体换号率仍下控热纯度**。因而可以从原作用检验一个概率下端，
不用知道真空波函数或配分常数。分母、有限步余量和内场重用见 [HALF (55)–(60)](math_tools/handoffs/2026-12-13/physical-partner93/HALF.md)。

**所缺的输入**　在指定四维 Wilson 提取的物理尺度上，
尚未证明一次实际换号有足够概率，也未得与之对应的低温热迹上端。
本轮有限群与正转移的复算没有给出连续理论的质量间隙。

## 1　一个直接可用的含量纲判据

取同一实形状表，普通三维空间边长 \(T\)，正热时 \(s\)，\(m=T/s\)，
\(K(s,T)\) 为首根归一、保留 Gauss 空间全部中心与重数的普通全迹。
写 \(p=K(2s,T)/K(s,T)^2\)。在 \(n\) 只独立原圆中，逐对从其原始正票根重开上述更新。
允许任意预先固定的候选对集合，有 \(N\) 对。令 \(a\) 为至少换号一次的概率，则
\[
                 a\le Np/2\le\frac{N}{2K(s,T)} .
\]
因此只要同一提取保有 \(a>0\)，且
\[
       m a\ge2^{21}N,
       \quad\text{便有}\quad
       \Delta_\xi\ge3/(2^{19}s)
       \quad\text{对每个指定支撑相。}
\]
传递使用 [LINEAR (1)](math_tools/handoffs/2026-12-13/physical-seed89/LINEAR.md) 的全部上游前提。
若改用 [ROOF](math_tools/handoffs/2026-12-13/physical-spectral92/ROOF.md)，则一个充分大但有限的 \(m\)
满足 \(N/(2a)\le m^\rho,\ \rho<3\pi/\mathrm B(1/2,1/4)\simeq1.79721\) 已经足够。
这个版本没有给出起点。所有几何与初始分布先固定，再沿原先后的两层极限取表。
若只有按参数变化的一批候选，可用 [MULTITIME (48)](math_tools/handoffs/2026-12-13/physical-partner93/MULTITIME.md) 的有限和。

用 \(U^*U\) 可自动满足半正定，\(U\) 自己只要保持两票条件律。
若直接用任意保平稳更新，一般只得 \(a\le Np\)。
两条回程跨接时，交叉票是一只双长圆。四片布局相同给定，分支的起点来自两短圆。
把给四片后的热浴误作从两票各半起步，或只读原来的外层力而省去内场权，均不满足上式的假设。

## 2　选择读法

| 原根上保留什么 | 观测 | 能直接推出什么 |
|---|---|---|
| 一张起点和 \(n\) 张候选 | 给定同根两分支的末编号不同，概率 \(e\) | [PARTNER](math_tools/handoffs/2026-12-13/physical-partner93/PARTNER.md) 给 \(K\le(n-1)/(2e)\) 及更紧非线性反演 |
| 两端仅报粗标签 | 同上及完整端遗漏信息上端 \(c\) | [REPORT](math_tools/handoffs/2026-12-13/physical-partner93/REPORT.md) 给 \(K\le(n-1)e^{c/e}/(2e)\)，\(c\) 不乘候选数 |
| 全部原圆对径端片，去回一起换 | 末号频率或一次换号 | [BIRTHDAY](math_tools/handoffs/2026-12-13/physical-partner93/BIRTHDAY.md)、[ONCE](math_tools/handoffs/2026-12-13/physical-partner93/ONCE.md) 用三圆迹支付交叉 |
| 两条回程末端直接换 | 从两短圆读一次负票 | [HALF](math_tools/handoffs/2026-12-13/physical-partner93/HALF.md)、[SHARED](math_tools/handoffs/2026-12-13/physical-partner93/SHARED.md) 给精确常数和整份路径重用界 |
| 只积分长度 \(d\) 的末段 | 同上 | [SHORTER](math_tools/handoffs/2026-12-13/physical-partner93/SHORTER.md)、[DELETE](math_tools/handoffs/2026-12-13/physical-partner93/DELETE.md) 从三个热时长下控理想检出率 |
| 四片只保留粗报告 | 一次整对换号 \(t\) 及共用一根两对同时成功 \(w\) | [TRIPLES](math_tools/handoffs/2026-12-13/physical-partner93/TRIPLES.md) 给 \(p\ge\max(t-2\sqrt{2cw},(t/2)\exp(-32cw/t^2))\) |

表中 \(e\) 在同一行指异号率。给定粗报告后的后验和给定整片后的后验分开。
同一只圆内部的复用只能按对应的流量公式计算。
[K 的反向检验](math_tools/handoffs/2026-12-13/physical-partner93/CONVERSE.md) 还允许用整张热谱上控理想的匹配概率。
[候选数的混合恒等式](math_tools/handoffs/2026-12-13/physical-partner93/MIXTURE.md) 将大整数 \(n\) 的校准压成每行 673 个对数点，
积分误差对任意候选数小于 \(10^{-16}\)。

## 3　外部样本与内部计算分开

在 \(K(s,T)\le B\) 的条件下，允许把周期与末段一起按固定倍率加长，
[MANY (85)](math_tools/handoffs/2026-12-13/physical-partner93/MANY.md) 给 \(O(\sqrt B)\) 只外部独立原圆和 \(O(B)\) 个配对，
至少一次成功有常数下端。只对保持已证下端固定比例的更新作这个反向保证。
[置换的必要量](math_tools/handoffs/2026-12-13/physical-partner93/BIRTHDAY.md) 说明一类总换号试验的这个量级无法普遍缩小。

若积分末段必须保持在同一 \(d\)，取 \(K(d,T)\le B,\ s/d\asymp1+\log B\)。
[两张真中片](math_tools/handoffs/2026-12-13/physical-partner93/LATENT.md)给共同隐变量 \(U\)，两片在给定 \(U\) 后独立同律。
对给定端片的两种布局，设 \(T_{\rm both}\) 为两臂一起完整热浴时换号率的两倍。
在一般条件独立模型上，[OVERLAP](math_tools/handoffs/2026-12-13/physical-partner93/OVERLAP.md) 证明
\[
       T_{\rm both}\ge (8/9)^{2/3}\exp[-8/3-4I(X;U)/3].
\]
在同一真实热圆，用一条长弧作非负权，有更强的 [DELETE (80)](math_tools/handoffs/2026-12-13/physical-partner93/DELETE.md)。
从真实样本中任意删去至多 \(1/32\) 的有序端片质量后，剩下两根同时入选
且长度 \(d\) 的末段换号的概率仍至少为
\(c\,K(s,T)^{1/3}K(d,T)^{-4/3}\)，其中 \(c>0\) 可依赖上述比例常数。
因此 \(O(B^{2/3})\) 只原圆就够，证明用到行内重叠与删掉高接触行后的交叉，
不假装各对独立。[MOMENT](math_tools/handoffs/2026-12-13/physical-partner93/MOMENT.md) 的有限域例同时有严格正核、正谱与唯一真空，
验证这项幂在一般模型上最优。[DENSITY](math_tools/handoffs/2026-12-13/physical-partner93/DENSITY.md) 与 [PLANE](math_tools/handoffs/2026-12-13/physical-partner93/PLANE.md) 另讨论半步假设。
上述必要量仅针对规定读数。

给定一张起点和两张候选，可以让另一张起点自由重抽。
[LIFT](math_tools/handoffs/2026-12-13/physical-partner93/LIFT.md) 从条件编号频率逐项恢复开根转移的 Gram。
[TWO](math_tools/handoffs/2026-12-13/physical-partner93/TWO.md) 对理想轮数 \(j\) 给误差至多
\(\mathrm B(1/4,1/2)/(\pi\sqrt2\,\mathrm e\, j)\)，其中倒数费用的常数锐。
[SWEEP](math_tools/handoffs/2026-12-13/physical-partner93/SWEEP.md) 给固定编号下内扫与实际标签更新的联合比较；
[PARITY](math_tools/handoffs/2026-12-13/physical-partner93/PARITY.md) 另给只读号、随机截断的下端。
内部混合、准备真实平衡外根的费用和压缩遗漏信息均未计入外根数。

## 4　三项独立的上游检验

1. [固定四种空间和三个热时长](math_tools/handoffs/2026-12-13/physical-cold93/BOXES.md) 给同一实表上的另一种充分条件。
   前五节每个长度仅取 \(u,16u,256u\)，每个空间用三张普通圆的对数配分作体积项严格相消的非负差。
   若 (X1) 的四项加权和 \(\mathcal A\) 满足
   \(\liminf_{X\to\infty}(\log X)^{-1}\int_0^X\mathcal A(x)\,dx<\log16\)，
   \(x=\log(u/u_0)\)，则有共同正隙。[二次幂的余量](math_tools/handoffs/2026-12-13/physical-cold93/AREA.md) 给出独立上端。
   第六节也给 \(u,7u,49u\) 的版本，配套的积分门槛为 \(\log 7\)，须同步更换权重。
   零温增长系数与上述积分条件仍未支付。
2. [整数谱兼容性](math_tools/handoffs/2026-12-13/physical-measure93/README.md) 检查仅用局部热窗、幂和及斜缝时能否提高
   第 92 轮的解析门槛。[有限阶精确相等的模型](math_tools/handoffs/2026-12-13/physical-measure93/LOCAL.md)
   保留有限阶校验，但没有全域真实换轴。不能用这种限制说明 Wilson 最优幂等于 1.79721。
3. [曲率相消的密度](math_tools/handoffs/2026-12-13/physical-gauge93/CURVATURE.md) 将低物理窗口转到
   配置空间带权一形式算子的近 \(-1\) 计数上。若同一支撑相有过低谱，
   给定的物理窗口会迫使至少常数乘四体积个方向。若能在指定极限中证得该计数低于四体积阶，
   则 (G74) 给共同隙。此处不从有色传播的短程性直接推中性相隙。
   [中心扇区的条件信息](math_tools/handoffs/2026-12-13/physical-gauge93/THERMAL.md) 另列。

[共用整条路径的独立核查](math_tools/handoffs/2026-12-13/physical-partneraudit93/README.md) 给两组严格正反例。
即使给每个端片组的条件均值都接近理想值，复用整条内场仍可能使换号集中在少量根上。

## 5　复算

[实数与整数表](math_tools/handoffs/2026-12-13/physical-partner93/FIELD.md) 包括 \(Q_8\) 的四个 Wilson 核、十一种弧长、
499 张条件独立表、1,225 种删法、4,096 张小图，以及反例和精度。
本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py
~~~

完整包解出后可在发行物根目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

[原构造、既有方法和出处](math_tools/handoffs/2026-12-13/physical-partner93/SOURCES.md) 区分已发表的循环谱工具与这里对原作用的推导。
有限群对照只核读法。本轮没有把辅助模型的概率当作指定 Yang–Mills 的输入。
