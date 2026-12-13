# 第 96 轮　用一只长圆生成交换片

2026 年 12 月 13 日。取同一空间方盒，三边 \(L=ms\)，首根归一普通热迹
\(K=K_s\)。在一只 \(s\) 圆和独立的 \(L\) 圆之间交换各一张片。
短圆留下对径片，长圆只允许改动被换片两侧各 \(d=ks\) 的路径。
令 \(A_d\) 为积分这些路径后的五片亲和度。

**主要结论**是有限格双向界
\[
              K^{-1-1/k-1/m}\le A_d\le K^{-1}.
\]
例如 \(k=7\)，若已有 \(K\le m^{3/2+o(1)}\)，
\(A_d\ge m^{-12/7-o(1)}\)。
反方向只需从原作用独立证明 \(A_d\ge m^{-7/4}\)，
在[第 92 轮的上游前提](math_tools/handoffs/2026-12-13/physical-spectral92/ROOF.md)和充分大的合格形状下，
[本轮独核](math_tools/handoffs/2026-12-13/physical-roots96/README.md)给每个指定支撑相
\(\Delta_\xi\ge 1/(s m^{39/20})\)。
第一个热迹假设尚未取得。第二个亲和度下端也是待证的真实动力学输入。
有限形状何时足够大未作数值判定。

## 正向衔接

| 稿件 | 收到什么输入 | 传出什么结论 |
|---|---|---|
| [生成一张片 (1)–(4)](math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) | 原作用正反换元得分或五片真联合律 | 热迹上端。保留补弧的损失由一只 \(L+s\) 圆的三片条件信息控制 |
| [不同周长 (5)–(8)](math_tools/handoffs/2026-12-13/physical-sheet96/TEMPERATURE.md) | 同一裸格的短弧，长圆的读锥及第 84 轮条件信息 | 长短圆可用同一核从粗报告还原中心片，固定形状后误差趋零 |
| [共同报告 (9)–(13)](math_tools/handoffs/2026-12-13/physical-sheet96/REPORT.md) | 五处对齐的完整粗报告 | 两向误差及可直接从平衡根估计的有界下端，不用先求配分 |
| [温度混合 (14)–(17)](math_tools/handoffs/2026-12-13/physical-sheet96/MIXED.md) | 允许把热长放入远外部，沿原壳交换证明重作控制 | 给任何有限热长表一个共同解码器，避免 (7) 的弱幂 |
| [正概率和振幅 (18)–(20)](math_tools/handoffs/2026-12-13/physical-sheet96/BINARY.md) | 独立二态 \(M\theta^2\to\infty,\theta\to0\) | 每个固定 \(0<\epsilon<1\) 的正生成最小对数项数为 \((1+o(1))M\theta\) |
| [原格运输](math_tools/handoffs/2026-12-13/physical-motion96/README.md) | 同长度总步数的接圈实验，十月基本 \(SU(2)\) 参数 | 不动空间边时实际成功率指数小。局部更新须改变正比例的首层边。强耦合另证对数厚度足够 |
| [逐相回传](math_tools/handoffs/2026-12-13/physical-roots96/README.md) | 指定真实形状表与热迹幂 | 重新计算首次接触、围道和逐相计数的时间损失，另有异长圈共享约束 |
| [热谱几何](math_tools/handoffs/2026-12-13/physical-tensor96/README.md) | 温度、热迹曲率及共同标签 | 温度到真空的欧氏距离平方等于相对热迹对数，另给单圆拆接与多尺度判据 |

## 查错和反向对照

1. 两圆抽样独立，同一圆内必须联合取对应格位。实际可逆换元得分**下控**
   \(A_d\)，理想端点得分的下端无法传给一项未验证的换元。
   附卷的接圈实验和主卷的原片交换有不同的保留量与权重。
2. 在一条弧上保留两端时，不同周长的真实条件律相同。只给粗报告时一般不同。
   小核测试的条件概率最大差为 0.1772083。各自解码良好仍须检查解码器能否共用。
   先固定合格形状再取层深和格距极限。
3. 非负生成与有符号逼近具有不同的误差和时间预算。独立二态给出反例，
   没有将该体系算成各向同性四维格场。
4. [来源记录](math_tools/handoffs/2026-12-13/physical-sheet96/SOURCES.md) 给原构造、独立推导归属和外部校核。
   第 265 阶段的旧空间预算沿用[原复核](math_tools/handoffs/2026-12-13/physical-speed94/LEGACY.md)，
   未将它换算为五片试验成功率。

## 离线复算

从项目根运行以下命令，使用 Python 3 与 NumPy。默认不写文件。
发行目录另有汇总入口。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-13/physical-sheet96/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-13/physical-motion96/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-13/physical-roots96/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-13/physical-tensor96/check.py
~~~

[五片](math_tools/handoffs/2026-12-13/physical-sheet96/sheet.py) 复核 2,016 个小矩阵布局和 \(Q_8\) 真格的 176 轨道。
在 \(b=12,s=4,m=16\) 上 \(K_s\simeq7.8634623\)，
\(k=1,2,4,7,8\) 分别得到
\(0.0974053,0.1195784,0.1265626,0.1271521,0.1271623\)。
这些是浮点对照，不参与认证四维常数。
[热长](math_tools/handoffs/2026-12-13/physical-sheet96/thermal.py) 给 7,500 个逐行有理检验、252 组弧比较与共同核风险、
756 组真延拓及 480 组抽样平均。[独立二态](math_tools/handoffs/2026-12-13/physical-sheet96/binary.py) 给 630 个重合律对照。
主卷对照值在 [results.json](math_tools/handoffs/2026-12-13/physical-sheet96/results.json)，如需重新生成，仅主卷的检查入口加
`--write`。各附卷列出相应有理和数值边界。
