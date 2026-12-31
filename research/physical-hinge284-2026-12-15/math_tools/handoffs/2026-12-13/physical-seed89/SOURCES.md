# 物理设定与来源

核对日为 2026 年 12 月 13 日。本目录是一组连续实形状表上的纸面推导。
所称实际应用指沿同一份十月 Wilson 构造的原提取使用下列历史输入。
没有独立复编整个 Lean 工程，也没有将本目录结论作 Lean 形式化。

## 一、指定历史与量词

固定 [WilsonExistence 陈述第 142–157 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157)
的群 \(G\) 及其简单性条件和指定正参数。
[ConstructionRun 第 11–31 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L11-L31)
先选运行，随后才讨论提取阶次和观测量。
[Accepted 第 130–149 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L130-L149)
所用加细与该族同属一个运行。
[Wilson/Law 第 29–77 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L77)
给出所有面的能量、概率 Haar 乘积及裸 Boltzmann 权。
[EveryPhase/Extension 第 51–74 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L51-L74)
的低能及热上端针对给定场词向量。单凭这些条款无法读出
本目录 (1)、(15) 或 (62) 的全 Gauss 空间热迹上端。
本地查阅的是这些链接所标同一提交的十月源码树。

按[原运行](../../2026-12-12/physical-rg83/INPUT.md)
及[两层提取](../../2026-12-12/physical-audit84/SCALES.md)，
每个原方体 \(R^4\) 固定后沿其原格距序列加细，
所有辅助矩形、周期格和缝使用原 \(\beta(N,p,N)\)、
表示、裸作用、物理时钟和同一无限体积压力减法。
先取得该 \(R\) 的第一层实表，再沿原大盒列取得第二层表。
只要求同时相容的可数角及形状，用复幂估计或整数标号补到实变量。
三向平移写作三根周长的比例，按每个固定组的合法共倍数逼近，
不要求原 \(R^3\) 每条裸格都能直接读任意分母。
保留有理角时允许同列再抽取，未把不同列的最优上端拼在一起。

## 二、普通谱、标记和回传

以下为本目录的依赖，均须保持各自证明的条件。

1. [热上端与实矩形](../../2026-12-12/physical-audit84/PROFILE.md)
   及[普通压强 (P1)–(P5)](../../2026-12-12/physical-thermal85/PRESSURE.md)
   给有限正周期 \(t,X,Y,Z\) 上的
   \[
      Z(t;\mathbf X)=e^{tB(\mathbf X)}\mathscr Z(t;\mathbf X),\qquad
      B(\mathbf X)=XYZ\,P(\infty,\mathbf X),\qquad
      \mathscr Z(t;\mathbf X)=\sum_i e^{-t E_i(\mathbf X)} .
   \]
   \(Z\) 扣过共同全无限压力，\(0=E_1\le E_2\le\cdots\) 按整数重数计，
   允许多个零能。\(P\) 是相应的单位四体积对数配分。
   只在单方向比较时进一步扣一次相同的面积线性项。
   [横轴谱角度 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)、
   [普通换轴 (X1)–(X4)](../../2026-12-12/physical-thermal85/RECTANGLES.md)
   和[定量扩轴 (43)](../physical-scale88/CENTERED.md)给所需形状比较。
2. [有理缝 (1)–(2)](../physical-shear86/SEAM.md)及
   [三维周期格 (16)](../physical-shear86/CUBE.md)
   给普通坐标的换基和实部上端。
   [实支标记](../physical-shift87/LABELS.md)与
   [整数标号 (6)](../physical-shift87/INTEGER.md)
   将连续表的全部有理平移读成 \(\mathbb Z^3\) 上的真多重集。
   [本目录第一节](PLANES.md)补出同时保持联合角色时的延拓。
3. [斜正转移](../physical-shift87/DIAGONAL.md)、
   [第二谱 (7)–(10)](../physical-shift87/SECOND.md)和
   [非线性相位 (12)–(14)](../physical-shift87/CHIRP.md)
   用于[频率上端](FREQUENCY.md)、[整数方向](LINES.md)及
   [二阶矩](TIGHT.md)。只用 \(u=t+x,v=x-t\) 的合法同奇偶格。
   这些步骤没有调用任意实旋转下有限环面的等价性。
4. [半缝 (29)–(30)](../physical-scale88/HALF.md)、
   [幂和与整数尾 (47)](../physical-scale88/TAIL.md)和
   [固定八倍递推及回传 (49)–(52)](../physical-scale88/CUBIC.md)
   是有限条件传给原相的入口。
   设 \(h=k+1\)。在固定 \(t_0>0\) 和全部
   \(\mathbf X\in[t_0,8t_0]^3\) 上，
   若去前 \(k\) 项的真空归一尾和及三份
   \(2\sum_{n_{i,b}\ {\rm odd}} e^{-t_0 E_i}\) 都一致严格小于
   \(e^{-112h}\)，则 \(t_0\Delta_\xi\ge16h\)。
   先把这个固定的严格不等式传到同列充分靠后的第一层表，
   再在每个第一层表上做各自有限步递推。
   原方体时间、空间、局域化和
   [热低窗计数 (73)](../../2026-12-12/physical-cooling85/RANK.md)
   决定最后的相结论。若只给了抽象热谱与平移表，
   没有这条原相输入，就只能使用纯谱的部分。

令 \(m=T/s\) 后，本目录还考察了 \(m\to\infty\) 的列。
这是已经取得相容实表以后，另选固定物理参数所作的反证。
在 (62) 的实际使用中，先选择一只有限的有效输入，再据第 4 项回传。
没有把 \(m\) 或整数动量随原格距变化的上端直接带入有限格。

## 三、公开资料与实际使用范围

* Leonardo Giusti 与 Harvey B. Meyer，
  [Thermal momentum distribution from path integrals with shifted boundary conditions，arXiv:1011.2727v1](https://arxiv.org/pdf/1011.2727v1)。
  核对第 1 节的热总动量生成函数和欧氏时间平移缝。
  这是普通热迹与平移插入的背景。该文有限温模拟没有给这里要求的
  沿十月原提取、对任意简单群的动力学上端。
* 同作者，
  [Implications of Poincaré symmetry for thermal field theories in finite-volume，arXiv:1211.6669v1](https://arxiv.org/pdf/1211.6669v1)，
  第 3、4 节。核对广义周期格与同体积换基。
  本目录的最小核验是同时保留空间三根轴的平移比例，
  检查两个周期格相同，特别是模逆和余缝。
  本目录没有沿用无限空间速度公式来断定有限环面上有线性能动量锥。

本目录的方向分解、相邻分母二阶差、缩放角极限、投影到整数平面
及一次测量条件均以所列依赖和各页证明为准。
[复算](check.py)只检查有限代数。其 \(\mathbb Z_2\) 小环面用来核对
Wilson 作用的换基，标量谱用来核对同时移动三根轴的几何。
它们没有代替所指定的紧单群理论。
