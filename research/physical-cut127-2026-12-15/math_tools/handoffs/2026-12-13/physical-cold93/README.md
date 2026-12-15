# 第 93 轮　固定普通盒、冷端压力递推与共同正隙判据

**首推 [BOXES 第 6 节](BOXES.md) 和 [RAW](RAW.md)。**
在同一原裸作用上，十个普通盒的边数只取 \(n,7n,49n\)。
一个非负加权对数配分差 \(\mathcal A\) 消去真空体积项。
对任意固定正幂，它的局部积分与三紧轴压力 \(b\) 的同幂上端等价。
若沿一列 \(X\to\infty\) 有
\[
                  \int_0^X\mathcal A(x)\,dx\le a\log X,\qquad a<\log 7,
\]
则原提取的全部指定支撑相有共同正隙。
**尚未从 Wilson 作用证出这个长时输入。**
本轮也未无条件把 \(b=O(u^2)\) 降为更小的幂，未证杨–米尔斯共同质量间隙。

## 1　范围和限序

固定十月的 \(G.\mathrm{Simple}\)、原 Wilson 表示、原历史、指定提取和时钟。
按[来源与限序](../physical-seed89/SOURCES.md)使用同一张相容第二层实表。
先在同一裸格上取各固定物理盒的极限，再在同一张表内增大长时区间。
普通 \(Z\) 只扣同裸参数的全无限四体积项，\(K\) 另除以该空间的真空首指数，
保留完整 Gauss 和全部重数。上游纸面结论的依赖沿原文保留。
本册所说无附加假设是指在这些实表与谱输入上无需再假定冷端读数。
共同正隙指 \(\inf_\xi\Delta_\xi>0\)，\(\xi\) 走本次原提取指定的支撑相。
公式同样适用于每个满足这些输入的紧单群，未证明下端跨不同群或历史一致。

设 \(u=u_0e^x\)，\(b(x)=u^4P(\infty,u,u,u)\)，\(F(x)=\log Z(u,u,u,u)\)。
在空间 \(u^3\) 记 \(w_i=uE_i,\ K_r=\sum_i e^{-r w_i},\
M_r=\sum_i w_i e^{-r w_i}/K_r,\ K=K_1,\ M=M_1\)。
有 \(F=b+\log K,\ F'=4(b-M)\)。
\(I(X)=\int_0^X b,\ J(X)=\int_0^X M\)，此处 \(X\) 自身已是物理长度的对数。

## 2　首要的原作用检验

在 \(z_{ijk}(t,x)=\log Z(tu,u^{\times i},(7u)^{\times j},(49u)^{\times k})\)
取 \(i+j+k=3\)。令
\[
 C_{ijk}=\tfrac16[z_{ijk}(49,x)-8z_{ijk}(7,x)+7z_{ijk}(1,x)],\qquad
 \mathcal A=\tfrac1{216}(49C_{201}+84C_{111}+134C_{021}+C_{003}).
\]
四项均由凸性非负。由 [BOXES (X15)](BOXES.md) 无条件有
\(b\le27F/200+2\mathcal A/5\)。
这一式只用前三种空间。对四根轴分别作一次线性外推，得到常数项随尺度的精确增量。
在所有十种三维空间曲率中，六种未测量的项能由上述四项和终端控制，
收缩系数 \(309/350\)。用 [COST (18)](../physical-pressure91/COST.md) 回传即得首段判据。
另有带符号的 (X5)，可允许 \(\int\mathcal A\le X^{\sigma+o(1)}\)，
\(0\le\sigma<1\)，此时还须相应的带符号累计上端。

对任意 \(\lambda>0\)，无须改变这些盒，
\[
         \int_{x-1}^x\mathcal A=O(e^{\lambda x})
                       \quad\Longleftrightarrow\quad b(x)=O(e^{\lambda x}).
\]
两端同时取小 \(o\) 亦可。甚至只取前三项的组合 \(\mathcal A_7^{(3)}\)，若 \(\liminf e^{-2X}\mathcal A_7^{(3)}(X)=0\)，则给出整个冷尾 \(b,F,M=o(u^2)\)。
若只用同一空间和三时长，可选 [POWER](POWER.md) 的更短配置，
例如 \(t=1/2,1,15\) 的非负割线差在长度一窗口的积分为
\(O(u^{2047/1024})\) 时 \(b,F,M\) 也有该幂上端。

额外采用 [第 91 轮真实尺度律](../physical-renorm91/SCALING.md) 时，
[RAW](RAW.md) 给出十盒整数权重与总面作用的一阶矩版本。
令 \(a(s)=\mathcal A(-s/c_G)\) 为固定原尺度上裸位移 \(s\) 的读数。
\(U(R),V(R)\) 是 \([-R,0]\) 上对同一组原格总面期望差
取权 \(1,-s\) 的积分极限。以下两项合用也足以得到共同正隙，
\[
        \limsup U(R)=a(0),\qquad
        \limsup V(R)/\log R<c_G\log7 .
\]
条件不要求期望差逐点定号。热端定形公式只给可选的锚点。
另有单侧的 [RAW (G3)–(G4)](RAW.md)。只看 \(V_-=\max(0,-V)\)，
每个 \(\lambda>0\) 的 \(V_-=O(R e^{\lambda R/c_G})\)
等价于 \(b=O(u^\lambda)\)。一列 \(V_-=o(R e^{2R/c_G})\) 即给全尾 \(b=o(u^2)\)。

## 3　独立的压力、热能和有限盒判据

| 文稿 | 无额外冷端上端时的推论或所需条件 |
| --- | --- |
| [DISK](DISK.md) | 以任意偶实部边值比较全体有序根，在有一根短边的矩形同时平均三根长边，得到 (D6) 的两条积分估计。 |
| [LINEAR](LINEAR.md) | \(h-l\ge2,\ 0<\eta\le1\) 时 \(\int_l^h b\le\eta\int_{l-2}^l b+10^5\eta^{-1}\int_{l-1}^h M\)。热能费用只用一次幂。 |
| [AREA](AREA.md) | \(A=\lim u^2P(u,\infty,\infty,\infty)\) 存在，普通全配分 \(\limsup F/u^2\le5.16660 A\)，改进原系数 6。 |
| [TESTS](TESTS.md) | 任意尖峰下，\(\liminf I/\log X\le.27029\) 或 \(\liminf J/\log X\le.02029\) 各自充分。无共同隙的必要下端保留 \(-\log\log X\) 次项。另以 [第 92 轮长宽比](../physical-spectral92/ROOF.md) 的任意 \(0<\rho<3\pi/{\rm B}(1/2,1/4)\) 给单点深谷判据 (T4)。 |
| [VARIANCE](VARIANCE.md) | 上两种积分可各扣除 \(.20836\int_0^X(M_r-M)\) 后取历来最大值，\(r\) 为固定阶梯均值。给出四个有限时长的扣项下端。 |
| [BARE](BARE.md) | 只用两只同体积普通盒，长宽比 \(L/\log X\to\infty\) 即可检验带符号的 (B1)。同一空间三时长的非负版本见 (B11)。 |
| [MIXED](MIXED.md) | 加上稀疏假设 \(\int b\min(1,b)=o(\log X)\) 后，沿同列 \(I\le(.78341+o(1))\log X\) 即充分。相应的一级热能条件见 (T5)，系数 .53341。 |

## 4　怀疑派核查与否证条件

1. 优先复核 (X15) 中的真空扣项、(X7) 在四根轴外推的符号、
   (X10) 未来时段误差和 (X13) 的固定比例区间。外推到零只取正时长线性组合。
   当 \(c=7\) 必须单独付最近一段的 \(2/25\)，不可把所有未来段都按此数处理。
2. [LIMITS](LIMITS.md) 的平方倒数压强满足 (P3)、迹导数 (D3) 和
   \(\mathcal A-\mathcal B=0\)，却有 \(b=3A_0u^2\)。
   它缺少离散热谱，仅反驳从这些标量条件直接降幂或丢掉 (X5) 第一项的尝试。
3. 若原运行无共同正隙，则 \(\liminf\int_0^X\mathcal A/\log X\ge\log7\)。
   若另有 \(\liminf\mathcal A=0\)，则必有 \(\limsup V(R)/\log R\ge c_G\log7\)。
   这给出原裸格上可继续检验的明确否证方向。
4. (D2) 用补偿后的全纯行列式及有序根，不要求单根全局复支。
   (M3) 交换混合偏导须先有局部一致差商。
   正谱测度只在开正能轴上用，误差限覆盖零端和无穷尾。
   复算没有验证上游实表存在性、实际 Wilson 冷端读数或最终共同隙，没有 Lean 形式化。

## 5　离线复算

从项目根执行

~~~sh
python3 -B math_tools/handoffs/2026-12-13/physical-cold93/check.py
~~~

仅需 Python 3 标准库，无网络、无输出文件写入。
[boxes.py](boxes.py) 核验两组外推系数、收缩和十盒原格权重，
[check.py](check.py) 与 [power.py](power.py) 复算圆盘、面积及正幂条件。
正幂阶梯只用浮点提议，各不等式以有理区间检查。
[rows.py](rows.py)、[bernstein.py](bernstein.py) 和 [weights.json](weights.json)
核验 728 行约束及 597 个非零有理权重，在整条正能轴取得 \(c>0.783413078101\)。
参见 [CHECKS.txt](CHECKS.txt) 和 [card.json](card.json)。
