# 第 87 轮　原 Wilson 条件运输、整片桥和物理谱检验

**十月指定轨迹的物理正质量隙仍未证明。** 本轮排除了第 86 轮逐站点最坏边框检验对所有群同时成功的可能。另得到按真实端点平均的整片检验、有限正规核的局部消去、原热圆的有限群重数和一位规变不变读数的精确物理指数。固定原件和依赖见 [SOURCES](SOURCES.md)，核查重点见 [AUDIT](AUDIT.md)。

## 优先检查的四端表

在原物理四方体中取 \(0,a,2a,3a\) 的四张完整空间片，可取 \(a=1\)。给首尾两片 \(A,B\)，对中间 \(u,v\) 取真实条件协方差。固定 \(0<c<1/2\)，设
\[
   \epsilon_{R,N}(c)= E_{A,B}\sup_{|f|,|g|\le1}
       [\,2|\operatorname{Cov}(f(u),g(v)\mid A,B)|
              -c(\operatorname{Var}(f(u)\mid A,B)
                      +\operatorname{Var}(g(v)\mid A,B))\,].
\]
若在同一提取上
\[
              R^6\log^3(2+R)\limsup_N\epsilon_{R,N}(c)\to0,
\]
则全部指定支撑相满足
\[
              \boxed{\displaystyle
             \Delta_\xi\ge a^{-1}\operatorname{arcosh}\frac1{2c}.}
\]
只要在每个充分大的固定物理周期上先细化后缺额为零，亦足够。每个固定端点的零缺额就是相应中间条件表的归一第二奇异值至多 \(c\)。该常数在二值 Wilson 单空间点链上取等。

* [BRIDGE (J6)–(J13)](BRIDGE.md) 给一步条件方差的传播、圆上逆矩阵及同一低正窗接口。[SLICE (J1)](SLICE.md) 证明固定周期下，整片更新冻结的读数在极限中必对时间平移不变。证明保留彼此不通的类。
* [CLOCK (J14)–(J17)](CLOCK.md) 逐片移动观测时刻，允许坏端点概率只按物理周期负幂变小。[PATCH (J23)–(J25)](PATCH.md) 允许改验内部任意固定 \(L\) 张片的方差下端，临界值为 \(12/((L+1)(L+2))\)。
* [RECORD (J18)–(J22)](RECORD.md) 证明可以仅在真实下传的同一粗层读四条带，用它们的**真实四端联合频数**。例如 \(a=1\) 时取首个 \(d_m\ge R^9\log^{74}(2+R)\)，每边箱径 \(R^{-40}\)，每带 \(R^{30+o(1)}\) 个坐标。允许把系数先严格留在 \(1/2\) 以下再取极限。总状态数仍很大。

尚缺上述真实端点缺额的严格上端。全空间片随 \(R\) 增长，不能把它的面积成本省略。

## 局部块和有限核

1. [METRIC](METRIC.md) 允许逐站点费用无损地规变等距化。[HELIX (X1)–(X4)](HELIX.md) 证明有限中心覆盖中只要 \(\pi^{-1}\Gamma\to\Gamma\) 不分裂，就有 \(\beta_0\)，使任何 \(\beta\ge\beta_0\)、任一有限边长及任一允许距离的原逐钉 \(\Theta\ge1\)。包括 \(SU(p^2)\) 第 \(p\) 外幂像。[RARE](RARE.md)、[TOPOLOGY](TOPOLOGY.md) 另以闭扭曲处理二、三阶见证及全外框局部谱检验。
2. [ODD](ODD.md)、[WINDOW](WINDOW.md)、[FIBRE](FIBRE.md)、[SUM](SUM.md)、[REMEZ](REMEZ.md) 只检验时间平移一个物理单位后变号的频率。[SINGLE (37)](SINGLE.md) 将分子写成同一块的两次真条件抽样。[CERT](CERT.md) 给带小质量例外词的半正定检验。
3. [ADJOINT (26)](ADJOINT.md) 对任一有限正规核 \(K\) 给出**无条件**局部屏蔽。给固定格步厚的壳上的商边，原内外条件总变差平均为 \(O_{R,A}(d_N^{-A}+\beta d_N^3\eta^2)\)，厚度按 \(A\) 预选，\(\eta\) 是商边箱径。可取 \(K=\ker\operatorname{Ad}\)，保留的是真商边缘。
4. [WALL](WALL.md)、[CUT](CUT.md)、[COMPARE (K10)](COMPARE.md) 证明变号检验可只留每胞格壁旁的 \(O(d_N^3)\) 根商边。没记录的涨落得到系数一的单块耗散下端，另保留格壁自己的全部粗耗散。还须控制后者。[LAYER](LAYER.md) 另给单一支撑相原像的真实粗层版，可逐相选参数。

## 整片通量和热谱

* [TORUS](TORUS.md)、[CENTER](CENTER.md) 保留空间三环面的三根生成圈。对中心核 \(K\)，给全部商边时剩余的两侧条件信息趋于 \(3\log|K|\)。[PRODUCT](PRODUCT.md)、[FLAT](FLAT.md) 对直积 \(G_0\times F\) 的任意忠实耦合嵌入得到精确常数 \(\log D_F\)，其中 \(D_F=|\operatorname{Hom}(\mathbb Z^3,F)/F|\)。
* [SPECTRUM](SPECTRUM.md)、[COPIES (A1)](COPIES.md) 以热迹矩及同一张原圆两种办法证明直积中所有固定物理盒、有限能量极限的重数均为 \(D_F\) 的倍数。每批内部的半圆热本征值差至多 \(C_R e^{-c d_N^\varepsilon\log d_N}\)。
* [THERMAL](THERMAL.md)、[HISTOGRAM (H2)](HISTOGRAM.md) 将对径薄带的联合概率逐项开方，用奇异值恢复全部归一热权。[RANK](RANK.md) 只辨认多个副本匹配的排列奇偶，给出普通低秩误差对正热谱尾的反向界。[COARSE](COARSE.md) 在同一粗层只需每带 \(R^{3+o(1)}\) 根边即可做低秩的充分检验。按既有平台路线还要核实较短立方上端或全实尺度输入。

## 怎样区分塔内低能和真实物理低能

* [CELL](CELL.md) 在一个固定小盒上，先丢掉任意固定秩仍检测到同一个局部塔指数。[COLLISION](COLLISION.md) 只求未选相碰撞概率的时间差。[ONE](ONE.md) 给有限原圆的非负二阶差分及单能量检验。
* [PHYSICAL (P4)–(P7)](PHYSICAL.md) 直接用原点场词。通过角落里两枚小面的条件分布作一位规变不变读数。对这一个位取 \(0,s,s+1,s+2\) 的四个镜像配对，除去同一零时距配对，按固定 \(s\) 先取原极限再读二阶差分的衰减指数，**精确**得到 \(\inf_\xi\Delta_\xi\)。[SELECT](SELECT.md) 只用短时矩选取有限格上的同一位，并允许在有限圆对径直接作一侧充分检验。位值小不保证分母好估。

## 复算

本目录用 Python 3 和 NumPy。原件目录含 YM 和上游 SOURCES.sha256。

~~~bash
python3 -B check.py
python3 -B check.py --source-root /path/to/OpenAI-YM-20261028
~~~

[TESTED.txt](TESTED.txt) 为带原件核对的实际输出。[check.py](check.py) 也调用 [checks_extra.py](checks_extra.py) 和 [checks_bridge.py](checks_bridge.py)。没有把这些有限算例读成真实四维连续谱的数值下端。
