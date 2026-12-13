# 从双圆纯度到同点谱窗

2026 年 12 月 13 日　独立分析侧研究稿、工具及反例。接[第 85 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12)与[第 86 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13)。上游文稿的支撑相、裸参数轨迹和先后取限约定继续适用。这里提供同行可核的解析推导和有限算术，**仍缺四维原 Wilson 的动力学输入，没有得到指定连续真空的正质量隙**。

## 先看三项可使用的变化

| 原问题 | 本轮结果 | 原场仍须给出 |
|---|---|---|
| 空间边长 $T$，普通双圆 $s,2s$ 的纯度 $u=Z(2s)/Z(s)^2$ 至少一半时，需多大的长宽比 | [CYCLE (C1)](CYCLE.md) 在同一张第 85 轮物理形状表上，将充分条件 $T/s\ge150$ 降到 $T/s\ge9$。仍得每个支撑相 $T\Delta_\xi>0.00331$ | 全扇区普通热迹的同提取下端。没有证明 9 最小。有限盒的 $T/s$ 和经验纯度不能直接套用 |
| 单一时间段中不同时刻的同点剪切曲线 | [MOMENT](MOMENT.md) 核对指数 32 和逐相的 64。[SHELL](SHELL.md) 用原剪切的正壳与一次反射平方上控低窗，当 $2b\sum t_i\le1$ 时，系数取 $(2b\sum t_i)^6/221$。[RATIONAL](RATIONAL.md) 不拟合测量表的逆 | 各固定行先完成指定物理提取，再沿无界子列证明同源指数。已知每个有限阶正定仍兼容无隙 |
| 三轴平移必须精确标出一个位置吗 | [ORIGIN](ORIGIN.md) 用合格分母的子群合并相对原点。二幂例可合并 $m^6/8$ 个位置，向亲和度的负对数只加 $\log(m^6/8)$ | 真实轨道商上的亲和度或公平号后验下端。端片的完整内部场仍须保留或付恢复费 |

第一项在第 85 轮纸面分析前提下是有限区间证明。第二项的逆 Gram 常数项与零阈极限属于解析推导。第三项的有限群夹逼无须先有质量隙。三者没有相加，也未把不同几何或不同统计事件当成一份数据。

## 怎样复算

要求 Python 3.11 或较新版本的标准库。在解包后的本目录内运行。快速版检验三角覆盖中的一个区段。完整版本用两套独立程序重新覆盖全部 56 个区间和 11,501 个终止矩形。Lean 4.36.0 只用于 35 条标量命题。

~~~bash
python3 -B check.py
python3 -B check.py --full --lean
python3 -B flywheel.py list
python3 -B flywheel.py trace cold-nine
python3 -B flywheel.py trace cold-hankel
python3 -B flywheel.py open
~~~

如果另有本地研究树，可给 check.py 加 **--raw 原树/scalar/mixed_paired_cover_probe_data** 验 16 份旧场，或加 **--catalog 原树/math_tools/catalog.json** 验工具卡快照与复算入口。离线包包含汇总、派生读数、来源和散列，未重复分发原大场。SHA256SUMS 覆盖本目录的其余文件。任何门槛的严格比较以代码中的有理端点为准。

## 两条最短的后续实验

**普通双圆。** 在第 85 轮所需的同一几何，首选 $s=T/9$。按 [MEETING (M1)–(M4)](MEETING.md) 的对径条件转移，若一次平衡交换给 $1-h_1\ge4/5$，两次条件步的合法耦合给 $1-v_2\ge41/50$，则 $u\ge1/2$。第二项要求完整端点同值。用不同长臂、只令两个标签相同，或用真热圆长度加倍替代对径条件核两次复合，都会改变测量对象。

**同点应力。** 取 $J_{11}-J_{22}$ 的正谱物理配对。在 $t_i=1,3/2,2$ 上冻结一把和为一的实系数，设该真空平方除以 $C(2)$ 的上端为 $1/200$。则 $[0,1/12]$ 上乘 $e^{-2E}$ 后按 $C(2)$ 归一的质量小于 $1.535110\cdot10^{-7}$。用 [EDGE](EDGE.md) 中更宽的非降密度类，上端为 $1.612198\cdot10^{-6}$。这里 $1/200$ 是输入示例。极低能小正权仍允许。真正的无界行判据另见 [MOMENT (M3)](MOMENT.md) 和 [RATIONAL (Q2)](RATIONAL.md)。

~~~bash
python3 -B meeting.py meeting-examples.json --exact
python3 -B shell.py --layer layer-example.json
python3 -B edge.py --layer layer-example.json
python3 -B edge.py --layer layer-example.json --emit
python3 -B muntz.py --layer layer-example.json
python3 -B muntz.py --order 8 --candidate 1
python3 -B origin.py
~~~

## 接在什么旧工作上

1. [COVER](COVER.md) 的凸性分解用局部三圆差替代一次大跨度比较。[PRESSURE §5](PRESSURE.md) 逐项说明对 ANGLE、COOL、RANK 和 INTEGER 的核查。[AXES](AXES.md) 保留同盒两方向，共同减法消去。若换裸参数或改变中心投影，不能照搬。
2. [GATE](GATE.md)、[CLUSTER](CLUSTER.md)、[SIGNED](SIGNED.md) 与 [CELLS](CELLS.md) 将完整片、带符号读数、按组试验和未读细节放回同一分母。[OVERLAP](OVERLAP.md) 给共同标签的定性和定量版本，[RACE](RACE.md) 用两步抵消和 Poisson 共同耦合将最优分组损失夹在 $\chi/2$ 与 $14\chi$ 之间。
3. [HEIGHT](HEIGHT.md) 用第三外幂控制两首项，[FINE](FINE.md) 控紧区间，[CYCLE](CYCLE.md) 在三处共享同一尾质量，再乘一圈消除首项误差。充分倍率依次为 50、16、9。纯度略低于一半时另有离散表。首两项相等的情形没有被略去。九倍证明的证书见 [参数](cycle-results.json)、[分裂表](cycle-proof.txt)和[独立核验器](recheck.py)。
4. [DILATION](DILATION.md) 从实盒的离散 Chebyshev 系数上限导出伸缩幂，$a=1/4,\chi=5$ 可改进为 $18/(5\pi)>8/7$。仅为条件定理。[POLES](POLES.md) 给慢因子反例和有限反向见证。即便三次幂也尚未给出正隙。[UNBOUNDED](UNBOUNDED.md) 与 [REDTEAM](REDTEAM.md) 另核增长及有限核中容易漏掉的方向。
5. [KERNEL](KERNEL.md) 识别正阈指数后的 Poisson 几何平均，[HANKEL](HANKEL.md) 在零阈正则变化类中给出完整幂律首项和 $1/(2\sum t_i)$ 尺度的移动阈。以 $t^{-8}$ 作无隙校准时，128 阶有理行的逐点最坏误差可能要压到 $10^{-274}$。[muntz-table.json](muntz-table.json) 给出量级。这不等于测整行的必要精度。

## 实物与反例

[MEASURE](MEASURE.md) 记录第 51 轮与第 64 轮的原来源和几何。旧 $12^3\times6$ 的两种绕圈标签经验表各有负的反射正读数。按统一绝对半径，恢复非负性至少要 $1/6$ 与 $1/16$，这时均匀标签也已可行。不能据这两张表声称正在逼近目标。

三维 $\mathbb Z_2$ 的 20 个原作用例可完全枚举。某 16 层例真实纯度约 .869586，固定分组只保证 .249181，改用条件合流后可保证 .792302。另一个 8 层例真实纯度 .528247，后者只保证 .401612，显示同一方法也会漏检。它们只校验读法。没有新开四维 Wilson 生产链。

## 研究循环与公开方法

[来源和迁移说明](SOURCES.md)连接截图所指的十二篇手稿、Anthropic、相关论文及本轮实际用到的外部引理。每个新结果的六项追问及七个交接字段在 [cards.json](cards.json)，共 22 张、132 项，另列每张卡尚未解决的物理输入。**proved** 是本包给出解析推导的标记。**checked** 指有限核查。**conditional** 保留前提。**refuted** 指强推断有反例。程序只检查记录和依赖的完整性。

[本轮快照](snapshot.tsv) 固定第 86 轮时的 338 个条目，原有 258 张具备七项交接字段，沿用[上一包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/277e64bb8c3032b20993c80502f1aefa162e17dc/research/posterior-purity-2026-12-12)的 18 张补项。这次另补 22 个下一步和 40 个固定公开复算入口。所有 40 份 check.py 与相应 Git blob 对应。没有声称跑完这 40 份上游发行。字段齐全不衡量证明有效性或实际调用率。

~~~bash
python3 -B flywheel.py audit
python3 -B flywheel.py legacy
python3 -B flywheel.py legacy --catalog /path/to/math_tools/catalog.json
python3 -B flywheel.py new my-lemma
~~~

目录摘要和快照完全一致时，最后一个 legacy 命令可加 **--render** 从标准输出读取合成表。若主目录已经向前推进，只报差异。不会改写主控工作树。这里的入口和结论均应与其限定的实际版本一起使用。
