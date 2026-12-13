# 第 85 轮　从同一 Wilson 热谱到低温衰减与有限尺度检验

**在第 83、84 轮的纸面输入下，每物理空间体积的真空归一对数热迹在零温极限至少按 \(1/t\) 衰减。** 这排除了正的剩余热熵密度。证明正质量隙还需给出更快的低温衰减，或者在一个固定物理盒验证下文的一项充分条件。**目前未证原作用通过这些条件。**

沿用[十月构造](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)的指定提取。对每个原群和一条提取，先固定原物理边长 \(R\) 并细化，再让 \(R\) 沿原序列趋于无限。辅助矩形全部沿用在 \(R,N\) 上已选的裸作用。所有周期上的结论在同一列聚点上取得，允许继续提取。支撑相的质量结论来自原方体的正谱窗，覆盖该提取的每个支撑相，未假设热谱唯一或真空唯一。

## 1　量和界

以 \(S_{\bf L}(t)=\log\operatorname{Tr}e^{-t\mathcal H_{\bf L}}\) 记普通含 Gauss 投影、真空能量置零的对数迹，\(V=L_1L_2L_3\)，\(H\) 是归一热分布的熵。用 \(p\) 表示减去同一裸格无限体积常数后的四维对数配分密度，\(e_p(t)=t p(t,\infty,\infty,\infty)\)。对周期有共同正下限的整个形状族，取长度单位使此下限为 1。新估计为
\[
 0\le e_p(t)\le C/t,\quad
 \frac{H_{\bf L}(t)}{V}\le\frac{C'}{\min(t,L_1,L_2,L_3)},\quad
 \frac{\log\#\{j:E_j\le uV\}}V
      \le C''(\sqrt{u}+1/\min_i L_i),\quad 0\le u\le1 .
\]
该计数包括全部谱的重数和所有零能。更精确地，\(t e_p(t)\) 非增。原方体三圆的对数比每体积和 \(e_p(t)\) 的差，在 \(1\le t\le R\) 先细化后为 \(O(R^{-1})\)。短热迹和沿同列热压之间还有[更小的形状误差](math_tools/handoffs/2026-12-12/physical-thermal85/PRESSURE.md)。

| 证明 | 关键输入与用途 |
|---|---|
| [ANGLE](math_tools/handoffs/2026-12-12/physical-cooling85/ANGLE.md)、[COOL](math_tools/handoffs/2026-12-12/physical-cooling85/COOL.md) | 每一轴都是离散热迹。在另一周期的复右半平面控制倒根辐角，得到每个有序能级随空间长度的双向比较。令一根轴无限长得上述估计。 |
| [PREDICT](math_tools/handoffs/2026-12-12/physical-cooling85/PREDICT.md)、[单列条件尾](math_tools/handoffs/2026-12-12/physical-tail85/README.md) | 上端转到同一圆的互信息降幅和任一固定粗层的前缀预测。给定已读前列后再给四维外尾，单列增益为零。仍可有零密度相信息。 |
| [SHARP](math_tools/handoffs/2026-12-12/physical-cooling85/SHARP.md)、[四轴谱审核](math_tools/handoffs/2026-12-12/physical-angle85/README.md) | 一个对称的四轴热谱族有 \(e_p(t)=\pi/(12t)\)，符合固定周期下限时的纯谱假设。四边同时缩小时它不满足额外的短时界，没有将它当作 Wilson 反例。 |
| [INTEGER](math_tools/handoffs/2026-12-12/physical-cooling85/INTEGER.md)、[BARRIER](math_tools/handoffs/2026-12-12/physical-cooling85/BARRIER.md)、[EXIT](math_tools/handoffs/2026-12-12/physical-cooling85/EXIT.md) | 若同一形状表的大盒配分趋于共同的正整数，则多项式逼近可自我改进到指数。充分条件之一是 \(\limsup\log T\,T^4p(\infty,T,T,T)<1/4\)。 |
| [RANK](math_tools/handoffs/2026-12-12/physical-cooling85/RANK.md)、[阈值刚性](math_tools/handoffs/2026-12-12/physical-angle85/RIGID.md) | 回到原提取，用真实局域词的正窗检验首批激发，保留能级数和动量重数。 |

## 2　在固定物理盒上可推翻的条件

空间为 \(T^3\)，两圆时长 \(s,2s\)，\(m=T/s\)。记 \(p_j=Z(js)/Z(s)^j\)，普通 \(Z\) 中真空因子或共同的体积常数在比值中抵消。下表中每行单独充分。各种长度比各有自己的真实纯度。

| 同一列上的输入 | 对每个支撑相的结论 | 证明 |
|---|---:|---|
| \(p_2\ge.60,\ m\ge8\) | \(T\Delta_\xi\ge .0175\) | [PAIR §5](math_tools/handoffs/2026-12-12/physical-thermal85/PAIR.md) |
| \(p_2\ge1/2,\ m\ge150\) | \(T\Delta_\xi>.00331\) | [WIDE](math_tools/handoffs/2026-12-12/physical-cooling85/WIDE.md) |
| \(p_2\ge.40,\ m\ge1000\) | \(T\Delta_\xi>.00331\) | [WIDE](math_tools/handoffs/2026-12-12/physical-cooling85/WIDE.md) |
| \(m=2,\ (1-3p_2+2p_3)/6\le2^{-3072}\) | \(T\Delta_\xi>.00331\) | [TWO](math_tools/handoffs/2026-12-12/physical-cooling85/TWO.md)、[RANK](math_tools/handoffs/2026-12-12/physical-cooling85/RANK.md)、[WIDE §2](math_tools/handoffs/2026-12-12/physical-cooling85/WIDE.md) |
| \(m=2,\ p_2\ge1/2,\ \log(p_3/p_2^2)\le10^{-32}\) | \(T\Delta_\xi\ge.00026953\) | [CUBE](math_tools/handoffs/2026-12-12/physical-thermal85/CUBE.md) |

当 \(m=2\) 且只用一次纯度时，保留[第 83 轮的普通纯度门槛](math_tools/handoffs/2026-12-12/physical-shape83/SIDE.md)。第 265 阶段的空间亲和度迄今没有通过完整测量。固定格点数、改换中心扇区或使用热梯工作下端，均不能直接给表中的输入。

推广到任意预定 \(k\) 个首项，令 \(a_i\) 为 \(s\) 圆归一热权。独立抽 \(k+1\) 次，所得能级编号全异的概率为 \((k+1)!e_{k+1}(a)\)。这比指定首项之间的分裂更宽松。保留全部重数的有限盒检验见 [EXTERIOR](math_tools/handoffs/2026-12-12/physical-cooling85/EXTERIOR.md)、[MOMENTS](math_tools/handoffs/2026-12-12/physical-cooling85/MOMENTS.md)、[SMALL](math_tools/handoffs/2026-12-12/physical-cooling85/SMALL.md)、[FIVE](math_tools/handoffs/2026-12-12/physical-cooling85/FIVE.md) 和 [ONE](math_tools/handoffs/2026-12-12/physical-cooling85/ONE.md)。

## 3　在原圆上读数

* [REPLICAS (80)–(83)](math_tools/handoffs/2026-12-12/physical-cooling85/REPLICAS.md) 对 \(k+1\) 个普通副本的对径片打乱标号。用真实排列后验表达外幂。两份独立条件分支给任意有限步的上端，要求真平衡根及完整条件律。
* [PREFIX (86)–(90)](math_tools/handoffs/2026-12-12/physical-cooling85/PREFIX.md) 以未读前缀的平均损失限制整张热谱的夹角。只对粗表逐项开根所得的纯度是上端。需要从它反推下端时可用 (88) 或 (89)。若以长圆上的交替多臂恢复短圆，仍需另付罕见历史的费用。
* [来源与范围](math_tools/handoffs/2026-12-12/physical-cooling85/SOURCES.md) 区分上游构造、纯度递推、有限复算和本轮未闭合的物理输入。本轮没有新增模拟链，也没有将纸面论证形式化为 Lean。

## 4　重放

解压后在发行根目录执行

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

在完整工作树只复算主稿可执行

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/physical-cooling85/check.py
~~~

复算包括有理阈值、有限转移模型、重根、近简并模型及带标签的随机正矩阵。整数和有理检验的结论限于所列恒等式及常数。浮点检查用于定位错误，未取代解析估计。
