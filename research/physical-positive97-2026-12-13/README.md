# 第 97 轮　两张真片的共同信息及原链接取票障碍

**关键问题。** 两张相距 \(b=C\log R+O(1)\) 的原空间片，能否先抽一个共同变量，
再让左右两侧用几乎独立的随机数生成？这里生成的是同一普通 Wilson 圆上的完整片。
给定共同变量后的剩余相关与它本身携带的信息分别计费。
本轮给出能推出各指定相正隙的量化条件，并从反面排除一大类原链接估计。
实际四维指定提取上的共同信息上端仍待证。

## 对真实物理律的充分条件

沿同一 \(R^4\) 提取先细化、再扩盒。取一个总变差趋零的近似 \(Q(J,A,B)\)。
令 \(H=I_Q(J:A,B),\ d=I_Q(A:B\mid J)\)。
若 \(H\le R^{\alpha+o(1)},\ d\le R^{\delta+o(1)}\)，\(0\le\alpha,\delta<3\)，
在 [真实开窗与代理的假设](math_tools/handoffs/2026-12-13/physical-thick97/WINDOW.md) 下有

| 两栏 \(A,B\) | 每个指定支撑相可推出的 \(C\Delta_\xi\) 下端 |
|---|---|
| \(X_0,X_b\) 两张完整片 | \(\min(3-\alpha,(4-\alpha)/2,(3-\delta)/2)\) |
| \((X_0,X_{R/2}),(X_b,X_{R/2-b})\) | \(\min(3-\alpha,(3-\delta)/2)\) |
| 两片各向外延伸任意大的固定物理宽度 | 同上 |

条件独立时可取 \(\delta=0\)。例如只用两片、\(\alpha=5/2\) 时，
指数为 \(1/(2C)\)。这里 \(J\) 可连续，也可取非负乘积混合的标号。
按 \(\log r\) 计 \(r\) 个正项时，这一例的下端是第 95 轮有符号秩路线的两倍；
两种秩的限制不同。以上结论不预设一个有限表可以看见全谱。

* [REFINE](math_tools/handoffs/2026-12-13/physical-positive97/REFINE.md) 先用一侧的私有位让条件矩母函数服从同一上端，
  再用接受位限制到真低窗事件，保留固定总变差余量。
* [FOLD](math_tools/handoffs/2026-12-13/physical-positive97/FOLD.md) 用四个切口在两边分别生长真实桥。
  [TIPS](math_tools/handoffs/2026-12-13/physical-positive97/TIPS.md) 用补弧条件密度而只需两个切口，单付 \(H/R\)。
  [补弧推导及反例](math_tools/handoffs/2026-12-13/physical-block97/README.md) 说明这个费用的来源。
* [联合读数](math_tools/handoffs/2026-12-13/physical-thick97/README.md) 保留整个固定宽时间带并核对
  \(R^3\) 个位置的矩母函数及真开窗。[共同信息对照](math_tools/handoffs/2026-12-13/physical-source97/README.md)
  提供另一组推导、生成器与限制。

## 针对物理上端的有限格试验

沿用[长短圆生成片](math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md)，短圆的中央片与长圆生成片交换。
[VOTES](math_tools/handoffs/2026-12-13/physical-positive97/VOTES.md) 的一个有限次读数为同一原场真根上独立重启 \(l\) 次、取末票频率的
归一二元熵。它的期望减去共同解码 KL 除以 \(\log 2\)，下控五端亲和度 \(A_d\)。
若每根有相同的末票概率 \(1/2\)，从两票到八票，其期望由 \(0.5\) 升至
\(0.90244\)。实际末票概率依根而变，保持标签不动的核给零。

[LOCK](math_tools/handoffs/2026-12-13/physical-positive97/LOCK.md) 对原链接给出了确定性障碍。普通 \(SU(2)\) 的
\(12^3,\ \beta=2.299188\) 上，若保持平衡的每一步至多改变同棋色 864 组双侧星中的
432 组，则标签一步变化的概率低于 \(2.9\,10^{-174}\)，允许按场选位。
障碍不随逐步换位置而立刻解除。可先对时间键整片积分或联合变换，
重新核查哪些原坐标仍保持不动。这个极小数没有给出 \(A_d\) 的上端。

## 复算

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py`。
主档与 results.json 逐字比较，包括 120 组整数核布局的 14,120 个条目、
5,483 个私有位、960 组重合律检验、末票、星组的有理上端及小型算子对照。
数值恒等式和例子的覆盖范围见各程序。[来源与证据边界](math_tools/handoffs/2026-12-13/physical-positive97/SOURCES.md) 单列。
同轮其余三个目录各有独立入口。
