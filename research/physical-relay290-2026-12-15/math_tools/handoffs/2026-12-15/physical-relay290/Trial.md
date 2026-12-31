# 有限复算和结论范围

在本目录运行，使用 Python 3 和 NumPy，仅在内存构造小表。

```sh
OPENBLAS_NUM_THREADS=1 python3 -IB returns.py
```

本次输出为

```text
paths 59049 two-gap traces 15 bridge posteriors 926 extra slice 2778 bad mass 0.11872014
label kernels 132 power and cutoff tests 1320
center trace and quotient tests 168
projected kernel tests 1728
refresh decompositions 65538 singleton mass 0.10016848
two-box and common parts 160 same arc paths 3502
OK, maximum absolute floating equality error 3.11e-15
```

* 用三点严格正、正定整数核穷举十步圆。分色截核至少一只含负根。逐色逐间隔核真迹 CT5。对三步开桥逐个补弧记录核 CT10，再多给中间一片并直接限制分母。用十步圆两半核双弧次序、分段包含与 CT12 的事件恒等式。有限表中的正坏质量刻意保留，渐近小量须另用 CT1 和删号。
* 随机正定核按固定种子核 CT2 的一次项来源、CT3 的实谱展开、CT5 混合项、CT7 的单步删选与 CT8 的双缝比较。原色孤弧另在三点八步圆穷举刷新位置及各段状态，用整数权核对直接全路径。渐近反查的完整推导见 [Sharp.md](Sharp.md)。
* 取群阶二、四、八的异或平移，在逐点正、正半定、同时平移不变的半群上核 CT16–17。另保留一份任意隐藏位对照，说明只计位数的推法可能失败。两端各自经硬分箱、随机信道或两者混合时直接核 CT18，含互信息权重和常权。
* 160 组带稀疏先验的两盒表，核接收位的互信息代价、CT25 的条件平方根公式和 CT28 里的三项对数比。另穷举 3,502 条同弧路径，核对单位圆换律所用的双端 HS 上界和端片裁剪。没有把有限表当作四维 Wilson 历史，也没有以数值试验代替渐近证明。

## 适用范围

在紧致自由 \(U(1)\) 上，连续平坦角不能用 CT16 的固定阶数求和消去。自由 Maxwell 的纵模和固定短周期通量累积要保留原形状限序。沿固定形状同比放大的 Banks–Zaks 或热边界 \(\mathcal N=4\) 比较若热表有界，本文发散 \(X\) 的前件不成立。固定临界短周期、拉伸其余方向的三维 Ising 型临界列与本稿限序不同。以上各例不提供 Wilson 上端。
