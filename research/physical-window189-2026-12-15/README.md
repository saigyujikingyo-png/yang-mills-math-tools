# 第 189 轮　厚时间窗内分隔的两室与相交矩形墙

2026-12-18。沿[原输入](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)、[共同谱表](math_tools/handoffs/2026-12-15/physical-bands140/README.md)、[第 188 轮](math_tools/handoffs/2026-12-15/physical-bundle188/README.md)。四维纯基本表示 \(SU(2)\) 的正边底为概率 Haar，正面各一次，Wilson 密度正比于 \(\exp[-\beta\sum_p(1-\Re U_p)]\)，\(\Re\) 是半迹。同裸历史、同指定相、同一体积减法和完整 Gauss 迹。给 \(u_n=2^nu_0\) 和空间 \(u_n(4,8,32)\) 的首根归零迹 \(K_n\)，沿普通 S1 全尾的
\[
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X\left(K_n(1)K_n(3)/K_n(2)^2-1\right)=O(1)
\]
分支。辅助方圆四边 \(16u_n\)，各周记一，\(F_t\) 为沿时间轴在两张整片上读的原号。先在每个有限物理前缀布置所有布局、有限网格、精度及公倍数，取足够晚的外盒及相容细格，最后增长物理层。谱计数没有用格边数 \(L\) 替代 \(X\)。

## 本轮推进

1. **厚窗也排除了正比例的隐蔽两室依赖。** [诺特 NC1–42](math_tools/handoffs/2026-12-15/physical-corridor189/README.md) 用原正半桥与反向插值。两室沿 \(x\) 分开，两道净隙至少固定 \(g>0\)，共同时间窗任意固定宽 \(w<1\)，可绕满 \(y,z\)。每个号 \(i\) 自选最坏事件，条件联合律到条件边缘积的 TV 为 \(d_i\)。任取 \(r\) 个号，\(\sum d_i\le C_{g,w}r^{1-\alpha}\)，其中 \(\alpha>0\) 取 NC3。特别地任意固定精度只有常数个号越线。旧 [CX67](math_tools/handoffs/2026-12-15/physical-cone126/QUANTITATIVE.md) 的全号平均已排除 [RU14](math_tools/handoffs/2026-12-15/physical-bundle188/EXCHANGE.md) 字符例在真格上覆盖正比例号。本轮排掉任意无界的坏号集合。没有允许零空隙或绕满时间整周。
2. **相交两向检验。** [主控 WR1–23](math_tools/handoffs/2026-12-15/physical-window189/RIM.md) 给厚单室上中心变号仍可分辨的必要条件。若按 [SS21](math_tools/handoffs/2026-12-15/physical-sheet186/RATES.md) 计的可辨一次变号权无界，则在同一批普通根、同一外框、两对公共墙各自给定时，两向都须出现去常数的条件慢方向，且有统一有界的见证。尺度取墙距 \(d/k\)，单尺度的条件预测损失至多 \(128\delta^{-4}d/k\)，同一输出跨尺度用 WR12。WR17 给两次真外墙及内部边缘的检验，WR21–23 将多处的判决变成同一个可向外传播的内室读数。
3. [EX FP](math_tools/handoffs/2026-12-15/physical-polar189/README.md) 处理接近半周的移动号与依后验选检验。两室可用未筛跳的原磁缝正表与两段空隙差取一次项。涉及实际交换的检验保留真实条件，不另归一化。
4. [狄拉克 DPU1–56](math_tools/handoffs/2026-12-15/physical-pulse189/README.md) 把依整段记录选周期取余的上端推进到 \(\exp(c(\log X)^{4/3})\)，并给多室、长短名单及拼接条件。它需要其原有后验亏损 \(Q\) 条件，不能去掉。

## 复算及边界

主控有限核对包括 786,432 个正 Gibbs 方格态、51,156 个外墙对、566,525 个单跳切口和 32,736 个有理奇偶后验。方格只是条件律测试，未对四维产生生产样本。Lean 4.32 通过只读缓存核标量及有限代数，未形式化 Wilson 构造、条件核、解析传播或极限。四个目录均有独立程序。于本目录执行

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in . ../physical-corridor189 ../physical-polar189 ../physical-pulse189
do
  python3 -IB "$d/check.py" --lean || exit 1
done
~~~

本轮推理没有在四维低温处给 \(D_g\) 本身的统一上端。无界分支、单尺度 32、指定相正隙仍待证明。紧致 \(U(1)\) 及三色 Maxwell 的纵根 \(2\pi/x\) 在方盒 \(x=Y\) 有 \(Y E=2\pi\)，在固定 \(Y\) 令 \(x\to\infty\) 时 \(Y E\to0\)。局部条件收缩和矩形检验都不能单独排除它们。伴随 Banks–Zaks 或热边界 \(\mathcal N=4\) 的共形布局没有从本轮代数得到纯 Wilson 的整组 S1 谱输入。固定 \(Z=Z_c=1/T_c\) 的三维 Ising 解禁闭临界点不沿此处全形状倍长序列。条件墙上的共同近场、裸格 \(O(1/\beta)\) 伪质量或紫外双模未作远距物理收益。
