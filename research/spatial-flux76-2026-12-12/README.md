# 第 76 轮　原 Wilson 转移的中心分裂、方向比和热迹

固定紧连通群 \(G\)，李代数非阿贝尔简单，固定忠实酉表示，度量采用归一实迹。三维空间为任意周期 \(4\le L_i\le L\)，体积 \(V=\prod_iL_i\)。用真实的时间转移，保留所有站点的 Gauss 投影，不先取中心中性。记 \(h=\beta^{-1/2},\ Z=Z(G)\)，\(\lambda_0\) 为时间真空本征值，\(\lambda_\chi\) 为 \(Z^3\) 的特征标 \(\chi\) 所在物理扇区的首值。以格步为时间单位。

## 主要结果

令 \(\beta\to\infty\)，取 \(L\le\beta^\alpha\)，其中任意固定 \(0<\alpha<1/12\)。长宽比任意，奇周期也可以。空间形状可随参数改变。对每个非平凡 \(\chi\)，令
\[
  S_{\chi,L}=\min_{\chi_i(z)\ne1} S_i(z),\qquad
  S_i(z)=\frac{\sqrt V}{L_i}
           \frac{\sqrt{C_{\rm ad}}|a_z|^2}{4\pi^2}
                    \int_0^{2\pi}\sqrt{2\Phi_i(\theta)}\,d\theta .
\]
这里 \(a_z\) 是实际群中满足 \(\exp a_z=z\) 的最短对数，\(\sum_{\rm roots}\gamma(a)^2=C_{\rm ad}|a|^2\)。扭转函数 \(\Phi_i\) 是单份普通空间频率和在第 \(i\) 轴增加角 \(\theta\) 后的差，见 [AXIS (1),(3)](math_tools/handoffs/2026-12-12/spatial-flux76/AXIS.md)。它严格付出了三维原场中不同动量的涨落。

1. 全部物理谱最上的 \(|Z|^3\) 条谱值恰好每个中心特征一条，每条在自身扇区内简单。相异特征间允许相等。对 \(\chi\ne1\)，
   \[
        -h\log(1-\lambda_\chi/\lambda_0)=(1+o(1))S_{\chi,L}.
   \]
   这是相对误差，允许 \(S_{\chi,L}\) 趋零或无界。有非平凡中心时全谱首隙的指数系数取最大的 \(S_{\chi,L}\)。所有第二条及以下的分裂都远大于这一组。若 \(Z\) 平凡，结论只排除该尺度的额外低位，未在整个尺寸范围给出首隙幂次。
2. 令 \(d_\chi=-\log(\lambda_\chi/\lambda_0)\)。按 [SCHUR (16)–(21)](math_tools/handoffs/2026-12-12/spatial-flux76/SCHUR.md)，不同空间方向的能量相加到相对指数精度。\(SU(N)\) 单轴上第 \(k\) 个中心特征相对第一个的能量比趋于 \(\sin^2(\pi k/N)/\sin^2(\pi/N)\)。特别在 \(SU(2)\) 立方空间，非平凡特征按活跃轴数分三组，能量比趋于 \(1:2:3\)，重数分别为 \(3,3,1\)。
3. [THERMAL (22)–(26)](math_tools/handoffs/2026-12-12/spatial-flux76/THERMAL.md) 给真实热迹、扭转迹和时间真空下的绕圈读数。以 \(SU(2)\) 立方单轴的**真实**能量 \(\Delta\) 定时，在 \(t\Delta\to x>0\) 时，全物理真空归一热迹趋于 \((1+e^{-x})^3\)，两圆纯度趋于 \([(1+e^{-2x})/(1+e^{-x})^2]^3\)。有限时刻上的中心标号趋于三枚独立平稳翻转位。可收缩的局域环只读中性。
4. 基本 \(SU(2)\) 立方空间的单轴作用满足
   \[
      S(L)=6.2318622774152818576\ldots+
             \frac{2.2150569980279668241\ldots}{L^2}+O(L^{-4}).
   \]
   按 \(g_0=2h\)，连续形状的主系数 \(2S=12.46372455483056\ldots\) 与 [van Baal、Koller 的式 (7.17)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=34) 主项相合。同一页的另一时间积分，由 [整数包围](math_tools/handoffs/2026-12-12/small-coulomb76/NUMBERS.md) 得 \(3.918312863094109891\ldots\)，与原印 \(3.9186\) 有差别，见 [原公式逐项检查](math_tools/handoffs/2026-12-12/small-coulomb76/LITERATURE.md)。这一轮只用主作用证明格谱的指数率，时间积分没有被当作已证的次指数。

## 证明路线与范围

* [AXIS](math_tools/handoffs/2026-12-12/spatial-flux76/AXIS.md) 先从任意空间场的协变热迹证明单轴下端，再给出取等的平坦路径。[GEODESIC](math_tools/handoffs/2026-12-12/small-shape76/GEODESIC.md) 和 [CENTRES](math_tools/handoffs/2026-12-12/small-shape76/CENTRES.md) 分析各根系、实际中心商及最短路径。[ORDER](math_tools/handoffs/2026-12-12/small-coulomb76/ORDER.md) 证明若 \(L_i>L_j\)，则 \(S_i(z)<(L_j/L_i)^{3/2}S_j(z)\)。
* [BARRIER](math_tools/handoffs/2026-12-12/spatial-flux76/BARRIER.md) 和 [BRIDGE](math_tools/handoffs/2026-12-12/spatial-flux76/BRIDGE.md) 从指数权和全边共动 Gaussian 链分别推两向估计，给出有界长宽比的起点。[LONG](math_tools/handoffs/2026-12-12/spatial-flux76/LONG.md) 与 [CENTRE](math_tools/handoffs/2026-12-12/small-bridge76/CENTRE.md) 给 \(L\le\beta^{1/100}\) 上任意长宽比的加性误差。
* [任意形状的相对估计](math_tools/handoffs/2026-12-12/small-shape76/README.md) 包含独立的 \(L=o(\beta^{1/30})\) 证明，给指数分裂和扇区计数。[SCHUR](math_tools/handoffs/2026-12-12/spatial-flux76/SCHUR.md) 将所有返回块放在同一中心群上，用联合权抑制多轴改变。
* **[SIXTH (27)–(38)](math_tools/handoffs/2026-12-12/spatial-flux76/SIXTH.md) 是本轮最大尺寸范围的证明。** 它使用 [分段核下端 (B1)](math_tools/handoffs/2026-12-12/small-bridge76/BLOCK.md)，改进权的局部线性化、全部平行线的共同预算和井端的近对易估计，得到 \(L\le\beta^\alpha,\ \alpha<1/12\)。不把前面各独立证明的尺寸上限直接替换。
* 上述形状常数的误差与真转移的谱误差分别记账。要读 \(L^{-2}\) 格修正，可在 \(L\to\infty,\ L=\beta^{o(1)}\) 上用两条加性界。未将大范围的相对误差解释为所有细项的误差。

## 复算和局限

在发行包解压根目录运行

```sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
```

[主检查](math_tools/handoffs/2026-12-12/spatial-flux76/check.py) 含原格单轴比较、共动 Gaussian、首返消元、扭转迹和尺度幂次。[其余检查和来源](math_tools/handoffs/2026-12-12/spatial-flux76/SOURCES.md) 含球面积分、整数根系表、块积分及原刊对照。没有新平衡样本。数值或有限表核验均不能单独证明无穷族结论。

固定物理长度下的细化需要更大的格子。沿对数裸耦合轨迹，本轮允许的空间尺寸乘格距仍趋零。全中心分裂对此范围是一个需要分离的真实低能贡献。局域中性场对它没有谱权。这里没有证明指定连续真空相的统一正质量，也没有用带电分裂反驳该猜想。
