# 第 287 轮　四维原圆上裸矩形的密度与联合检验

2026-12-29。固定普通各向同性四维基本 \(SU(2)\) Wilson 原格。各轴偶周期至少四，最短周期 \(N_{\min}\)。每根正边取概率 Haar，反向取逆，面权为 \(\exp[-\beta(1-\Re P)]\) 且每面一次，实部为实半迹。全迹及全部扇区保留。以下常数只需 \(N_{\min}\ge c_0(1+\beta)\)，\(c_0>0\) 固定。这个条件覆盖项目原来的对数裸耦合限序，两个 S1 分支都可用。

## 1　概率与信息

取不绕回的 \(a\times b\) 坐标矩形，\(1\le a\le b\)，两边都严格短于各自格周。记有序积 \(H\)，\(D=|H-1|\)，\(\theta(h)=\arccos\Re h\)，令 \(\sigma^2=\min(1,b/\beta)\)。[LD1–6](math_tools/handoffs/2026-12-15/physical-perimeter287/Law.md) 给对概率 Haar 的连续密度
\[
 c e^{-C\theta(h)^2/\sigma^2}\le \sigma^3\rho(h)
         \le C e^{-c\theta(h)^2/\sigma^2},\qquad
 \|D\|_{L^q}\asymp\min(1,\sqrt{q b/\beta}),\quad 1\le q<\infty .
\]
长边 \(b\) 与全部边数只差固定因子。上下指数中的常数未要求相同。读给一面长边以外的全场后，密度上确界仍是 \(O(\sigma^{-3})\)，且 \(b\ge1+\beta\) 时与 Haar 均匀密度之差的上确界至多 \(C e^{-c b/(1+\beta)}\)。**单位元中心的定位只用于无条件律。**

* [P1–5](math_tools/handoffs/2026-12-15/physical-perimeter287/Fan.md) 给不同尺寸和有交叠整批矩形的带权联合尾。固定方向与互异始点，\(a_i\le A,\ b_i\le B,\ A\le B\)，除概率 \(2e^{-u}\) 外
\[
             \beta\sum_i D_i^2\le C\big(B\#I+(AB)^2u\big),\quad u\ge1 .
\]
这里非平凡尺寸的边长沿用 P1 的局部提升。超过 \(\min(\beta/40,N_{\min}/32)\) 的项目直接由有界性支付第一项，常数依赖 \(c_0\)。代 [GS1](math_tools/handoffs/2026-12-15/physical-fourpath286/Stack.md) 的整盒计数可把首项 \(d^{3/2}\) 降为 \(d\)。尾项仍可能占主导。
* [B1–8](math_tools/handoffs/2026-12-15/physical-perimeter287/Batch.md) 对不交扩盒给整批积帽的双向概率和代码长度。若各长边不被其它环读取，即使其余边共用，也有
\[
 I(H:\mathcal O)+D(\mu_H\|\textstyle\bigotimes_i\mu_{H_i})
        \le C\sum_i e^{-c b_i/(1+\beta)} .
\]
\(\mathcal O\) 是所有选中长边以外的原场。这里 \(H\) 表整批。若每个坐标容许半径 \(r_i\sigma_i,\ 0<r_i\le1\)，在不交扩盒下达到固定正成功概率的所需码数满足 \(\log M=3\sum_i\log(1/r_i)+O(\#I)\)，给齐 \(\mathcal O\) 时也成立。证明同时说明，只读大量相距足够远的裸长环无法获得不衰减的共同报告。

## 2　怎样从原电层得到周界尺度

1. [O2–4](math_tools/handoffs/2026-12-15/physical-perimeter287/Ordinary.md) 以未投影电核的正特征加一次真实余程。O2 先给整面版本。O4 只放开路径端点的规范投影，收费按端点数，免除热迹上端和整面体积。O4 只引用 LD2–3 的独立单行换元，不用 LD4。
2. [P6–8](math_tools/handoffs/2026-12-15/physical-perimeter287/Fan.md) 在长边以外三轴逐档分散。每次固定被平移的坐标，保留公共端点，再对另两方向取四元数平均。末端换成三维单调折线，控制路径占用率的平方和。只对全族使用一次 Jensen，保住高阶矩与联合计数。
3. [LD2](math_tools/handoffs/2026-12-15/physical-perimeter287/Law.md) 将一次群旋转按长边格数摊薄，各步依原前缀取共轭，三角换元。在峰点向外及目标点向内各用一次，得到整张密度。各条长边若彼此共面，用 [B2](math_tools/handoffs/2026-12-15/physical-perimeter287/Batch.md) 的同时二阶差分。
4. [密集平移反查](math_tools/handoffs/2026-12-15/physical-perimeter287/Fan.md) 给绝对系数阵的额外对数。单路分散消不掉法向二维投影的共同电流。该下界限于指定证明，尚未证为真实方差的下界。

第 67 轮已经有[固定表示周长首项及正热时间网络](math_tools/handoffs/2026-12-12/spatial-perimeter67/README.md)。本轮不将这些列为新增。这里关注全 \(q\)、全角度、联合上尾、极小事件与给原记录后的条件密度。特别在 \(1\ll b\ll\beta\) 可用 \(q\) 随尺度增长。具体反查及边界见 [INPUT.md](math_tools/handoffs/2026-12-15/physical-perimeter287/INPUT.md)。未从裸环密度推出物理质量隙。
