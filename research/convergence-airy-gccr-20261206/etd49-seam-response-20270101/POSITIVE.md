# PC · 保持四角的正协议，把费用有界与一致可积分开

**PROVED-DRAFT。** 费用 $D=D_b^*$ 的热迹表达和旧参数 C 的积分沿用 [CR](../etd48-fixed-buffer-20270101/CROSS.md)。[WE](EDGE.md) 已证明原始 C 在两个交叉角严格负。以下先换协议，不把结果冒充原插值的正性。

## PC1 · 角点权的混合与必要充分条件

把每道缝的整个核换成
$$
 \widetilde W_s=(1-s)W_0+sW_1.
$$
物理实现为每道缝一个全局二元接线标签，条件于标签后整道缝用同一匹配。没有给各键独立接线。四角配分完全不变。记 $h=e^{-D}\in(0,1]$，$r=(1-h)/(1+h)$，$x=1-2s,y=1-2t$。相对直直角的配分和响应是

$$
 \widetilde z(s,t)=\tfrac{1+h}{2}(1+rxy),\qquad
 \widetilde C=\partial_{st}\log\widetilde z
 =\frac{4r}{(1+rxy)^2}\ge0 .
$$

这是 [CR2](../etd48-fixed-buffer-20270101/CROSS.md) 单位球面上两端向量的归一化弦。曲线在两向量张成的平面中单调走过短弧（夹角为零时恒定），所以
$\int\sqrt{\widetilde C(s,s)}ds=2\arctan\sqrt r=\arccos h$，达到同端点角长下界。由四角或直接积分，

$$
 \tfrac12\int\widetilde C=D,\qquad
 \|\widetilde C\|_\infty=e^{2D}-1 .
$$
因此在任意格族上，**该协议**的下列条件等价：
$$
 \sup D<\infty\ \Longleftrightarrow\
 \{\widetilde C\}\text{ 一致可积}\ \Longleftrightarrow\
 \sup\|\widetilde C\|_\infty<\infty .
$$

换协议没有解出 D。若 D 大，均匀网格下仍可能漏掉交叉角附近的峰。参见 [GC](GAUSS.md)，相同四角不能推出原 C 也一致可积。

## PC2 · 一个有界标签与实际代价

取 $s=t=1/2$，按联合平衡律采两道缝的标签及其场，记 p 为两标签不同的概率。则
$$
 p=h/(1+h),\quad D=\log((1-p)/p),\quad
 \widetilde C(1/2,1/2)=4(1-2p).
$$
若有 $p\ge p_*>0$，立即给 $\|\widetilde C\|_\infty\le (1-2p_*)/p_*^2$。但若只能分别产生四个角上的条件真场，**先均匀抽标签再抽场会错误地得到 $p=1/2$**。扩展系综的标签权重必须包括配分。未知混合时间不能用这个恒等式跳过。对此类混合的物理实现参照 [复制格几何及扩展系综，第 4 节](https://arxiv.org/pdf/2211.00425#page=6)。

独立核验可走 [TH2](THERM.md)，只在一个普通圆及观测噪声下验证 $P(J\le B)\ge\delta$，即有
$$
 h\ge(\delta/2)^4\exp(-B-4\sqrt{(B/2)\log(2/\delta)}).
$$
也可直接用 [TH5](THERM.md) 的均值上界 $D\le\mathbb E J$。在 [LX1](../etd48-fixed-buffer-20270101/LENGTH.md) 两个方向分别做一次，所得费用上端相加并除以 $T_0$，就能对任意更长盒作核查。以上没有声称真实加细序列已付出 B 与 $\delta$。

对两条独立平衡圆的对径两片定义匹配记录律 P，错配为 Q。若有路径桥的完整接受下端 $p_{\rm acc}$，则 $p_{\rm acc}\le\int\min(dP,dQ)\le h$，可代入 PC1。只需总费用有界即可用替代协议。若目标是旧作用下的绝对可积性，仍须用 [UI](UI.md) 的额外控制。
