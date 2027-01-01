# ETD51 · 真 Wilson 交换费的次体积界、短时间系数和接缝残差

2027-01-01 · [接 ETD50](../etd50-collar-information-20270101/README.md) · [问题及来源](EVENT-LEDGER.md) · [冻结复算](REPLAY.json) · [实际小格](RUN.md)

**研究状态为 PROVED-DRAFT / CONDITIONAL。固定物理厚度的总费用仍 OPEN。** 本组以四维普通周期 SU(2) Wilson 作用、概率 Haar、完整 Gauss 平均为对象。$\mathcal Z_j$ 是未除首根的原配分，V 是空间点数，j 是完整时间格数，b 是半周，$j=2b$。$D_b=2\log\mathcal Z_j-\log\mathcal Z_{2j}$。沿用 [ETD50 P1](../etd50-collar-information-20270101/PREFIX.md) 的平均平方标签优势 B，$N=12V\lceil\beta\rceil$，$NB\le D_b\le74NB$。以下结论不依赖本轮小格读数。

## 主结果

令 $\ell=\log(e\beta)$，$H=\beta^{3/40}\ell^{-1/8}$。取 $\beta\to\infty$，三个空间周期最小值至少 $2\lfloor\beta^{3/10}\sqrt\ell\rfloor$。在所有 $j\ge cH$ 上，对每个固定 $c>0$ 一致有
$$
 \boxed{\frac{D_b}V=O_c(\beta^{-9/40}\ell^{3/8}),\quad
 B=O_c(\beta^{-49/40}\ell^{3/8}).}
$$
特别包含各方向长度与 $n=1/a$ 同阶、$\beta\asymp\log n$ 的目标几何。每点费用趋零，但总费用上端仍含 $V\asymp n^3$，距离 $B=O(1/(V\beta))$ 很远。这个裸耦合阶不是重整化轨道的证明。

若 $j\to\infty$ 且 $j=o(H)$，还有
$$
 \boxed{\frac{j^3D_b}V\longrightarrow\frac{\pi^2}8,\qquad B=\Theta(1/(\beta j^3)).}
$$
在目标族上该系数适用于物理长度趋零的窗口，不能延伸到 $ja$ 固定。利用传递正谱能把一份上界传到长圆，不能把短圆的 $j^{-3}$ 速率直接搬过去。

## 三层证明，分别可退回

|入口|时间尺度 H|关键估计|
|---|---|---|
|[CH](CHANNEL.md)|$\beta^{1/32}\ell^{-1/4}$|空间开块、保留时间圈，只钉一个根绕圈来夹逼。三角面逐层处理大场，纵向行列式消去，横向谱给系数。|
|[W](RIBBON.md) 和 [C](CYLINDER.md)|$\beta^{1/16}\ell^{-1/8}$|将动能分半，给定高斯中点后保留差分的正核。薄带的四阶矩控制真实压力的变分上界，保留扭转而不固定实际场。|
|[CU](CUBIC.md)|$\beta^{3/40}\ell^{-1/8}$|保留条件熵，用树路径矩阵奇异值计数及高斯输运控制三次项。闭合时颜色混合的协方差误差另付。|

每行都给自己的 $D_b/V=O(H^{-3})$ 长圆上界与 $j=o(H)$ 的短圆系数。优先独立复核 CU2–4 的奇异方向分离、跨闭合处运输及条件熵的使用。若这层待修，不影响 C 和 CH 独立给出的较弱结论。所列渐近式没有给中等裸参数的数值起点。

## 原插值的 $O(a)$ 边界层

[残差 R1–9](RESIDUAL.md) 从 [WP2](../etd50-collar-information-20270101/PROJECTED.md) 的二阶配对面元开始。令 $D_*$ 表示原插值四角往内推后的归一交换费。把配对乘积按各方向真实单圆面均值中心化，改成两道**确定性**时间面耦合 $v_*=w+\lambda\mu$，所得交换费为 $D_{\rm lin}$。在 $h=L_0/n$ 下，

* 把三个时间方向裸耦合比在 $[1/2,3/2]^3$ 上平均，得到 $\int|e^{-D_*}-e^{-D_{\rm lin}}|=O(n^{-1/6}(\log n)^{1/3})$。这是纯度差。低纯度时不能直接取对数。
* 指定各向同性点取 [CU6](CUBIC.md) 的 $\delta_\beta=\beta^{-3/10}\sqrt\ell$，有 $\frac14D_{\rm lin}-O(n\delta_\beta)\le D_*\le D_{\rm lin}+O(n\delta_\beta)$。损失比 n 小，但可能增长。
* 只有另付 R6 的短圆压力差，才可在指定点用更强的比较。确定性改层本身的代价仍待估。原混合响应绝对值积分不由这条带符号路线给出。

## 外推和现场检查顺序

1. [IR2](LIMIT.md) 构造两族短圆热迹精确相同、共同有正物理首激发的严格正传递矩阵。在周长 n 时，一族费用有界，另一族增长为 $\log n+O(1)$。这是对仅用谱正性和短圆迹的反例，未改变真实 Wilson 的结论。
2. 现场先拿 [IR3](LIMIT.md) 的相邻加倍检验。两种 LX1 几何在同一裸参数和空间盒上，记录 $\mathcal D(j)=D_{j/2}$、$j^3\mathcal D(j)/V$、$8\mathcal D(2j)-\mathcal D(j)$ 和同时误差。要跨越增长的档数，归一后的正偏差须可求和。不要预置 $1/8$ 衰减。若直接做谱计数，IR1 中要包括所有简并度及尾量。
3. 用 [MC1–4](RUN.md) 的长圆历史、两种接线后验、四批交叉及同拓扑零对照。首轮 b=3 的正值未在新种子长链中复现。先控制初始化、误差与历史覆盖，再做空间加细。两档固定体积的实验均不判别连续极限。另测 R6 所列单层单方向压力差，不能用 B 代替它。

## 复算

Python 3，`cylinder.py` 另需 NumPy。C++17 需 OpenMP 和特殊函数支持。保留断言，浮点履历只在同一实现中要求可重放。

```sh
export OPENBLAS_NUM_THREADS=1
for f in channel.py cylinder.py infrared.py residual.py
do
  python3 -I -B "$f" || exit 1
done
g++ -O3 -std=c++17 -Wall -Wextra -fopenmp prefix_run.cpp -o /tmp/etd51-prefix
/tmp/etd51-prefix
g++ -O3 -std=c++17 -Wall -Wextra -fopenmp -DEXTENDED_RUN prefix_run.cpp -o /tmp/etd51-extended
/tmp/etd51-extended
```

六种运行方式分两个隔离目录复算，输出及源码摘要见 REPLAY。没有外部独立审稿、Lean、平衡或物理加细认证。主门 `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING` 保持 OPEN。
