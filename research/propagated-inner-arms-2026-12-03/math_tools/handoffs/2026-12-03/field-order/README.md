# 场刷新必须在哪些条件阶数上起作用

**2026 年 12 月 3 日，工具侧。** 本轮只做解析估计、精确对照和原脚本复算，没有新开普通整墙生产链。对象始终是同一真空波函数 \(f=P^dz\)，\(h=4da\)，非零分母 \(N=\|z\|^2\)。设 \([F]=2dF/N\)。条件阶数指给定整墙后，同一个正交分量里同时中心化的列数。它可能远大于原局域词包含的边数。

## 两个方向的结论

| 条件阶数 | 对场依赖 \(D\) 的结论 | 前提 |
|---|---|---|
| \(k\le J,\ J=o(e^{\beta/2})\) | 归一贡献一致趋于零，较原式 (7) 去掉一个对数损失 | 偶空间周期、列数随 \(1/a\) 至多多项式增长、固定物理 \(h\)、\(\beta/\log(1/a)\to c>0\) |
| \(k\ge\lceil e^{2\beta}\rceil\) | 合计至多 \(\coth(1)/(2e)<.241519343534\) | 任意相容有限空间、任意 \(\beta>0,d\ge1\)，无限时间真空 |
| 二者之间 | 若 \(\liminf[D]\ge1/4\)，此区间归一贡献的下极限必须大于 .008480656466 | 采用第一行格族，四分之一全部由 \(D\) 承担 |

第二行通过交替时间和与条件马尔可夫链的 Gram 矩阵证明，与旧梯纯度无关。在 \(\beta=2.299188\) 时，全 \(d\) 从 94 阶起、\(d=1\) 从 91 阶起已经可以排除上尾单独付四分之一。最强结论仍然是必要条件。若另计时间余项，先扣减实际要求 \(D\) 支付的目标。三行均未证明质量间隙。

1. [上尾、低阶和中间范围的证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/field-order-2026-12-03/research/field-order-2026-12-03/math_tools/handoffs/2026-12-03/field-order/PROOF.md) 包含非平稳条件通道、原作用好窗和坏段交叉的处理。固定窗口由 16 个时间键组成，窗口数可非常大，渐近常数不能用于生产点定号。
2. [四角、八角检验与有限阶锐区间](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/field-order-2026-12-03/research/field-order-2026-12-03/math_tools/handoffs/2026-12-03/field-order/MEASURE.md) 给出正交差采样方法。独立抽真实场掩码，把所有列随机分为互斥两色，八角量 \(G\) 恰读到每个 \(k\ge1\) 分量的真实场权再乘 \(1-2^{1-k}\)。于是 \(G\le D_{\ge2}\le2G\)，且 \(0\le D-G\le(1-q(4\beta))B\)。实际原 Wilson 八角实验仍待测量。
3. [同一投影态的两种场率排列](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/field-order-2026-12-03/research/field-order-2026-12-03/math_tools/handoffs/2026-12-03/field-order/PAIR.md) 给出严格正条目、可逆的对照。两者连所有均匀 \(V_p\) 与场率直方图也相同，但 \([D]\) 分别趋于零与约 .07034293，剩余条件方差全在 \(k=e^{\beta/2}\)。这是信息不足的反例，不判定 Wilson 的真实场率排列。

## 对接十二个偶矩与三步波

沿用[同短波 Gram 核查](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/766993caf43d7b546add61b8ed6ec8b482f40b0b/research/propagated-inner-arms-2026-12-03/scalar/shear_short_gram.md)的 \(d=1\) 情形。令
\[
 W_j=\langle v,P^jv\rangle,\quad x=P^2,\quad
 f=P(x^4-u(1-x^2))v,\quad g=P^3v,\quad
 u=(W_8-W_{12})/(W_0-2W_4+W_8).
\]
设 \(P\) 在此源上的谱顶至多 \(y\in(0,1]\)，可无条件用 \(y=1\)。在 \(0\le x\le y^2\) 上，凸函数 \((1+\sqrt x)^{-2}\) 位于端点弦下方。写 \(\ell_y=(1-(1+y)^{-2})/y^2\)，\(A=I-P^2\)，则
\[
 \frac{A}{(1+y)^2}\preceq (I-P)(I+P)^{-1}
 \preceq U_y=A(I-\ell_yP^2)\preceq A .
\]
因此令 \(r=\tanh\beta\)，在 \((f,g)\) 上同时有
\[
 0\preceq D_{\ge K}\preceq \frac{1+r^K}{1-r^K}U_y,\qquad
 0\preceq D_{\ge K}\preceq A .
\]
两上界都可用，不能相加。最高次项只到 \(W_{22}\)。程序 form 按次序收 \(W_0,W_2,\ldots,W_{22}\) 和 \(y\)，给原 \(N,u\) 及两组对称矩阵的 \(ff,fg,gg\) 项。符号交叉要保留。若是有误差的观测，须先在同一事件中约束矩和投影系数。gram.json 的 189 个有理检查与旧 162 态两例只验证代数。

对同一场和两种波函数，八角对比可以交叉读取 \(G(f,g)\)。有
\[
 |D(f,g)-G(f,g)|^2\le a_*^2 B(f)B(g),\qquad
 D(f)\,G(g)\ge |G(f,g)|^2,\quad a_*=1-q(4\beta).
\]
第一式对 \(D-G\) 用柯西，第二式用 \(D\ge G\ge0\)。短波单项决定不了目标高阶。若 \(g\) 是固定三步，不能将 \(P^dz\) 的物理平滑上端原样移给它。

## 可复算内容

[上游固定原稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/aee356b939485cf36a1d60bc237af47492b94274/research/propagated-inner-arms-2026-12-03/scalar/shear_wall_screening.md) 及配套程序随包收入，Git 对象分别为 5a4f91e3a98b1361e69f2276a234db2d457c09d1 与 64a6a300cbbcd332a057acbdc53d0e5c29c56fab。原复算含几何样本，新增五个入口只用 Python 标准库。Lean 验证 28 条代数与有理常数，分析证明见正文。独立下载 [field-order-2026-12-03.zip](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/download/field-order-2026-12-03/field-order-2026-12-03.zip) 并在解压根目录执行。

~~~sh
sha256sum -c SHA256SUMS
python3 -B -m scalar.shear_wall_screening
python3 -B -m scalar.shear_field_order
python3 -B -m scalar.shear_order_time
python3 -B -m scalar.shear_order_filter
python3 -B -m scalar.shear_order_pair
python3 -B -m scalar.shear_order_gram
lean -DwarningAsError=true math_tools/handoffs/2026-12-03/field-order/Order.lean
~~~

上游复算需 NumPy。此卡的重点是实测前可以排除哪些范围、何种观测才能知道场率与高阶质量是否重合。上线新的实测区间前，内臂条件独立、同帧成本、真空修正和共同误差预算都仍需单列核对。
