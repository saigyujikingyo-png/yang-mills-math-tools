# 第 109 轮　等长立方、同时平移与三个动量的局部谱

**共同正质量间隙仍未证明。** 本轮把可检验的短圆比例推到四条边完全相等。在有界绝对费用且立方首指数趋零的分支上，如果没有严格初值，我们确定了每个三维整数动量格点的高能计数，包括零动量。另对基本 \(SU(2)\) 改进了原格共面双边热浴的下端，给出整圆的必要慢谱条件。

全部物理推论沿用[第 100 轮原相接口](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)中的十月原群、忠实表示、同一历史与时钟、完整 Gauss 谱、中心、正整数重数和指定支撑相。先固定各组有限物理形状、缝和误差，在原外盒上按原提取加细，再沿同一提取放大外盒。下文的尺度放大和能窗增长都在形成相容实表后进行。本轮沿用的四轴正转移、斜切、紧形状上端和逐相回传在所引各页列为纸面前提。严格初值按该接口给所有指定支撑相同一个正下端 \(16h/T_0\)。本卷未给出这样的 \(h,T_0\)。

## 1　四边等长，只测对径片

令 \(u=u_0e^x\)，用 \(u\) 作长度单位，\(u_0>0\) 固定。在 \(u^4\) 原圆取两张完整对径片联合密度的逐点平方根 \(A\)。先按积分核形成算子幂迹，再按上述次序取极限。写
\[
       r=\operatorname{Tr} A^4,\quad s=\operatorname{Tr} A^6,\quad
       X=1/r,\quad Q=(s-r^2)/r^3,\quad D=\log(1+Q).
\]
等价读法是 \(K(t)=\operatorname{Tr}\exp(-t u H_{u^3})\)，首根能量置零，\(X=K(1)^2/K(2)\)，\(Q=X[K(1)K(3)/K(2)^2-1]\)。各项在同一个空间上。下列任一项单独充分给出严格初值。

* 对某个固定 \(p>0\)，\(\liminf_{T\to\infty} T^{-1}\int_0^T Q^p=0\)。还可只要求在一列前缀上，每个倍距块内先平均 \(Q^p\)，再取 \(\log(1+\cdot)\) 的块平均趋零。见[连续尺度 (24)](math_tools/handoffs/2026-12-14/physical-cube109/REAL.md)。
* \(\lim_{T\to\infty}T^{-1}\int_0^T D=0\)，或 \(\liminf_{T\to\infty}(\log(2+T))^{-1}\int_0^T D=0\)。在整倍距块的末端保留热秩时，只须沿一列有 \(\log X(T)+\int_0^T D=o(T)\)。见[末次大压强 (L1)–(L5)](math_tools/handoffs/2026-12-14/physical-cubelog109/README.md)。若要去掉末端热秩且只在一列前缀上控制 \(D\) 的线性平均，仍有[尖峰障碍](math_tools/handoffs/2026-12-14/physical-cubelog109/PEAK.md)要处理。反例族只检验局部估计。
* [统一体积减法 (O1)–(O2)](math_tools/handoffs/2026-12-14/physical-cubelog109/ODD.md) 给出另外两种末端费用。取 \(t=s+N\log 2,\ s\ge0\)，令 \(W\) 为三维等长空间上至少一个整数动量为奇的最小无量纲能量。若无严格初值，则
\[
 N\le C\left[1+\log(1+b(s-2\log 2))+\log(1+\log X(s))+\int_s^t D
                   +\min\{\log(1+W(t)),[-\log b(t)]_+\}\right].
\]
这里 \(b=u^4P(\infty,u,u,u)\)，\(b=0\) 时第二种末项取正无穷。否则沿右端括号为 \(o(N)\) 的反例列，(O2) 迫使两种末项同时至少为 \(cN\)。证明没有利用同一减法在该段以外的效力。
* 若立方首指数 \(b(x)=u^4P(\infty,u,u,u)\) 有界，\(Q(x)\) 也有界，甚至 \(\liminf Q(x)=0\) 即可。没有把 \(Q\) 有界单独当成首指数有界，见[四轴直接和](math_tools/handoffs/2026-12-14/physical-cube109/MODEL.md)。
* [多比例 (1)–(5)](math_tools/handoffs/2026-12-14/physical-cube109/README.md) 允许不同层使用任意正时间比例，也可以只控制低能簇的总方差和簇外第一根的能量。所需压强代价及长短时间的不同幂次均须保留。只取严格小于一且离一有固定距离的比例时，仍可用[上一轮对数段判据](math_tools/handoffs/2026-12-14/physical-bulk108/RATIO.md)。

## 2　为什么要同时保留三个整数动量

以下另外假设[第 108 轮 (W1)](math_tools/handoffs/2026-12-14/physical-winding108/README.md)的有界绝对费用及压强条件。具体为 \(u_n=2^n u_0\)，在 \(u_n(4,8,32)\) 空间取普通首根归零迹 \(K_n(t)\)，实际时长 \(t u_n\)，要求
\[
 \sup_n\frac{K_n(1)^2}{K_n(2)}
  \log\frac{\sqrt{K_n(1)K_n(32)}}{K_n(33/2)}<\infty,\qquad
 b(n\log2)\to0 .
\]
保留所有能级和相同的全无限四体积减法，取[剩余聚点](math_tools/handoffs/2026-12-14/physical-cusp108/README.md) \(G=\lim_n(Z_n-h_n)\) 及其带平移读数。以下 \(E_i>0\) 是聚点的正能量，按整数重数计。选任一正紧空间盒内的 \(S=(x,y,z)\)，体积为 \(V\)，整数动量为 \(\mathbf m_i\)。

若无严格初值，则每个固定 \(0<\epsilon<1\)，所有满足 \(|2\pi\mathbf m/S|\le(1-\epsilon)T\) 的整数格点均有
\[
     \#\{i:1\le E_i\le T,\ \mathbf m_i=\mathbf m\}\asymp T^3 .
\]
这补全了[三坐标同时为零](math_tools/handoffs/2026-12-14/physical-winding108/LOCAL.md)时的下端。另有同一个能窗上的比例
\[
 \lim_{T\to\infty}
 \frac{\sum_{1\le E_i\le T,\ \mathbf m_i=\mathbf m}E_i^{-3}}
      {\sum_{1\le E_i\le T}E_i^{-6}}
      =\frac{15\pi^2}{2 V\zeta(8)}
                \sum_{l\mid m_1,\,l\mid m_2,\,l\mid m_3}l^{-5}.
\]
此处 \(\mathbf m\) 固定，零向量取全体正整数。特别地，零向量与任一原始整数向量的分子比趋于 \(\zeta(5)\)。因此若上述输入成立且在任一张聚点上否定必要条件，就有严格初值。不能在原格直接令 \(T\) 与细化指标一起增长。

证明顺序如下。

1. [两种正转移 (D1)–(D14)](math_tools/handoffs/2026-12-14/physical-double109/README.md) 用原轴与格面对角的解析性和正谱，消去可能的二阶角项。由[能量卷积 (D19)–(D23)](math_tools/handoffs/2026-12-14/physical-double109/THRESHOLD.md)得到极限锥，再由[三根长轴 (D40)–(D44)](math_tools/handoffs/2026-12-14/physical-double109/THREE.md)得到质量平方分解。旁观整数格点的长轴分析见[绕数反演](math_tools/handoffs/2026-12-14/physical-double109/WINDING.md)。
2. [三轴同时极限 (C1)–(C2)](math_tools/handoffs/2026-12-14/physical-cut109/README.md) 允许空间边长任意相对速度。关键在[三次换基 (C19)](math_tools/handoffs/2026-12-14/physical-cut109/JET.md)，不把换基后的空间斜缝省略。由此得到高温速度密度 \(5(3-|\mathbf v|^2)/(16\pi)\) 于单位球内，权重为 \(E^{-6}\)。
3. [联合整数动量 (J1)–(J7)](math_tools/handoffs/2026-12-14/physical-drift109/JOINT.md) 把一个有理中心的其余分量保留到换轴后的空间，按联合分母递降。维数、体积、共同除数和开闭窗均有影响。前述连续密度本身不足以给出单个整数点的下端。 [连续谱反查 (72)–(73)](math_tools/handoffs/2026-12-14/physical-cusp108/MODELS.md) 也能满足对数比值，但缺少真实离散谱。

## 3　原格动力学

[条件隙及重叠块](math_tools/handoffs/2026-12-14/physical-bath109/README.md) 使用四维配置热浴。基本 \(SU(2)\) 在普通各向同性 Wilson 律、\(\beta=(11/(3\pi^2)+o(1))\log(1/a)\)、固定物理四维盒时，除概率至多 \(a^{39.49/\pi^2-4+o(1)}\) 的事件外，充分细时每对共面边冻结补集后的单边热浴隙同时至少 \(1/202\)。每边速率一。旧下端为 \(1/5002\)。整圆判据允许重叠块，保留半移奇函数及大热秩时模为一的片读数。尚需控制整圆低谱及其在相应实读数上的投影。

## 4　复算与外部核查

从项目根运行以下只读命令。主稿只用标准库，整包的有限热浴核核对另需 NumPy。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-14/physical-drift109/check.py
~~~

主稿核对 55,650 次整基变换，其中 54,785 次含公因子。抛弃分数余数会在 55,415 个参数上改变输入。另有 165 个相位直方图、448 组质量推前、654 次端点差异及角项阶数检查。包根的 `python3 -B replay-all.py` 复算各目录入口。脚本只检验有限恒等式和反向例。本轮新证明没有在 Lean 中形式化，未增加生产抽样。

2026 年 12 月 14 日公开更新筛查沿用[第 107 轮版本表](math_tools/handoffs/2026-12-14/physical-propagate107/SOURCES.md)，包括上游数学仓、技术评阅仓及项目拉取请求。本轮额外查阅 [Kaidi 与 Perlmutter 的离散性和整数性论文第 5 节](https://arxiv.org/abs/2008.02190)及[高维环面 Casimir 能量与模性论文](https://arxiv.org/abs/2212.14866)。前者的不相容性结果要求尖点衰减和相应的模函数条件，后者研究共形场论。不对 \(G\) 加这些条件。实际反查采用 (72)–(73) 的连续正测度，将整数重数和热谱渐近式分开。
