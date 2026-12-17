# 第 100 轮独立推导　完整原片上的强逆指数和换接

取 [NOTATION](../physical-seam100/NOTATION.md) 的同一只真实原 Wilson 圆和纸面前提。
\(a=1/d_N\) 是格距，\(b\) 是格步，\(\delta=ab\to0,\ b\to\infty,\quad
\mathcal N=(R/\delta)^3\)。以下均用自然底，\(D=\dim G\)。
对长圆两片真律 \(P_b\)，令 \(O_k\) 和 \(\Lambda_k\) 分别为它与任意至多
\(k\) 项非负乘积混合的最大公共质量 \(1-{\rm TV}\) 和最大亲和度。
两侧允许任意内部关联。令 \(\log k/\mathcal N\to\rho\ge0\)。

**结果。** 全格步分支有
\[
 \liminf\frac{-\log O_k}{\mathcal N}
 \ \ge\ \liminf\frac{-\log\Lambda_k}{\mathcal N}
 \ \ge\ \mathcal E_D(\rho).
\]
在更宽的原格范围
\[
              1\le b\le B_N^\gamma,\qquad 0<\gamma<1/33
\]
内，两极限都等于 \(\mathcal E_D(\rho)\)。此处 \(\gamma\) 任意预定，
\(B_N=\bar\beta+c_G\log d_N\)。[POWER](POWER.md) 的直接证明无需 (5) 或中间层前提。
固定 \(b\) 有 [SHORT](../physical-seam100/SHORT.md) 对应的格点积分版本。
给 \(r=e^{-|k'|},\ x=\operatorname{atanh}r\)，以
\(\langle f\rangle=2D\int_{\mathbb R^3}f\,d^3k'/(2\pi)^3\) 计，
当 \(0\le\rho\le c_D=D\pi^2/48\) 时，选 \(v\in[0,\infty]\) 使
\[
     \rho=\langle(x-2v)_+\rangle,\qquad
     \mathcal E_D(\rho)=\left\langle\log\cosh\big(\min(x/2,v)\big)\right\rangle .
\]
\(\rho\ge c_D\) 时指数为零。单项 \(k=1\) 及 \(\log k=o(\mathcal N)\)
的常数满足
\[
    0.0035029796665718918
 \ \le\ \mathcal E_D(0)/D
 \le\ 0.0035029796665718920 .
\]

两份独立长圆交换末端时，两种配对的亲和度和公共质量的负对数除以
\(\mathcal N\) 都有下极限至少 \(D\pi^2/720\)，上述原格范围内都取等。
[CYCLE](CYCLE.md) 给任一固定副本数的循环和一般置换。
对等先验二元检验，最小平均错误率是公共质量的一半，指数相同。

| 推导 | 作用 |
|---|---|
| [GAUSSIAN (C1)–(C6)](GAUSSIAN.md) | 用高斯投影相对熵不等式，精确配平选场 KL 与给共同标号后的互信息。 |
| [OPEN (C7)–(C13)](OPEN.md) | 用两端秩一边界的开段延拓。两侧分别给本侧盖，不为给盖另付改权散度。量化侧壁后保留原改权 KL 的系数一。 |
| [ATTAIN (C14)–(C17)](ATTAIN.md) | 在短步原格，以一份概率至少 \(e^{-o(\mathcal N)}\) 的固定报告给出真密度下界，再以条件高斯和有限字典达到指数。 |
| [CYCLE (C18)](CYCLE.md) | 两种补段共用外面读数，未对齐的标架用 Schatten Hölder，换接反向用固定报告下界。 |
| [POWER (C19)–(C22)](POWER.md) | 单独控制底盖左壁二维面片的曲率，核对树路四次和。把两种取等结论从 \(y_N\) 的固定幂扩大到上述 \(B_N\) 的固定小幂。 |

补充对照见[反射铺格独立审查 (D3)](../physical-repeataudit100/DUAL.md)。
在该式取 \(s=\eta,\lambda=1/\eta\) 并乘 \(\eta>0\)，
即可独立得到 (C7) 的同一系数。这里的 OPEN 只量化侧壁，
ATTAIN 和 POWER 另给可达性，CYCLE 处理两套配对。

## 限制及反向核查

这是本地数学推导，依赖被引原稿的相应输入。没有新增生产点数据或形式化证明。
[C7](OPEN.md) 是端片改权的结论。它允许换一份开段作比较，
没有改进任意整场改权的原盖片互信息。\(j<N\) 的反向若要用同一条路，
还需控制稀有中间层改权后未被中间读数看见的原格自由度。
目前只在 POWER 的原格范围内证明了 (C16a) 的点态下界。
短时指数本身未给出固定物理时长或红外质量间隙。

**小 KL 的反例。** 令 \(m=2^n\)，\(P\) 为 \(m^2\) 个对角原子上的均匀律。
\(Q\) 在第一原子给 \(1/m\)，其余各给 \(1/[m(m+1)]\)。
则 \(P\le(1+1/m)Q\)，
\(D(P\Vert Q)\le\log(1+1/m)\)，\(D(Q\Vert P)\le(\log m)/m\)。
然而非负对角振幅的最大奇异值等于最大质量的平方根，
\(\Lambda_1(P)=1/m,\ \Lambda_1(Q)=1/\sqrt m\)。
双向 KL 都趋零仍不足以传递指数。这一反例保留抽象两栏律及单向密度控制，
不具备 Wilson 作用或铺格要求。

**复算。** 在项目根执行

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-costaudit100/check.py
~~~

Python 3.10 及以上、NumPy、SciPy，无网络，不写文件。
375 组高斯参数的精度和行列式恒等式用有理数逐一核对。
单项常数夹逼使用
\[
 \frac{E_1}D=\frac1{16\pi^2}\sum_{n\ge1}
        \frac{1-\binom{2n}{n}4^{-n}}{n^4}.
\]
由 \(\log\cosh(\tfrac12\operatorname{atanh}\sqrt z)\) 的导数
\(\{(1-z)^{-1}-(1-z)^{-1/2}\}/(4z)\) 展开后径向积分得到。
对 \(c_n=\binom{2n}{n}4^{-n}\)，递推
\(c_n/c_{n-1}=(2n-1)/(2n)\) 给 \(c_n\le1/\sqrt{n+1}\)。
用 \(\zeta(4)=\pi^4/90\) 分离，余下 \(n>N\) 的尾至多
\(2/(7N^{7/2})\)，\(N=40000\)。程序用整数向外舍入，
\(\pi\) 由 Machin 恒等式和交错级数上下夹逼。
另用浮点核对径向积分、支撑线、有限正定开段、Dirichlet 端值、
25 组换接精度行列式和相对熵。后者的最大绝对残差在本机为
\(5.33\times10^{-14}\)。另在 \(3\times2\times3\times2\) 步的开盒上用整数余链核对所有 408 根树规边的填面式，共 166464 个系数，复核四次和的幂 38 和分摊后的三次项幂 \(33/2\)。复算只检验这些有限公式。
