# 形状权重的独立复算与起始次数

## 1　旧证书的末位问题

复核 12 月 13 日 12:50 UTC 左右的 [同轮核验器](../physical-entropy91/verify_shapes.py) 时，
见到尾部按 \(j\in[i,\mathrm{last})\) 分段。
每段设 \(v=\min(1,4T/\mathrm{last})\)，原代码把 weight 重置为 \(H=2^{176}\)。
但是 [SHAPES (58)–(59)](../physical-entropy91/SHAPES.md) 中用于支付负系数的基函数是
\[
 e^{-vE}=\sum_{j=0}^\infty e^{-TE}\frac{(TE)^j}{j!}(1-v/T)^j .
\]
故在 \(i>0\) 时，第一项已需要 \(H(1-v/T)^i\) 的下端。
若从 \(H\) 起算，除数过大，负项的费用低估。
原目录由同轮作者维护，我只修改本目录内的新核验器。

[verify_cap.py](verify_cap.py) 用 \(H=2^{192}\)，每段先向下迭代 **begin 次**。
等价地，可在原程序 d、e 定义后、循环进入 j 前补

~~~python
for _ in range(i):
    weight = weight*d//e
~~~

在上述时刻的 [shape_flux.json](../physical-entropy91/shape_flux.json) 上复算，
单改起始次数并提高定点精度后，\(\epsilon<10054\cdot10^{-12}\)，下端为 \(0.779348226038\)。
再用下节的二选一矩和较细上端，\(\epsilon<3948\cdot10^{-12}\)，下端升为 \(0.779348230796\)。
旧程序报的 \(0.779348232801\) 不能直接由其当时那次误差估计取得。
这影响末位和证书的逻辑，不会推翻 0.7793。甚至不必改变这 311 份非零权。只把 Poisson 展开的中心 \(T=32\) 改成 \(T=64\)，
此时 \(\epsilon<2\cdot10^{-12}\)，同一批权重严格证明 \(0.779348233872\)。
这恢复了原声称的数值。使用更大的 \(T\) 是合法的，因为深度 10 的约束本身不含 \(T\)，
它只用于把 \(W_s(E)\) 展成指数项，所有实际形状的时长均保持不变。
本目录还用新权重进一步提高了下端。
若上游后来已修复，这条记录指修复前版本。

## 2　新权重和逐轴支撑线

[STATIC (70)–(73)](STATIC.md) 只用静态计数截距解释 (55)、(56) 和 (61)。
[cap.py](cap.py) 调用原 [spectra.py](../physical-entropy91/spectra.py) 形成深度 10 的旧行，
在末尾添加 (73)。每次把三根空间周期写成
\((r^i,1,r^j)\)，其中 \(0\le j\le n,\ j-n\le i\le n\)。
把第一根指数改成 \(i\pm1\)，只保留仍合格的项。
以最短轴 \(r^l\) 归一后，\(h\) 和 \(d_i\) 均乘 \(r^{-l}\) 恢复原单位。
若多根轴等长，则 (71) 的对应测度先合并，各根取等份。
令某次合并的根数为 \(d\)，该份在 (73) 中的乘子为 \(2/d-1\)，其余份为 \(-1\)。
这就是 direction 中的 sign。

将常数 \(y\) 的行减去全部证书加权式，所有不等式的权重均非负。
对数误差向下支付，剩余形式记成
\[
  c+b y+\sum_L \int e^{-TE}\sum_{j\ge0}\frac{(TE)^j}{j!}
       \sum_s \left(p_{Ls}+\frac{q_{Ls}}{j+1}\right)(1-s/T)^j\,dm_L.
\]
这里为简洁把各轴分量也计入 \(L\)。
逐次幂的上下端以分母 \(2^{192}\) 舍入。
这里用到稍强于 (56) 第三式的矩上端。对于最短空间边为 1 的形状，\(0<v\le1\)，
由 (72) 在三条空间轴上的上端及 Euler 式，
\(v\partial_v J_*\ge4-3V(1+y)/v^3\)。再用 (72) 的时间版，得
\[
 M_L(v)=\int e^{-vE}dm_L
       \le (1+y)V(1+3/v^4)-4/v \le(1+y)V(1+3/v^4).
\]
有限段内若负系数除以 \((1-v/T)^j\) 的负部最大为 \(a\)，用成本
\(a V(1+y)(1+3/v^4)\)。除 \(v=\min(1,4T/\mathrm{last})\) 外，
还可以选首次达到上次最大比值的次数 \(j_*\)，重算
\(v=\min(1,4T/(j_*+4))\) 时的整段上端，取两个成本中较小的一个。
两次都从真实次数 0 起迭代到所需的次数，不允许迟起的幂重置成一。
对 \(j\ge144T/s_{\min}\) 取 \(v=\min(1,s_{\min}/2)\)，有
\[
 \left(\frac{1-s/T}{1-v/T}\right)^j
 \le \exp[-j s_{\min}/(2T)]\le e^{-72}<2^{-100}.
\]
故余项统一按 \(2^{-100}\sum_s(|p_{Ls}|+|q_{Ls}|)\) 乘同一个矩上端。
总成本 \(\epsilon(1+y)\) 后，得
\[
      y\ge (c-\epsilon)/(1+\epsilon-b),\qquad
                 I/Y=\tfrac34(1+y)
\]
在极限意义成立。程序直接检查分母为正。
[verify_cap.py](verify_cap.py) 的 coefficient12 是最终系数乘 \(10^{12}\) 后向下取整。
无需接受浮点优化的目标值、停止状态或最优性声明。

## 3　复算入口

在本目录运行

    python3 -B verify_cap.py cap.json
    python3 -B verify_cap.py ../physical-entropy91/shape_flux.json
    python3 -B verify_cap.py --recenter 64 ../physical-entropy91/shape_flux.json

只需 Python 3.12 标准库，以及原行生成器 spectra.py。各次复算都重新构造全部行并核验权重符号。
可选搜索入口为 cap.py 的 search 命令。该步使用 SciPy 和同轮的 cut_search.py，
结果随浮点版本和停止状态而变。只要给定权重，复算不依赖这两项。


本轮搜索使用

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B cap.py search /tmp/shape-candidate.json 6 5/4 144

最后一次浮点优化超时，保留已生成的候选向量。
最终 [cap.json](cap.json) 把展开中心提高到 576，除此之外保持这份候选向量。
复核结果为 898 行，731 个等式，560 个非零权，其中 40 个新支撑线。
有限次数共 9286023 个，计入全部尾代价后
\(c>0.043337915716,\ \epsilon<0.000063348611\)，
最终压力系数严格大于 \(0.782453869421\)。

旧版文件摘要如下，均为 SHA-256。
* spectra.py　b0aaa0062f47e6590b330d202edd22d71af0ff39b4934253c1340ec98068c2f0
* verify_shapes.py　85cd7d624bb0039497e64ed4c24f38e3f5679690532b636dd1fcc20b18b0d737
* shape_flux.json　642c2dc1903bdf8018966c5032e7150b0a9ed8f6c330cd5541d2ec333b0e7810
