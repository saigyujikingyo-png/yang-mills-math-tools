# \(SU(N)\) 的半单常边与原格穿越费用

三条空间周期 \(4\le L_i\le L=\max L_i=h^{-o(1)}\)，\(V=\prod_i L_i\)，\(h=\beta^{-1/2}\)，\(\kappa=(h^2/V)^{1/3}\)。固定 \(N\ge2\) 和忠实酉表示。设其度量为 \(\alpha\) 倍的基本表示归一迹度量。\(E_r^{\rm fund}\) 是 \(SU(r)\) 在自身基本归一迹度量下的三矩阵慢基态，\(E_1^{\rm fund}=0\)。

[真实中心分裂 (S4)](SPLIT.md) 给出
\[
 -h\log(1-\lambda_\chi/\lambda_0)
 \le \min_{i:\chi_i\ne1}
 \left\{S_i-\kappa\alpha^{-1/3}
  \left(E_N^{\rm fund}-
       \left(\frac N{N-1}\right)^{1/3}E_{N-1}^{\rm fund}\right)T_i^*\right\}
              +O_*(h^{7/10}).
\]
\(S_i,T_i^*\) 是同格最短中心生成元的整轴作用和定时时长。\(O_*\) 允许 \(L,1+|\log h|\) 的固定多项式。此式下控真实分裂量。这里不证明反向界，也没有把中心扇区能量当作中性局域谱隙。

## 推导顺序

1. [QUARTIC](QUARTIC.md) 在全程固定的半单常边上使用四次势离散钉桥。其负对数乘 \(h\) 等于 \(nh\kappa E_{\mathfrak k}+O_*(h)\)。伸缩给出精确的增量总预算。
2. [CENTRALIZER](CENTRALIZER.md) 证明规变切向二次修正后，仍有一份正交于线性旋度的常值面交换子。其平方正是钉桥中的四次价。
3. [KERNEL](KERNEL.md) 在真实全边 Haar 积分中把半单钉桥和 [第 77 轮 Gaussian 桥](../small-bridge77/PIN.md) 合并。仅需对全链一次用 Jensen。首尾停驻直接容纳真实近井端点。
4. [SPLIT](SPLIT.md) 保留实际 Gauss 平均及 [第 72 轮真空一次项](../spatial-shape72/REDUCE.md)，由正核 Dirichlet 型收回角色首值。一般紧简单李代数的个别中心直路也给出 (S1)，本页的显式选轴以 \(SU(N)\) 为准。

## 两个独立比较

* [ORDER (D1)、(D6)](ORDER.md) 用部分径向换元和单面 Fourier 去偏置证明半轴下界。另对任意非零真子代数严格有 \(E_{\mathfrak k}/\dim\mathfrak k<E_{\mathfrak g}/\dim\mathfrak g\)，度量为限制内积。
* [OFFSET (O2)、(O5)–(O6)](OFFSET.md) 允许每张面有两份线性偏置和一份常偏置，并可保留外部正核的整个乘积范数。离散步在全空间使用。若同一面的偏置依赖第三份慢变量，这个比较不直接适用。

## 冷复算

在此目录运行

~~~bash
python3 -B check.py
~~~

需要 Python 3 与 NumPy。复算内容包括有理指数、四次钉桥换元及增量恒等式、55 组精确径向调和与迹公式、复 Hermitian 块行列式的环境二阶导数、有限 Fourier 模型的逐坐标去偏置，以及 \(4^3\) 边表上 \(SU(3),SU(4)\) 的真实面二阶余项和剪切后三次衰减。有限模型和数值点只交叉核验公式，统一渐近结论由正文的估计证明。

