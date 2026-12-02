# 阶段二十五　把每一物理层的误差传到整段时间

在连续真空固定 \(k>0,\ell>0,\ t_n=t_0+n\ell\)，取 \(g_n=G(t_n,k)\)。这个由 \(T_{00}\) 和 \(\Theta\) 构成的混合关联有正谱表示，比普通迹关联多一个 \(1/s\) 权重。给定候选质量平方 \(\delta>0\)，定义真正需要证明的局部时间不等式
\[
 L_\lambda g_n:=g_{n-1}-2\cosh(\lambda)g_n+g_{n+1}\ \ge0,\qquad
 \lambda=\ell\sqrt{k^2+\delta}.
\]
对单一谱项，左侧乘子是 \(2[\cosh(\ell\omega)-\cosh(\lambda)]\)。若迹谱在 \(s<\delta\) 为零，从第一层起处处成立。反向上，\((g_{n-1}+g_{n+1})/(2g_n)\) 是 \(\cosh(\ell\omega)\) 在正时间倾斜谱测度下的均值，单调趋向 \(\cosh(\ell\sqrt{k^2+s_*})\)。如有 \(s<\delta\) 的正谱权，则所有充分晚的层都违反上式。这就是通常周期核或指数核的双曲余弦有效能量判据，用在由守恒律放大了低质量权重的场上。[谱投影来源](https://arxiv.org/pdf/2012.08538#page=22) · [离散时间差分的谱分析](https://arxiv.org/abs/1907.09926) · [连续见证中已识别的迹场](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L84)

这一检验在 \(\delta=0\) 由相对论谱条件自动通过。守恒还提供更强的阈值边界控制。由 \(w_j(k\ell)\ge e^{(j-1)k\ell}\)、阶段二十的正和界，并将两次求和卷积，得
\[
 \ell^4\sum_{j\ge2}(j-1)e^{(j-2)k\ell} C_{\Theta\Theta}(t+j\ell,k)
 \le \frac{9\,C_{00,00}(t,k)}{k^4\gamma^2},\qquad
 \gamma=\frac{\sinh(k\ell)}{k\ell}.
\]
它对所有时间层、任意固定物理厚度成立，右侧为连续理论的有限正时间关联。正的运动学率 \(k\) 随动量趋零而趋零。质量间隙要求为它赢得 \(\delta>0\) 的裕量。[物理层核的完整推导](ward.md)

## 有格点残差时的严格比较

对 \(1\le n<N\)，允许 \(L_\lambda g_n\ge-\varepsilon_n\)，\(\varepsilon_n\ge0\)。离散 Dirichlet 逆为正，给出
\[
 g_n\le
 \frac{\sinh[(N-n)\lambda]}{\sinh(N\lambda)}g_0+
 \frac{\sinh(n\lambda)}{\sinh(N\lambda)}g_N+
 \sum_{j=1}^{N-1}
 \frac{\sinh(\lambda\min(n,j))\sinh(\lambda[N-\max(n,j)])}
      {\sinh\lambda\ \sinh(N\lambda)}\,\varepsilon_j .
\]
在对角位置代入三项递推，跳跃恰为一；其余位置满足齐次方程。对常数测试向量作比较，逆矩阵的每行和不大于 \(1/[2(\cosh\lambda-1)]\)，与层数 \(N\) 无关。这给出有限块的确定性误差传播。对固定 \(N\) 的每个残差在实际重整化单位下随规定的两次极限消失，就可先取极限恢复零误差不等式，随后沿 \(N\to\infty\)。正谱使 \(g_N\) 有界，因而 \(g_n\le g_0e^{-n\lambda}\)。若只在固定切断下有一个不消失的常数误差，这个公式给的是加性误差底，无法推出严格谱空窗。[离散 Green 核](layer_residual.py) · [独立直接求逆检查](../test_physical.py)

需控制的实际 Wilson 输入可以更具体地写为每个固定物理波包、每个固定 \(n,N\) 下，经重整化的正部 \([-L_\lambda g_{n,a,L}]_+\) 在取规定极限后为零，其中 \(\delta>0\) 对所有 \(n,N\) 相同。若用非零宽度的动量波包，作用 \(2\cosh(\ell\sqrt{k^2+\delta})\) 时应按动量分量逐个加权。其平方根可吸收到光滑空间测试中。另一种做法是令波包变窄，先在固定 \(n,N\) 下取包宽极限，再使用上面的定动量比较。阶段二十二的零动量配对和阶段二十四的色散修正给出可分别检验的误差来源。尚无非微扰估计迫使这个正部在 \(\delta>0\) 时消失。

## 可解谱中能提前多少层发现反例

取阶段二十的无质量连续谱 \(d\rho=s^2ds,\ t_0=k=1,\ell=1/2\)。用正区间算术逐层检验 \(L_\lambda g_n/g_n\)，在除去共同指数后只需计算指数、双曲余弦和有理式。下表是第一次严格为负的层号。此前各层的下端点均严格为正。

| 候选质量平方 \(\delta\) | 普通迹关联 \(C_{\Theta\Theta}\) | 经守恒加权的 \(G\) |
|---:|---:|---:|
| 1 | 15 | 10 |
| 1/4 | 52 | 34 |
| 1/16 | 196 | 130 |

在这个可解例子中，混合算符约提前三分之一的时间步发现同一个无隙反例。它为优先测量混合关联提供了定量理由。对真正的杨–米尔斯族，仍需要来自非线性 Wilson 动力学的正裕量，或对上述未知正部的上界。下一项面向动力学的检验是以多个独立正时间探针投影零动量守恒方向，再在真实等边体积的固定物理窗口中控制混合核的逐层残差。[区间算术的复算程序](layer_residual.py)

~~~bash
python3 -B -m scalar.layer_residual
python3 -B -m unittest discover -q
~~~
