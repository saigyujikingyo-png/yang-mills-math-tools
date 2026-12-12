# 两个不可约分量的真实半径

在 [MOMENTS (18)](../small-numeric72/MOMENTS.md) 记号下，令 \(r=|X|\)。
\(h\) 作用于 \(SO(3)\) 左不变量。以 \(e_0,e_T\) 记基态和五重张量态能量。
在各自的右旋转等型空间，令 \(P_i\) 表相应能级的**整个**投影。
因 \(r^2\) 是右旋转标量，两个 \(P_i r^2P_i\) 均为纯量 \(m_i P_i\)。
下文不将整数试探波的半径等同于 \(m_i\)。

## 1　带权投影误差

让 \(w\) 是表中相应的单位试探向量。取张量时既可用任一单位分量，也可对五个分量作直和再归一。写
\[
 \mu=\langle w,hw\rangle,\qquad \sigma=\|(h-\mu)w\|,\qquad
 B=\begin{cases}6.38&i=0,\\6.4&i=T.\end{cases}
\]
[MOMENTS (16)–(18)](../small-numeric72/MOMENTS.md) 给出该旋转类型的最低值是所求的 \(e_i\)，其余谱至少为 \(B\)。对 \(v=(1-P_i)w\)，取
\[
 a\ge\sigma/(B-\mu),\quad a<1,\qquad b=\sigma+\mu a .
\]
于是
\(\|v\|\le a,\ \|hv\|\le b,\ 0\le\mu-e_i\le \sigma^2/(B-\mu)\)。

有便于使用的型下界 \(h\ge r\)。事实上
\(4h=\sum_{i\ne j}(-\Delta_{X_j}+|X_i\times X_j|^2)\)。
每项先固定 \(X_i\)，在 \(X_j\) 的垂直平面上为二维振子，底为 \(2|X_i|\)，其余动能非负。求和给 \(h\ge\sum_i|X_i|\)。
取 \(\phi=(1+r)^{1/2}\)，则
\[
 \begin{split}
 \|rv\|^2
 &\le\langle\phi v,h\phi v\rangle\\
 &=\operatorname{Re}\langle (1+r)v,hv\rangle+
                   \tfrac12\||\nabla\phi|v\|^2
 \le(\|rv\|+a)b+a^2/8.
 \end{split}                                                      \tag{17}
\]
此处 \(v\) 为 Schwartz 函数，见 [REDUCE §2](REDUCE.md)。权在原点取弱导数即可。令 \(X_*\) 为 \(X^2=b(X+a)+a^2/8\) 的非负根或其上端。

## 2　再消去一项线性误差

令 \(\bar m=\langle w,r^2w\rangle\)，选任意同类型的原算子定义域向量 \(T\)。算出
\[
 \epsilon=\|(r^2-\bar m)w-(h-\mu)T\|,\quad
 c=\operatorname{Re}\langle(h-\mu)w,T\rangle,\quad
 d=a\epsilon+\sigma^2\|T\|/(B-\mu).
\]
由 \(v=w-P_iw\)，
\[
 \left|\operatorname{Re}\langle v,(r^2-\bar m)w\rangle-c\right|\le d .
\]
所以 \(0\le k=\|v\|^2\le a^2\) 时，
\[
 \bar m+\frac{-2c-2d-\bar m k}{1-k}\ \le m_i\le\
 \bar m+\frac{-2c+2d+X_*^2-\bar m k}{1-k}.                         \tag{18}
\]
两边均只需在 \(k=0,a^2\) 比较。这里从正交分解得到的是 \(1-k\)，未把误差改成一个归一新波的长度。

[radial.py](radial.py) 读取 [整数主波](../small-numeric72/vectors.txt) 和 [整数辅助波](duals.txt)，使用相同的 \(Y=\sqrt{7/2}\,X\) 及同一主波范数作分母。向量 \(T\) 的选取是有限基里近似解
\((h-\mu+ww^*)T=(r^2-\bar m)w\)，用整数缩放消元提议。复算只代入 (17)–(18)，不使用提议解的精度假设。可用单独的临时副本执行 `python3 -B radial.py --generate` 重作提议。

## 3　严格区间

\[
\begin{array}{c|r|r}
 &\text{严格下端}&\text{严格上端}\\\hline
 m_0&3.9014424743&3.9014424773\\
 m_T&5.9893126081&5.9893151525\\
 m_T-m_0&2.0878701308&2.0878726782
\end{array}                                                        \tag{19}
\]
差的端点取自未舍入的有理数。所有根式按整数平方根向外，比较用有理数。[PHYSICAL](PHYSICAL.md) 中的间隙修正用 (19) 以及立方形状常数。

