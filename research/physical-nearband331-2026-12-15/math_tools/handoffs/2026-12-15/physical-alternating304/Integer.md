# 无限格时钟的整数包围

本页独立于 [paths.py](paths.py) 的浮点积分。沿 [Width](Width.md) 记号，\(\delta_j=\Gamma(j,0)^2-\Gamma(j,1)^2\)。保留跨步项、只取对角及全常号的三个系数满足
\[
\begin{array}{c|cc}
 &\text{严格下端}&\text{严格上端}\\\hline
 4 D_*&.9470137424&.9470137446\\
 4\delta_0&.9810250771&.9810250776\\
 4 D_{\rm const}&1.0166126514&1.0166126535
\end{array}
\]
相邻换轴损失系数 \(2\int v(1-v)^2d\nu(v)>.008306379\)。这里只包围无限格二次型，未量化 \(\beta\) 有限时的传递余项。

设 \(\mathscr A\) 为四维最近邻邻接，\(\Delta=8-\mathscr A\)。取 Chebyshev 多项式
\[
 R(x)=\left(\frac{1-T_m(x)}{m^2(1-x)}\right)^3,\quad R(1)=1,\quad
 G_m=\frac{1-R(\mathscr A/8)}{\Delta}.
\]
两式在端点按多项式除法定义。\(0\le R\le1\) 因括号是 \(\sin^2(m\theta/2)/(m^2\sin^2(\theta/2))\)。用 \(G_m\) 代入 W2 得次数 \(n=3m-3\) 的近似 \(\widehat\Gamma\)。误差 Fourier 符号
\((q_0+q_1)R/\sum q_i\ge0\)，所以所有系数误差至多原点误差
\[
 \epsilon=\tfrac12 R(\mathscr A/8)_{00}.
\]
最后等式只用四轴对称和零频点零测。令 \(D=m^6 8^n\)。程序用整数加乘直接检查
\(D R(\mathscr A/8)+(8-\mathscr A)D G_m=D\) 的全系数，计算 \(\epsilon\) 和 \(\widehat\Gamma\) 只需数步行。平面 \(l\) 步到 \((i,j)\) 的条数为
\(\binom l{(l+i+j)/2}\binom l{(l+i-j)/2}\)，因为旋转坐标后独立选择两串正负号。越界和非整数取零。两个平面步行按二项系数交织。程序先消去最后两轴，面符号乘子在前两轴只需多乘 \(4-\mathscr A_{01}\)，再消去横轴，整套计算不建四维格。

对 \(j>0\) 以 \(\widehat\Gamma\) 的两平方差作 \(\widehat\delta_j\)，\(j>n\) 自动置零。
因 \(0\le|\Gamma(j,1)|\le a_j\)、\(\sum_{j>0}a_j=1/12\)，全正整数上
\[
 \sum_{j>0}|\delta_j-\widehat\delta_j|
 \le \epsilon(1/3+2n\epsilon).
\]
确实每个平方差误差至多 \(\epsilon(2|\Gamma|+\epsilon 1_{j\le n})\)，连 \(j>n\) 也成立。对 \(j=0\) 直接用精确的 \(1/2\) 配横偏一的近似，误差至多 \(\epsilon(1/6+\epsilon)\)。对换轴系数 \(2(\delta_1-2\delta_2+\delta_3)\) 取四倍正半轴误差即可。[moments.py](moments.py) 用 \(m=216\)，\(\epsilon<3.15\cdot10^{-10}\)，输出及最后的比较均为整数或有理。

[wide.py](wide.py) 则用 \(m=52\) 的有理多项式。从四维原有向边内积重新生成闭流表，另从两个同向面求和生成同轴表，逐项比对。异轴时余项也受控，因为完整面的误差符号为正半定，任一坐标面在原点的对角误差都是 \(\epsilon\)。由 Cauchy，每对面误差至多 \(\epsilon\)，其原系数和截断系数绝对值均不超过 \(1/2\)。故每个行列式误差至多 \(2 A_a A_b\epsilon\)，程序扩大到五倍乘积并同时付基准表，验证 80,232 张非退化及最优表中的非平凡下端，最优表直接跳过。异轴 Gram 另做 3,645 次有限多项式比较，未以多项式截断自动保反射正性为前提。