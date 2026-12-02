# 原四维热圆中第一个完整时间段的绝对损失

对固定短移位 \(r=1\)，在任意 \(N\ge4\) 的四维周期 \(SU(2)\) Wilson 时间圆上，既可证明首段的相对损失 \(1-H_2/H_1\) 为正，也可在原正配分的单位中给 \((H_1-H_2)/W\) 写出严格下界。这个下界使用一个规范不变基本面和数条互不共面的活动链接。磁作用的局部代价只按裸耦合的幂变坏；主要损失来自对整张空间片电核取上下界。

## 用一个基本面检验真实平移核

空间边数为 \(E_s=3L^3\)，各物理磁半权为 \(M\)，置 \(m=M^2,\ \mu=m\,d\sigma/Z_m\)。去掉电权的共同常数，令 \({\cal E}\) 为两端之间 Gauss 积分后的电算子，核记为 \(e(x,y)\)，\(\ell\le e(x,y)\le u\)，\(\rho=\ell/u\)。\({\cal E}\) 对称、半正定，且每行的 Haar 积分为 \(Q=A(\beta)^{E_s}\)，其中 \(A(\beta)=2I_1(\beta)/\beta\)。完整一步 \(T=M{\cal E}M\)。取相同格数的 \(x,y\) 方向平移，阶为 \(d\ge2\)，设 \(A_\pm=(I\pm U_x)^2(I\pm U_y)/8\)。正臂与有符号臂在第一步的核分别为 \(M(x)M(z)e_\pm(x,z)\)，其中 \(e_\pm\) 是 \({\cal E}A_\pm\) 的核。同一圆上的 \(W=\langle S_2,T^{N-4}S_2\rangle\) 采用相同标签归一。[实际 Wilson 热圆和正配分](mixed_odd_sign_transfer.md) · [原 Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87)

取一张 \(xz\) 空间基本面的实半迹 \(f\)，\(F=A_-f\)。两者绝对值均不超过 1。每一平移后的基本面都是 \({\cal E}\) 在本征值 \(Q\lambda^4\) 下的本征函数，\(\lambda=I_2(\beta)/I_1(\beta)\)。令
\[
 v(z)=\int m(y)|e_-(y,z)|\,dy,\qquad
 w(z)=\int m(y)e_+(y,z)\,dy\le u Z_m .
\]
有符号的检验积分满足
\[
 \begin{split}
 I&=\iint m(y)m(z) F(y)e_-(y,z) f(z)\,dy\,dz
   =\langle mF,{\cal E}mF\rangle\\
  &\ge Q\lambda^4 Z_m^2\,\mu(F^2)^2/\|F\|_\sigma^2 .
 \end{split}                                                          \tag{1}
\]
等号使用 \(A_-\) 与磁权交换；不等式是把正电算子投影到 \(F\) 所在方向上。另一方面，\(\mu(v^2)^{1/2}\ge I/Z_m\)。令 \(a=T|D_1|\)。对每个 \(x,z\) 有 \(a(x,z)\ge\ell M(x)M(z)v(z)\)，而 \(S_2(x,z)\le u M(x)M(z)w(z)\)。分别给 \(H_1=\langle a,T^{N-4}a\rangle\) 及 \(W\) 作界，中间正核的共同因子 \(\langle M,T^{N-4}M\rangle\) 消去。结果是
\[
       H_1/W\ge (\ell Q/u^2)^2\,\lambda^8\,
                    \frac{\mu(F^2)^4}{\|F\|_\sigma^4}.                \tag{2}
\]

## 固定其余空间链接后的磁涨落

记 \(F=\sum_i a_i f_i\)，将平移重合的面合并。不同面即便共用某些链接，也至少有一条独有的 Haar 边，故 Haar 下交叉二阶矩为零；单面二阶矩为 \(1/4\)。于是 \(\|F\|_\sigma^2=\sum_i a_i^2/4\)，在 \(d=2\) 时为 \(1/16\)，在 \(d\ge3\) 时为 \(3/64\)。

这些面分处两个 \(y\) 坐标。对第一层的每张面选其下侧 \(x\) 边，对第二层选其上侧 \(x\) 边。任何空间基本面至多含一条被选边：在同一层里它们的起始 \(x\) 不同；若起始 \(x\) 相同而来自不同层，它们在 \(y,z\) 上都不同。即使 \(L=2\)，正向的周期边仍各自独立。给定所有其余边，选中链接在磁律 \(\mu\) 下独立。每项 \(f_i=t_i\cdot X_i\)，其中单位四元系数 \(t_i\) 已固定，\(X_i\) 有 \(S^3\) 上 von Mises–Fisher 密度，浓度 \(\kappa_i\le4\beta\)，因为一条空间边只接触四张磁面。

写 \(a(z)=I_2(z)/I_1(z)\)。在浓度 \(\kappa\) 下，四分量协方差的平行本征值为 \(a'(\kappa)\)，三个横向本征值为 \(a(\kappa)/\kappa\)；在零处均为 \(1/4\)。定义
\[
      c_\beta=\min_{0\le\kappa\le4\beta}
                    \min\{a'(\kappa),a(\kappa)/\kappa\}>0 .
\]
这个最小值精确等于 \(a'(4\beta)\)。由 Bessel 递推，\(a'=1-a^2-3a/x\)，且 \(a=x/4-x^3/96+O(x^5)\)。若 \(a''\) 从负侧第一次到达零，在该点 \(a'=3a/[x(2xa+3)]<a/x\)，于是 \(a'''=-2(a')^2+6(a'-a/x)/x^2<0\)，与第一次到零矛盾。故 \(a'\) 递减且 \(a(x)/x\ge a'(x)\)。四元数条件方差给 \(\mu(F^2)\ge c_\beta\sum_i a_i^2=4c_\beta\|F\|_\sigma^2\)。大 \(\kappa\) 时 \(a'(\kappa)\sim3/(2\kappa^2)\)，故该磁代价 \(c_\beta\) 在弱裸耦合下为 \(\beta^{-2}\) 阶。[Bessel 函数的大参数展开](https://dlmf.nist.gov/10.40) · [回路的四元数电本征值](mixed_odd_heat_boundary.md)

由全轨道电核比较 \(H_2/H_1\le[(1-\rho)/(1+\rho)]^2\)，得
\[
 \boxed{\displaystyle
 \frac{H_1-H_2}{W}\ \ge\
 \frac{4\rho}{(1+\rho)^2}
 \left(\frac{\ell Q}{u^2}\right)^2\lambda^8 c_\beta^4
 \begin{cases}
    1,&d=2,\\[2pt]9/16,&d\ge3 .
 \end{cases}}                                                        \tag{3}
\]
这个确定性不等式对每个 \(N\ge4\) 成立，右侧与时间步数无关。核界 \(\ell,u\) 取自生成树与按空间直线的 Jensen 比较。下表小数为使用精确表达式 \(c_\beta=a'(4\beta)\) 时的对数数值评估。[电核的体积代价和逐层相对界](mixed_odd_paired_blocks.md) · [计算程序](mixed_odd_absolute_floor.py) · [分项值](mixed_odd_absolute_floor.json)

| 空间格、移位、裸耦合 | 解析下界的 \(\log_{10}\)，取近似值 | 用有理数证得的严格下端 |
|---|---:|---:|
| \(2^3,\ 1,\ \beta=2.299188\) | \(-65.09\) | \(8\times10^{-66}\) |
| \(5^3,\ 1,\ \beta=2.299188\) | \(-751.81\) | \(10^{-752}\) |
| \(6^3,\ 2,\ \beta=2.510363\) | \(-1436.10\) | \(10^{-1437}\) |

另以有理数从头计算最后一列，并在 \(2^3,\beta=2.510363\) 证得 \(8\times10^{-73}\)。程序用正项级数 \(A(x)=\sum_{j\ge0}(x^2/4)^j/[j!(j+1)!]\) 及其导数，在第 40 项后用几何级数控制余项。端点均向外取整，最后直接比较两个有理数。按同样方法处理电核下界中的实指数。[有理数证书](mixed_odd_absolute_certificate.py)

(3) 的两个绝对振幅位于第 1、2 张普通片。同一五格盒上用路径数据得到的 12.06% 工作下端，度量的是从第 1 片一直到圆心的相对损失。它们控制的时段与归一不同。对连续理论，仍需要将整片最坏电核比值换成按真实热圆端点加权的失配或零面流，并让固定物理厚度上的平均估计在取极限时保持为正。[五格实测时段](mixed_odd_cross_witness.md) · [逐物理时间段的判据](mixed_odd_paired_blocks.md)
