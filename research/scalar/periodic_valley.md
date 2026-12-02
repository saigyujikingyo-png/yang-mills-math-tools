# 周期 Wilson 盒中平坦 Cartan 背景的横向零点能

取三维周期空间，每边 \(L\ge2\) 格，格距 \(a_s=a_t=a\)，离散时间向两端无限延伸。沿相互对易的常值空间背景，令 \(C_i\) 是第 \(i\) 个绕盒 holonomy 的伴随转角。带电横向 Wilson **二次转移**相对于中心背景的零点能差记作 \(V_L(C)\)，能量以一个格点时间步为单位。设 \(d(C)=\operatorname{dist}(C,2\pi\mathbb Z^3)\)。存在与 \(L,C\) 无关的 \(0<c<A<\infty\)，使
\[
 c\,d(C)\le L V_L(C)\le A\,d(C),\qquad
 L V_L(C)=2d(C)+O(d(C)^2)\quad(d(C)\to0).
 \tag{1}
\]
两个式子的常数对 \(L\) 一致。把要留给九个零动量变量的带电软频率扣除后，中心尖点消失。其余模式的二次系数在 \(L=2\) 为正，在每个整数 \(L\ge3\) 都严格为负。以物理能量计，离中心固定角距的全剖面代价在 \(1/(aL)\) 量级。这些结论涉及固定平坦背景下的 高斯行列式。完整 Wilson 转移在背景间的动力学及无限体积谱隙还需另行研究。

## 离散时间频率和计数

采用 \(\beta\sum_p(1-\tfrac12\operatorname{ReTr}U_p)\)，\(\beta=4/g_0^2\)，每个无向面计一次。取 \(U_i^{(0)}=\exp(i C_i\sigma_3/(2L))\)、\(U_0^{(0)}=1\)，则空间 holonomy 是 \(\exp(i C_i\sigma_3/2)\)。严格周期的 \(SU(2)\) 规范变换可把 \(C_i\) 移动 \(4\pi\)。移动 \(2\pi\) 改变相应的基本表示中心符号。伴随 Hessian 具有 \(2\pi\) 周期，因此覆盖八个中心邻域。Pierre van Baal 的论文直接从有限四维周期 Wilson 作用取 \(N_0\to\infty\)，保留一个离散时间步。其第 399 页式 (7)–(9)、(11) 分别给出离散频率、全谷势、尺度极限和剔除空间零模后的势。原刊版面中式 (9) 的右边为正，式 (7) 的“a sinh”表示反双曲正弦。[原刊第 398–399 页](https://lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/PLB224_397.pdf#page=3) · [作者的勘误清单，第 31 条](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/errata.html) · [十月提交中的 Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L33)

把两个带电实颜色写成一个复向量。其空间协变差分符号为 \(d_i=e^{ip_i}-1\)，\(p_i=(2\pi n_i+C_i)/L\)。背景曲率为零，磁二次型为 \(\sum_{i<j}|d_i A_j-d_j A_i|^2\)。在 \(\sum_i\bar d_i A_i=0\) 上其特征值是 \(q(p)=\sum_i|d_i|^2=4\sum_i\sin^2(p_i/2)\)。线性 Gauss 约束除去纵向。一个实横向分量吸收公因子后的时间核为
\[
 (2\pi)^{-1/2}
 \exp\!\left[-(x-y)^2/2-q(x^2+y^2)/4\right].
\]
若 \(q>0\)，令 \(f(q)=\operatorname{arcosh}(1+q/2)=2\operatorname{arsinh}(\sqrt q/2)\)。直接积分，基态 \(\exp[-(\sinh f)x^2/2]\) 的转移本征值为 \(e^{-f/2}\)。每个动量含两个复横向分量，零点能合计 \(2f(q)\)。把共轭负电荷再次求和会重复计数。中性颜色的频率与 \(C\) 无关。碰到 \(q=0\) 时按连续极限取零点能零，零频自由坐标需单独处理。精确的背景差为
\[
 V_L(C)=2\sum_{n\in(\mathbb Z/L)^3}
 \left[f\!\left(q((2\pi n+C)/L)\right)-f\!\left(q(2\pi n/L)\right)\right].
 \tag{2}
\]

## 正绕线系数与全角下界

设 \(p_t(j)=e^{-2t}I_{|j|}(2t)\) 为一维格点热核。由 \(f'(s)=[s(s+4)]^{-1/2}=\int_0^\infty e^{-st}p_t(0)\,dt\)，积分得到 \(f(s)=\int_0^\infty(1-e^{-st})p_t(0)\,dt/t\)。对于 \(r\in\mathbb Z^3\setminus\{0\}\)，\(f(q(p))\) 的 Fourier 系数为 \(-b(r)\)，其中
\[
 b(r)=\int_0^\infty p_t(0)\prod_{i=1}^3p_t(r_i)\,\frac{dt}{t}>0,\qquad
 V_L(C)=2L^3\sum_{w\ne0} b(Lw)(1-\cos(w\cdot C)).
 \tag{3}
\]
前式可先截断热时间再取极限，后式由格点动量求和筛出 \(L\mathbb Z^3\) 频率。下面的 \(O(|r|^{-4})\) 界保证 Fourier 级数绝对一致收敛。

选择 \(|r_j|=m=\|r\|_\infty\)，令 \(r'=(0,r_i,r_k)\) 收集欧氏时间频率的对偶零坐标和另两空间坐标。时间积分有
\[
 f(s)=\int_{-\pi}^{\pi}\log(s+2-2\cos u)\,\frac{du}{2\pi}.
\]
在这个四维对数中先取第 \(j\) 个空间变量的第 \(m\) 个 Fourier 系数。利用 \(2\cosh F-2\cos u=e^F|1-e^{-F+iu}|^2\)，得另一个精确表示
\[
 b(r)=\frac1m\int_{[-\pi,\pi]^3} e^{-m f(q(p))}\cos(r'\cdot p)\,\frac{d^3p}{(2\pi)^3}.
 \tag{4}
\]
当 \(r=Le_j\) 时余弦恒为一，\(f(q(p))\le |p|\)。只积 \(|p|\le\pi\) 的球，得
\[
 b(Le_j)\ge
 \frac{1-e^{-\pi L}(1+\pi L+(\pi L)^2/2)}{\pi^2L^4},\qquad
 L V_L(C)\ge
 \frac{4[1-e^{-2\pi}(1+2\pi+2\pi^2)]}{\pi^2}
       \sum_i(1-\cos C_i).
 \tag{5}
\]
后一裸系数为 \(0.38483294\ldots\)。其余绕线项都非负，所以中心是全剖面的唯一极小点，按伴随角的周期识别。

## 有限格距误差与中心尖点

取 \(c_0=2\operatorname{arsinh}(\sqrt3)/(\pi\sqrt3)\)。在 \([-\pi,\pi]^3\) 上，\(c_0|p|\le f(q(p))\le |p|\) 且 \(0\le |p|-f(q(p))\le |p|^3/12\)。后一式分别对 \(2\sin(p_i/2)\) 和 \(2\operatorname{arsinh}(\sqrt q/2)\) 使用三次余项。将 (4) 和全空间的 \(e^{-m|p|}\) Fourier 积分比较，后者除以 \(m\) 后等于 \(1/(\pi^2|r|^4)\)。立方内被积指数的差至多 \(m|p|^3e^{-mc_0|p|}/12\)，立方外用 \(1\le |p|^2/\pi^2\)。径向积分给
\[
 \left|b(r)-\frac1{\pi^2|r|^4}\right|\le\frac B{\|r\|_\infty^6},\qquad
 B=\frac5{\pi^2c_0^6}+\frac{12}{\pi^4}<40.
 \tag{6}
\]
记 \(F(C)=(2/\pi^2)\sum_{w\ne0}(1-\cos(w\cdot C))/|w|^4\)，与原刊式 (9) 的 \(4\sin^2(w\cdot C/2)\) 一致。将角选入 \([-\pi,\pi]^3\)，用 \(1-\cos x\le x^2/2\) 和立方反射得到
\[
 |L V_L(C)-F(C)|\le\frac{BS}{L^2}|C|^2,\qquad
 S=\sum_{w\ne0}\frac{w_1^2}{\|w\|_\infty^6}
   =\frac{40\zeta(2)+14\zeta(4)}3<27.
 \tag{7}
\]
这里第 \(m\) 个立方壳上的 \(\sum w_1^2\) 为 \((40m^4+14m^2)/3\)。在中心邻域，分布意义下 \(\Delta^2F=2/\pi^2-16\pi\delta_0\)。因 \(\Delta^2(2|C|)=-16\pi\delta_0\)，椭圆正则性和立方对称给 \(F(C)=2|C|+\gamma_\infty |C|^2+O(|C|^4)\)。这与 (7) 给出 (1) 的一致中心渐近。离中心时 (5) 给下界，(7) 及 \(F\) 的有界性给上界，因而线性距离的两侧估计覆盖整个角环面。

## 单独保留九个零动量变量

在所选中心邻域，同步重编号使最软的带电动量为 \(n=0\)。邻近中心可以用同一编号，跨越相邻中心须作中心变换并重编号。在 \(|C_i|\le\pi\) 时，每个 \(n\ne0\) 至少有一个分量的折回角不小于 \(\pi/L\)，故相应频率至少为 \(2\operatorname{arsinh}(\sin(\pi/(2L)))\)。留给九个常值变量的软分量有精确零点能 \(V_{\rm soft}=2 f(q(C/L))\)。对应于仅积去非零空间动量的硬模能差为
\[
 H_L(C)=V_L(C)-2 f(q(C/L)),\qquad
 L H_L(C)=F(C)-2|C|+O(|C|^2/L^2).
 \tag{8}
\]
式 (8) 的误差对整个所选角立方一致，因为 \(0\le2|C|-2L f(q(C/L))\le |C|^3/(6L^2)\)。在原点，\(H_L\) 是有限个解析频率的偶和。特别地 \(L H_L(C)=\gamma_L |C|^2+O_L(|C|^4)\)，且 (7) 给出 \(|\gamma_L-\gamma_\infty|\le BS/L^2\)。中心尖点的全部线性系数已经进入软模。

连续二次系数可独立求出。置 \(G(C)=\sum_{w\ne0}\cos(w\cdot C)/|w|^2\)，用热核正则化的分布意义理解，则 \(\Delta F=2G/\pi^2\)，且 \(6\gamma_\infty=(2/\pi^2)\lim_{C\to0}[G(C)-2\pi^2/|C|]\)。在热积分 \(\int_0^\infty[\sum_w e^{-t|w|^2+iw\cdot C}-1]dt\) 于 \(t=\pi\) 分开，小 \(t\) 作 Poisson 求和。中心镜像给 \(2\pi^2/|C|\)，截掉的中心长时尾及常数分别给 \(-2\pi,-\pi\)。得到
\[
 \gamma_\infty=\frac1{3\pi^2}
 \left[-3\pi+\sum_{w\ne0}\left(
 \frac{\pi\,\operatorname{erfc}(\sqrt\pi|w|)}{|w|}
 +\frac{e^{-\pi |w|^2}}{|w|^2}\right)\right]
 =-0.301046612588\ldots .
 \tag{9}
\]
这重现 van Baal 表 1 的 \(\gamma_1\)。用 \(\operatorname{erfc}(x)\le e^{-x^2}/(\sqrt\pi x)\) 和 \(\sum_{k\in\mathbb Z}e^{-\pi k^2}\le(1+e^{-\pi})/(1-e^{-\pi})\) 得 \(\gamma_\infty<-0.29830\)。在式 (9) 只取 \(\|w\|_\infty\le4\)，解析截断尾小于 \(1.4\times10^{-34}\)。[原刊第 400 页的连续系数](https://lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/PLB224_397.pdf#page=4)

对每个 \(L\ge75\)，有 \(\gamma_L<-0.1\)，由 \(BS<1080\) 和 (7)、(9) 立即得到。其余盒可直接从原有限和作带舍入界的检查。写 \(s_i=4\sin^2(\pi n_i/L),\,s=\sum s_i,\,h=s(s+4)\)，对 \(n\ne0\) 有
\[
 \gamma_L=\frac1{3L}\sum_{n\ne0}\Delta_p f(q(p))\big|_{p=2\pi n/L}
 =\frac1{3L}\sum_{n\ne0}
 \frac{(6-s)h-(s+2)(4s-\sum_i s_i^2)}{h^{3/2}} .
 \tag{10}
\]
例如 \(L=3\) 沿坐标轴逐项整理已有闭式
\[
 \gamma_3=\frac13\left[\frac{32}{7\sqrt{21}}-\frac{16}{5\sqrt{60}}-\frac{400}{39\sqrt{117}}\right]<-0.12 .
\]
只需代入 \(\sqrt{21}>4.58,\ \sqrt{60}<7.75,\ \sqrt{117}<10.82\) 即得严格不等式。

按立方对称整理后，用 25 位有向区间算术逐盒验证 \(3\le L\le74\)，72 个上端均小于 \(-0.1\)，最大值出现在 \(L=3\)，约为 \(-0.1212520630\)。\(L=2\) 则恰有 \(\gamma_2=1/(4\sqrt2)-1/(4\sqrt6)-1/(8\sqrt3)=+0.0025458390\ldots\)。这个例外也有 \(2H_2(\pi,0,0)<-1\)，可从八项频率和作区间核验。因此删去软模的有效势不能单独充当正的中心屏障。[区间核验和独立时间行列式](periodic_valley.py)

| \(L\) | \(L V_L(\pi,0,0)\) | \(L V_{\rm soft}(\pi,0,0)\) | \(L H_L(\pi,0,0)\) |
|---:|---:|---:|---:|
| 2 | 4.175957 | 5.267832 | −1.091875 |
| 4 | 3.543270 | 5.982555 | −2.439285 |
| 8 | 3.266766 | 6.203953 | −2.937186 |
| 16 | 3.223186 | 6.263096 | −3.039910 |

表中全能差还用一个独立表达式复核。固定横向动量与时间频率 \(u\)，在轴向行列式里精确积掉全部 \(L\) 个格点动量。对 \(C=(c,0,0)\) 其对数比为 \(\log[1+(1-\cos c)/(\cosh(L f(q_\perp))-1)]\)，其中 \(q_\perp=4[\sin^2(u/2)+\sin^2(\pi n_2/L)+\sin^2(\pi n_3/L)]\)。求 \(n_2,n_3\) 和，取 \(2\,du/(2\pi)\) 积分，与 (2) 在表中四盒均相合。

## 与单格点四次振子的对接

将常值链接暂写成 \(U_i=\exp(i\,\boldsymbol C_i\cdot\sigma/(2L))\)。直接展开空间常值限制的 Wilson 作用，每时间步的首项为 \((\beta L/8)\sum_i|\Delta_t\boldsymbol C_i|^2+(\beta/(8L))\sum_{i<j}|\boldsymbol C_i\times\boldsymbol C_j|^2\)。在这个树级约化中取 \(\boldsymbol C_i=2\beta^{-1/3}X_i\)，对应能标为 \(\beta^{-1/3}/L\)，无量纲振子为 \(-\Delta_X/2+2\sum_{i<j}|X_i\times X_j|^2\)，与一格点结果使用相同的四元数归一化。在这一级软角范围，Cartan 切线上由 (8) 得到的硬模差仅为 \(O(\beta^{-2/3}/L)\)。直接把未扣除的 \(V_L\) 再加入九变量算子，会把同一组带电软自由度算两遍。将这项尺度比较提升到完整周期盒的低谱，需要控制偏离平坦背景的相互作用、随背景变化的模空间以及误差对 \(L,\beta\) 的依赖。[一格点完整理论的谱结论](periodic_zero_limit.md) · [原论文的非绝热近似讨论](https://lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/PLB224_397.pdf#page=1)

~~~bash
python3 -B scalar/periodic_valley.py
~~~
