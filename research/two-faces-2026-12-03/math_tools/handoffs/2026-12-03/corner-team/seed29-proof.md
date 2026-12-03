# 第 29 轮证明　整线捕获在原时间表上的成本

固定[原 Wilson 真空次序](../diagonal-table/WILSON.md)，四维各向同性纯 SU(2)，每个有限 \(\beta\ge2\) 先取时间真空，三个偶空间周期扩盒后取任一局域聚点。本文三组结果分别用不同的量词。

* 同一 \(v_h\) 的全时间表，只用两条参考时间协方差，就能将整条 x 线自由改选的响应换算成向前损失。式 (3) 无条件，式 (4) 的常数只随参考比的对数增长。
* 空间词只用 n 个位置时，式 (6) 无需参考比。时间步 b 取对数阶即可控制成本，位置可以任意远，时间表长不限。
* 如果每个时刻的 x 模板也可任意选，存在固定成本的充要条件是单个零动量易感率有限。无质量自由格例把这个条件与第一项严格分开。

## 1　同一时间多项式的两个参考方向

沿用[磁面和整线输入 §2、6](seed27-explore.md)。F 是 yz 面半迹 B 或 \(B+T_{12}(B)/44\)，已减去平移不变域条件均值。P 为普通时间正转移，U 为沿 x 的片平移。记 \(\mathcal L\) 为 F 的全部 x 平移的闭线性包，\(\Pi\) 为到它的正交投影。记 \(\mu_\xi(ds)\,d\xi/(2\pi)\) 为 F 的时间乘子 s 与 x 动量的正谱。用该稿全耦合常数 \(N,\gamma\)，令 \(D(\xi)=\int d\mu_\xi\)。所用输入为
\[
 \gamma/\beta^2\le D(\xi)\le N/\beta^2,\qquad
 (s^{-1}-s)d\mu_F(s,\mathbf p)\text{ 投到三动量后}\le (2N/\beta^2)d\mathbf p .
\]
动量均用归一 Haar。前一式的下端用私边一阶损失，后一式用每根边至多属于两张同向面。去零能后没有 \(s=1\) 原子，逆矩排除 \(s=0\)。[三维普通锥](../mirror-state/SPECTRUM.md)给
\[
 d=(1-s)/\sqrt{s}\ge\max(x,2r),\qquad
 x=|1-e^{i\xi}|,\quad r=\max(|p_y|,|p_z|)/\pi .
\]
令 \(b,h\ge1\) 为整数，\(D_b=1-P^b\)，置
\[
 R_h=\sum_{j=-h}^{h-1}U^j F,\quad v_h=(U-1)R_h,\quad
 g=f(P)R_h,\quad w=f(P)v_h .
\]
f 为任意有限时间表的复多项式，允许起点正、时距稀疏、系数相消。定义三个二次型
\[
 A_b=\langle w,D_b w\rangle,\quad B_b=\langle w,P^b D_b w\rangle,\quad
 T_b=\langle g,P^b D_b(1-P)^2g\rangle .
\]
均可由原场两组单源矩读出。令 \(m_j(Y)=\langle Y,P^jY\rangle\)，\(\nabla_i m_j=m_j-m_{j+i}\)。表元 \((i,j)\) 依次为
\(\nabla_b m_{i+j}(v_h),\ \nabla_b m_{i+j+b}(v_h),\ \nabla_b\nabla_1^2 m_{i+j+b}(R_h)\)。
常数由差分消掉。R 的矩用时距固定的 x 三角和 \(\sum_{|l|<2h}(2h-|l|)C(j,l)\)，没有整片条件预测。

## 2　用两维未定动量给交叉项付费

对任意 \(a>0\) 令
\[
 c(a)=\frac N{2\gamma}\left(\frac1{1+a}+\log(1+1/a)\right).
\]
有
\[
 \boxed{\ \|\Pi P^b w\|^2\le \frac{c(a)}b(B_b+aT_b).\ }                 \tag{1}
\]
证明中投影到整线等价于每个 \(\xi\) 取到常数的投影。因而以 \(R_h(\xi)=\sum_{j=-h}^{h-1}e^{ij\xi}\) 记乘子，左边是
\(\int |R_h(\xi)|^2 x^2|\int s^bf(s)d\mu_\xi|^2/D(\xi)\,d\xi/(2\pi)\)。
在内层 Cauchy 分出权 \(s^b(1-s^b)(x^2+a(1-s)^2)\) 给 f，其余所需上端是
\[
 \frac1{D(\xi)}\int\frac{s^b}{1-s^b}\frac{x^2}{x^2+a(1-s)^2}\,d\mu_\xi
 \le c(a)/b.                                                       \tag{2}
\]
确实 \(s^b/(1-s^b)\le s/[b(1-s)]\)。再除以磁面逆矩乘子后，去掉 \(1/b\) 的被积函数至多为
\[
 \frac{s}{1+s}\frac{x^2}{d^2(x^2+as d^2)}
 \le \frac{x^2}{d^2(x^2+a d^2)}.
\]
右侧随 d 递减。在 r 上用密度 \(2r\)，置 \(m=\max(x,2r)\)，得到
\[
 \int_0^1\frac{2r x^2}{m^2(x^2+a m^2)}dr
 =\frac14\left(\frac1{1+a}+\log\frac{1+a}{a+x^2/4}\right).
\]
这里 \(0<x\le2\) 已足够。乘 \(2N/\gamma\) 即得 (2)。此处 x 极小时仍然有限，原因是第二条参考方向保留了空间差在小动量的零点。

由 \(w=D_b w+P^b w\) 和 \(\|D_bw\|^2=A_b-B_b\)，对同一 f 有无条件界
\[
 \boxed{\quad \|\Pi w\|\le
  \sqrt{A_b-B_b}+\sqrt{c(a)(B_b+aT_b)/b}.\quad}                       \tag{3}
\]
令 \(K\) 为 \(T_b\preceq K B_b\) 的任一上端。可按一个方向、慢子空间或整表取，后两者必须保留交叉。取 \(a=1/K\)，对两个平方根再作二维 Cauchy，得到
\[
 \boxed{\quad
 \|\Pi w\|^2\le
 \left[1+\frac N{b\gamma}\left(\frac K{1+K}+\log(1+K)\right)\right] A_b .
 \quad}                                                            \tag{4}
\]
零值用极限。固定表非零 f 的 \(B_b>0\) 由[时间谱无限支撑](seed28-proof.md)和去零能保证。也可对 a 优化 \(c(a)(1+aK)\)。若实测空间表 L 的每列都在 \(\mathcal L\) 中，\(E=L^*W,\ J=L^*L,\ Wf=w\)，则 (4) 可将 \(E^*J^\dagger E\) 全矩阵除以方括号，下控原向前损失。不同试词之间的全部交叉都在 J 内。取[负半墙精确校正](seed28-proof.md)的 x 奇表仍有效，因为奇目标配对不变，校正成本只增。公共有限阶 m 时，若校正平方捕获为 H，未校正捕获幅度至少 \([\sqrt{H/2}-2^{-m-1}\|w\|]_+\)，由校正范数下端与奇部误差直接得到。以上不把捕获再加到原损失。若一张联合表另有双磁面词，(4) 只支付其中落在整条同面线上的部分。

**可否证的量词。** 若对所有长度和所有 f 要求同一个 K，恰等价于
\[
                  (1-s)^2d\mu_{R_h}(s)\le K d\mu_{v_h}(s)
                    \quad(0<s<1).                                \tag{5}
\]
对两个有限测度用多项式逼近连续函数的平方根，再去掉共同严格正权 \(s^b(1-s^b)\) 即可。该式只比较角度平均。在联合谱上逐点要求相同方向的反锥会更强。若只在 \(s\ge1/2\) 有 (5)，则 (4) 的方括号可再加 \(1/b\)。确实在 (2) 只给高 s 区加入 a 项，低 s 区的逆因子至多 \(1/b\)，其积分除以 D 至多 \(1/b\)。这时 (1) 的直接写法为 \((c(a)+1)(B_b+aT_b^{\rm high})/b\)，给 (4) 多付 \(2/b\)。要只付 \(1/b\)，在 (2) 高 s 区的分母改成 \((x^2+a(1-s)^2)/(1+aK)\)，低 s 区用 \(x^2\)。此时付给 f 的积分至多 B 的条件是高 s 区单独满足参考比较，这正由局部测度序给出。未证 Wilson 满足 (5)。

## 3　不要求第二参考方向的有限位置界

任意有限线词 \(l=\sum c_jU^jF\)，置 \(n=|c|_1^2/|c|_2^2\)，\(M=\lceil2n/b\rceil\)。对任意中央波 w，
\[
 \boxed{\quad
 \frac{|\langle l,w\rangle|^2}{\|l\|^2}\le
 \left[1+\frac N{b\gamma}
  \min\left(1+\tfrac12\log M,\frac{\pi^2n}{6b}\right)\right]
   \langle w,D_b w\rangle .\quad}                                 \tag{6}
\]
若 w 有零能分量，先将它扣掉。n 可用位置总数上界，此时整个有限子空间可改系数后一起投影。无需知道位置跨度。

证明以 \(j\ge1\) 记步数。[整线输入 (4)](seed27-explore.md)给 \(\langle l,P^j l\rangle\le N|c|_2^2/(2j\beta^2)\)。只用一个面时，把三动量最大绝对值除以 \(\pi\) 记为 r，密度 \(3r^2\)。逆矩和锥给
\[
 \langle F,P^j F\rangle\le
 \frac{3N}{2\beta^2}\int_0^{\operatorname{arsinh}1}\sinh v\,e^{-2jv}dv
 \le \frac{3\sqrt2 N}{8j^2\beta^2}.
\]
用到了 \(v=\operatorname{arsinh}r\) 以及 \(\sinh v\le\sqrt2 v\)。故改用 \(|c|_1^2\) 的上端可取 \(N|c|_1^2/(j^2\beta^2)\)。展开 \(D_b^{-1}\) 的正级数，零项保留真实范数，其余除以 \(N|c|_2^2/\beta^2\) 后至多
\(\sum_{m\ge1}\min(1/(2mb),n/(mb)^2)\)。在 M 处截开，用调和和与积分余尾或全用第二项得到 (6)。最后对 \(D_b^{1/2}w,D_b^{-1/2}l\) 作 Cauchy。这是逆二次型，不要求 \(D_b^{-1}l\) 作为向量存在。有限求和后再取极限即可。

## 4　任意 x 时间模板与单参考零动量

考虑所有 \(w=\sum a_{jx}P^jU^xF\) 的共同界 \(\|\Pi w\|^2\le C_b\langle w,D_b w\rangle\)。其最优常数为
\[
 C_b=\operatorname*{ess\,sup}_{\xi}
 \frac{K_b(\xi)}{D(\xi)},\qquad K_b(\xi)=\int(1-s^b)^{-1}d\mu_\xi .
\]
充分性用逆权 Cauchy。必要性对每个线词 l 用 \(w=\sum_{m=0}^J P^{mb}l\)，其能量至多 \(\langle l,w\rangle\)，再令 J 增大并对线系数取任意三角多项式。甚至只取 x 奇词也足以读出本质上确界，因为符号为偶，正弦系在半圆上稠密。

由换轴反射，原场 \((t,x)\) 频率密度既为 \(\int\mathcal P_s(\tau)d\mu_\xi\)，也为 \(\int\mathcal P_s(\xi)d\mu_\tau\)，其中 \(\mathcal P_s(u)=(1-s^2)/(1+s^2-2s\cos u)\)。用[连续矩版本](seed27-explore.md)和多项式逼近，在两频率均非零处两式连续而相等。固定 \(\xi\ne0\)，令 \(\tau\downarrow0\)，左式单调，右式用弱连续性，得
\[
 2K_1(\xi)-D(\xi)=\int\mathcal P_s(\xi)d\mu_0(s),\qquad
 K_1/b\le K_b\le D+(K_1-D)/b.
\]
两端逐点用几何和。\(\mu_0\) 无 1 原子，由整线的 \(1/(2j)\) 矩上端得出。因此 \(C_b<\infty\) 对某个或所有有限 b 成立，恰好等价于
\(\chi=\int(1+s)/(1-s)d\mu_0<\infty\)。这条必要性用了每时刻可改 x 模板，不能强加给固定 h 的一个时间多项式。

**严格反查。** 取四维最近邻无质量自由点场，原频率密度 \(1/\sum_i u(p_i)\)，\(u(p)=4\sin^2(p/2)\)。记 \(L=\sum_{i=x,y,z}u(p_i)\)，则 \(d^2=L\)，时间谱为 \(d\mathbf p/(2\sinh E)\)，\(s=e^{-E}\)。直接将时间分母写成 Poisson 核即可。逆矩乘子抵消分母，D 一致正且有界。零 x 动量时 \(\chi=\int dp_y dp_z/(u_y+u_z)=\infty\)。然而 h=1 时 \(|R_1(\xi)|^2=4-u_x\)，在 \(s\ge1/2\) 有 \(L\le1/2\)。按 L 条件化，交换对称给 \(E[u_x\mid L]=L/3\)。因此
\[
 (1-s)^2 E[4-u_x\mid L]\le4L,\qquad
 E[u_x(4-u_x)\mid L]\ge7L/6 .
\]
故 (5) 在高 s 区取 \(K=24/7\) 即可，固定 h 的全表仍有常数成本。反过来，在该场加一个充分小正质量后，谱端对应 \(\mathbf p=0\)，\((1-s)^2\) 不趋零，\(u_x\) 却一致趋零，所以 (5) 失效，即使时间本身已有隙。两例只检验量词，没有替代 Wilson 作用。

## 5　复算与边界

从项目根运行下列命令，Python 标准库，无写入。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed29-proof.py

[有理复算](seed29-proof.py)检查角积分、时间权、参考矩差分、含相消的全表和两种量词的边界。上述原作用输入都已在项目稿逐条链接，没有附加外部定理。未给出同一物理时间上整表的正捕获，未证 \(\chi\) 有限，未把固定格距结果换序移给连续极限。
