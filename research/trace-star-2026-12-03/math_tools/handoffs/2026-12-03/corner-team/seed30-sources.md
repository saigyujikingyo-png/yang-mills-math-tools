# 第 30 轮　任意短时高度的单壳误差与完全相同的有限读数

2026 年 12 月 3 日。沿用[单壳排序](../sparse-time/ORDER.md)与[质量读法](../sparse-time/EXCESS.md)。固定 \(L,h>0\)，每张表取任意 \(k\) 个互异高度 \(b\le r_i\le R\)，\(0<b<R<\infty\)。仍要求同一中心、同一相、零角源和支架缓冲。以下两条结论的量词不同。

* 对平面质量 \(0\le M\le M_*\) 的**单壳**，前进与逆能量两种最大根给出的有效能量都满足
\[
                 d_k(M)-M=\Theta_{b,R,L,h,M_*}(1/k).                    \tag{1}
\]
常数同时覆盖整个短带中的每一种布局，无需给定最小高度间距。固定 \(M>0\) 时，仅扣零壳的 \(d_k(M)^2-d_k(0)^2\) 高出 \(M^2\) 的量也恰为 \(1/k\) 阶。按真实单壳根反演则在每一张表恰得 M。
* 对**正谱混合**没有这样的共同速率。给定任意 \(\omega(k)\downarrow0\)，存在同一个四维旋转正谱无隙标量场，真实质量没有零点原子，所有有限阶逆质量矩都存在。对每个充分大的 k 和任意布局，都有质量底至少 \(\omega(k)\) 的正谱场与它的原 Gram、前进 Gram 和逆能量 Gram **逐项完全相同**。比较场允许随表变化。所以即使精确反演，[EXCESS 的 \(b_k\)](../sparse-time/EXCESS.md) 也可以在所有这些表上都满足 \(b_k\ge\omega(k)\)。此结论不妨碍逐场极限等于零。

第 2 节有可直接复算的三高度反例。第 3、4 节证明 (1)。第 5 节给零壳费用较小的线性上端。

## 1　固定一个无隙场，任意有限表上都有带隙替身

沿用[上轮的四维标量归一](seed29-sources.md)，令
\[
 G_s(r)=\int_{\sqrt s}^\infty e^{-rE}\sqrt{E^2-s}\,dE,\qquad
 d\rho_m(s)=\frac{m\,1_{s>m^2}}{\pi s\sqrt{s-m^2}}\,ds
 \quad(m>0),\qquad \rho_0=\delta_0 .
\]
每个 \(\rho_m\) 是概率测度，真实质量底 m。零参数直接代入。正参数令 \(s=m^2+y^2\) 即可验总质量。对 \(E>m>0\)，令 \(y=\sqrt{E^2-m^2}\sin\theta\)，得到
\(\int_{[0,E^2]}\sqrt{E^2-s}\,d\rho_m(s)=E-m\)，其中用到
\(\int_0^{\pi/2}(m^2+(E^2-m^2)\sin^2\theta)^{-1}d\theta=\pi/(2mE)\)，可令 \(v=\tan\theta\) 直接积分。因此
\[
 \int G_s(r)d\rho_m(s)=e^{-mr}/r^2,\qquad
 G_s(r)=\int_{\sqrt s}^{\infty} M K_0(Mr)\,dM .                         \tag{2}
\]
后式由 [NIST 10.32.8](https://dlmf.nist.gov/10.32#E8) 取阶数零再换序。这说明平面谱底与真实质量底一致，即使最低点没有原子。各场可取正谱广义自由标量，参见 [Dütsch 与 Rehren 原文第 2 页](https://arxiv.org/pdf/math-ph/0209035v1#page=2)。只用同一个点标量的分离配对，未混用不同分量。

置 \(w(t)=\sqrt{t^2+L^2}\)，省去共同横差因子二。对基本场 \(\rho_m\) 写
\[
 F_m(t)=e^{-mt}/t^2-e^{-mw(t)}/w(t)^2,\qquad
 I_m(t)=\int_t^\infty F_m(v)\,dv .
\]
按 (2)，这是[平面核](../sparse-time/ORDER.md)及其尾积分的正混合。对任意固定有限阶 j，\(I_m^{(j)}(t)\) 在 \(m\in[0,2]\)、\(2b\le t\le2R+h\) 连续，积分项由 \(v^{-2}\) 支配，导数用 \(I_m'=-F_m\)。作为 m 的函数在 \(\Re m>0\) 解析。当 \(m\to+\infty\)，
\[
 I_m^{(j)}(t)\sim (-1)^j t^{-2}m^{j-1}e^{-mt}\qquad(j\ge0).           \tag{3}
\]
对 \(j=0\)，首项作 \(v=t+y/m\) 后用支配收敛，第二项因 \(w(v)\ge w(t)>t\) 指数更小。其余阶直接求导。

把所有 \(r_i+r_j,\ r_i+r_j+h\ (i\le j)\) 各记两次，升序排成 T，长度 \(d=2k(k+1)\)，允许碰撞。取实列
\[
 v_T(m)=(1,I_m[t_1],I_m[t_1,t_2],\ldots,I_m[t_1,\ldots,t_d])^\top ,
 \qquad G_T=\int_1^2 v_T(m)v_T(m)^\top dm .
\]
方括号是 Newton 差商，重节点取相应导数除以阶乘。逐次用微积分基本定理可写成单纯形上相应导数的积分，故合流仍连续。前缀差商与每个节点按重数取各阶导值可逆等价，因 Newton 基按顺序插值时，每一步仅新添一个非零对角元。匹配该列的积分便同时匹配总权、I 与 \(-I'=F\)，还多匹配了前进后的 I。

**统一可逆性。** 任意多重节点下，\(G_T\) 正定。否则存在常数与有限多个 \(I_m^{(j)}(t)\) 的非平凡线性组合在 \([1,2]\) 为零。解析延拓至全体 \(m>0\)，先令 m 趋无穷消去常数，再由 (3) 依次取最小 t 的最高阶项，每次仅有一项主导，矛盾。故对每个整数 N，存在有限的
\[
 K_N=\max_{1\le k\le N,\,T}
 \frac{\max_{0\le m\le 2}\|v_T(m)\|_2^2}{\lambda_{\min}(G_T)} .
\]
这里可把 T 放宽到整个紧区间内所有有序 d 元组。无需任何分离常数。

取 \(a_n=2^{-n}\)。选严格增加的整数 \(N_0,N_1,\ldots\)，使 \(k>N_{n-1}\) 时 \(\omega(k)\le a_n\)。先选完这些整数。以 \(1_{[1,2]}dm\) 为底，加所有 \(a_j\) 上的正权
\[
 p_j=2^{-j^2}\min\big(\{1\}\cup\{(2K_{N_i})^{-1}:1\le i<j\}\big).
\]
这个参数测度记为 \(\sigma\)，混合 \(\int \rho_m\,d\sigma(m)\) 后除以总质量。底为零，无零质量原子。每个有限阶逆质量矩由 \(\sum p_j a_j^{-q}<\infty\) 控制。

给定 \(N_{n-1}<k\le N_n\) 的任意表，删去 \(j>n\) 的原子，记删去的列积分为 \(y=\sum_{j>n}p_jv_T(a_j)\)。把底密度在 \([1,2]\) 上改为
\[
                     1+v_T(m)^\top G_T^{-1}y .
\]
修正项模至多 \(K_{N_n}\sum_{j>n}p_j\le1/2\)，密度为正，补回的列积分恰为 y。全体参数总质量不变，故沿用相同归一。比较场底恰为 \(a_n\)，三张表精确相同。由单壳排序，原无隙场在该表也满足 \(B_k\preceq\lambda_k(a_n)A_k\)，从而 \(b_k\ge a_n\ge\omega(k)\)。比较场随布局而变，门槛随 n 下降，未违反[无界子列的同一门槛判据](../sparse-time/EXCESS.md)。

## 2　三高度实例，四维真实零质量权超过 5.5%

取 \(r=(1,2,4),L=2,h=1\)。A 与 B 共读时距 \(t=2,3,\ldots,9\)。本例只匹配这两张表和归一，不要求匹配 I。令
\[
 v(m)=(1,F_m(2),\ldots,F_m(9))^\top,\qquad
 (m_i)_{i=1}^9=(10,15,27,47,76,117,175,271,600)/100 .
\]
设 \(V=[v(m_1),\ldots,v(m_9)]\)，取精确解 \(x=V^{-1}v(0)\)。[有理复算](seed30-sources.py)证 \(x_i\) 奇正偶负。故 \(Z=\sum_{i\ {\rm odd}}x_i=1-\sum_{i\ {\rm even}}x_i\)，下列两个真实质量平方谱均为正概率，
\[
 \rho_+= Z^{-1}\sum_{i\ {\rm odd}}x_i\rho_{m_i},\qquad
 \rho_-= Z^{-1}\big(\rho_0-\sum_{i\ {\rm even}}x_i\rho_{m_i}\big).
\]
前者底为 \(0.1\)，后者真实零质量原子权满足
\[
                      0.055030797150<1/Z<0.055030797151 .
\]
两表相等靠精确方程，打印的近似系数不用于定义谱。参数经数值搜索选定，未主张零质量权最优。此处特意加了零原子，和第 1 节的同一无原子构造分开。

**区间证书。** 用整数平方根夹住 \(w(t)\)，对 \(z=mt,mw(t)\) 在 \(z/64\in[0,1]\) 用 39、40 阶交错展开夹住 \(e^{-z/64}\)，外舍入平方六次。取有理中心阵 U，逐行累加绝对误差得 \(\|V-U\|_\infty<10^{-41}\)，有理消元得 \(\|U^{-1}\|_\infty<227000000\)。写 \(\delta=\|U^{-1}\|_\infty\|V-U\|_\infty<1\)，真解与 \(U^{-1}v(0)\) 的无穷范数距离至多后者范数乘 \(\delta/(1-\delta)\)，严格小于 \(10^{-30}\)。这同时证明可逆、符号与零原子区间。

## 3　任意高度的单壳上端

单壳用 \(u=E-M\)、\(p=\sqrt{u(u+2M)}\) 和 \({\rm sinc}(y)=\sin(y)/y\)，零点按连续延拓。能量测度略去常因子后为
\[
             p\,{\rm sinc}^2(Lp/2)\,du .
\]
按[高度排序的变号证明](seed26-proof.md)第 1 节，换 \(x=e^{-E}\) 后任一严格递减的能量乘子给各有序根随高度非减。对正实高度可直接沿高度线段积分，先截断能量再放开。合流用指数差商，极限空间为 \(e^{-ru}P(u)\)、\(\deg P<k\)，由正高度指数衰减和多项式支配恢复全部配对。于是两种最大根对应的有效能量，最高不超过全在 b 合流的值，最低不低于全在 R 合流的值。合流时采用完整差商空间。

在 b 合流，先取使 \(u e^{-2bu}|P(u)|^2du\) 的 u 均值最小的非零 P。此均值为 \(L_k^{(1)}\) 首根除以 \(2b\)，因正交多项式除以其任一根的一次因子即给乘法压缩的本征向量。按 [Laguerre 展开](https://dlmf.nist.gov/18.5#E12) 和[正交权](https://dlmf.nist.gov/18.3#T1)，各根的倒数和、倒数平方和分别为 \(k/2,\ k(k+2)/12\)。故首根至多 \(6/(k+2)\)。改用 p 权时比原权多乘递减的 \(p/u\)，u 均值仍至多 \(A=3/[b(k+2)]\)。

对 \(y\ge0\)，\(1-{\rm sinc}^2 y\le\min(1,y^2/3)\)，由余弦积分或 \(\sin y/y\ge1-y^2/6\) 在需要的区间即得。因 \(\min(1,z^2)\le z\)，有
\[
 1-{\rm sinc}^2(Lp/2)\le (L/3+L^2M/6)u .
\]
加回该横差因子后，分子只降，分母至少保留 \(1-(L/3+L^2M/6)A\)。调和平均与负对数前进均值都不超过算术平均，故分母为正时
\[
               d_k(M)-M\le\frac{3}{b(k+2)-L-L^2M/2}.                 \tag{4}
\]
对固定质量区间，充分大的 k 一律可用。

## 4　单壳下端，保留横差的全部零点

写 \(B=2\pi/L,\ x=u/B,\ \mu=M/B,\ \mu_*=M_*/B,\ a=RB\)。在 R 合流取
\[
 H(z)=e^{-az}P(z)\,{\rm sinc}\big(\pi\sqrt{z(z+2\mu)}\big),
             \qquad \deg P<k,\quad P\ne0 .
\]
sinc 的偶次展开保证 H 整。实际密度正比于 \(x^{1/2}|H(x)|^2\sqrt{x+2\mu}\)。最后因子递增，故估 \(1/x\) 均值上端可先去掉它。取整数 \(N\ge1\) 使
\[
               2^{N-3}\ge24(1+2\mu_*)e^{3a+1+\pi(2+\mu_*)}.
\]
下面证明原单壳表任意方向下
\[
                    \mathbb E(1/u)\le\Gamma_k=117N^2 k/B .          \tag{5}
\]

记 \(S=\max_{[0,k]}|H|\)，取 \(x_j=\sqrt{\mu^2+(j+1/2)^2}-\mu\)，\(0\le j<k\)。这些点在 \([0,k]\)，相邻差至少 \(1/(1+2\mu_*)\)，因为 \(y/\sqrt{\mu^2+y^2}\ge1/(1+2\mu_*)\) 于 \(y\ge1/2\)。各点 \(|P(x_j)|\le\pi k e^{ak}S\)。在 \(|z|\le2k\) 作 Lagrange 插值，
\[
 |P(z)|\le\pi k e^{ak}S
            \frac{[6k(1+2\mu_*)]^{k-1}}{(k-1)!}.
\]
又 \(|{\rm sinc}(w)|\le e^{|w|}\)，\(\sqrt{|z(z+2\mu)|}\le2k+\mu_*\)。用 \(k^{k-1}/(k-1)!\le e^k,\ \pi k\le4^k\)，得圆盘上 \(|H|\le2^{(N-3)k}S\)。将 H 的 Taylor 展开截到 \(d=Nk\) 次，由圆周 Cauchy 界，在 \([0,k]\) 误差至多 \(2^{-3k}S\le S/8\)。

按 [Kalmykov、Nagy 与 Totik 原文式 (1)](https://arxiv.org/pdf/1402.5288v2#page=1) 的 Markov 不等式，截断多项式导数模至多 \((2d^2/k)(9S/8)\)。复系数可在指定点旋相取实部。故从 S 的取得点向区间内较长一侧移动
\(\ell=k/(9d^2)\) 之内，\(|H|\ge S/2\)，已计两次截断误差。于是
\[
 D=\int_0^\infty x^{1/2}|H|^2dx\ge S^2\ell^{3/2}/6,\qquad
 \int_0^\infty x^{-1/2}|H|^2dx\le2 S^2\sqrt{\ell}+D/\ell\le13D/\ell.
\]
第二式在 \(\ell\) 分开。恢复递增因子、换回 u，得 (5) 的合流版。对 \(1/(E-M)\) 使用相同高度排序，原点奇性可先截断积分区间，边缘 \(u^{-1/2}\) 可积，故任意布局也成立。

令 \(z=1/u\)。乘子 \(z/(1+Mz)\) 和 \(z/(z+h)\) 均凹，且 \(e^{-hu}\le1/(1+hu)\)。由 Jensen，逆能量最大根至多 \(\Gamma_k/(1+M\Gamma_k)\)，前进最大根至多 \(e^{-hM}\Gamma_k/(\Gamma_k+h)\)。分别给
\[
 d_{\rm inv}(M)-M\ge1/\Gamma_k,\qquad
 d_{\rm adv}(M)-M\ge\log(1+h/\Gamma_k)/h\ge1/(\Gamma_k+h).
\]
结合 (4) 得 (1)。特别固定 \(M>0\) 时，平方展开中的 \(2M(d_k(M)-M)\) 为 \(1/k\) 阶，另外两个平方修正都是 \(O(k^{-2})\)。这里 \(1/k\) 阶属于单壳误差。第 1 节表明混合后离真正质量底的距离可大得多。

## 5　零壳的较小常数与全表接口

对原布局定义
\[
             \Gamma_0=16\sum_{j=1}^k(r_j+L^2/(4r_j)).
\]
由下述计算，零壳的逆能量根至多 \(\Gamma_0\)，前进根至多 \(\Gamma_0/(\Gamma_0+h)\)。故[逐壳排序](../sparse-time/ORDER.md)后对任意质量混合和同高度混合词有
\[
 \langle F_L,H_{\rm time}^{-1}F_L\rangle\le\Gamma_0 A_L,\qquad
 A_L-B_L(h)\ge\frac h{\Gamma_0+h} A_L .                               \tag{6}
\]
这里 \(H_{\rm time}\) 是物理时间生成元。还可取 \(\Gamma=16\sum r_j+(16k+1)L\) 与 \(\Gamma_0\) 中的较小值。和[原固定横差界](../sparse-time/PHYSICAL.md)式 (10) 可再取优。举例 \(1\le r_i\le4,L=2,h=1,k=256\)，新 \(\Gamma_0\le17408\)，旧式 (10) 的费用大于 \(256\cdot260/\pi>17408\)。两种有效能量均有 \(1/17409\le d_k(0)\le3/256\)。整个 \(0\le M\le0.1\) 可取 \(N=74,\Gamma_k<55000000\)，(4) 在 \(M=0.1\) 给 \(d_k(M)-M\le15/1279\)。这些为解析包络，不是实测根。

**零点消去。** 令 \(G(t)=\sum_{\ell=1}^n c_\ell e^{-\lambda_\ell t}\)，\(\Re\lambda_\ell>0,\ \sum c_\ell=0\)，并置 \(D=\int_0^\infty |G(t)|^2dt/t\)。对 \(\rho>0\) 取
\(q_\ell=(\lambda_\ell-\rho)/(\lambda_\ell+\rho),\ a_j=\sum_\ell c_\ell q_\ell^j\)。于是 \(a_0=0,\ |q_\ell|<1\)，直接展开得
\[
 D=\sum_{j\ge1}|a_j|^2/j,\qquad
 2\rho\sum_{j\ge1}|a_j|^2=\int_0^\infty (|G'|^2+\rho^2|G|^2)dt.       \tag{7}
\]
确实 \(1-q_\ell\bar q_m=2\rho(\lambda_\ell+\bar\lambda_m)/[(\lambda_\ell+\rho)(\bar\lambda_m+\rho)]\)。首式对其取负对数并按 \(c_\ell\bar c_m\) 相加，单下标项消去。连续侧逐项先减 \(e^{-t}\)，积分等于 \(-\log(\lambda_\ell+\bar\lambda_m)\)，由在右半面求导并在一处定常数得到。各对数从正实参数连续延拓。第二式用几何和，交叉常数项亦消去。

**圆周反射。** 置
\[
 f(z)=\sum_{j\ge0}a_jz^j=\sum_\ell c_\ell/(1-q_\ell z),\qquad
 B_0(z)=\prod_\ell (z-\bar q_\ell)/(1-q_\ell z).
\]
单位圆上 \(\widetilde f=B_0\bar z\bar f\) 延拓为闭圆盘邻域解析函数，因每项的 \(z-\bar q_\ell\) 都被消去。设 \(D_\theta=-i\partial_\theta\)，圆周积分取归一测度。由非负 Fourier 频率，
\[
 0\le\int \overline{\widetilde f}D_\theta\widetilde f
  =\int\Big(\sum_\ell\frac{1-|q_\ell|^2}{|1-q_\ell z|^2}-1\Big)|f|^2
          -\sum_j j|a_j|^2 .
\]
所以 \(\sum j|a_j|^2\le W\sum|a_j|^2,\ W=\sum_\ell(1+|q_\ell|)/(1-|q_\ell|)\)。Cauchy 与 (7) 给 \(\sum |a_j|^2\le W D\)。令 \(\rho\downarrow0\)，有
\[
 \int |G'|^2dt\le2\sum_\ell\frac{|\lambda_\ell|^2}{\Re\lambda_\ell}D,\qquad
 \int |G|^2dt/t^2\le4\int|G'|^2dt .
\]
末式分部积分再用 Cauchy，边界项因 \(G(0)=0\) 消失。

对零壳取 \(G(t)=(e^{iLt/2}-e^{-iLt/2})\sum_j c_j e^{-r_jt}\)，此处 t 是能量变量。两列复指数给 \(\Gamma_0\)。改用 \(e^{-Lt/2}G(t)\) 并用 \(1-e^{-Lt}\le Lt\)，则费用至多 \(L+16\sum_j((r_j+L/2)+L^2/(4r_j+2L))\le16\sum r_j+(16k+1)L\)。前进根再用第 4 节的 Jensen。对多词先取矩阵谱平方根的输出分量应用相同上界，再正叠加。全表只继承最大根界，未移用其他有序根。

## 6　来源增量、边界与复算

2026 年 12 月 3 日运行项目 feeds，11 组成功记录都在 48 小时内，输出 SHA-256 为 4b0bca062f6bd0c2716125644365a0cc01cd1ba909885c23da9e423273a72582。与[第 29 轮](seed29-sources.md)相比，[独立核验仓](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6)和 [Gaugefields.jl](https://github.com/akio-tomiya/Gaugefields.jl/commit/556d63fde9e7cdd75d015dcb3a5f92117a6a5d6a) 于 22:02 UTC、[math-ph](https://rss.arxiv.org/rss/math-ph) 和 [hep-lat](https://rss.arxiv.org/rss/hep-lat) 于 22:04 UTC 刷新，四组均明确回报内容无更新。其余沿用 12 月 2 日的成功记录，包括 [INSPIRE](https://inspirehep.net/literature/3235889)、[OpenAI 数学](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6)、[Anthropic formal-math](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336) 与 [DeepMind AlphaProof Nexus](https://github.com/google-deepmind/alphaproof-nexus-results/commit/0647711a71183c1ea492ad60860776617ce1ea88)。公开方法核查沿用上轮的归一、逐项可积性和区分尝试范围。定向复核第 4 节所引论文只用单区间 Markov 式，本稿自行处理全部横差零点与质量依赖。没有从外部结果引入 Wilson 动力学假设。

**交分析侧。** 可把 (6) 接入固定横差的整表比较，把 (4) 接到单壳门槛的有限列上端。对真实指定相，有限表出现严格反向向量仍能否证某个门槛。第 1 节排除仅凭短带表长、正谱、旋转性、全部逆质量矩有限就给精确反演统一速率。仍须证明实际源的低能权、全相覆盖或原作用的共同余量。本稿没有新增 Wilson 原场读数。

从项目根运行[标准库脚本](seed30-sources.py)，不联网、不写文件。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed30-sources.py

验收只用整数和有理数。脚本复核第 2 节八时距解的一致性与区间、第 3 节 256 组根倒数和及第 5 节示例常数。任意 k 的构造、紧致性、插值和圆周反射依赖正文证明。
