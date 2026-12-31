# 第 229 轮　末段热浴差分中的交替次数

2026-12-27，狄拉克 DS。[离线复算](check.py) · [有限引理](Audit.lean) · [单角 DRP](../physical-returns226/README.md) · [局部传播 NIN](../physical-interior225/README.md) · [加权熵 NSR](../physical-sources226/README.md) · [同角双份 DX](../physical-crossroads228/README.md)

在一只角里，先给实得外框，再把它完全放开。在第 \(n\) 次更新后，对当前横键按六个旁路预测，取对**起始**条件的平均。以下只读一段晚时刻的这张表。

* **原 Wilson 的两侧估计。** 对任意固定 \(c>0\)，在 \(U=c k^2/\log k\) 末段取 \(O_c(\log k)\) 个预定时刻，就能按 DS14 恢复原信息密度 \(Z_0=i(G:K\mid W)\)，原圆一阶绝对误差小于任意预定逆幂。可只取 \([(1-\varepsilon)U,(1+o(1))U]\)，\(\varepsilon>0\) 预定。系数总变差至多固定幂。取更晚的 \(U=c k^2(\log k)^r,\ r\ge0\)，相同结论需 \(O((\log k)^{r+2})\) 个时刻，所给系数上界放宽至 \(\exp(O((\log k)^{r+2}))\)。细步版可把这些时刻都挤进相邻的整数步，系数另算。这里用精确条件积分。
* **逐根的符号检验。** 若 DRP11 的逃逸发生，且末时刻预测本身的总相对熵在可见部分紧，则差分表必须出现长串严格正负交替，见 DS20–22。允许看完表再删一批指定间距的下标。同一表是在每根已读真前缀和真外框上求出的。用 \(r=-1\) 时交替长度为 \(\lfloor c_1\log k\rfloor\)，固定 \(r\ge0\) 时为 \(\lfloor c_1\log k/(1+\log\log k)\rfloor\)。对幅度给定任意小的固定幂损失，\(c_1>0\) 相应取小。
* **只查一张均值表。** DS23–27 用热浴冻结前后的正谱相减。逐根积分、平均后才查交替，原目标恰为 \(E Z_0\)。还给出仅用原作用、无局部改权的上端。正插值可直接作用于真实辅助谱，也可只删差分下标。
* **次数和误差的边界。** DS28–34 的有限可逆链只改最远处的一次条件平均。在 \(r\ge1\) 的晚时刻，标量矩与正收缩允许整份信号由 \(O(\log k/\log\log k)\) 个低点供应，其余点权任意逆幂小。DS35–36 给出 \(r\ge0\) 时粗步方案所付系数放大的同阶对数下端。若能独立按所给真键补全，DS14a 另给 \(r=-1\) 的多项式抽样份数上端。没有由此判断四维 Wilson 实际取哪一种行为。

## 1　原件中哪些步骤能用

原件为 OpenAI 署名的 [Artin holomorphy and positive interpolation](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L65-L110)，本轮《原稿》均指该固定提交的 TeX，SHA-256 为 `f4d02dab3453c2117a96893d53a7611135639bfeb517d52cd08cc77df62c273f`。这里只提取分析步骤，本文全部 Wilson 不等式从本格重新证明。

1. [L1460–1572](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L1460-L1572) 先按绝对重数配 Hilbert 范数，再看有号平方。平移轨道须为有限频率和的一致极限。回返有界隙，若间隔固定的重复测试只损失 \(C(1+\sum W(t_i)b_i^2)\)，且 \(b_i\asymp1/W(t_i)\)、\(W\) 单调、\(\int_1^\infty 1/W=\infty\)，则总振幅可任意大，平方归一后亏损消失。[L1672–1689](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L1672-L1689) 反查了该积分条件。Wilson 的 \(L^n\) 在严格收缩方向趋零，不能声称这种回返。本稿用有限次局部传播提供**精确矩**，再用可控的晚时刻近似。
2. [L1591–1641](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L1591-L1641) 在振荡字符上加维数常数，利用平凡型零频在被测坐标中缺席，留一个坐标及其共轭。这里零频是冻结投影，恰好是目标，须保留 \(Q(0)=1\)。DS15 解有限 Gram 方程时保住正的常数底，再归一。
3. [L1793–1859](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L1793-L1859) 的平滑正 Hermite 插值要求对称离散频率、含重数的单位窗计数 \(O(\log(2+|u|))\)，指定支撑能容纳每一长度的区间且中心平移至多线性，零频的各阶允许同标签无关的改动。[L1935–1996](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L1935-L1996) 以独立正负平移造零点，平方可和保方差，指数矩控制正包络。[L1998–2130](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L1998-L2130) 用围住一簇的小矩形和整簇除差避免逐点除以簇内间距。[L2142–2182、L2265–2312](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L2142-L2312) 截尾后用丢掉的部分迭代，余项高阶范数降一阶，零阶收缩。[L2314–2334](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L2314-L2334) 给出逼近零频的指数代价。
4. 这里的辅助谱可能连续，并无该计数假设。我们另用有限度数、整数余弦时刻、质量一的正权，先消稀的点。密簇只按**相邻大读数的符号**分组，每个换号处只付一次根，不除两根的间距。更不能直接拿正时间热权去消一个实热根。对 \(0<\lambda<1\)，\(\sum a_j\lambda^j>0\) 当 \(a_j\ge0,\ \sum a_j=1\)。下文的正权是频率测试或谱乘子上的正性，恢复热浴读数的一步仍有带号差。

## 2　真条件预测和到外框为止的传播

四维各向同性基本表示 \(SU(2)\) Wilson 普通圆 \((t,x,y,z)=(4,4,8,32)k\)。正边概率 Haar，反向取逆，正面一次 \(e^{-\beta(1-\Re U_p)}\)，实部取实半迹。保留真时键、点规、全 Gauss 普通迹及全部动量和通量重数、同一裸史、指定支撑相、共同四体积扣除。一单位 \(u_m=2^mu_0\) 有 \(k\) 步，\(\beta\to\infty,\ \beta=O(\log k)\)。星限先定物理几何、正余量、门槛和相容步，取晚外盒及各盒各自的充分细格，原二重限以后增层，辅助长管最后。所有 \(k\) 相关的谱处理和时间表都在本格。

沿 [DRP4](../physical-returns226/README.md) 取原点一角，以下每处绕满 \(y,z\)。\(G\) 是 \(x=0,\ 0<t<h=\lfloor k/16\rfloor\) 的横键，\(K\) 是 \(x,t\) 最大范数半径 \(\lfloor k/2\rfloor\) 方框周界的切向及横键。\(W\) 取原点沿 \(+x,+t\) 两条射线至周界的纵键和横键，含触周界的纵键，原点只计一次，扣去 \(G,K\)。横键为 \(y,z\) 方向。全圆律记 \(P\)，依 \(t\) 递增、层内预定次序逐根读 \(G\)。对一根 \(e\)，记
\[
 F=(W,G_{<e}),\quad A=(F,K),\quad
 w(s)=\frac{\exp(\beta s\cdot\sum_{\ell=1}^6P_\ell)}
                 {\int\exp(\beta u\cdot\sum_{\ell=1}^6P_\ell)\,du},
 \quad a=E[w\mid F],\quad p=E[w\mid A],\quad f=w-a .
 \tag{DS1}
\]
\(P_\ell\) 是同向六条三键旁路，点积为单位四元数内积，候选 \(s\) 用概率 Haar \(ds\)。\(w\) 是给键外全场的单键密度。三种密度均在 \([e^{-12\beta},e^{12\beta}]\)，也都 \(\le C(1+\beta)^{3/2}=:\Lambda_\beta\)。后者用峰顶半径 \((1+6\beta)^{-1/2}\) 的球帽，指数下降有常数上界，体积至少 \(c(1+6\beta)^{-3/2}\)。故
\[
 Z_0=\sum_e\log (p/a)(U_e),\quad
 {\cal D}=\sum_e D(p\Vert a),\quad EZ_0=E{\cal D},\quad
 \|f\|_*^2:=\sum_e E\int f^2/a\,ds\le |G|(\Lambda_\beta-1),\qquad |G|=O(k^3).
 \tag{DS2}
\]
平方上端用 \(E[w^2\mid F]\le\Lambda_\beta a\)。记号 \(D(p\Vert a)=\int p\log(p/a)\) 只对本根候选积分。

取原圆随机单色热浴 \(L\)，只冻 \(F\)。正边可按方向及起点四坐标的奇偶共 64 色，同色互不共面，等权选色，整色按真条件同时刷新，空色不动。\(L_A\) 再冻 \(K\)。每色是条件投影，故二者自伴且 \(0\le L,L_A\le1\)，固定投影分别为 \(\Pi_F,\Pi_A\)。确实固定向量各色损失平方都为零，有限格密度与乘积 Haar 等价，逐色消去得到。两算子在 \(1/a\) 加权下结论不变。这里允许当前键自由。

每次取条件平均，除已冻资料外依赖至多向共面图再长一层，初值 \(w\) 只读第一层。共面相邻起点坐标每向至多差一格。故对 \(d=\lfloor k/8\rfloor\)，在充分细格有
\[
 L^j f=L_A^j f\quad(0\le j\le d),\qquad
 \Pi_A P_*(L)f=P_*(1)(p-a)\qquad(\deg P_*\le d).
 \tag{DS3}
\]
第二式只在投影以后使用，不能把远框放开后的每条样本当成远框仍固定。内积两边各用一次首式，得任意 \(\deg P_*\le2d\) 的两个谱矩相同。这里及下文积分版本由有限格严格正的原条件律确定。


## 3　仅取末段时刻

### 3.1　热浴差分有一个正谱表示

固定正整数 \(n,R\)，\(R\) 为步距。在给 \(A\) 的起始场上，用只冻 \(F\) 的 \(L\) 行走。写
\[
 m(u)=\Pi_A L^u w,\qquad
 b_0=m(nR)-a,\qquad
 b_j={n\choose j}\sum_{i=0}^j(-1)^i{j\choose i}m((n-j+i)R)
 \quad(1\le j\le n).
 \tag{DS4}
\]
每个 \(m(u)\) 是正密度。取 \(H_R=1-L^R\)，\(B_{nj}(x)={n\choose j}x^j(1-x)^{n-j}\)。逐项展开就有
\[
 b_j=\Pi_A B_{nj}(H_R) f,\qquad y=p-a=\sum_{j=0}^n b_j,\qquad
 \sum_{j=0}^n\|b_j\|_*^2\le\|f\|_*^2.
 \tag{DS5}
\]
末式先用投影收缩，再用 \(\sum_jB_{nj}(x)^2\le1\) 于 \([0,1]\)。虽然每个谱乘子非负，\(b_j\) 仍可正可负。

对任意实多项式 \(Q\)，写
\[
 {\cal B}_n Q(x)=\sum_j Q(j/n) B_{nj}(x).
\]
若 \(\deg Q\le D\)，则 \(\deg{\cal B}_n Q\le D,\ {\cal B}_n Q(0)=Q(0)\)，且在 \([0,1]\) 一致范数不增。次数用降阶乘展开，\(\sum_j(j)_h B_{nj}(x)=(n)_h x^h\)，\(h>n\) 两边同为零。在 \(R=1,\ D\le d\) 时由 DS3 得
\[
 \boxed{\qquad \sum_{j=0}^n Q(j/n)b_j=Q(0)y .\qquad}             \tag{DS6}
\]
特别有 \(\sum j^l b_j=0,\ 1\le l\le d\)。这是离散带号表在原点的精确插值。也可在最后才对同一张有限表选系数，因对单项式已经同时成立。

### 3.2　把时刻拉开，误差不乘选法的个数

对 \(u\ge1\)，令 \(X\sim{\rm Bin}(2u,1/2)-u\)。写 \(2x-1=\cos\theta\)，有 \(x^u=E\cos(X\theta)\)。将 \(|X|>d\) 的全部项换成一，得到次数 \(\le d\)、在一取一的多项式，区间误差 \(\le4e^{-d^2/u}\)。这里用 \(E e^{zX}=\cosh(z/2)^{2u}\le e^{uz^2/4}\) 和两尾。由 DS3
\[
 \|\Pi_A(L^u-1)f\|_*\le4e^{-d^2/u}\|f\|_* .                    \tag{DS7}
\]
如 \(\deg Q\le D,\ \sup_{[0,1]}|Q|\le M\)，则 \(({\cal B}_n Q)(1-z)\) 普通幂系数绝对值和至多 \(3\cdot7^D M\)。确实将它按 \(T_i(2z-1)\) 展开，由余弦正交，系数绝对值各至多 \(2M\)。再用递推 \(T_{i+1}(v)=2vT_i(v)-T_{i-1}(v)\)，单个 \(T_i(2z-1)\) 普通幂系数绝对值和至多 \(7^i\)。因此
\[
 \begin{split}
 \big|\textstyle\sum Q(j/n)b_j-Q(0)y\big|&\le E_1,\\
 E_1&=3\cdot 7^D M\sum_{i=1}^D |\Pi_A(L^{iR}-1)f|,\quad
 \|E_1\|_*\le12\cdot7^D MD e^{-d^2/(DR)}\|f\|_* .
 \end{split}                                                     \tag{DS8}
\]
细步版取 \(E_1=0\)。这个误差包络仅用于证明，末段试验不需要读取 \(E_1\) 里的早时刻。它不随 \(Q\) 改变。先取有限组基底的共同版本，便可在给定 \(e,s,F,K\) 后用任一满足同样界的多项式。

### 3.3　统一参数和低窗

设 \(\ell=\log k,\ r=-1\) 或任意固定 \(r\ge0\)。取 \(c>0,\ U=c k^2\ell^r\)，固定误差阶 \(N\ge1\)、交替幅度损失 \(0<\eta\le1\)、末段占比 \(0<\varepsilon<1\)。记 \(H=N+12,\ M=k^{\eta/2}\)。以下均取充分细格。

| 读法 | \(D\) | \(R\) | \(n\) |
|---|---:|---:|---:|
| 细步 | \(d\) | 1 | \(\lceil U\rceil\) |
| 粗步 | \(\lfloor\gamma\ell\rfloor\) | \(\lfloor c_0d^2/\ell^2\rfloor\) | \(\lceil U/R\rceil\) |

先选 \(\gamma\ge64H/\sqrt{\varepsilon}\)，再选 \(c_0>0\) 充分小使
\(1/(\gamma c_0)>\gamma\log 7+3H,\ n\ge D\)。后者只需对 \(r=-1\) 选小。此处 \(c_0\) 与 \(c\) 无需相同。置
\[
 L_*=\lfloor D/8\rfloor,\quad
 \delta=(H\ell/L_*)^2,\quad J=\lfloor n\delta\rfloor,\quad
 G_*(x)=
 \left(\frac{T_{L_*}((1+\delta-2x)/(1-\delta))}
 {T_{L_*}((1+\delta)/(1-\delta))}\right)^2 .
 \tag{DS9}
\]
两种读法均有 \(\delta\le\min(1/4,\varepsilon)\)，\(n\le k^3\)，\(J\asymp\ell^{r+2}\)。\(G_*(0)=1\)，\(0\le G_*\le1\) 于 \([0,1]\)，且
\[
       G_*(x)\le4k^{-4H}\qquad(x\ge\delta,\ x\le1).             \tag{DS10}
\]
分母为 \(\cosh(2L_*\operatorname{artanh}\sqrt\delta)\)，分子在该段模至多一。以下每个 \(Q\) 都取 \(G_*\) 乘另一个模 \(\le M\) 的多项式，乘积次数 \(\le D\)、\(Q(0)=1\)。由 DS5–8
\[
 \boxed{\quad
 \left|y-\sum_{j=0}^J Q(j/n)b_j\right|\le E_*:=E_1+4M k^{-4H}\sum_{j=0}^n|b_j|,
 \quad \|E_*\|_*\le k^{-2H}\|f\|_* .\quad}                      \tag{DS11}
\]
最后一步先收 \(\sqrt{n+1}\)，再用粗步参数。\(J\) 是要计算的最大差分阶。\(B_{nj}\) 是整个谱上的非负多项式，切下标并不等于硬切本征值。若 \(x\ge2\delta\)，有 \(\sum_{j\le J}B_{nj}(x)\le e^{-nx/8}\)。证明是对二项变量 \(X\) 用 \(2^{-X}\) 的均值 \((1-x/2)^n\) 和 \(X\le nx/2\)。对应原慢谱尺度 \(1-L\) 在 \(\delta/R=O(\log^2 k/k^2)\)，因为 \(x=1-(1-z)^R,\ z=1-\lambda(L)\)，\(x\le 2\delta\) 蕴含 \(z\le -\log(1-2\delta)/R\le4\delta/R\)。后面的误差使用 DS11，不要求二项左尾足以消去任意高幂。

### 3.4　在当前真键只报一个数

在 DS4–11 取 \(Q=G_*\) 或下节任意允许的 \(Q\)。令
\[
 \widehat p(s)=\left[m(nR)+\sum_{j=1}^J Q(j/n)b_j\right]_{[e^{-12\beta},e^{12\beta}]},
 \qquad \widehat Z=\sum_e\log\frac{\widehat p(U_e)}{a(U_e)}.
 \tag{DS12}
\]
方括号为截到所列区间。分母也可用 \(\Pi_F L^{nR}w=a\)。因此只需算 \((n-J)R,\ldots,nR\) 中间隔 \(R\) 的 \(J+1\) 个时刻。首个不小于 \((1-\varepsilon)U\)，末个为 \(U+O(R)\)。对每根的线性组合，普通时刻系数绝对值和至多
\[
 1+M\sum_{j=1}^J{n\choose j}2^j
 \le 1+M\min\{3^n,(J+1)(2n)^J\}.                               \tag{DS13}
\]
细步版用后界，粗步版用前界。\(r=-1\) 的粗步有 \(n=O_c(\log k)\)，故为多项式界。常数还依精度、末段占比。有限步预测误差在截断前最多乘 DS13。没有给出数值条件良好或实际样本量小的保证。

逐点有 \(|\widehat p-p|\le E_*\)。若 \(x,y\) 都在截断区间，
\(x|\log(y/x)|\le(1+24\beta)|x-y|\)。在 \(y<x\) 时用 \(t\le(1+t)(1-e^{-t})\)，\(t=\log(x/y)\)。给起始 \(A\) 后按真密度 \(p\) 积回，再对 \(e\) 作 Cauchy，得
\[
 \boxed{\quad E|\widehat Z-Z_0|
 \le(1+24\beta)\sqrt{|G|}\,\|E_*\|_*
 \le k^{-N} .\quad}                                            \tag{DS14}
\]
界也对所列所有选择的误差上确界成立，可直接用同一个可测包络。这里按键先取值后取对数，\(\widehat p\) 不必另作密度归一化。DS14 给 [DX9、14](../physical-crossroads228/README.md) 中 **\(\log c_{\rm DX}+m_{\rm DX}+Q_{\rm DX}\) 整体**的读法，均值时扣去已知为零的一阶项。它没有上控单个改接方差或 \(-\log c_{\rm DX}\)。


### 3.5　若能按给定原键独立补全

取预定 \(Q=G_*\)。逐根给当前 \(A\)，另抽 \(b_*\) 份真实条件起点，各自放开 \(K\)，行走 \(nR\) 步后结束。沿一条路径可读完全部所需时刻。分母另给 \(F\)，独立补全 \(b_*\) 份，读同一末时刻。每组只按给定资料抽，不用当前真值 \(U_e\) 生成起点，只将它作为 \(w(s)\) 的候选。用各组样本均值代替 DS12 中的条件积分，分子、分母各在取对数前按 DS12 截断，输出 \(\widetilde Z\)。若 \({\cal W}\) 为 DS13 的系数上端，则
\[
 E|\widetilde Z-Z_0|
 \le k^{-N}+
 \frac{(1+24\beta)|G|\Lambda_\beta({\cal W}+1)}{2\sqrt{b_*}} . \tag{DS14a}
\]
每份单时刻值在 \([0,\Lambda_\beta]\)，组平均的绝对误差均值至多 \(\Lambda_\beta/(2\sqrt{b_*})\)。分子估算在给 \(A,s\) 后用 DS13，分母在给 \(F,s\) 后直接用该界。按 \(p\) 及 \(a\) 分别积回，沿 DS14 的密度加权对数估计即得。不用各时刻独立，也不用各根独立。故 \(r=-1\) 粗步版在**能独立按真条件取起点**的前提下，要求固定逆幂精度只需多项式份数。没有证明产生这些起点的时间为多项式。用原始密度直接拒绝抽样，按单面振幅只保证成功率至少为 \(e^{-O(\beta k^4)}\)。

## 4　正插值和可见部分上的反查

### 4.1　有限支撑、无符号时间权、零频质量一

给定 \(L_*\ge2\)，令 \(\theta(x)=\arccos(1-2x)\)。取实角集合 \(S'\subset(0,\pi/2]\)，\(\{0\}\cup S'\cup(-S')\) 在模 \(2\pi\) 圆上间距至少 \(16\pi/L_*\)。存在实多项式 \(V\)，次数 \(\le2(L_*-1)\)，满足
\[
 0\le V\le1,\quad V(0)=1,\quad
 V(x)\le\min(1,L_*^2\operatorname{dist}(\theta(x),S')^2).
 \tag{DS15}
\]
空集取一。更具体地，\(V(x)=\widehat v(\theta(x))^2\)，其中 \(v\) 是对称概率，支撑在 \(|i|<L_*\) 的整数上。

证明。令 \(b_i=(L_*-|i|)_+/L_*^2\)，其 Fourier 和为
\(B(u)=(\sin(L_*u/2)/(L_*\sin(u/2)))^2\)。在非零圆距处，\(B(u)\le\pi^2/(L_*^2 |u|_{\rm circ}^2)\)。对非零节点 \(s,t\in\pm S'\)，令 \(G_{st}=B(s-t)\)，\(r_s=B(s)\)。从任一节点按两侧距离求和，用 \(\sum_{j\ge1}j^{-2}\le2\)，得
\[
 \|G-I\|_{1\to1}\le1/64,\qquad
 \|r\|_1\le1/64,\quad \alpha=-G^{-1}r,\quad
 \|\alpha\|_1\le1/63 .                                         \tag{DS16}
\]
逆由几何级数给出，\(\alpha\) 实且 \(\alpha_{-t}=\alpha_t\)。把
\(b_j(1+\sum_t\alpha_t\cos(jt))\) 归一化为 \(v_j\)。系数全非负，归一化前在 \(s\) 处的变换为 \(r_s+\sum_tG_{st}\alpha_t=0\)。归一化后导数模至多 \(L_*\)，\(\cos(j\theta)\) 是 \(\cos\theta\) 的次数 \(|j|\) 多项式，故 DS15 成立。

这还提供簇的两种处理。要求同中心消至 \(2q\) 阶时，改用 \(\lfloor L_*/q\rfloor\) 和 \(q\) 次幂。若能把中心分到 \(q\) 组、组内满足该缩短长度的间距，则取各自多项式之积。组间间距可任意小，重复点重复计阶。与仅逐点分摊可用时长相比，对于等距 \(\theta_j=16\pi j/L_*\le\pi/2\) 可一次放 \(\lfloor L_*/32\rfloor\) 点，逐个独立平移 \(\pi/(2\theta_j)\) 所需的最远支撑却为 \((L_*/32)\sum 1/j\)。反向若仅靠支撑 \(|i|<L_*\) 的概率，\(0<\theta<\pi/(2L_*)\) 上其变换实部严格正。近零处的代价不能删。

### 4.2　对任一根、任一候选，先看表再删

任选 \(S\subset\{1,\ldots,J\}\)，其 \(\theta(j/n)\) 满足 DS15 的间距条件。也允许用上一段的多组形式。记
\[
 A_m(b;S)=
 \max_{\substack{1\le j_1<\cdots< j_m\le J,\ j_i\notin S\\
                  b_{j_i}b_{j_{i+1}}<0\ (i<m)}}
          \min_i |b_{j_i}|,\qquad A_m(b)=\min_S A_m(b;S).       \tag{DS17}
\]
空最大值取零。可从大到小扫幅度，超过门槛的余项按相同符号的连续段计数。比较的是正负段，零不计。\(A_m(b)\) 只看正阶差分。可用任一允许删法的较大值作上端。

一组间距时不必枚举删法。固定门槛 \(t\ge0\)，从左向右扫，记住最后一个删除位置（初值为零频）和最后一个保留的 \(|b_j|>t\) 的符号（初值空）。每个状态只存最少段数。保留一个大项时，仅在符号变化或原来为空时加一段。删除则须与上次删除相隔要求的角距，且不改保留符号。全体角度在 \((0,\pi/2]\)，上述检查已保证加上负角后的圆间距。未来选择只依这两项，故可合并同状态。末段最少数 \(<m\) 当且仅当 \(A_m\le t\)。在零和各幅度上二分，用 \(O(J^2\log(2J))\) 次比较。若每项改动不超过 \(e_*\)，则 \(A_m\) 变化不超过 \(e_*\)。确实每个门槛以上再加 \(e_*\) 的交替串仍保号并越过原门槛，两向再取最小即可。

有依 \(c,r,\eta,N,\varepsilon,\gamma,c_0\) 的固定 \(\kappa>0\)，充分细格取
\[
 m=\begin{cases}
 \lfloor\kappa\ell\rfloor,&r=-1,\\
 \lfloor\kappa\ell/(1+\log\ell)\rfloor,&r\ge0 ,
 \end{cases}
 \qquad
 \boxed{\quad |y|\le |b_0|+k^\eta A_m(b)+E_* .\quad}            \tag{DS18}
\]
实际上右侧 \(k^\eta\) 可取 \(J\max_{0\le a'<m}(8\pi^2 J)^{a'}/a'!\)。

证明。取达到最小的 \(S\)，作 DS15 的 \(V\)。只看没有删且 \(|b_j|>A_m(b)\) 的位置。自左而右，初始符号为 \(\operatorname{sign}y\)（零时结论直接成立）。每遇一个同当前符号的大值就在该下标放一个根，随后翻转符号。所放根 \(j_1<\cdots< j_b\) 给出严格更大的交替串，故根数 \(b<m\)。这里根数的字母 \(b\) 不表系数列。

取 \(t=\lfloor1/(2\sqrt\delta)\rfloor\)，给根 \(j_i\) 放因子
\[
 C_i(x)=\frac{T_t(1-2x)-T_t(1-2j_i/n)}{1-T_t(1-2j_i/n)},
 \qquad Q(x)=G_*(x)V(x)\prod_i C_i(x).                         \tag{DS19}
\]
在 \([0,\delta]\) 有 \(t\theta(x)\le\pi/2\)，所以每个因子在该窗只换一次号。又 \(t\ge1/(4\sqrt\delta)\)，
\(1-\cos(t\theta(x))\ge2t^2\theta(x)^2/\pi^2\ge 8t^2x/\pi^2\)，故
\(\|C_i\|_\infty\le4\pi^2 n\delta/j_i\le8\pi^2 J/j_i\)。
分母只付根到零的距离。总度数 \(\le4L_*+m t\le D\)。因 \(j_i\ge i\)，乘积一致上端至多 \((8\pi^2J)^b/b!\)。对 \(b\le m\le J\) 的对数至多 \(m\log(8e\pi^2J/m)\)，用 \(\log(m!)\ge m\log m-m\)。由 \(J\asymp\ell^{r+2}\)，在 \(r=-1\) 取 \(\kappa\) 小使 \(\kappa\log(C/\kappa)<\eta/2\)，在 \(r\ge0\) 用 \(\log(J/m)=(r+1+o(1))\log\ell\) 即可统一到 \(\le(\eta/2)\ell\)。

现在 DS11 乘 \(\operatorname{sign}y\)，已删项和根处恰为零，其余大项非正，剩下至多 \(J M A_m(b)\)，且 \(JM\le k^\eta\)。结论逐 \(s\) 和真 \(A\) 成立，完全不需将 \(Q\) 的选择提前。若先验只知剩余大点有少数同号段，这就给上端。若一张表差分虽大却大多同号，它们无法单独供应带号缺口。

### 4.3　回到可见标记，允许在不同时刻和步距中选择

为保留相对熵的幅度尺度，对 \(v\ge-a\) 写 \(h_a(v)=(a+v)\log(1+v/a)-v\)，端点连续取值。对 \(v\ge0\) 写 \(H_a(v)=h_a(v)\)。有
\[
 H_a(|v|)\le h_a(v)\le4H_a(|v|),\quad
 H_a(t v)\le t^2 H_a(v)\quad(t\ge1,\ v\ge0),\quad
 H_a(v)\le v^2/(2a)\quad(v\ge0).                               \tag{DS20}
\]
正半轴用 \(H_a(v)=\int_0^v(v-u)/(a+u)\,du\)。负半轴 \(v=-u,\ 0\le u\le a\)，二阶导比较给第一处下端，上端用 \(h_a(-u)\le u^2/a\) 与 \(H_a(u)\ge u^2/(4a)\)。

由凸性、三倍缩放、DS18 有
\[
 \begin{split}
 T&=\sum_e\bigg[D(m(nR)\Vert a)+\int H_a(k^\eta A_m(b))\,ds\bigg],\\
 {\cal D}&\le12 T+6\sum_e\int E_*^2/a\,ds,\qquad
 E\sum_e\int E_*^2/a\,ds\le k^{-4H}|G|(\Lambda_\beta-1).
 \end{split}                                                     \tag{DS21}
\]
也可把第一项换为 \(\int H_a(|b_0|)\,ds\)。两项连同误差可逐 \(e,s,A\) 从预定有限时刻表中择优，先取两项之和再取最小，误差平方至多按表数取并。固定多项式张表如有共同参数界，可先把 \(N\) 提高支付。因 \(H_a\) 为平方与相对熵之间的实际函数，这里无需假设大似然比的 \(\chi^2\) 尾有统一界。

只在以下反查调用 [DRP2、11、12](../physical-returns226/README.md)。标准空间 \((4,8,32)\) 单位热长 S1 概率 \(p_i\) 满足 \(X_m=(\sum p_i^2)^{-1}=O(1)\)、\(X_m\sum_i p_i(X_m p_i-1)^2=O(1)\)。同一提取有 \(u_m^4 P(\infty,u_m,u_m,u_m)\) 共同正峰，且每个指定换轴首分量满足 [BU28](../physical-bulk201/README.md) 固定开窗单片消失。\(V_\epsilon\) 取 \(x=0,2k\) 两墙同一非零标记。下标 \(V\) 表先星限，再送 \(\epsilon\downarrow0\)。这些前提下 \(P(V_\epsilon)\to p_{\rm vis}(4)>0\)，在标记内 \(Z_0\) 和 \({\cal D}\) 各依概率越过每一固定门槛。故对任意固定 \(v\)
\[
 \boxed{\quad
 \overline{\lim}_V P(V_\epsilon,\widehat Z\le v)=
 \overline{\lim}_V P(V_\epsilon,T\le v)=0,\qquad
 EZ_0\longrightarrow+\infty .\quad}                            \tag{DS22}
\]
最后一步用 \(P(Z_0<-s)\le e^{-s}\)。只要在标记中有固定正质量的 \(T\) 或 \(\widehat Z\) 有界即可反查合取。若末时刻熵紧而交替项有界，也得到冲突。未断言每根都出现交替。\(W,K\) 与真前缀的读法保留在本角内，外场按原圆积分。若要按 DRP8–10 回到原表，搬运同一局部规则，DS14 用 Markov，DS21 先扣误差再用 DRP12。仍只返回整棵树至少一次冲突。


## 5　把所有根合成一张带号表

逐根读数的交替位置可能不同。下面给出平均、相减后仍须查交替的另一条必要性，它不从逐根取平均推得。

### 5.1　两套内积

第一套取 DS1–5 的 \(L,L_A,f\)，内积 \(\sum_e\int ds\,dP/a\)。第二套在每根候选 \(s\) 再加 \(\rho>0\)，用 [NSR7–8](../physical-sources226/README.md) 的
\[
 d\mu=(w(s)+\rho)dP,\qquad
 f^\mu=\frac{w}{w+\rho}-\frac{a}{a+\rho},\qquad
 \|z\|^2=\sum_e\int ds\int_0^\infty \int z^2\,d\mu\,\frac{d\rho}{\rho}.
 \tag{DS23}
\]
热浴换为此正权下的条件平均。为保局部传播，将本键与六旁路涉及的至多 19 根边各自另用一色，其余沿原 64 色。冻结方式仍为 \(F,A\)。新权只使这些边彼此相邻。在以本键为中心的半径一球内新增边不会加快向外的传播。任一步同时更新的自由坐标条件独立，DS3 的幂等式原样成立。内积中 \(\rho\) 的因子不改变给定参数的条件律。

两套分别简记 \(z=f\) 或 \(f^\mu\)，\(L_0,L_1\) 为对应的少冻、多冻核，\(\Pi_0,\Pi_1\) 为固定投影。写 \(I_*=\|\Pi_1 z\|^2\)，则
\[
 \begin{array}{c|c|c}
     & I_* &\|z\|^2\\ \hline
  \text{原核} &\sum_e E\int (p-a)^2/a\ge E Z_0 &\le |G|\Lambda_\beta\\
  \text{局部加权} & E Z_0 &\sum_e E D(w\Vert a)\le |G|\Lambda_\beta
 \end{array}
 \qquad\qquad\Pi_0z=0 .                                        \tag{DS24}
\]
加权时 \(\Pi_1 z=p/(p+\rho)-a/(a+\rho)\)。直接在平方中把权对 \(A\) 条件平均，再用
\[
 \int_0^\infty\frac{\rho(x-a)^2}{(x+\rho)(a+\rho)^2}\,d\rho
      = x\log(x/a)-x+a
\]
即得，因被积函数等于 \(x[(a+\rho)^{-1}-(x+\rho)^{-1}]+(a-x)a/(a+\rho)^2\)。原核用 \(\log t\le t-1\)。这里先用球帽给出的上界。用 [DRP19](../physical-returns226/README.md) 的单面预算和 \(a\) 在 \(F\) 预测中的最优性，加权套还能改为 \(O(|G|)\)。

### 5.2　从两个普通热相关的差分查一组数

令 \(\nu_i\) 为 \(1-L_i\) 对 \(z\) 的谱测度，**去掉零根**。包括 DS24 的全部求和和积分。令 \(\Delta=\nu_0-\nu_1\)，则对 \(\deg P_*\le2d\)
\[
 \int P_*(x)\,d\Delta(x)=P_*(0)I_* ,\qquad
 \|\Delta\|_{\rm TV,abs}\le 2\|z\|^2.                            \tag{DS25}
\]
这里总变差指绝对值测度的总质量。两套完整谱在 \(2d\) 阶内各矩相同，去根时多冻核少了 \(I_*\)，所以右边为正。此处确实不假定两个非零谱可逐根配对。

写 \(x_R=1-(1-x)^R,\ d_j=\int B_{nj}(x_R)d\Delta(x)\)。
对 \(j\ge1\)，只用两个未去根的热相关
\[
 C_i(v)=\langle z,L_i^v z\rangle,\qquad
 d_j={n\choose j}\sum_{a'=0}^j(-1)^{a'}{j\choose a'}
   (C_0-C_1)((n-j+a')R),\qquad
 d_0=C_0(nR)-C_1(nR)+I_* \le C_0(nR).
 \tag{DS26}
\]
每一张核各自对 \(j\ge1\) 给非负差分。上端保留了它们相减的方向。若直接用 \(d_0\) 求值会把未知量 \(I_*\) 放回去，所以下式只用 \(C_0(nR)\)。

对 \(Q\) 作 DS6–11。细步用 DS25 精确插值。粗步把每个 \((1-x)^{iR}\) 换成 DS7 的低次多项式，零点值不变，误差对 \(|\Delta|\) 付费。高下标直接用 \(\sum |d_j|\le2\|z\|^2\)。因此 \(|I_*-\sum_{j\le J}Q(j/n)d_j|\le 2 k^{-2H}\|z\|^2\)。在 DS18 证明中初始符号恒取正，\(d_0\) 保留原号，得到单表上端
\[
 \boxed{\quad
 EZ_0\le I_*\le C_0(nR)+k^\eta A_m((d_j)_{1\le j\le J})
                          +2k^{-2H}\|z\|^2 .\quad}              \tag{DS27}
\]
这里 \(A_m\) 还可只求从正号开始的交替串，因为第一个触发根必为正。两套中任一套右侧有界即可反查 DS22。只在 \(C_0(nR)=O(1)\) 时，才可断言对**每个**允许删法都要留下同一张合并表的长串，最小幅度乘 \(k^\eta\) 还须发散。未把该先决条件视为已证。

### 5.3　实际辅助谱上也可删除一批中心

还可在形成 DS26 **以前**取 DS15 的 \(V_0(x)\)，此处角度为真实 \(x=1-\lambda(L_i)\) 的 \(\theta(x)\)，令长度 \(\le \lfloor d/8\rfloor\)。用源
\(z_i'=\widehat v(\theta(1-L_i))z\)，这是次数 \(\le\lfloor d/8\rfloor\) 的实多项式作用，DS3 给两源相等。固定投影不变，非零谱换成 \(V_0\nu_i\)，范数不增。留 \(d'=\lfloor d/2\rfloor\) 作 DS3–27 的传播长度，其余完全同证。只须给两核同一多项式，可逐位置和积分参数选，按共同冻结资料分解时可依 \(F\) 选。若在成表后才按实际 \(A\) 对两核**分别**选，矩等式不保证保留。

因 \(V_0\le L_*^2 \operatorname{dist}^2\)，低窗外用 \(G_*\) 或 \(L_0^{nR}\) 抑制，窗内各中心半宽 \(w_*\) 的邻域至多留下 \(L_*^2 w_*^2\) 倍的原绝对质量。尤其 \(L_*\asymp d,\ w_*=k^{-3}\) 时，DS24 给这些邻域总共 \(O(k^{-1}\Lambda_\beta)\)。可取数量随 \(k\) 增长的整组中心。这里的低窗是辅助谱。没有按物理热根频率套用这个乘子。

## 6　反向见证，晚时刻的次数尺度不可随意提高

下面构造一个与 DS3、5、25 的假设相容的正收缩例。它还能写成有限可逆条件更新，且两核只在图距 \(d\) 的末点不同。取 \(r\ge1\)、任意固定 \(P_0>0\)，保留 \(d=\lfloor k/8\rfloor,\ \ell=\log k\)。令 \(m_0\) 为向上取偶的 \(C\ell/\log\ell\)，\(C\) 充分大。取 \(2d+1\) 个递增节点。前 \(m_0\) 个等距铺满 \([d^{-2},2d^{-2}]\)，后 \(b+1\) 个为
\[
 b=2d-m_0,\qquad x_j=h+(a_*-h)\sin^2(\pi j/(2b)),\quad
 0\le j\le b,\quad h=(\ell/d)^2,\quad a_*=1/8 .                  \tag{DS28}
\]
合并起号 \(z_1<\cdots<z_{2d+1}\)。设
\[
 w_i=\prod_{t\ne i}\frac{z_t}{z_t-z_i},\qquad
  \sum_i w_i Q(z_i)=Q(0)\quad(\deg Q\le2d),\quad
 {\rm sign}(w_i)=(-1)^{i-1}.                                    \tag{DS29}
\]
第一式是 Lagrange 取值，节点全非零。只保留奇数号节点时，在该子表重算权 \(w_i'\)，也有 \(d\) 阶矩。两表均满足
\[
 \sum_{\rm 低}|w_i|\le k^{o(1)},\qquad
 \sum_{\rm 高}|w_i|\le k^{-P_0},                                \tag{DS30}
\]
对子表按 \(w_i'\) 计。低点自身的等距插值绝对权和至多 \(C_1^{m_0}\)，由间距和分母 \((i-1)!(m_0-i)!\) 即得。增加高点给每个低权乘至多 \(\exp(4d^{-2}\sum_j1/x_j)=\exp(O(1/\ell))\)。用 \(x_j\ge d^{-2}(\ell^2+c_2j^2)\) 及积分比较。高点自身的绝对权和为 \(T_b((a_*+h)/(a_*-h))\)，因为该区间的 Chebyshev 多项式在这些点恰取交替号。此值 \(\le\exp(C_3\ell)\)。增加低点给每个高权乘至多 \((4/\ell^2)^{m_0}\)。奇数子表的高点恰为每隔一个的节点，阶数变为 \(b/2\)，低点仍等距、数目减半。故先给 \(P_0\) 再取 \(C\) 即可。

### 6.1　将带号矩做成同一对可逆核

写 \(W_*=\sum_{i\ {\rm 奇}}w_i\)。两张概率表
\[
 \mu_+=W_*^{-1}\sum_{i\ {\rm 奇}}w_i\delta_{z_i},\qquad
 \mu_-=W_*^{-1}\left(\delta_0+\sum_{i\ {\rm 偶}}|w_i|\delta_{z_i}\right)
 \tag{DS31}
\]
各有 \(d+1\) 点，前 \(2d\) 阶矩相同。将 \(1,x,\ldots,x^d\) 按共同内积正交归一，并令第 \(j\) 项首项符号为 \((-1)^j\)。两张表上乘 \(x\) 的矩阵 \(A,B\) 分别为三对角，紧邻非对角元严格负。因为 \(x\) 只升一次，紧邻系数为两首项之比。矩相同使矩阵只在 \(dd\) 项有差。\(B\) 有零根，取其单位零向量 \(\psi\) 各分量为正。确实用绝对值替换不升能量，若有零分量，方程沿非零的相邻项传到全部为零。常数基向量 \(e_0\) 在零根上的谱质量为 \(1/W_*\)。于是
\[
 0\le B\le A\le a_* I,\qquad
 A-B=\gamma_* e_de_d^\top,\quad
 0<\gamma_*\le a_*,\quad \psi_0^2=1/W_* .                      \tag{DS32}
\]
正号由 \(A\) 正定和 \(\langle\psi,A\psi\rangle=\gamma_*\psi_d^2\) 给出。

在 \(\{0,\ldots,d\}\) 上令 \(T_{ij}=(I-B)_{ij}\psi_j/\psi_i\)，平稳概率 \(\pi_i=\psi_i^2\)。它逐元非负、行和一、可逆。添公平号 \(\sigma\)。多冻核保号，只走 \(T\)。少冻核仅改末点自环，分出 \(\gamma_*/2\) 给原地翻号。于偶号、奇号子空间，经平稳平方根共轭，少冻核分别为 \(I-B,I-A\)，多冻核两者均为 \(I-B\)。二者均正收缩。

它们确可写成条件投影的凸组合。每条边 \(i,i+1\) 需要以 \(q_i=T_{i,i+1}+T_{i+1,i}\le2a_*\) 的概率对这对点按 \(\pi\) 平均，号不动。以各 \(2a_*\) 的概率选边起点奇偶，选中类内各对以 \(q_i/(2a_*)\) 独立启用。一批不交点对的同时平均就是对相应划分的条件投影。另以 \(\gamma_*\) 概率仅在末点重抽公平号，余下用恒等，因 \(4a_*+\gamma_*<1\)。多冻时去掉最后一次重抽换成恒等。

### 6.2　远号的低点贡献和交替数

取 \(f(i,\sigma)=\sigma1_{\{i=0\}}\)，给号作远读数，\(\Pi_A f=\sigma/W_*\)。两核前 \(d\) 步作用于 \(f\) 逐点相同，因从零到末点需 \(d\) 步。两张去根谱之差是 \(W_*^{-2}\sum w_i\delta_{z_i}\)。少冻核的奇号空间只含奇数号节点，因 DS3 的 \(d\) 阶插值唯一性，
\[
 b_j=\frac{\sigma}{W_*}\sum_{i\ {\rm 奇}} w_i' B_{nj}(1-(1-z_i)^R).
 \tag{DS33}
\]
\(j=0\) 除以 \(\sigma/W_*\) 后绝对值至多 \(k^{o(1)}e^{-nR/d^2}+k^{-P_0}=o(1)\)。高点对所有 \(j\) 的绝对和至多 \(k^{-P_0}\)。对低点单独看，除去正因子 \({n\choose j}\)，它们是 \(m_0/2\) 个不同正底的实指数和。因此 \(j\) 序列至多 \(m_0/2-1\) 次严格变号。证明是除以最小底的指数，再用 Rolle 归纳，每个换号区间至少含一个零点。于是即使不删点
\[
 m>m_0/2\quad\Longrightarrow\quad
 A_m(b;\varnothing)\le k^{-P_0}/W_* .                          \tag{DS34}
\]
DS26 的带号表同证，用全部 \(m_0\) 个低点和 \(W_*^{-2}\)。其 \(C_0(nR)/I_*\le W_* e^{-nR/d^2}=o(1)\)。\(W_*\le k^{o(1)}\)，取 \(k\) 份直和甚至能使总平方信号发散而末时刻单项相对消失。故 DS18 的晚时刻次数量级在这些局部矩和正收缩条件下不能一般提高到 \(\omega(\ell/\log\ell)\)。\(r=-1\) 时表长已是 \(O(\ell)\)。这里的端号和指标链没有四维 Wilson 的作用、几何或物理热迹。此反查只界定单靠矩与正性可得的范围。


### 6.3　粗步版的系数放大在这些假设下已同阶

再取同一种可逆链，把 DS28 的低点全部去掉，直接在
\([h,a_*]\) 取 \(2d+1\) 个 Chebyshev 极值点，
\(h=(\alpha\ell/d)^2\)，固定 \(\alpha>0\)。DS29、31、32 原样有效。
\[
 1\le W_*\le T_{2d}((a_*+h)/(a_*-h))
 \le \exp(8d\sqrt{h/a_*})=k^\xi,\qquad \xi=8\alpha/\sqrt{a_*}.
 \tag{DS35}
\]
末步用 \(2\operatorname{artanh}x\le4x\) 于充分小 \(x\)。奇号空间内少冻核 \(L\) 的范数至多 \(1-h\)。给号的投影是奇函数，对每个号值其模等于二范数。若所有可取的晚时刻 \(u_i\ge c'k^2\ell^r\)，则
\[
 |\Pi_A L^{u_i}f|\le W_*^{-1/2} e^{-64c'\alpha^2\ell^{r+2}} .
\]
因此对任何带号系数，哪怕在看到这些值后再选，
\[
 \left|\Pi_A f-\sum_i a_i\Pi_A L^{u_i}f\right|
       \le\frac1{2W_*}
 \quad\Longrightarrow\quad
 \boxed{\quad
 \sum_i|a_i|\ \ge\ \frac{e^{64c'\alpha^2\ell^{r+2}}}{2\sqrt{W_*}} .\quad}
 \tag{DS36}
\]
取 \(\xi<1/4\) 时本来信号的 \(k\) 份平方直和发散。对每个固定 \(r\ge0\)，DS36 迫使放大系数的**对数**至少为 \(\Omega(\ell^{r+2})\)，与粗步 DS13 同阶。\(r=-1\) 且 \(64c'\alpha^2>\xi/2\) 时也迫使固定幂放大。任意 \(c'>0\) 可另取较大的 \(\alpha\) 使不等式成立，此时要把目标逆幂阶选在 \(\xi\) 以上才保证相对误差。若仅把这些晚时刻向量给同一估计器，要求同时对 \(f,-f\) 成功，输入取最大范数，其 Lipschitz 常数有同一必要下端，两次结果相距至少 \(1/W_*\)。这没有给可读取作用、早时刻或有其他先验的算法下限，更没有证明 Wilson 上必须付这个代价。


## 7　使用次序和反查边界

1. **先定尺度和读法。** 在原圆先选 \(c,r,N,\varepsilon,\eta\)。用 DS9 的格内时刻、DS4 的条件密度和 DS13 的系数。若只需一个真样本的读数，在每根真 \(U_e\) 只算 DS12，按 DS14 回传。若有独立条件起点，可用 DS14a 另定预算。只有第 4.3 节在物理门槛上使用 DRP11。
2. **查带号差。** 在原作用上，均值路线只需由 DS26 的两套真热浴相关求 \(j\ge1\) 的一张差分表、\(C_0(nR)\) 一个标量。若用 DS24 的第二套，必须把局部权也放进条件更新。这时表对应相对熵本身。若只有一份实得真外框，在 DS21 用真 \(F,K\) 条件投影。选择哪个门槛影响的是所需上端，不可把均值差的符号当成每条真路径的符号。
3. **仍缺的物理估计。** 对一组允许尺度，证明 \(C_0(nR)\) 一致有界并将 DS27 的首号为正的交替幅度压至 \(O(k^{-\eta})\)，或直接使 DS21、DS14 在标记中有固定正质量的有界读数，即可反查。本稿未证明这些条件在真实裸史上成立。两条谱可能都很大，只有真符号和真分母下的差进入 DS27。DS22 也没有把判向冲突定位到预定第一刀。
4. **其他模型。** 紧致 \(U(1)\) 可在保留谐和角、整数通量及绕数时用圆上单键热浴，球帽幂改为 \(1/2\)，但需另证物理输入。非紧三色 Maxwell 先去点规和零模，保留每色两横极化。无全局正下密度时 DS14 的截断论证不适用。第一非零纵模 \(aE=2\operatorname{arsinh}(\sin(\pi a/x))\)，方盒 \(x=Y\) 先细化有 \(YE\to2\pi\)，固定 \(Y\) 先逐盒细化再增 \(x\) 则 \(YE\to0\)。辅助 \(nR\) 不能替物理长度。四维共形窗口允许固定形状热迹有界与能量 \(O(1/u_m)\) 并存。伴随 Banks–Zaks 候选、热边界 \(\mathcal N=4\) 的作用、正性及 BU28 各须重核。固定临界厚度的三维 Ising 型解禁闭满足 \(Z_c/u_m\to0\)，在所定正比例几何之外。本稿未得指定相质量隙。

## 8　离线复算

从项目根运行

    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-sieve229/check.py --lean

只解包本目录的三个文件后可运行

    VERIFIED_CORE=/path/to/VerifiedCore OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean

使用 Python 3、NumPy、elan、Lean 4.32.0 和已编好的 Mathlib。也可给完整的 LEAN_PATH 代替 VERIFIED_CORE。省去 --lean 只跑有限复算。固定种子 22920261227，无联网和持久化结果。核对脚本不导入其它项目源码。下列均为有限代数或数值对照。

|位置|核对范围|
|---|---|
|DS1–3|96 种四维面方向和起点奇偶，481 个格步的外框余量。七自旋链用正权 \(\prod(4+x_i x_{i+1})\) 与单点热浴，给末位前后 24 项同场传播、54 项双倍阶矩|
|DS4–14、23–27|第一位候选两号，原权和两种局部权。96 项给末位的差分矩、84 项去固定根后的带号矩。96 项短多项式替代长时间，3 组正步距上的精确末段恢复。另有 600 组熵、截断和 9 组变分积分对照|
|DS15–19|正插值核对 140 个对称 Fourier 节点、420 个邻域值。18,296 次交替选根、120 次动态删点与穷举及扰动对照、387 次有理数压缩多项式检验|
|DS28–36|8 个不同长度的有理节点表，96 项带号插值、380 项 Jacobi 矩阵元、44 对条件平均、144 项末点真投影及带号谱、32 项放大反查。另用 24 组 Chebyshev 高低两簇及奇数子表核对对数权界|
|[Audit.lean](Audit.lean)|55 条有限引理。含二项基底的降阶乘变换、有限带号矩插值、真实热差分、正包络修正、贪心扫描确给交替子列及余量、真密度加权对数误差、加权投影、去根号向和放大下端。警告按错，逐名核仅有 propext、Classical.choice、Quot.sound 以内的依赖|

热浴链、差分、插值与末点链使用整数或有理数。正插值 Gram 求解、熵及连续积分、指数尾界对照与高低两簇渐近例证中含浮点，严格证明在正文。有限链没有充作四维 Wilson 样本。Lean 未形式化一般谱定理、紧群积分、全部渐近或物理输入。

