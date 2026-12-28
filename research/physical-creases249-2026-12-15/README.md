# 第 249 轮　时间带辨向需要整片重建和一条真桥上的共同信息

2026-12-28。式号 CRS。[输入与复算](math_tools/handoffs/2026-12-15/physical-creases249/INPUT.md) · [BR](math_tools/handoffs/2026-12-15/physical-branch249/README.md) · [XCP](math_tools/handoffs/2026-12-15/physical-crosscap249/README.md) · [LAT](math_tools/handoffs/2026-12-15/physical-lattice249/README.md) · [ALS](math_tools/handoffs/2026-12-15/physical-aliastight249/README.md)

把一道固定正宽的时间缺口留空，沿长轴 \(x\) 在有限窗内还能辨出反射交换的一对首分量吗？本轮得到三层限制。

1. [BR1–17](math_tools/handoffs/2026-12-15/physical-branch249/README.md) 把上一轮 [ARC13](math_tools/handoffs/2026-12-15/physical-arcade248/README.md) 的 \(2(r-m)\) 压到 \(r-m\)。能支付差异的必须是**同一解析根内同时有两种反射符号**的方向。只在一个周长相遇的两根不能支付这一对。单看普通迹不保证无交叉，[LAT](math_tools/handoffs/2026-12-15/physical-lattice249/README.md) 给真双轴正的例子。
2. 若开半圈观测同组的列恰是这一对，[XCP1、18](math_tools/handoffs/2026-12-15/physical-crosscap249/README.md) 允许**两串**各自宽过半周一个固定量，别组可以含固定列。[ALS](math_tools/handoffs/2026-12-15/physical-aliastight249/README.md) 单独核过逐格平移，不让窄缺口靠奇步混叠。
3. 下文给不要求追踪解析根的必要条件。若一条留隙带能辨向，取任何预定足够细的**有限物理时间网格**，只保留各格点的整张原空间片，在普通圆上就能以随横长指数下降的错误读回方向。给两对径片后，在**同一半圆真桥**上放两套错开的网格。若一个开半圈组里的每一列都能在指定带宽辨向，这两套网格之间必须有线性于横长的条件信息，同时有指数多近一奇异值。只给一个不完整组仍有 CRS19 的下端。未证消去全空间片上一处共同横向缺口的代价。

## 1　原史与观测分组

同 [ARC §1](math_tools/handoffs/2026-12-15/physical-arcade248/README.md)。四维各向同性基本表示 \(SU(2)\) Wilson，正键概率 Haar、反键读逆，每个正面一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)，全部原时间键、点规、普通 Gauss 全迹及所有整数重数。保留指定相、同一裸史与共同体积扣除。以 \(u_j=2^j u_0\) 量长，\((t,x,y,z)=(4,T,8,32)\)，每单位 \(k\) 格。沿普通全尾 S1 有界支，标准空间 \((4,8,32)\) 单位热概率 \(p_i\) 有 \(X=(\sum p_i^2)^{-1}=O(1)\) 以及 \(X\sum p_i(Xp_i-1)^2=O(1)\)。使用 [#107 (3)](math_tools/handoffs/2026-12-14/physical-mark107/README.md) 的固定正热长上端及 [BU3–8](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的横轴首簇。先固定物理几何、整步取整余量和有限菜单，同一共同晚外盒内取充分细格，按原限后升层合记 \(*\)。横长度 \(T\) 最后沿整数增长。指数估计均指每一固定 \(T\) 的星上限。没有给 \(k,T\) 同时增长的速度。本稿 §§1–5 不用 BU28。

沿 \(x\) 的归首传递记 \(S_d\)，\(Z_T=\operatorname{Tr}S_T\to r\)（先过星限）。\(r\) 个趋于一的单位距离特征值后为不超过 \(e^{-2\kappa}<1\) 的余谱。取 BU 的不交非负近首列 \(\xi_i\)，两端插同列的开段律记 \(q_i\)。时间反射 \(\theta:t\mapsto-t\) 诱导对合 \(\sigma\)。所有平移对分量平凡，可用 [ALS1](math_tools/handoffs/2026-12-15/physical-aliastight249/README.md)，也可只预置 \(r!\) 倍数的平移，并留正宽余量。

固定 \(2<l<4\)。对所有有限宽横窗内支撑在宽 \(l\) 开时间弧内且有严格余量的试验，按极限开段律相同把列分组，记组号 \(C(i)\)。先取可数个有理窗及余量下每对 TV 的共同极限，随后保留各不同组间的逐格有界见证。有限组使它们能共用一只宽 \(l_0<l\) 的弧和一个固定整数宽 \(d\) 的横窗。按中心放置，加进时间镜像。以同一方式在开半圈分组，记组号 \(B(i)\)，这是较粗的分组。按 [TRN1](math_tools/handoffs/2026-12-15/physical-turning247/README.md)，
\[
 B(\sigma i)=B(i),\qquad
 s_i=\operatorname{sgn}(C(i))\in\{0,\pm1\},\qquad s_{\sigma i}=-s_i .
 \tag{CRS1}
\]
此处每对被交换的细组各选相反的号，固定细组给 0。令 \(D=\{i:s_i\ne0\}\)。称一个粗组完备，若其中所有列都在 \(D\)。记这些粗组之并为 \(D_0\)，\(\alpha=|D_0|/r,\ \alpha'=|D|/r\)。若没有完备组，下文关于 \(\alpha\) 的正结论不给正数。相同见证组合可用于对任一分量置号的更细读数。所有号都指换轴首列，不给原相编号。

## 2　沿长轴以指数精度报告组号

**先在同一开段内重复。** 令 \(f\) 是一个见证，\(|f|\le1\)，可沿 \(x\) 反向对称化，因两端同列不改均值。把若干见证补到同宽 \(d\)，将 \(n\) 份窗首尾相接。取 \(m_i=\lim_* E_{q_i}f\)，记 \(V(t)\) 为加权 \(e^{t(f-m_i)}\) 的 \(d\) 段核，则
\[
 \lim_* E_{q_i}\exp\left(t\sum_{b=1}^n(f_b-m_i)\right)
      =\langle\xi_i,V(t)^n\xi_i\rangle .
 \tag{CRS2}
\]
左侧按 \(nd\) 开段取律。右侧取同一极限空间。每个固定的整数 \(n\) 和实数 \(t\) 先在原格把核连乘。下面给出不用量化相邻样本独立性的估计。

与 [EA2](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 相同，取极限 Hilbert 空间中 \(|v|\le A\xi_i\)（某有限 \(A\)）各列的闭包作为子空间 \(\mathcal B_i\)。也可用共同超积，只用有限个算子乘积的矩阵元。因 \(|V(t)v|\le e^{2|t|}S_d|v|\) 且 \(S_d\xi_i=\xi_i\) 在极限成立，\(\mathcal B_i\) 不变。它正交于其余首列，\(S_d\) 在其中的正交余部算子范数至多 \(\gamma=e^{-2\kappa d}<1\)。对 \(|t|\le1/4\)，逐核 Taylor 和正核支配给
\[
 \|V(t)-S_d\|\le4|t|,\qquad
 |\langle\xi_i,(V(t)-S_d)\xi_i\rangle|\le4t^2 .
 \tag{CRS3}
\]
第二项用中心化。写单位向量为 \(c\xi_i+v,\ \|v\|=z,\ v\perp\xi_i\)。当 \(4|t|\le(1-\gamma)/2\)，自伴性及取二次型绝对值得
\[
 \|V(t)|_{\mathcal B_i}\|\le
 \sup_{0\le z\le1}\{1+4t^2+8|t|z-(1-\gamma)z^2/2\}
       \le 1+(4+32/(1-\gamma))t^2.                              \tag{CRS4}
\]
因此固定正偏差的两侧超限率各为 \(O(e^{-c n})\)。没有把 \(V(t)\) 当成半正定算子。有限个报告坐标联合，按最近均值中心分类，给
\[
            \limsup_*\max_i q_i\{\widehat C\ne C(i)\}
                          \le C_1 e^{-c_1 n}.                    \tag{CRS5}
\]
中心恰相同者先合组，阈值取不同中心间距的固定小倍数。对粗组同理。此结论允许报告沿 \(t\) 作预定有限个平移，仍在相同 \(x\) 窗内。

**回到普通圆。** 所有报告使用一段长度至多 \(T/2\) 的共同横窗，取 \(n=\lfloor T/(2d)\rfloor\)。余弧原核与不交列投影的差，按 BU4 用 HS 付，横窗上的试验取模后由 \(S_{nd}\) 支配，其 HS 范数一致有界。故任意固定批的联合记录是同列等权混合，TV 误差 \(O(e^{-cT})\)。可以把两套资料放在**不相交**的两个横窗，各宽约 \(T/4\)，中间和回程各留约 \(T/4\)，按 BU29 付两次同量级误差。于是普通圆上各个报告同时报出同组的失败概率至多
\[
       \varepsilon_T=C e^{-c T},\qquad
       {\Pr}_T\{\widehat C=c_0\}=|c_0|/r+O(\varepsilon_T),        \tag{CRS6}
\]
后式 \(|c_0|\) 是该组列数。以下将常数依赖于固定菜单的有限倍损失并入 \(\varepsilon_T\)。可在每个固定 \(T\) 上用稍宽的误差对充分晚原格逐格读，不能同时取 \(T\) 随 \(k\) 增长。

## 3　去掉全部时间区间内的原场

取时间周 \(4\) 上的有限分划 \(\mathcal P\)，每格间距严格小于 \(4-l\)。给分点处全部原空间片 \(Y_{\mathcal P}\)，不含时间键。令 \(U_b\) 是第 \(b\) 段的所有余键，含首尾时间键。原普通圆上有
\[
       {\cal L}((U_b)_b\mid Y_{\mathcal P})
       =\bigotimes_b {\cal L}(U_b\mid Y_{\mathcal P}) .             \tag{CRS7}
\]
每一面只落在一段或给定的片中。选上节的一只报告 \(H\) 作原号。对每一段 \(b\)，把整个读带移开该段，留固定余量，得报告 \(H_b\)。只动时间位置，不改变分量编号。由 CRS6，
\[
                 {\Pr}_T(H\ne H_b)\le\varepsilon_T .
 \tag{CRS8}
\]
一套报告可以读很多横键，但 \(H_b\) 不依赖 \(U_b\)。要读细组号时统一用细组号，读三值号时则统一用三值号。

给 \(Y_{\mathcal P}\) 后依次把每个 \(U_b\) 换成独立同律样本。每一步前后都是原平衡根，且本步的 \(H_b\) 完全相同。并集界及 CRS7 给
\[
 E[1-\textstyle\sum_j{\Pr}(H=j\mid Y_{\mathcal P})^2]
     \le2\sum_b{\Pr}(H\ne H_b).
 \tag{CRS9}
\]
因此只给 \(Y_{\mathcal P}\) 的最大后验分类器 \(s_{\mathcal P}\) 误判率不超过右端，用的是 \(\sum p_i^2\le\max p_i\)。无需抽样算法。有限个分划可在同一圆上共用 \(H\)，两两输出错开的概率也为 \(O(\varepsilon_T)\)。

**反射。** 若分划关于 0 对称且读三值号，\(H\circ\theta\) 与 \(-H\) 以 \(1-O(\varepsilon_T)\) 概率相同。将 \(s_{\mathcal P}(Y)\) 改成 \({\rm sign}(s_{\mathcal P}(Y)-s_{\mathcal P}(\theta Y))\)，取 \({\rm sign}(0)=0\)，仍有同阶误差并严格反对称。这里用到普通圆的时间反射不变性，未在给标记后作 DLR 断言。

## 4　只看真实的一臂，两套时间片都要留什么

在 \(0,2\) 两张整片取共同底 \(Y\)。两个半圈从 0 指向 2，负半圈反向后，两臂给 \(Y\) 独立同律。在正半圈放两张分点表 \(\mathcal P_0,\mathcal P_1\)，内点互异且间距和端距严格正，各自最大步严格小于 \(4-l\)，在负半圈镜映。正半圈两套内部整片记 \(U_0,U_1\)，负半圈相应为 \(V_0,V_1\)。用 CRS9 得严格反对称的三值号 \(s_j(U_j,V_j;Y)\)。令
\[
 d_j(Y)=\Pr(s_j\ne0\mid Y),\quad e(Y)=\Pr(s_0\ne s_1\mid Y),
 \qquad \bar d=(d_0+d_1)/2 .
\]
则
\[
       E\bar d=\alpha'+O(\varepsilon_T),\qquad E e=O(\varepsilon_T).
 \tag{CRS10}
\]
更强地，有可测的底事件 \(G\) 使
\[
             P(G)=\alpha+O(\varepsilon_T),\qquad
             E[1_G(1-\bar d+e)]\le C\varepsilon_T .              \tag{CRS11}
\]
证明用开半圈粗组报告判定是否属于 \(D_0\)。两半各报一次，已依 CRS6 知不合率 \(O(\varepsilon_T)\)。给底后两票独立同率，故条件成功率取 \(1/2\) 截断即可用 \(Y\) 报出同一件事。完备组里全是非零号，其外可有可辨列，故 CRS10 不能自行换成 CRS11。

### 4.1　两只同底独立副本消去反对称号

直接用 [CTZ30](math_tools/handoffs/2026-12-15/physical-centers248/README.md) 的有向计数。给底后取 \(N\) 个共同参考正半场。第 \(j\) 张表对真 \(U_j\) 及每份参考的同张表求 \(s_j\)，所得三值串记 \(L_j\)。参考固定后这是各张表各自的函数。对参考求平均有
\[
 E_{\rm ref}\Pr(L_0\ne L_1\mid Y)\le N e(Y),\qquad
 E_{\rm ref}\sum_a\Pr(L_j=a\mid Y,{\rm ref})^2
              \le1-d_j(Y)+2/(N+2).                               \tag{CRS12}
\]
第一项用并集界，第二项是两份独立真样本对 \(N\) 份参考同报的概率。若两真样本相互打出非零号且对其余 \(N\) 份同报，它们在 \(N+2\) 个点的反对称表上按正号定向。每个点至多一条出边，每条边让正号数恰减一，故至多 \(N+1\) 条。交换性给上式。

先在每个 \(T\) 固定 \(N\)。选择使两碰撞率与不合率之和不大于其均值加 \(1/(N+2)\) 的参考，可用有限输出的条件概率核作近优选择，或保留参考作为独立于本臂的公开随机数。取 \(N=\lceil e^{cT/2}\rceil\)。由 CRS11–12，存在 \(c_2>0\)，除 \(G\) 中概率 \(O(e^{-c_2 T})\) 的底外，每底都有只读各自一张表的有限标签，满足
\[
 \Pr(L_0\ne L_1\mid Y)\le e^{-c_2T},\qquad
       \sum_a\Pr(L_j=a\mid Y)^2\le e^{-c_2T}\quad(j=0,1).
 \tag{CRS13}
\]
例如可取 \(c_2=c/6\)，充分大 \(T\) 吸收常数。下文均对每个这样的底读。没有预设两张表独立；独立的是两个半圈。

写 \(\mathsf P_Y\) 为单臂上 \((U_0,U_1)\) 真联合，\(\mathsf R_Y\) 为其边缘积。对应的密度比为 \(L=d\mathsf P_Y/d\mathsf R_Y\)。对事件 \(A=\{L_0=L_1\}\)，
\[
        \mathsf P_Y(A^c)\le e^{-c_2 T},\qquad
        \mathsf R_Y(A)\le e^{-c_2 T},\qquad
        \mathsf P_Y\{\log L<c_2 T/2\}\le 2e^{-c_2T/2}.
 \tag{CRS14}
\]
前两式由 CRS13 及 Cauchy，末式用似然比换律。二元 KL 还给
\[
        I(U_0:U_1\mid Y=y)\ge (1-e^{-c_2T})c_2 T-\log2 .
 \tag{CRS15}
\]
此为实得 \(y\) 的条件信息。全体底平均至少要乘上 \(\alpha-O(e^{-c_2T})\) 的份额。

### 4.2　同时出现多少个慢方向

令 \(\mathsf K_y:L^2(U_1\mid y)\to L^2(U_0\mid y)\) 为单臂条件期望。其奇异值大于 \(1-\delta\) 的个数记 \(n_\delta(y)\)，含常数一。有限格真密度正且连续，切开位置不同，算子紧。把两张表的标签指示按各自概率归一，写两个高奇异投影为 \(P_0,P_1\)。令 \(a\) 为两组未归一指示投影平方范数总和的半数，\(b\) 为两碰撞率平均。[CTZ34](math_tools/handoffs/2026-12-15/physical-centers248/README.md) 逐底给
\[
    1-\Pr(L_0\ne L_1\mid y)\le1-\delta+\delta a,\qquad
                  a^2\le b\,n_\delta(y).
 \tag{CRS16}
\]
于是取 \(\delta=e^{-c_2T/2}\) 有
\[
 \boxed{\quad
   \Pr_Y\{n_\delta(Y)\ge(1-\delta)^2e^{c_2 T}\}
                       \ge \alpha-O(e^{-c_2T}).\quad}             \tag{CRS17}
\]
如果仅能给两组标量的相关下端，不能据此推出相同的指数多重数。

### 4.3　不用把粗组全判成活动

令 \(N\) 如上，按 [CTZ30](math_tools/handoffs/2026-12-15/physical-centers248/README.md) 碰撞计数仍有 CRS12，且 \(1/n_\delta\le b+2\Pr(L_0\ne L_1\mid y)/\delta\) 由 CRS16 给出。对参考和底平均，
\[
 E\, n_\delta(Y)^{-1}
       \le1-\alpha'+O(\varepsilon_T+N^{-1}+N\varepsilon_T/\delta).
 \tag{CRS18}
\]
取 \(\delta=e^{-cT/4}\)，从而
\[
  \boxed{\quad \Pr_Y\{n_\delta(Y)\ge2\}
               \ge\alpha'-O(e^{-cT/4}).\quad}                    \tag{CRS19}
\]
这是一个只用单臂、整片、真实同底积分的检验。若在一系列 \(T\) 上该概率严格低于 \(2/r\) 并有余量，一条有上述缺口的时间带就不能辨向。可以逐列选择在 \(l\) 内不同的有限试词后合并，所需 \(c\) 依见证，反向使用时应控制每个固定正指数，或改取先固定 \(\delta\)、后令 \(\delta\downarrow0\) 的次序。

## 5　同一普通热圆的检验，不读参考标签

转到时间轴。令 \(T_s\) 为真空归一后的原时间传递，\(K_s=\operatorname{Tr}T_s\)，\(K=K_4\)。本节记 \(X_t\) 为整片，\(\pi(x)=T_4(x,x)/K\) 是普通圆片边缘。定义
\[
 B_s(x,y)=T_s(x,y)/\sqrt{\pi(x)\pi(y)},\qquad
 b_s=E_T \log B_s(X_0,X_s),\qquad 0<s\le4 .
 \tag{CRS20}
\]
这里 \(E_T\) 仍按横长 \(T\)、**时间周 4** 的原圆。\(b_s\) 也可在原未归首的核上计算，只会加一个关于 \(s\) 的线性函数。取正整步并保留同一裸参。

有
\[
 \log K=b_4\le b_s\le\log K_s,\qquad
 b_d-b_{d+a}-b_{d+c}+b_{d+a+c}
 =I(X_a:X_{a+d}\mid X_0,X_{a+d+c})\ge0 ,
 \quad d,a,c>0,\quad a+d+c\le4 .
 \tag{CRS21}
\]
上端由核的对角 Cauchy 及 \(E_\pi B_s(x,x)=K_s\) 给出。下端对 \(s<4\) 将两片真律 \(B_s B_{4-s}\pi\otimes\pi/K\) 与 \(B_{4-s}\pi\otimes\pi\) 比。后者总质量 \(\langle\sqrt\pi,T_{4-s}\sqrt\pi\rangle\le1\)。第二式给两端后，内点联合对独立条件边缘之比正是四个核的交叉比。等长整圆时两个条件端相同，仅给一片。故 \(b_s\) 离散凸且不增。

对正半周的任意分划 \(\mathcal A\)，记 \(\mathcal B(\mathcal A)=\sum_{[a,b]\in\mathcal A}b_{b-a}\)，对并网格先排序再求和。桥密度逐项相除得
\[
 I(U_0:U_1\mid Y)=
 \mathcal B(\mathcal P_0\cup\mathcal P_1)+b_2
     -\mathcal B(\mathcal P_0)-\mathcal B(\mathcal P_1).
 \tag{CRS22}
\]
每个内部点的底密度恰抵消。取偶数 \(N\ge4,\ h=2/N,\ 2h<4-l\)。一套取偶数倍 \(h\)，一套取奇数倍 \(h\)，各补 \(0,2\)。为免取整，可先取 \(N\) 为二幂，或在同一格取对称舍入，非等格直接用 CRS22。整除时
\[
 I_N=(N-2)b_h-(N-1)b_{2h}+b_2
   =\sum_{j=1}^{N-2}(N-1-j)
       (b_{jh}-2b_{(j+1)h}+b_{(j+2)h})
   \le (N-2)\log(K_h/K).
 \tag{CRS23}
\]
右边的二阶差全部是单点对的真实条件信息，中间无异号损失。等式对 \(b_s\) 的任意仿射项精确为零。

CRS15 给出第一行。即使没有完备组，以两臂的真数据各自加工成 \(s_0,s_1\)，给底的两臂是独立同律，故 \(2I_N\ge I(s_0:s_1\mid Y)\)。条件于底，非零号两向等概，第一票的条件熵至少为 \(E d_0\log2\)。用第二票复原，平均条件熵损失至多 \(h_2(Ee)+Ee\log2\)，其中 \(h_2\) 为用自然对数的二元熵。因此
\[
 \begin{split}
 I_N&\ge \alpha c_2 T-O(1),\\
 2I_N&\ge\alpha'\log2-O((1+T)e^{-cT}) .
 \end{split}                                                    \tag{CRS24}
\]
下端按固定 \(T\) 取星下限。尤其若出现完备组，CRS23 中至少一项四点条件信息的星下限或同一有限菜单的最大值须按 \(T\) 线性增长。更准确地，先取最大值再取星下限，其系数至少为 \(2\alpha c_2/((N-1)(N-2))\)。单独指定某一项还须选定相同子列。若只知有一对辨向列，则上面第二行仍迫使 \(I_N\) 的长轴下限至少为 \((\log 2)/r\)。热迹差 \(O(T)\) 自身容许这个现象。

## 6　再假设单片消失，整片的一处横缺口就会抹去方向

本节另用 [BU28、32](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的逐分量消失及 [EA4–7](math_tools/handoffs/2026-12-15/physical-arms204/README.md)。凡含标记 \(J\) 的极限在星限后再送标记阈值到零。读 \(S=s_J\)，约定 \(s_0=0\)。由 EA6 可在任一预定 \(x\) 墙读同一标记。先放在 CRS6 的共同窗起点。余弧归首只留首列，EA5 在各首列上给 \(\delta_{iJ}\)，故
\[
       \Pr(S\ne H)=O(\varepsilon_T),\qquad
       \Pr(S\ne s_{\mathcal P})=O(\varepsilon_T),
       \qquad P(S\ne0)=\alpha'+O(\varepsilon_T) .               \tag{CRS25}
\]
\(H\) 和 \(s_{\mathcal P}\) 均读三值号。取反射对称代表，或用极限理想在反射下两两对应，则 \(p_i=p_{\sigma i}\)。

给 \(Y_{\mathcal P}\) 的每张整片在同一处删去一个预定正宽 \(x\) 区间的内部，删掉的全部数据记 \(G_1\)，余者记 \(R\)。由 EA7，给定 \(J=i\ne0\) 的余者分布是各时刻在 \(q_i\) 下的各自边缘积，TV 误差趋零。对 \(\sigma i\) 该积相同，因单片放到 \(t=0\) 后反射逐点不动。故给 \(S\ne0\) 后，\(S\) 对 \(R\) 是公平独立位。假定 \(\alpha'>0\)，由 CRS25 和二元熵上界得
\[
 I(S:G_1\mid R,S\ne0)\ \ge\ \log2-O((1+T)e^{-cT}).
 \tag{CRS26}
\]
可取随 \(T\) 任意快缩小的正物理宽度，只要在原限前固定。用原圆无条件读这笔信息时，链式法则至少保留 (CRS26) 乘 \(P(S\ne0)\)。共同缺口不能无说明换为各自错开，EA12 的取消条件后比较也不能直接当成给 \(J\) 的比较。

取任意固定 \(q\) 个互不重叠的删区 \(G_1,\dots,G_q\)，余记 \(R_*\)。在给 \(S\ne0\) 的同一律上记
\[
 {\cal D}(Z)=\sum_{j=1}^{q} I(G_j:G_{j+1},\ldots,G_q\mid G_1,\ldots,G_{j-1},Z).
\]
在有限格用链式法则或条件密度直接相减，给
\[
 \begin{split}
 {\cal D}(R_*,S)-{\cal D}(R_*)&=
    \sum_j I(S:G_j\mid R_*,G_{-j})-I(S:G_1,\ldots,G_q\mid R_*)\\
 &\ge(q-1)\log 2-O(q(1+T)e^{-cT}).
 \end{split}                                                     \tag{CRS27}
\]
先在原格作差再取下限，两个量本身未要求一致有界。也可在有限读格上逼近后取差。CRS27 量化给方向后各段新增的共同依赖。一组独立公平位的奇偶校验正好取等。因此它不表示普通圆能读出 \(q\) 个独立方向。

## 7　适用边界

* 紧 \(U(1)\) 和三色自由 Maxwell 在横纵等长 \(x=Y\) 时第一纵模给 \(YE=2\pi\)，固定 \(Y\) 令 \(x\to\infty\) 则趋零。这个数指自由非零振子，紧群还须保留平坦角与通量。CRS20–23 对一般正传递成立，不凭这些式子排除无隙场。[自由场对照](math_tools/handoffs/2026-12-15/physical-bandfree237/README.md) 的横模仍可被局部时片读到，不能直接套用 §6 的额外消失。
* 伴随 Banks–Zaks 候选与热边界 \(\mathcal N=4\) 的等边共形检验要另核原测度、全迹、单片消失及横簇。即使仅给出 \(I_N=O(T)\)，它与 CRS24 也相容。没有用量纲计数代替亚线性上端。
* 固定厚度 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界检验与此处先同升各个物理尺寸、最后加长横轴的顺序不同。临界几何若丢失统一横向余隙，CRS4–6 的指数直接丢失。
* 本轮可排除的分支有明确检验。对应半圆桥若 CRS19 的非常数近一事件不足 \(2/r\)，则反射配对列在所测带宽内不能分开。没有该反向输入时，完备组选取还须通过 CRS17、24。BR、XCP 另限能发生分裂的解析重数与几何；LAT 的例子提示在单一周长遇到不同解析分支时须保留交叉。未给原 Wilson 的统一反向上端，未推出指定相正隙。
