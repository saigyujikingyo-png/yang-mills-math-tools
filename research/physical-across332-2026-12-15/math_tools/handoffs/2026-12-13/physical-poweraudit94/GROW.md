# 功率可以随原盒一起增长

沿用 [SPEED §6](../physical-speed94/SPEED.md) 的实际原提取、
紧连通简单群和原词输入。下文 \(Y=A/a^2\)，
\[
  N_{R,a}(u)=N_A^{\rm inv}(a^2 u)
  \quad\text{或}\quad
  \#\{\operatorname{spec}_{\rm mult}(C)\cap[-1,-1+c_B^{-1}\beta a^2 u]\}.
\]
第一种只数严格正谱，第二种用同页曲率上端和同一内积。
固定 \(R\) 和 \(u\) 后沿原细格取值，因 \(\beta a^2\to0\)，
第二种所用的窗最终与零分离。

## 1　结论

若某个指定支撑相在 \((0,\Lambda)\) 有正谱，则有常数 \(c,\eta>0\)，
使所有充分大的原盒、每盒所有充分深的指定细化上，**同时**有
\[
 \boxed{\qquad
   1+N_{R,a}(k\Lambda^2)\ \ge\
         \left(\frac{c R}{k}\right)^{4k},
        \qquad 1\le k\le \eta R,\quad k\in\mathbb N .\qquad}        \tag{D1}
\]
可令 \(\eta<c/2\)。常数和每盒的最小细化深度均依赖见证。
对任意增长窗 \(u_R\to\infty,\ u_R=o(R)\)，记
\(\Delta_*=\inf_\xi\Delta_\xi\)，则
\[
 \boxed{\qquad
  \liminf_{R\to\infty}\liminf_{a\to0}
     \frac{\log(1+N_{R,a}(u_R))}{u_R\log(R/u_R)}
               \ \ge\ \frac{4}{\Delta_*^2} .\qquad}                \tag{D2}
\]
两个下极限始终使用指定提取。右端在共同隙为零时取正无穷，
所有正谱都为空时取零。特别地，若左边沿任一无界盒列不超过 \(C<\infty\)，
则 \(\Delta_*\ge2/\sqrt C\)。只在 \(C>0\) 时按实数解释。
例如 \(u_R=\log R\) 时只须给一次
\(\log(1+N_{R,a}(\log R))\le(C+o(1))(\log R)^2\) 的上端。
这里并未对真实原格证出所需上端。

还有一条线性谱窗的必要条件。只要任一指定相存在有限正能量，
对于任意固定 \(b>0\)，就有
\(\log(1+N_{R,a}(bR))\ge c_b R\)，其中 \(c_b>0\)。
因为 (D1) 可取小于 \(\min(\eta,b/\Lambda^2)R\) 的一个正比例整数 \(k\)。
(D2) 本身只须 (D1) 的偶数版本。

## 2　一份局部词和全部幂的平方和

先定 \(g_1<\lambda'<\lambda_0<\Lambda\)，其中 \((0,g_1)\) 仍有指定相正谱。
按 [POWER (19)](../physical-speed94/POWER.md) 取四轴差分阶数 **\(P=4\)**。
该式只为获得一对低谱见证时，所需条件为 \(P\) 固定且正。
在时间方向保留正窗的乘子 \((1-e^{-H\omega})^{2P}\)。
选大而固定的时间间距 \(r\)，使 \(e^{-g_1r}\) 的信号胜过
[SPEED (11)](../physical-speed94/SPEED.md) 的误差，
再定空间步长 \(H'\)。此时空间位移展开中的异位项只有固定多个，
按普通背景 (T85) 可各付 \(O((H')^{-8})\)。
结果给同一实值原词 \(F\)，支架宽度至多固定 \(W\ge1\)，
\[
     |F|\le1,\qquad
     \|\mathbf1_{(0,\lambda_0^2]}(Y)F\|_2^2\ge b>0.                  \tag{D3}
\]
差分使期望为零。若先得复词，实部和虚部的低投影平方和等于原量，
可保留一份且把 \(b\) 减半。允许这份选择随格变化。
支架固定上端和这里的 \(b\) 同时适用于所有充分大的盒及各盒充分细格。

各轴在普通圆上取间距位于 \([L,2L]\) 的周期网，\(L>10^4(W+1)\) 固定。
每轴点数 \(m\asymp R\)，四轴直积网 \(\mathcal T\) 点数 \(M=m^4\)。
按实际格点取整，预留严格间距。对全部 \(k\) 元有序表 \(I\) 记
\[
 F_x=\tau_x F,\quad F_I=\prod_{x\in I}F_x,\qquad
        \mathcal F:\ e_I\longmapsto F_I .
\]
允许重复，完全保留各次幂。
有固定 \(C\) 使
\[
       \|\mathcal F^*\mathcal F\|_{\rm HS}^2
                        \le(C k m)^{4k},\qquad 1\le k\le m .         \tag{D4}
\]

先证明一轴的同时位移界。令 \(2k\) 个标记是 \(I,J\) 的两份表。
沿该轴，取各个只出现一次的坐标，其余同值坐标上的全部词合成一个带。
令 \(d_j\) 为标记到该轴另一标记的最小物理圆距。
在单现坐标上暂缓这一轴的四阶差分，所有其它差分留在原词中。
沿该轴给各单现坐标独立复移位 \(z_j\)，\(|z_j|\le d_j/8\)。
在实部范围内，各中心间距至少保留原来的 \(3/4\)，未占用的空段足够。
在 [POWER (16)–(17)](../physical-speed94/POWER.md) 取同一偶数 \(p\)
使 \(32W\le R/p\le48W\)，以 \(a\lfloor R/(pa)\rfloor\) 为各占用带宽。
占用带数至多 \(m<p\)，带和插入一起移动，只改变空段。
对**所有**单现位置共同用一次 Schatten 上端，
所得解析函数模至多 \((1+o_R(1))C_0^{2k}\)。
每个其余三轴差分后的局部词上确界只付一个固定 \(C_0\)。
在固定盒上，取整误差上端只依赖 \(R\)、\(p\) 和短圆界，
所需布局数也有限。可在全部 \(k\le m\) 中统一把 \(1+o_R(1)\) 换成 2。
按半径 \(d_j/32\) 在差分各实中间点用多元 Cauchy，得
\[
    |\langle F_I,F_J\rangle|
                  \le C_1^{2k}\prod_{j=1}^{2k}(1+d_j)^{-4}.
\]
重合坐标的 \(d_j=0\)。这一步用固定间距的稀网，可同时移动所有单现中心。
固定 \(k\) 时也可使用 [MIRROR (M3)](MIRROR.md)。
取四轴几何平均再平方，得到
\[
       |\langle F_I,F_J\rangle|^2
        \le C_2^{2k}\prod_{\alpha=0}^3\prod_{j=1}^{2k}
                               (1+d_{\alpha j})^{-2}.
\]
在一轴上把每个标记指向另一最近标记，解开平局。
每个弱连通分量至少两点，删掉每个分量环上一条边只增大权重。
有 \(h\le k\) 个根时，定根森林至多
\(2^{2k}(2k)^{2k-h}\) 个。给定森林，每个根有 \(m\) 种位置，
每个其它点的条件权重和有固定上端，因为
\(\sum_{l\in\mathbb Z}(1+|l|)^{-2}<3\)。
故单轴上端为
\[
    \sum_{h=1}^k 2^{2k}(2k)^{2k-h}m^h3^{2k-h}
                      \le(C_3 k m)^k ,
\]
末式用 \(k\le m\)。四轴可取不同森林，乘起来得 (D4)。

## 3　偶数幂只需平衡热流的两个端点

设 \(P_T=e^{-T Y}\)，取 \(T\) 固定且足够大，使
\[
      \beta_0=b e^{-T\lambda_0^2}>0,\qquad
                 e^{-T\Lambda^2}\le\beta_0/8 .
\]
这里 \(\beta_0\) 只是信号常数。令 \(U,V\) 为平衡配置热流在时刻 \(0,T\)
的两个原场，联合分布为 \(\mu(dU)P_T(U,dV)\)。
在**有限格**上精确有
\[
 \frac1{M^k}\sum_I \|P_{T/2}F_I\|_2^2
        =\mathbb E\left[
            \left(\frac1M\sum_x F_x(U)F_x(V)\right)^k\right]
        \ge\langle F,P_T F\rangle^k\ge \beta_0^k ,
        \qquad k\ {\rm 偶}.                                       \tag{D5}
\]
展开有序表和即得等号，偶幂在整个实轴上凸给第一个不等式。
两时刻的配置一般相关，且同一时刻各位置也相关。
本步完全不需要热流乘积近似。

令 \(Q=\mathbf1_{[0,k\Lambda^2]}(Y)\) 限在规范不变子空间。因高端贡献至多
\(M^k e^{-Tk\Lambda^2}\)，得到
\[
       \operatorname{Tr}(\mathcal F^*Q\mathcal F)
                            \ge M^k\beta_0^k/8 .
\]
取大一些的余量以便与下一节统一。
\(0\le\mathcal F^*Q\mathcal F\le\mathcal F^*\mathcal F\)
给平方迹范数上端 (D4)。于是
\[
 1+N_A^{\rm inv}(k\Lambda^2a^2)
   \ge \operatorname{rank}(\mathcal F^*Q\mathcal F)
   \ge\frac{M^{2k}\beta_0^{2k}}{64(Ckm)^{4k}}
   \ge\left(\frac{c R}{k}\right)^{4k}.
\]
起首的一包含唯一的常数方向。由 [G73 的右半](../physical-gauge93/CURVATURE.md)
同时给曲率版本，固定盒时 \(k\le m\) 的全部阈值是有限表。
取不超过 \(u_R/\Lambda^2\) 的最大偶数 \(k\)，有
\(k\sim u_R/\Lambda^2,\ \log(R/k)=\log(R/u_R)+O_\Lambda(1)\)。
故 (D2) 左边至少 \(4/\Lambda^2\)。再令 \(\Lambda\downarrow\Delta_*\)。
若存在任意低的见证，可对每个固定 \(\Lambda>0\) 分别使用此论证。

## 4　全部整数幂的统一余量

奇数幂不能直接套 (D5) 的 Jensen。下面给覆盖 \(1\le k\le\eta R\)
的另一条证明，\(\eta\) 取充分小的固定数。
令 \(u_x=|P_{T/2}F_x|^2\)，\(v=M^{-1}\sum_x u_x\)。
于是 \(0\le u_x\le1,\ \mathbb Ev\ge\beta_0\)，而且
\[
        \mathbb E[\mathbf1_{v\ge\beta_0/2}v^k]
                    \ge \beta_0^k-(\beta_0/2)^k\ge\beta_0^k/2 .
\]
在该事件上按 \(p_x=u_x/(Mv)\) 独立抽 \(k\) 个**下标**。
任一给定位置附近，原支架距离小于 \(D=A_0\sqrt{k}\) 的位置数至多
\(C_{A_0,W} k^2\)。由 \(p_x\le2/(M\beta_0)\)，至少有一对过近的条件概率
至多 \(C_{A_0,W}k^4/(M\beta_0)\)。
在先定 \(A_0\) 后取 \(\eta\) 足够小，可使其至多一半。
故只对相隔至少 \(D\) 的表求和也有
\[
        M^{-k}\sum_{I\ {\rm 分离}}\mathbb E\prod_{x\in I} u_x
                                                        \ge\beta_0^k/4 .
\]
若直接对近表比例付绝对误差，会失去随 \(k\) 增长时的指数小信号。

在 [HEAT (H2)](HEAT.md) 取时间 \(T/2,\ q=D/(13T)\)。
先固定 \(R\) 和 \(k\)，在充分小 \(a\) 上 \(c(a,q)\le13q^2\)。
于是每一分离表的真热流平方范数与乘积平方范数之差不超过
\[
             8\binom{k}{2}\exp[-A_0^2 k/(26T)] .
\]
取 \(A_0\) 足够大使其对全部 \(k\ge1\) 不超过 \(\beta_0^k/16\)。
每盒的有限个 \(q\) 可取共同细化阈值。
扣去高端 \((\beta_0/8)^k\) 后至少保留 \(M^k\beta_0^k/16\) 的迹，
调整上一节的 \(c\) 即证全体整数的 (D1)。
若希望与上一节完全使用同一个迹下端，可把 \(T\) 再取大使
\(e^{-T\Lambda^2}\le\beta_0/16\)，则保留 \(M^k\beta_0^k/8\)。

这两条证明均未交换格距与原盒的极限。
主体增长率 (D2) 仅用偶数幂的精确式 (D5)，
远距热流误差只在补齐奇数阈值时才需要。
