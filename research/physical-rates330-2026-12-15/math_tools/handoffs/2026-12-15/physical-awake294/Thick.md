# 真桥反射与长矩形的无记录下界

第 294 轮独立工作稿。原场、半迹、Green 常数、周期及短段记号见 [Inputs](Inputs.md)。令
\[
       X=x/\beta,\qquad Y=y/\beta,\qquad n\asymp\sqrt\beta,\qquad
       f(x,y)=\log E\Re H(x,y)+3g(X+Y).
\]
\(n\) 具体取不超过 \(\sqrt\beta\) 的最大奇数。设 \(x,y\) 为正整数，最短原周期至少 \(4\max(x,y)\)，且 \(\min(X,Y)\to\infty\)。在同一普通周期纯 \(SU(2)\) Wilson 原场上，得到
\[
  -C\left(\frac{X+Y}{n}+\frac{XY}{n^2}\right)
       \le f(x,y)\le C\frac{X+Y}{n}.                               \tag{T1}
\]
特别是正方形 \(\tau=b/\beta\to\infty\) 时，
\[
 \begin{array}{ll}
 \tau=o(\sqrt\beta)&
 E\Re H(b,b)= e^{-6g\tau}
             [1+O(\tau/\sqrt\beta)],\\
 \tau=o(\beta)& E\Re H(b,b)=\exp[-(6g+o(1))\tau].
 \end{array}                                                       \tag{T2}
\]
T1 还给出细长矩形 \(\min(X,Y)=o(\beta)\) 时的周界对数首项，不要求另一个方向同阶。

在 [Window W1–4](../physical-tube288/Window.md) 的粗网格上，相对等价行给出 \(\tau=o(\sqrt\beta)\) 的无记录下侧、临界 TV、双向熵及弱 Wilson 权比较，见 [Statistics](Statistics.md)。第二行的对数首项单独不能推出这些统计结论。

## 1　两次使用正性

[Inputs](Inputs.md) 独核 P4–9，并提出 I1–5。固定管宽的证明只需 [AnchorCheck 的 B1](AnchorRead.md) 在 \(2h,2h\) 的小锚，未用长矩形结论反证小锚。[Bridge](Bridge.md) 在一张 \(y\) 片内沿 \(x\) 连接 \(K\) 个反射全段。中间横向宽度 \(r\asymp\beta\)，每个半段更新一次横位置。各路按自身长度作确定归一化。用同一有限 \(x\) 圆上的真余弧，直角端部的正谱比控制主项，\(2K-1\) 段控制谱比的二阶差。电流端部与直角端部的差只在一次全段上支付。

[Scales M1–5](Scales.md) 把端部各档的管宽按实际长度重取。以下用这份加强，J5 的 \(J^2\) 和 K1 的 \(J\) 均改为一。若跳过 Scales，固定管宽的独立版本只需在 T1 左端额外减 \(C(1+\log\beta)^2/n\)，相对误差相应增加同阶量，两个渐近范围均不改变。

取 \(1\le K\le c_* n\)，\(d=d_K=2c+2Kh\)，其中 \(c=B+r=O(\beta)\)，\(h=\lfloor\beta\rfloor\)，\(c_*>0\) 充分小。中央 \(x\) 直路两头各留 \(3n\) 步，其余取半宽 \(R=\lfloor n/32\rfloor\) 同向管。记 \(C=z_d^{-1} E_o X_d\)，\(F=F_{DD}(K)\)，\(U=E|F|^2\)，\(z_l=e^{-3gl/(2\beta)}\)。由 J5–6、I5 及 [Pairs K1](Pairs.md)，
\[
 \begin{split}
 E\langle C,F\rangle&\ge1-C_1(K+1)/n,\\
 E|C|^2&\le1+C_1(K+1)/n,\qquad U\le1+C_1(K+1)/n,\\
 E|C-F|^2&\le C_2(K+1)/n,\qquad
 E|C|^2,\ U\ge1-C_2(K+1)/n,\qquad
 \|F\|_4+\|C\|_4\le C_2 .                                         \tag{T3}
 \end{split}
\]
下端由 Cauchy 与另一项的上端得到。以下取足够小的 \(c_*\)，使 \(U\ge1/2\)。所有常数都可先在一个固定小范围内取得，再缩小 \(c_*\)。

现在沿 \(y\) 交换两张片。对单片内函数 \(F\) 用 [Energy L1](Energy.md) 及 [传递 T2](../physical-tube288/Transport.md)。若 \(a\ge h,\ A=a/\beta\le c_* n\)，以真实两根端点键积对齐所定义的相关 \(Q_F(a)\) 满足
\[
 z_a^{-2} Q_F(a)\ge z_a^{-2} U(1-V/U)^a
    \ge U\exp[-C A(1/n+K/\beta+1/\beta)]
    \ge U-C' A/n.                                                  \tag{T4}
\]
首个不等式是正谱 Jensen，第二个用
\(2\beta V\le6g U+C(1/n+K/\beta)\)。
在 \(K\le c_* n\) 时 \(K/\beta\le C/n\)。中间滤去的真实直路长度可以随 \(K\) 增长，T4 的 \(U\) 仍有固定正下端。

## 2　换回四根真边

两条 \(y\) 边各端也留 \(3n\) 步。先给两只 \(y\) 管外，两份 \(F\) 只读片内原键，两份 \(C\) 只读留步和相邻面核，全部可读。两条 \(y\) 边的归一化条件均值为 \(u,v\)，设
\[
 L=\max(1,|u||v|),\qquad
 \mathcal D(P,Q)=\tfrac12 L(|P|^2+|Q|^2)-\langle P,u Q\bar v\rangle .
\]
由 I5 与 Hölder，\(\|L-1\|_2\le CA/n\)。逐记录 \(0\le\mathcal D(P,Q)\le L(|P|^2+|Q|^2)\)。由 T3–4，
\[
 E\mathcal D(F_0,F_a)\le CA/n,\quad
 E\mathcal D(C_0-F_0,C_a-F_a)\le C(K+A)/n .
\]
第二式的 \(L=1\) 部分只付平方差，余项用 \(\|L-1\|_2\) 和有界四阶矩。非负二次型三角不等式给 \(E\mathcal D(C_0,C_a)\le C(K+A)/n\)。

给四管共同外部时各管核保持，四根边条件独立。因此
\[
 (z_d z_a)^{-2} E\Re H(d,a)
    = E\langle C_0,u C_a\bar v\rangle
    \ge E|C|^2-E\mathcal D(C_0,C_a)
    \ge 1-C(K+A)/n.                                          \tag{T5}
\]
逐边 I5 也给 \(1+C(K+A)/n\) 的上端。这个推导中只有 \(F\) 进入 \(y\) 向传递，\(C\) 可以依赖邻片。

## 3　整数边长与更长的对数窗

缩小常数 \(c_0>0\)，使 T5 在 \(K,A\le2c_0n\) 时下端至少 \(1/2\)。对 \(10\le X\le c_0n,\ h\le y\le c_0n\beta\)，取不超过 \(x\) 的最大 \(d_K\)。它与 \(x\) 同阶，\(x-d_K<2h\)。在固定 \(y\) 上作 [W7](../physical-tube288/Window.md) 的割线外推，左端取 \(h\)，右端取 \(d_K\)。带负号的 \(f(h,y)\) 只需 I5 的上端。正性由 T5 在该方向一点为正及正谱给出。因外推倍率有界，得到
\[
             -C(X+Y)/n\le f(x,y)\le C(X+Y)/n .                 \tag{T6}
\]
这一步不要求目标 \(x\) 的奇偶性。所有外推都在同一原周期，直路及真实余弧的谱未换圆。

当长度任意大时，上端仍由 [Statistics S1](Statistics.md) 成立。令 \(p=\lfloor c_0n\beta/2\rfloor,\ p'=\lfloor p/2\rfloor\)。对 \(x\ge p\)，\(10\le Y\le c_0n\)，从 \(p',p\) 外推，T6 给右锚下端 \(-C\) 和左锚上端 \(C\)，故 \(f(x,y)\ge-CX/n\)。换轴同理。若 \(x,y\ge p\)，固定 \(x\) 再以 \(p',p\) 沿 \(y\) 外推，右锚下端 \(-CX/n\)，左锚上端 \(CX/n\)，得 \(f(x,y)\ge-CXY/n^2\)。这就给 T1。采用较长锚点时只需固定小常数窗内的正下端，不需要把误差趋零的断言用在窗外。

## 4　范围与复算

[Statistics](Statistics.md) 列出无记录结论、未排除的对照和限序。此稿没有形式化整条原场证明，也未外发或改动底座。独立有限复算命令如下。

~~~sh
python3 -IB first.py
~~~

脚本只检验有限谱展开、转弯处活跃管的几何分离、相碰事件及端部误差的代数。记录见 [Check](Check.md)。
