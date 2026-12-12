# 单个源的双切口估计与任意正时间小开盒

采用[原热圆的双切口](../two-cut-gap/CUT.md)及其 \(\mathcal D_j\) 定义。下文证明一条针对固定源的有限次矩估计，给出从固定时距收缩到指定相谱窗的条件推论。**尚无实际各向同性精化轨迹上全部源的共同收缩输入。**

## 一　预测二矩倒数之差的精确系数

在同一有限圆上，令 \(U\) 是支架位于内弧、规范不变、中心化的平方可积复读数。可先对原词作顶点规范平均，读数的二范数不增，彼此分开且无共同顶点的反射配对不变。用 \(\langle X,Y\rangle=E[\overline X Y]\)。内外端两片分别记作 \(X,Y\)，对称外推一层。按[换框与条件独立](PROXY.md)有
\[
 f=f_j=E[U\mid X],\quad g=f_{j+1}=E[f\mid Y],\quad
 H=E[f\mid G],\quad h=E[H\mid w],\qquad
 G=\sqrt\beta w+\xi.
\]
设 \(u=\|f\|_2^2,\ d=\|H\|_2^2,\ v=\|g\|_2^2\)。给定 \(G\) 后两侧独立，所以 \(E[H\mid Y]=g\)。给定 \(X,Y\) 后，\(G\) 的律只看 \(w\)，因此
\[
 u\ge d\ge v,\qquad
 \langle U,h\rangle=\langle f,h\rangle=d,\qquad \langle g,h\rangle=v .
\]
首个内积替换还用了给定 \(X\) 后内弧与外部独立。若 \(u=v>0\)，正交投影取等给 \(f(X)=g(Y)\) 几乎处处。两侧联合律与两边缘乘积等价，故两函数为同一常数，与中心化矛盾。若 \(v=0\)，之后所有预测都为零。

在 \(u>v>0\) 时，将 \(h\) 投影到正交的 \(g\) 与 \(f-g\) 上，配合高斯平移系数的 Bessel 不等式，得到
\[
 \begin{aligned}
 \mathcal D_j(h)&\le d-\|h\|_2^2
   \le d-v-\frac{(d-v)^2}{u-v}\\
 &=\frac{d^2}4\left(\frac1v-\frac1u\right)
   -\frac{((u+v)d-2uv)^2}{4uv(u-v)} .
 \end{aligned} \tag{1}
\]
这里的 \(h\) 对有限格可直接微分。事实上 \(w\) 取值有界，\(G\) 的边缘密度有高斯下界乘 \(e^{-c|G|-c'}\)。将高斯密度的任意固定次导数除以该下界的平方根仍在 Lebesgue 二范数中局部一致可积。Cauchy 给出高斯卷积及其导数。

记 \(\mathcal P_m\) 为每边四坐标总次数不超过 \(m\)、在两排各自顶点群作用下不变的复多项式。定义
\[
 \mathcal C_{j,m}(U)=\sup_{p\in\mathcal P_m,\ \mathcal D_j(p)>0}
 \frac{|\langle U,p(w)\rangle|^2}{\mathcal D_j(p)} ,
 \qquad
 S_m(U)=\sum_{j=j_0}^{r-1}\frac4{\mathcal C_{j,m}(U)} . \tag{2}
\]
取空上确界为零，\(4/0=+\infty,\ 4/\infty=0\)。在基本表示 \(SU(2)\) 下，正密度和各边两单位向量之和的满支撑保证 \(\mathcal D_j(p)=0\) 时 \(p\) 为常数，分子亦为零。有限 \(m\) 的商在去常数空间上有限。复源使用复多项式或等价的两份实分量。若用实多项式只测试一个共同方向，不能直接沿用同一系数。

把次数放开，(1) 意味着 \(4/\mathcal C_{j,\infty}\le1/v-1/u\)，其中 \(\mathcal C_{j,\infty}=\sup_m\mathcal C_{j,m}\)。下一节证明可以用多项式逼近 \(h\) 的值及全套混合导数。**有限 \(m\) 的 \(\mathcal C_{j,m}\) 更小，故直接替换会把不等式往过强的方向推。**

## 二　有限次矩的二范数截断

取整数 \(m\ge\max(1,128\beta)\)，总边数 \(D\) 如 [CUT](../two-cut-gap/CUT.md)，记
\[
 \delta=4(m+6)^2 2^{-m},\qquad \epsilon=(1+\delta)^D-1 .
\]
对任一 \(H\in L^2(\operatorname{Law}(G))\) 且规范不变，存在 \(p\in\mathcal P_m\) 满足
\[
 \|p-h\|_2^2+\mathcal D_j(p-h)\le\epsilon^2\|H\|_2^2. \tag{3}
\]
与上确界版本相比，(3) 用实际高斯边缘下的二矩，适合最终外弧读数仅有二范数的情形。

**单边。** 记 \(\nu_s=N(s,I_4)\)，\(s=\sqrt\beta w_e\)，\(z=|s|^2\le4\beta\le m/32\)。令 \(P_\nu\) 是按 \(\nu_0\) 归一的概率论 Hermite 基，\(n=|\nu|\)。取系数泛函 \(\ell_\nu(F)=\int P_\nu F\,d\nu_0\)。其定义域取 \(L^2(\nu_s)\) 时
\[
 \begin{aligned}
 \|\ell_\nu\|^2
 &=e^z\int |P_\nu(x-s)|^2d\nu_0(x)\\
 &=e^z\sum_{\alpha\le\nu}{\nu\choose\alpha}
                  \frac{s^{2\alpha}}{\alpha!}\le 2^n e^{2z}.
 \end{aligned}
\]
第一步对 Lebesgue 密度 \(\varphi_s\) 用 \(\varphi_0^2/\varphi_s=e^z\varphi_{-s}\)。第二步由
\(e^{t\cdot x-|t|^2/2}=\sum_\nu P_\nu(x)t^\nu/\sqrt{\nu!}\)
平移后逐项正交得到。

令 \(\mathsf R_sF=(\int Fd\nu_s,\int(x-s)Fd\nu_s)\)，它是到常数和一次 Hermite 分量的收缩。对阶数 \(n>m\)，由[单边响应平方和](PROXY.md)和 Cauchy
\[
 \begin{aligned}
 \left\|\sum_{|\nu|=n}(\mathsf R_s P_\nu)\ell_\nu\right\|
 &\le \left(\frac{z^n}{n!}
          +(n+3)\frac{z^{n-1}}{(n-1)!}\right)^{1/2}
        \left({n+3\choose3}\,2^n e^{2z}\right)^{1/2} \\
 &\le \sqrt2 (n+4)^2 e^z
        \left(\frac{2ez}{n-1}\right)^{(n-1)/2}
 \le\sqrt2 (n+4)^2 2^{-(n-1)} .
 \end{aligned}
\]
末步用 \(e^{17/16}<4\)。求和得 \(2\sqrt2((m+6)^2+2)2^{-m}\le\delta\)。先在有限多项式和上作差，再由多项式在 \(L^2(\nu_s)\) 中稠密，得到
\(\|\mathsf R_s-\mathsf R_s\Pi_m\|\le\delta\)。此处 \(\Pi_m F=\sum_{|\nu|\le m}P_\nu\ell_\nu(F)\)，只使用有限系数，未假定 \(H\) 在整张零均值高斯下二次可积。

**所有边。** 固定 \(w\)，噪声平移后为 \(\bigotimes_e\nu_{s_e}\)。精确和截断后的各单边响应算子范数分别至多 \(1,1+\delta\)。在二范数张量积中逐边相减，整体差至多 \(\epsilon\)。对几乎处处 \(w\)，\(H\) 对这一平移律二次可积，且 \(\Pi_m^{\otimes D}\) 的有限个系数由同一个零均值高斯给出。对 \(\Pi_m^{\otimes D}H\) 作高斯平移平均得到 \(p\)。它与两排顶点规范作用相容，因为投影按每边总次数截断。所有边响应的第一坐标为函数值，其余坐标恰为按 \(\beta^{-|A|/2}\) 缩放的混合导数。最后对 \(w\) 积分即为 (3)。

### 每条边可保留到接近测试次数的导数

[GROUPS (G1)–(G2)](../two-cut-gap/GROUPS.md) 的单轴分解也适用于高阶响应。取任意固定实维数的正交单边坐标，每个群元素的长度取一，故 \(|s_e|^2\le4\beta\)。以下是 (3) 的加强。记 \(\lambda=(\lambda_e)_e\) 为所有坐标的非负整数多重指标，改用
\[
 \mathcal D_{j,k}(p)=
  E_{\mu_j}\!\!\sum_{\lambda\ne0,\ |\lambda_e|\le k\ \forall e}
        \frac{\beta^{-|\lambda|}}{\lambda!}\,|\partial^\lambda p(w)|^2 .
\]
\(k=1\) 时正是原成本。令 \(1\le k<m,\ b=m-k\)，只要
\[
 \boxed{\quad b\ge16\sqrt{m\beta},\qquad
         \delta=\sqrt2\,2^{-b},\qquad
         \epsilon=(1+\delta)^D-1 ,\quad} \tag{3a}
\]
则 (3) 对 \(\mathcal D_{j,k}\) 成立，(1) 至 (7) 的传递也适用。单边维数不进入 \(\delta\)。这里 \(b\) 只代表次数之差。上面去常数后的严格正性使用了基本表示 \(SU(2)\) 的满支撑。一般紧群可按 [SOURCE](../two-cut-gap/SOURCE.md) 保留二次型的核。当核上有非零源配对时将相应的 \(\mathcal C_{j,m}\) 记为 \(+\infty\)。

**轴向直和。** 将每边的响应换成 \(F(s+\xi)\) 在 \(\xi\) 所有总阶至多 \(k\) 的归一化 Hermite 基上的系数。其算子范数仍至多一。对高斯密度微分，系数恰为上述带权导数。因为响应与投影均按总次数，计算单边范数时可把 \(s\) 旋到第一轴，写 \(s=(t,0,\ldots,0)\)，\(z=t^2\)。横向 Hermite 指标 \(\omega\) 在输入、输出两侧皆正交，且同一指标只到自身。若 \(|\omega|>k\)，精确和截断后的输出都为零。余下各块是**一维**问题，输入截在 \(m'=m-|\omega|\)，输出截在 \(k'=k-|\omega|\)。每一块的 \(m'-k'=b\)，因此取这些块的范数上确界即可。

**一维尾。** 对整数 \(n>m'\)，令 \(L=n-k'\)。函数 \((n-k')/\sqrt n\) 对正的 \(n\) 递增，由 (3a)
\[
 L\ge b,\qquad
 \frac{L}{\sqrt n}\ge\frac{b}{\sqrt{m'}}\ge\frac{b}{\sqrt m}
 \ge8\sqrt z .
\]
对第 \(n\) 个 Hermite 系数的提取泛函，以 \({n\choose i}\le n^i/i!\) 得到
\[
 \|\ell_n\|^2\le e^z\sum_i\frac{(nz)^i}{(i!)^2}
 \le e^{z+2\sqrt{nz}}.
\]
第 \(n\) 个基向量的响应平方和由平移公式给出。设 \(l\) 是阶数降低量，则
\[
 \sum_{l=L}^{n}{n\choose l}\frac{z^l}{l!}
 \le\sum_{l=L}^n\frac{(nz)^l}{(l!)^2}
 \le\sum_{l\ge L}(e/8)^{2l}
 \le 2(e/8)^{2L}.
\]
因 \(z\le L^2/(64n)\le L/64\) 且 \(\sqrt{nz}\le L/8\)，取系数泛函范数与响应长度相乘至多
\(\sqrt2(e^{145/128}/8)^L\le\sqrt2\,2^{-L}\)。
\(n=m'+1\) 时 \(L=b+1\)，累加几何级数即得 (3a)。其余证明与 (3) 相同，包括按平移律的二范数延拓。单边可按不同平移方向旋转只限于估算算子范数，实际截断算子始终是同一个零均值总次数投影。

例如 \(m\ge\max(8,512\beta)\) 可选 \(k=\lfloor m/8\rfloor\)。沿第四节的实际轨迹，更可取 \(m=\lceil\log^2(D+1)\rceil\)、\(b=\lceil16\sqrt{m\beta}+\log^{3/2}(D+1)\rceil\)，在充分细网格上 \(k=m-b>0\)。此时 \(k/m\to1\)，而 \(\epsilon\) 比 \(1/D\) 的任意固定幂消失得都快。增加导数成本使 (2) 的上确界减小，因而使源的充分条件更容易满足。此结论保留了正的次数差，未用它证明 \(k=m\) 的有限截断误差。

## 三　正向和反向的有限格式

记 \(N=r-j_0\ge1,\ x=\|f_r\|_2,\ W=\|U\|_2\)。直接的有限格结论是
\[
 \boxed{\quad x\ \le\ \epsilon W+
         \frac{1+2\epsilon\sqrt N}{\sqrt{S_m(U)}} .\quad} \tag{4}
\]
若 \(x\le\epsilon W\)，结论自明。否则设 \(\Delta_j=1/v-1/u\)，由 (1) 和 (3)
\[
 |\langle U,p\rangle|\ge d-\epsilon\sqrt{ud}
   \ge d(1-\epsilon W/x),\qquad
 \sqrt{\mathcal D_j(p)}\le d\sqrt{\Delta_j}/2+\epsilon\sqrt d .
\]
内积误差使用 \(\langle U,p-h\rangle=\langle f,p-h\rangle\)，以及 \(d\ge v\ge x^2\)。分子严格为正，所以此时各 \(\mathcal C_{j,m}>0\)。按 \(j\) 取欧氏范数
\[
 (1-\epsilon W/x)\sqrt{S_m(U)}
 \le\left(\sum_j\Delta_j\right)^{1/2}+2\epsilon\sqrt N/x
 \le(1+2\epsilon\sqrt N)/x .
\]
这也说明 (4) 在某项 \(\mathcal C_{j,m}=0\) 时仍有效。

另从[反向证明](../two-cut-gap/SOURCE.md)交叉验证。可取 \(U=\sum_j V_j\) 为本格实际读数的等式，也可只要求 (S3) 的终片预测相等。每个 \(V_j\) 中心化且位于第 \(j\) 个内弧。取 \(x>0\) 和最终外端的 \(Z=f_r/x\)。在第 \(j\) 层定义
\[
 a=E[Z\mid X],\quad b=E[Z\mid Y],\quad H=E[Z\mid G],
 \quad h=E[H\mid X,Y].
\]
同样的条件独立给 \(E[h\mid X]=a\)，\(\langle b,h\rangle=\|H\|_2^2\)，\(\langle V_j,h\rangle=\langle V_j,Z\rangle\)。因 \(E[b\mid X]=a\)，有
\[
 4(\|H\|_2^2-\|h\|_2^2)+\|2h-a-b\|_2^2
    =\|b\|_2^2-\|a\|_2^2.
\]
第一项至少是 \(4\mathcal D_j(h)\)。按层求和得 \(\sum_j\mathcal D_j(h_j)\le1/4\)。直接用 (3)、Cauchy 和 \(\|H_j\|_2\le1\)，得到
\[
 x\le\left(\tfrac12+\epsilon\sqrt N\right)
       \left(\sum_j\mathcal C_{j,m}(V_j)\right)^{1/2}
       +\epsilon\sum_j\|V_j\|_2 . \tag{5}
\]
取 \(V_j=\alpha_j U\)，\(\alpha_j\) 正比于 \(1/\mathcal C_{j,m}(U)\)，和为一，即还原 (4)。有零项时只给该层分配全部权重。一般 \(V_j\) 也允许不同源方向的分配。若分配随格距变化，应核实 (5) 最后一项趋于零，不能直接把原 \(W\) 当成 \(\sum_j\|V_j\|_2\) 的上端。

## 四　同一热圆上的一次固定平移

取 \(h_0,s>0\)。固定一个位于正时间条带 \(0<t<h_0\) 的非空时空开盒 \(B\)。选其内任意有限个支撑紧、各词内部各槽分离的测试词，取固定复线性组合并在原圆中心化，记细格版本 \(U\)。支架含时间键时也须包在内弧中。取格点中心 \(c_a\) 使 \(2ac_a\to h_0\)，取 \(q_a\ge0\) 使 \(2aq_a\to s\)，令 \(j_0=c_a,\ r=c_a+q_a\)。大周期下 \(4r<L\)，细格支撑严格落在 \((0,2c_a)\)。对原词计算 (2) 时每层以 \(c_a\) 为中心。

置 \(Q_{a,R}(0)=E[(\Theta U)U]\)，\(Q_{a,R}(s)=E[(\Theta\tau_{q_a} U)(\tau_{q_a} U)]\)。后者的两个支撑包在 \([-2r,0]\) 与 \([0,2r]\)。给定三片 \(-2r,0,2r\)，两弧内部条件独立，分别由各自两端预测。两项的二范数都等于 \(x\)，由平移和反射对称性得到
\[
 0\le Q_{a,R}(s)\le x^2 . \tag{6}
\]
左端用反射正性。这里 \(s\) 对应配对的总空隙增量，两份模板各平移 \(s/2\)。

在真实十月构造上，对每个固定物理周期先取细格极限。固定词的二范数 \(W\) 至多按 \(1/a\) 的固定幂增长。具体地，[Tucked.up](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Hits.lean#L47-L75) 对 \(a^dO\) 给出 [clothed](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/RawTop.lean#L25-L36) 的逐配置界。[Sluggish](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Sluggish.lean#L12-L38) 和 [Coin.from_bound](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Sluggish.lean#L146-L153) 覆盖固定标签且对周期一致。每个固定紧支撑测试的 \(a^{4n}\) 归一化和有一致有界绝对系数和，见[原词展开](../../../../scalar/wall_fields.md)。[zeroUp_bound](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L30) 取 \(m=N\) 给 \(\beta=O(\log(1/a))\)。因 \(D\asymp_R a^{-3},N=O_s(1/a)\)，选
\[
 m=\left\lceil\max\{128\beta,\log^2(D+1)\}\right\rceil
\]
使 \(\epsilon(W+\sqrt N)\to0\)。此处 \(N\) 在 (4) 中表示切口步数，Lean 引文中的 \(N\) 表示截止层号。若转到另一构造，可直接检查这项误差。

按[固定测试的两次极限](PROXY.md)得到混合 Gram \(Q(0),Q(s)\)。假设存在共同的 \(\eta>0\)，对上述开盒内**每个固定有限线性组合**且 \(Q(0)>0\)，都有
\[
 \liminf_{R\to\infty}\liminf_{a\to0}
 Q_{a,R}(0)\,S_m(U)\ \ge\ 1+\eta . \tag{7}
\]
外层沿构造给定的周期列。由 (4)、(6) 得 \(Q(s)\le Q(0)/(1+\eta)\)。当 \(Q(0)=0\)，同一不等式由极限半群的收缩性自动成立。对单个词逐个检验正号通常不足以处理任意相消的线性组合。

下面证明这一个开盒已经足够稠密。于是混合空间中 \(e^{-sH}\) 在常数真空正交补上的范数至多 \(1/(1+\eta)\)。由谱定理和[相支撑传递](../../../../scalar/phase_support.md)，所有支撑相的正能区间
\[
               0<E<\log(1+\eta)/s
\]
为空。这个结论以 (7) 为条件。最后的选相仍使用同一混合表和同一组原标签。无需假设单个有限热圆的真空权接近一。

**双侧布局与时间差。** 也可用 [SOURCE (S6a)–(S7)](../two-cut-gap/SOURCE.md) 的 \(U=(1-\tau_1)F\)，其中 \(F\) 位于 \(3/8<t<5/8\)。格上均值自动为零。令 \(R>12\)，从 \(0,R/2-4\) 两处同步向外移动两单位，到达 \(-2,R/2-2\)。末两片正是同一站点反射的固定片，给定它们后两半弧条件独立且互为反射，所以 \(Q_4=\|E[U\mid X_r]\|^2\)。初始两片与计算 \(Q_0\) 的 \(0,R/2\) 不同。极限中对小盒内稠密的词施 \(I-e^{-H}\)，所得像的闭包是 \((\ker H)^\perp\)，因为算子自伴且乘子恰在零能处为零。只测这些差分组合仍足以给正能空窗，无须先证明混合表的零能空间只有常数。若以未知矩作仿射行，时间差还避免了两个未知均值相乘。

**对照用的单片上端。** 令 \(W\) 是远片 \(R/2-2\) 的乘法读数，\(F^\flat=\Theta_{1/2}F\) 为反射到同一盒的反向词。对上述有限热圆有
\[
 |E[U W]|\le
 \frac{\sqrt{2\{Q_0(F)+Q_0(F^\flat)\}}}{e(R/2-4)}\|W\|_2 . \tag{8}
\]
这里 \(Q_0(F)=E[(\Theta_0 F)F]\) 用未差分的词。取转移本征基，能量为 \(E_x\)，配分函数为 \(Z\)。用 \(B\) 表示从 \(0\) 到 \(R/2\) 按时间从左到右插入 \(F\) 的半圆算子，则 \(\|B\|_{\rm HS}^2=ZQ_0(F)\)。在 \(ZE[UW]\) 中，\(B_{xy} W_{yx}\) 的系数是
\[
 (1-e^{E_y-E_x}) e^{2E_y-(R/2+2)E_x}.
\]
写 \(d=|E_x-E_y|\)。若 \(E_x\ge E_y\)，系数绝对值至多 \(d e^{-(R/2+2)d}e^{-RE_y/2}\)。若 \(E_y>E_x\)，改用 \(B_{xy}=e^{-(R/2-1)d}\overline{B^\flat_{yx}}\)，系数遂至多 \(d e^{-(R/2-4)d}e^{-RE_x/2}\)。再用 \(\sup_{d\ge0}d e^{-td}=1/(et)\) 和
\(\sum_{xy}(e^{-RE_x}+e^{-RE_y})|W_{yx}|^2=2Z\|W\|_2^2\)，Cauchy 即得 (8)。可先取有界 \(W\) 再按二范数逼近。转移有零本征值时，所有外部间距严格正，限制到正本征值空间即可，上式的等号可相应改为上界。

只付 \(Q_0(F)\) 时没有一般性的 \(O(1/R)\) 系数。二态对称链在常数、符号基中取能量 \(0,1\)，令 \(W\) 是符号乘子。取 \(3/8<t_1<t_2<5/8\) 与 \(F=W(t_1)-e^{t_2-t_1}W(t_2)\)。此时 \(B_{10}=0\)，\(B_{01}=e^{-R/2+t_1}(1-e^{2(t_2-t_1)})\ne0\)，故
\[
 \frac{|E[U W]|}{\sqrt{Q_0(F)}}=\frac{(e-1)e^2}{\sqrt{1+e^{-R}}}.
\]
这是对一般热谱推理的检验。双侧布局不需要 (8)。

## 五　固定小开盒的稠密性

这里给出只用**未选相的混合表**的论证。任意非空开集 \(B\subset\{t>0\}\) 都足够。所需结论是，所有槽均在 \(B\) 中的有限正时分离点词以及空词生成的线性包，在混合 OS 空间中稠密。中心化后就稠密于常数真空的正交补。用紧支撑涂抹代替点词仍成立，因为内积核在分离点连续，分别将各插入点涂抹到小邻域，其向量按范数收敛。

**实际可用的解析性。** [Final](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Spec/Closed.lean#L20-L72) 的 `room.kernel`、`phase.transport.motion` 和 `realization.allWorld` 对应同一张混合表 \(S\)。[Oriented](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L44-L48) 允许在商标签上作任意 \(O(4)\) 刚性变换。[Contour.From](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Boundary/Contour.lean#L115-L121) 中的 [Region](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Boundary/Contour.lean#L71-L85) 对严格有序的虚时间高度给出标量表值的复时间全纯性和含实空间位置的联合连续性。只需该定理的 `roots` 和 `hol`、`together`。原标签先投到商，再使用旋转后的固定标签。[对称性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Table.lean#L71-L81) 与 [order](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L107-L119) 允许将旋转后的 \(2n\) 个点重新排列。单独的光滑性不足以做以下延拓。

**局部的方向选择。** 固定原标签列和一个带槽编号的正时间互异 \(n\) 点组 \(x\)。记 \(\Psi(x)\) 为相应 Gram 向量。将其 \(n\) 个反射点和 \(n\) 个原点放在一起，这 \(2n\) 点互异。选四个线性无关的单位方向 \(e_1,\ldots,e_4\)，每个都避开所有点差的垂直超平面。排除的是有限个真超平面，选择总可行。对每个方向，两个分别在 \(x\) 附近的正时点组 \(y,z\) 仍使 \((\Theta y,z)\) 的 \(2n\) 个投影保持同一严格次序。缩小共同邻域可留正间距。

固定其余坐标，只移动一槽 \(x_i+t e_k\)，记相应向量为 \(V(t)\)。对小实数 \(u,t\)，
\[
 K(u,t)=\langle V(u),V(t)\rangle
\]
是该反射并合组的混合表值。把整个组连同标签一起旋转，使 \(e_k\) 到时间轴。左槽反射词中的点随 \(u\) 实变即可，右槽移动点只改变一个虚时间高度，其余均固定。严格次序允许 \(t\) 在覆盖小实区间的复邻域中全纯变化。联合连续性和紧性使 \(K(u,t)\) 在稍小的复邻域对所有实 \(u\) 一致有界。这里没有将反射视为与任意旋转交换，也未对两槽同时作复延拓。

**向量的实解析性。** 取充分小的 \(\rho>0\)，定义 Hilbert 值 Fourier 系数
\[
 c_k=\frac1{2\pi}\int_0^{2\pi}V(\rho\cos\theta)e^{-ik\theta}\,d\theta .
\]
向量连续性由 Gram 的连续性给出。对某个 \(b>0\)，标量 \(K(u,\rho\cos\theta)\) 在 \(|\Im\theta|\le b\) 上全纯且对 \(|u|\le\rho\) 一致有界。按 \(k\) 符号把积分线向下或向上平移 \(b\)，得到
\[
 |\langle V(u),c_k\rangle|\le C e^{-b|k|}.
\]
再对 \(u=\rho\cos\varphi\) 积分即得 \(\|c_k\|^2\le C e^{-b|k|}\)。所以向量 Fourier 级数在 \(|\Im\theta|<b/2\) 的任意闭子带上一致绝对收敛。实轴上取任意标量内积后用 Fourier 唯一性，级数等于 \(V(\rho\cos\theta)\)。在 \(\theta=\pi/2\) 附近余弦可逆，故 \(V(t)\) 在 \(t=0\) 附近实解析。整个证明对该小邻域内每一槽和每个选定方向成立。

**从局部到全部位置。** 假设 \(z\) 与 \(B\) 内全部词正交。固定词长和标签，\(\langle z,\Psi(x)\rangle\) 在各槽取上述方向为坐标的局部小长方体中沿每个坐标分别实解析。若它在其中一块非空开子集恒零，取该子集中的积开盒，按一维恒等定理逐坐标扩张，便在整张长方体为零。于是局部恒零点集开且闭。正半空间中 \(n\) 个带槽编号的互异点的构型空间连通，可先将各点逐个移到互异的临时位置，再逐个移到目标位置，路径避开其余有限个点。故正交性从 \(B\) 延至全部正时间分离点词。由 [Gram.whole](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Hilbert/Kolmogorov.lean#L97-L102) 得 \(z=0\)。

若只需固定正时间条带且空间不受限，还有直接证明。将任意点词按相同时间分组，为每组取固定小宽度 \(d_i>0\) 的 [Spread.place](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Slabs.lean#L101-L121)，记为 \(A_i\)，使总宽度小于条带宽度，且仍能通过正空隙 \(s_i>0\) 还原原时间。给定条带起点大于零时可先选足够小的各 \(d_i\)，再调整第一个空隙。由[正自伴收缩半群](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Dynamics.lean#L57-L104)，
\[
 e^{-s_1 H}A_1 e^{-s_2 H}A_2\cdots e^{-s_n H}A_n\Omega
\]
对各个 \(\Re s_i>0\) 分别全纯。与条带全部词正交的线性泛函在一块正空隙开盒里为零，逐变量延拓到任意目标空隙。此证明无需所有插入时刻互异。

复算见[本目录脚本](check.py)的 `resistance`。脚本验证代数余量、源的倒数公式、平移 Hermite 取系数的二矩、逐阶响应和截断常数，未检验实际格族的 (7)。
