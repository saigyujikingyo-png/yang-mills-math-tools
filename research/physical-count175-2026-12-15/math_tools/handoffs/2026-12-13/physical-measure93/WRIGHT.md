# 一个空间截面与一个热时间截面的锐反演

这里直接处理有符号的 Wright 级数。
与 [CLOSURE 第 1 节](CLOSURE.md) 的一个离散倍率不同，
本页假设一条连续的精确缩放关系，但只需要一份空间指数和与一份正热谱。
无需实支角度比较、整行列式、真实动量或第二个空间长度参数。

## 1　精确的负实极点下端

取 \(c>1\)。设
\[
 F(y)=\sum_{\lambda\in\Lambda} a_\lambda e^{\lambda y},\qquad
 G(T)=\int_{\mathbb R} e^{-T E}\,d\mu(E),\qquad
                      G(T)=F(T^{-c}) .                            \tag{R1}
\]
\(\Lambda\subset(-\infty,p]\) 在每个有界区间内有限，\(p\ge0\)。
相同指数已合并，\(a_\lambda\) 为非零实数。指数和在每个实 \(y>0\) 绝对收敛。
\(\mu\) 是非负测度，对所有实 \(T>0\) 热迹有限。
(R1) 末式只需在非空开段成立，两边在实正轴解析，故对所有正时间成立。
置
\[
      C_c=\cos^{-(1+c)}\!\big(\pi/(1+c)\big).
\]
则
\[
                  \boxed{\quad -C_c p\le\lambda\le p .\quad}      \tag{R2}
\]
特别地，\(\Lambda\) 是**有限**集。\(c=3\) 给出的区间为 \([-4p,p]\)。
[POLES 第 5 节](../physical-audit92/POLES.md) 在这个端点给过谱位置检验。
本页第 3 节证明端点连同完整的正时间热谱也可实现。

证明只需转动一个截断拉普拉斯积分。固定 \(h>0\)，在 \(\Re z>p\) 有
\[
 I(z)=\int_h^\infty e^{-zy}F(y)\,dy
          =\sum_\lambda\frac{a_\lambda e^{h(\lambda-z)}}{z-\lambda}.
\]
右侧亚纯延拓至全平面，因远尾在每个紧集上一致收敛。
每个 \(\lambda\) 都是真极点，留数为 \(a_\lambda\ne0\)。
另一方面，把 \(F(y)\) 按 \(G(y^{-1/c})\) 延拓到
\(y=R e^{-i\theta}\)，\(R\ge h,\ 0\le\theta\le\theta_*:=c\pi/(1+c)\) 的扇区。
这里 \(\theta_*<\pi\) 且 \(\theta_*/c<\pi/2\)，全程有
\[
 |G(y^{-1/c})|\le G(R^{-1/c}\cos(\theta/c))
   =F(R\cos^{-c}(\theta/c))
           \le C_h \exp[pR\cos^{-c}(\theta/c)] .                 \tag{R3}
\]
最后一式由 \(y=h\) 的绝对和给出，使用的是正实自变量。

将积分路改成半径 \(h\) 的顺时针弧，再沿角 \(-\theta_*\) 的射线到无穷。
当 \(z\) 在辐角 \(\theta_*/2\)、模充分大的某个开圆盘内，
\(\Re(z e^{-i\theta})>p\cos^{-c}(\theta/c)\) 在整段有严格余量，
(R3) 允许丢掉大圆弧。新积分在半平面
\[
             \Re(z e^{-i\theta_*})>p\cos^{-c}(\theta_*/c)
\]
全纯。由亚纯唯一性，该半平面内没有极点。
因 \(-\cos\theta_*=\cos(\theta_*/c)=\cos(\pi/(1+c))\)，
负实轴的 \((-\infty,-C_c p)\) 全在这个半平面内，得 (R2)。

## 2　剩余热谱完全确定

定义实密度
\[
 {\cal W}_{c,k}(E)=
       \sum_{n\ge1}\frac{k^n E^{cn-1}}{n!\,\Gamma(cn)}
           \quad(E>0).
\]
级数在正实紧段上绝对一致收敛。由 Gamma 积分，
对任意 \(T>0\)，各项取模后加总的拉普拉斯积分为 \(e^{|k|T^{-c}}-1\)。
因此 (R2) 给出
\[
      d\mu(E)=F(0)\delta_0+
           {\bf1}_{E>0}\sum_\lambda a_\lambda {\cal W}_{c,\lambda}(E)\,dE .
                                                                    \tag{R4}
\]
确实 \(G(T)\to F(0)\) 排除任何负能量。右侧的正时变换等于 \(G\)，
将两侧乘 \(e^{-E}\)，再用 \(z=e^{-E}\) 的各整数矩即可证明有限测度唯一性。

若 \(F\) 非常数，设 \(d\ge1\) 是其 Taylor 级数中第一个非常数次数，
对应系数为 \(A\)。由 \(\mu\ge0\) 有 \(A>0\)，且 (R4) 的密度在 \(E\downarrow0\) 时为
\[
                 \frac{A E^{cd-1}}{\Gamma(cd)}(1+O(E^c)).
\]
所以非常数情形下，正能量部分全为绝对连续谱，且一直到零。
若热时间方向也离散，或者零点之上有任意正隙，只有常数解。
这也说明 [THERMAL](THERMAL.md) 中同时得到正谱下端和非平凡缩放时，
[负实割线](POTENTIAL.md) 上的连续部分不能直接换成一个局部有限的离散极点列。

## 3　到达负端点，并保留整数的空间重数

对 \(p>0\)，有常数 \(K_c<\infty\) 使
\[
           |{\cal W}_{c,-C_c p}(E)|\le K_c\,{\cal W}_{c,p}(E)
                        \qquad(E>0).                              \tag{R5}
\]
于是取整数 \(N>K_c\)，
\[
         F(y)=N(e^{py}-1)+(e^{-C_cp y}-1)                         \tag{R6}
\]
在空间侧是两份有限正整数谱的差。
其在时间侧有严格正的连续密度，无零点原子，并且恰在 \(-C_c p\) 有一份极点。
若要让两份空间谱都含零指数，给两边同时添加常数 1 即可。
这里没有构造真实角度、给定形状的真空减法或全域共同整数谱。

证明 (R5)。取
\[
         x=(cp/E)^{1/(1+c)},\qquad L_0=p/x^c=xE/c.
\]
当 \(L_0\) 在有界正区间时，(R5) 只需把两个级数同乘 \(E\)，
用 \(p E^c=c^c L_0^{1+c}\) 约成单变量。
分母严格为正，零点处两边首项之比的模趋于 \(C_c\)。
下设 \(L_0\) 充分大。

先作正侧下界。由
\(n!\asymp n^{n+1/2}e^{-n}\)，
\(\Gamma(cn)\asymp(cn)^{cn-1/2}e^{-cn}\)，
第 \(n\) 项与
\[
             E^{-1} e^{(c+1)n}(L_0/n)^{(c+1)n}
\]
相差固定因子。这里的阶乘估计只需对 \(\log t\) 作单位步长梯形求和，
总误差由 \(\sum_{k\ge1} k^{-2}\) 控制。Gamma 的非整数参数再用
[POWER 第 1 节](POWER.md) 的对数凸插值。
在 \(|n-L_0|\le\sqrt{L_0}\) 上，
\(n+n\log(L_0/n)=L_0+O(1)\)，故
\[
    {\cal W}_{c,p}(E)\ \ge\ C^{-1}\frac{\sqrt{L_0}}E e^{(1+c)L_0}
                  \ \ge\ C^{-1}\frac{x}{\sqrt{L_0}} e^{(1+c)L_0}. \tag{R7}
\]

负侧使用 \(e^{-xE}{\cal W}_{c,-C_c p}(E)\) 的 Fourier 反演。
它绝对可积，变换为 \(e^{-C_c p/(x+i y)^c}-1\)，
在无穷远为 \(O(|y|^{-c})\) 也可积。故取 \(y=xt\) 得
\[
 |{\cal W}_{c,-C_c p}(E)|
   \le\frac{x e^{cL_0}}{2\pi}
       \int_{\mathbb R}\left|e^{-C_c L_0(1+i t)^{-c}}-1\right|dt .
\]
设 \(\theta=\arctan t\)。指数实部除以 \(L_0\) 为
\[
           h(\theta)=-C_c\cos(c\theta)\cos^c\theta,\qquad
           h'(\theta)=c C_c\cos^{c-1}\theta\,\sin((c+1)\theta).
\]
其最大值为 1，只在 \(\theta=\pm\pi/(1+c)\) 取得，且二阶导严格为负。
确实其余驻点的绝对值为 \(C_c\cos^{1+c}\theta\)，随 \(|\theta|\) 增大而减小，
原点为负，端点极限为 0。
在包含这两个最大点的固定大 \(t\) 区间内，
两个小邻域用 \(1-\delta(t-t_0)^2\) 上控，剩余闭段用 \(1-\delta\) 上控，
故积分至多 \(C e^{L_0}/\sqrt{L_0}\)。
再把固定区间取大到外面 \(C_c |1+i t|^{-c}\le1/2\)，用
\(|e^z-1|\le |z| e^{|z|}\)，外部至多
\(C L_0 e^{L_0/2}\int_{|t|\ge R}|t|^{-c}\,dt\)。
这两段合计代回，正好与 (R7) 同阶，得 (R5)。

\(c=3\) 时 \(C_c=4\)，上述二次接触也可直接由
\[
         1+4\Re(1+i t)^{-3}
               =\frac{(t^2-1)^2(t^2+5)}{(1+t^2)^3}
\]
核对。锐性指 (R1)–(R2) 这对一维输入允许的负端点，
没有把它解释成 Wilson 谱的端点。

## 4　\(c=3\) 时可以把整数 \(N\) 取到最小的 4

在 \(c=3\) 有严格的逐点估计
\[
       |{\cal W}_{3,-4p}(E)|<4\,{\cal W}_{3,p}(E)
                            \qquad(p,E>0).                         \tag{R8}
\]
常数 4 是最佳的，由 \(E\downarrow0\) 的第一项即知。
因此两份完整整数空间指数和可具体取
\[
        P(y)=4e^{p y}+e^{-4p y},\qquad Q(y)=5.                      \tag{R9}
\]
\(P(T^{-3})-Q(T^{-3})\) 的正时间谱有处处严格正的连续密度，
近 \(E=0\) 的主项为 \(p^2 E^5/12\)。
在 (R6) 这组端点式中，若 \(N<4\)，时间谱的密度在原点右侧就是负的。

给出初等证明。记 \((s)_j=s(s+1)\cdots(s+j-1)\)，\((s)_0=1\)，
\[
       H_{\boldsymbol a}(z)=
                \sum_{j\ge0}\frac{z^j}{j!(a_1)_j(a_2)_j(a_3)_j}.
\]
分别把阶乘按模 3 和模 4 分组，有
\[
 \begin{split}
 {\cal W}_{3,k}(E)
      &=\tfrac12 k E^2 H_{\boldsymbol b}(k E^3/27),
                      \qquad \boldsymbol b=(4/3,5/3,2),\\
 H_{\boldsymbol a}(z)
      &=\frac{\cosh u-\cos u}{u^2},
           \qquad \boldsymbol a=(3/4,5/4,3/2),\qquad u=4 z^{1/4}.
 \end{split}
\]
例如第二行右边的第 \(j\) 次系数为 \(2\cdot4^{4j}/(4j+2)!\)。
对 \(z>0\)，把 \(u\) 换成 \((1+i)u\)，便有
\[
 H_{\boldsymbol a}(-4z)=\frac{\sinh u\sin u}{u^2},\qquad
 H_{\boldsymbol a}(z)^2-H_{\boldsymbol a}(-4z)^2
                        =\frac{(\cosh u\cos u-1)^2}{u^4}\ge0 .
\]
因 \(H_{\boldsymbol a}(z)>0\)，这给出所需的绝对值比较，
且等号只能在孤立点上出现。

取三个独立变量 \(V_i\)，密度在 \((0,1)\) 正比于
\(v^{a_i-1}(1-v)^{b_i-a_i-1}\)。这里每个 \(b_i>a_i>0\)。
由 Beta 积分，\(\mathbb E V_i^j=(a_i)_j/(b_i)_j\)。
级数在有界集上一致绝对收敛，故
\[
        H_{\boldsymbol b}(z)
          =\mathbb E H_{\boldsymbol a}(z V_1 V_2 V_3).
\]
右侧的随机缩放不集中于任何离散集，因而
\(|H_{\boldsymbol b}(-4z)|<H_{\boldsymbol b}(z)\) 对 \(z>0\) 成立。
代回即为 (R8)。这个端点估计不需要数值扫描或振荡渐近式。

最后说明 (R9) 同时通过哪些角度检查。将 \(y=x/T^3\) 代入，
\(x\) 方向两条普通实谱支为 \(\lambda_1(T)=p/T^3,\ \lambda_2(T)=-4p/T^3\)，
重数分别为 4 和 1。两支在 \(\Re T>0\) 全纯，
且由第 3 节末的恒等式均有 \(\Re\lambda_i(T)\le p/(\Re T)^3\)。
任给 \(\tau>0,\ M>p/\tau^3\)，
\(M-\lambda_i\) 在 \(\Re T>\tau\) 实部严格为正，实轴值为正实数。
在上下象限对辐角作有界调和比较，即得
\(|\arg(M-\lambda_i)|\le|\arg(T-\tau)|\)，包括相应的实支角度界。
当 \(\arg T=\pi/4\) 时第二支在上述实部上端达到等号。
这个例子因时间侧无正隙且有连续谱，不能提供 (T2) 的真实标记能量下端。
它给出的是在精确三次缩放和完整单向整数极点下，热正性本身对负实端点的锐限制。

## 5　若时间有隙，空间侧被迫有无限次变号的解析尾

把 (R1) 空间侧放宽成任意有符号测度
\[
          F(y)=\int_{(-\infty,p]}e^{\lambda y}\,d\nu(\lambda),
                 \qquad \int e^{h\lambda}\,d|\nu|(\lambda)<\infty
                                      \quad(h>0).
\]
正时间侧保持不变，仍有 \(G(T)=F(T^{-c})\)。
则在 \(\lambda<-C_c p\)，\(\nu\) **只能有实解析密度**，
不允许原子或奇异连续部分。
若 \(\mu\ne0\) 且 \(\operatorname{supp}\mu\subset[E_0,\infty)\)，\(E_0>0\)，
则该密度在任意远处都取正、负两种值。
因而 [POTENTIAL](POTENTIAL.md) 构造中的有符号空间尾在这组输入下有必要性。

具体地，固定 \(h>0\)，第 1 节截断积分记作 \(I_h\)。
\(e^{hz}I_h(z)\) 是有限有符号测度 \(e^{h\lambda}d\nu\) 的 Cauchy 变换，
原先在上半平面全纯。按第 1 节向下转路，从上半平面延过
\((-\infty,-C_c p)\) 上的任何一点。右侧半平面与上半平面的交集是凸的，
所以此处延拓与原来的上边值一致。
对 \(z=x+i\delta\) 取负虚部除以 \(\pi\)，得到该有限测度与
\(\delta/(\pi(x^2+\delta^2))\) 的卷积。
在上述开段内部对紧支撑连续试函数令 \(\delta\downarrow0\)，
左侧由全纯延拓局部一致收敛，右侧收敛到原测度作用在试函数上的值，
再除以 \(e^{hx}\)。因此
\[
       \frac{d\nu}{d\lambda}(-k)=-\frac1\pi\Im I_h(-k+i0)=:\sigma_*(k)
                        \qquad(k>C_c p).                           \tag{R10}
\]
这里不要求两侧的解析延拓一致。正是二者的跳跃给出密度。

在有严格热隙的情形，记 \(\phi=\pi/(1+c),\ \gamma=\cos\phi\)。
第 1 节转路中的小弧在 \(h\downarrow0\) 消失，
因其上 \(|G(y^{-1/c})|\le G(\gamma h^{-1/c})\to0\)。
射线 \(y=-R e^{i\phi}\) 给出
\[
 \begin{split}
 I_h(-k+i0)&\longrightarrow
       -e^{i\phi}\int_0^\infty\!\int_{E_0}^\infty
              e^{-e^{i\phi}(kR+E R^{-1/c})}\,d\mu(E)\,dR,\\
 |\sigma_*(k)|&\le \frac1\pi\int_0^\infty
                     e^{-\gamma kR}G(\gamma R^{-1/c})\,dR .       \tag{R11}
 \end{split}
\]
绝对换序所需的上端在 \(R\le1\) 用
\(G(\gamma R^{-1/c})\le G(\gamma)e^{\gamma E_0(1-R^{-1/c})}\)，
在 \(R\ge1\) 用 \(F(\gamma^{-c}R)\le C e^{p\gamma^{-c}R}\)。
因为 \(k>C_c p=p\gamma^{-1-c}\)，后段可积。
当 \(k\ge 2C_c p+1\)，前段将 \(kR/2+E_0 R^{-1/c}\) 取最小值，
后段直接指数积分，可得
\[
             |\sigma_*(k)|\le C k^{-1}e^{-\delta k^{1/(1+c)}} .
\]
于是 \(\nu\) 的全部幂矩绝对有限。
\(F(y)\le C e^{-E_0 y^{-1/c}}\) 在 \(y\downarrow0\) 全阶平坦，
故 \(\int\lambda^n\,d\nu=0\) 对每个整数 \(n\ge0\) 成立。
若尾部从某个 \(k_0>p\) 起不再变号且非零，
可取 \(k_1>k_0\) 使其在 \(k\ge k_1\) 仍有固定正的绝对质量。
第 \(2n\) 次矩的尾部绝对值至少为该质量乘 \(k_1^{2n}\)，
而 \([-k_0,p]\) 至多给 \(C k_0^{2n}\)，矛盾。
若尾部恒零，紧支撑和全部幂矩为零会给 \(\nu=0\)，也与 \(\mu\ne0\) 矛盾。
这就证明了远端的反复变号。

## 6　孤立的最低热能量给出明确的尾部振荡

再假设
\(\mu=m_0\delta_{E_0}+\mu_1,\ m_0>0,\ \operatorname{supp}\mu_1\subset[E_1,\infty)\)，
其中 \(0<E_0<E_1\)。这包括非平凡的离散有隙热时间谱。
沿用 (R11) 的 \(\phi,\gamma\)，置
\[
   r=1/(1+c),\quad D_j=(E_j/c)^{c/(1+c)}\ (j=0,1),\qquad
                     s=D_0 k^r,\quad R_0=s/k .
\]
则
\[
 \sigma_*(k)=
   \frac{m_0 R_0}{\pi}\sqrt{\frac{2\pi c}{(1+c)s}}\,
       e^{-(1+c)\gamma s}
   \left[
       \sin\!\left(\frac{\phi}2-(1+c)s\sin\phi\right)
       +O(s^{-1})
   \right].                                                       \tag{R12}
\]
特别地，
\[
       \limsup_{k\to\infty}k^{-r}\log|\sigma_*(k)|
                         =-(1+c)\gamma (E_0/c)^{c/(1+c)} .
\]
这从有符号空间密度远尾恢复了孤立最低热能量。
正、负峰可以依次取
\(s=(\phi/2+\pi/2+n\pi)/((1+c)\sin\phi)\)，相应主项符号为 \((-1)^{n+1}\)。

证明时在 (R11) 中先估计 \(\mu_1\)。
取 \(R\le1\) 后用其热隙和
\(\min_R(kR+E_1 R^{-1/c})=(1+c)D_1 k^r\)，
这段至多 \(C e^{-(1+c)\gamma D_1 k^r}\)。
外段 \(R\ge1\) 仍是 \(O(e^{-\gamma k/2})\)，两者比 (R12) 的余项还小。

对原子项令 \(R=R_0 u\)，得到
\[
   \frac{m_0 R_0}\pi \Im\left[e^{i\phi}
       \int_0^\infty e^{-s e^{i\phi} H(u)}\,du\right],\quad
       H(u)=u+c u^{-1/c},\quad H''(1)=(1+c)/c.
\]
\(H\) 只在 1 取最小值 \(1+c\)，离开其固定邻域时有固定余量，
且 \(\int_0^\infty e^{-\gamma H(u)}\,du<\infty\)。
在 1 附近改变量
\(v=\operatorname{sgn}(u-1)\sqrt{2(H(u)-H(1))}\)。
取固定的对称小 \(v\) 区间，Jacobian 为
\(\sqrt{c/(1+c)}+C_1v+O(v^2)\)，一次项积分恰为零，
二次误差付 \(O(s^{-3/2})\) 乘共同的指数模。
高斯积分给 \(\sqrt{2\pi/s}\,e^{-i\phi/2}\)，可由正实系数向右半平面解析延拓。
乘回 \(e^{i\phi}\) 再取虚部就得到 (R12)。

[主文 (M1)](README.md) 的正时间下端是连续谱，不使用 (R12) 的原子前因子。
仍可独立核对指数。令 \(c=3,\ E_0=E(a)\)，
有 \(4(E(a)/3)^{3/4}=a b^{-1/4}\)。
由 (P1)、(P2) 在负实轴上沿直接取虚部，
\(\sigma_*(k)=\sigma(k/b)/b\) 的对数模上极限系数
恰为 \(-a b^{-1/4}\cos(\pi/4)\)，与上述指数一致。
