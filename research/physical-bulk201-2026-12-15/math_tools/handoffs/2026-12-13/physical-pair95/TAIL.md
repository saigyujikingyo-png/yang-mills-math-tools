# 错报率是负幂时，两片比较多出一个 \(\log R\)

本页取物理时长下标 \(p_t=\mathcal L(X_0,X_t)\)，
\(\ell=C\log R+O(1)\)，\(0<\delta\le1\) 按格对齐且
\(\delta\ge R^{-\alpha-o(1)},\ 0\le\alpha<3/2\)。
记 \(v=\operatorname{TV}(p_\ell,p_{\ell+\delta})\)，总变差取半个 \(L^1\) 距离。
热迹费用
\(J=\log[Z(R-\delta)Z(R+\delta)/Z(R)^2]\)。
本页先证明有限格上的似然比尾部比较，再接
[LOCAL §2–5](../physical-poweraudit94/LOCAL.md) 的原正窗和空间估计。
主要结果如下。

* 若某指定支撑相有 \((0,(3/2-\alpha)/C)\) 内的正谱，
  则存在固定 \(\sigma,c>0\)，对充分大的盒及每盒充分深的指定细化，
  \[
   \Pr_F\{\log(F/F^\top)>\sigma\log R\}\ge c,\qquad
   \Pr_N\{\log(N/N^\top)>\sigma\log R\}\ge c .                      \tag{T1}
  \]
  \(F,N\) 分别是 [SQUARE](../physical-order95/SQUARE.md) 的远票和近票，
  正序各自对反序取比，概率在对应正序票下。阈值可用盒间固定的更小正数。
* 在同一低窗前提下，
  \[
       \boxed{\quad
         v\ \ge\ \frac{c'\log R}{J+\log R}
                 \ \ge\ \frac{c''\log R}{R\delta+\log R} .\quad}  \tag{T2}
  \]
  最后一步用 [NEAR §3](../physical-orderaudit94/NEAR.md) 的 \(J=O(R\delta)\)。
  因而固定 \(\delta=1\) 时，只须 \(R v/\log R\) 的原二重下极限为零，
  就有所有指定相 \(\Delta_\xi\ge3/(2C)\)。第 5 节再给出不用 \(R\)
  倍率的两片相对熵版本。

## 1　整带移动的似然比拆成两份远票

沿 [BRIDGE §3](../physical-poweraudit94/BRIDGE.md) 取两完整带的两个布局。
先将多余空段加进带，使两道空臂短值都是 \(\ell\)。
若原来只用较窄带的事件，可在增宽的带中读同一事件。
按该页两座桥的分解，设 \(\lambda(dz,du)\) 为对称端点测度。
固定端点，\(X,Y\) 是两座独立正向桥的正核比，\(X',Y'\)
分别取调换端点后的桥律。设
\[
        E X=E X'=a,\qquad E Y=E Y'=b,\qquad
        \int a\,d\lambda=\int b\,d\lambda=1 .
\]
这里的四个期望均给定端点。等式来自
\(E X=K_{\ell+w_1+\delta}(z,u)/K_{\ell+w_1}(z,u)\)
的对称性，\(Y\) 同理。给第一座桥长臂的票称正号。
在移动试验中两种密度是 \(X,Y'\)，在远试验中是 \(X,Y\)，
各相对对应两桥的独立底律乘 \(\lambda\) 而言。
端点之外保留全部桥路径也不改这两个比。必要时互换两座桥以选取正号。

现按概率 \(a\,d\lambda\) 取端点。给定端点后独立取四个变量，
其中 \(X,X'\) 分别按 \(X/a,X'/a\) 对原桥律加权，\(Y,Y'\) 保持原律。
此时正票下的三个对数似然比有如下耦合
\[
 L_{\rm move}=\log(X/Y'),\qquad L_f=\log(X/Y),\qquad
 L_f'=\log(X'/Y').
\]
后两项同律，因为端点测度对称。它们通常不独立。逐点有
\[
     L_{\rm move}=L_f+L_f'+\log(Y/X'),\qquad
                 E(Y/X')=\int a(b/a)\,d\lambda=1 .                \tag{T3}
\]
故对 \(h,k>0\)
\[
 \Pr(L_{\rm move}>2h+k)\le 2\Pr_F(L_f>h)+e^{-k}.                   \tag{T4}
\]
这只要求正核与桥分解。不能在 (T3) 中让 \(X'\) 仍按未加权的桥律抽取。

## 2　远票又能拆成两份近票

取 \(2\ell+2\delta\le R\)。条件于 \(X_0=z\)，沿用 SQUARE 的记号
\(p=K_\ell(z,\cdot),\ A=K_\delta,\ B=K_{R-2\ell-2\delta},\
r=Ap,\ q=Br\)，置 \(f=p/r\)。此处 \(p\) 是核的一行。
按原顺序再多取一片
\[
 U=X_\ell,\quad V=X_{\ell+\delta},\quad W=X_{R-\ell-\delta},
 \quad U'=X_{R-\ell}.
\]
密度正比于 \(p(U)A(U,V)B(V,W)A(W,U')p(U')\)。
两对 \((U,V),(U',W)\) 同为近票，两对 \((U,W),(U',V)\) 同为远票，
且 \(L_f=\log[f(U)/f(W)]\)。记两份近票的正对反对数比为 \(L_n,L_n'\)。

按 SQUARE 的正中段 Doob 核 \(P\)，\(V,W\) 同分布 \(\mu\)。
用该页 (2) 和给定 \(V\) 后 \(U,W\) 独立，
\[
 E\sqrt{\frac{f(V)}{f(U)}}
   \le \sqrt{\left(E\frac{(Pf)(V)}{f(U)}\right)
                  \left(\int\frac{f}{Pf}\,d\mu\right)}\le1 .
\]
第一期望等于 \(E[f(W)/f(U)]=1\)。所以
\[
 E\!\left[e^{-L_n}\sqrt{f(U)/f(V)}\right]\le1 ,
\]
只须换成反票再交换 \(U,V\)。第二份近票也成立。又
\(E[f(V)/f(U')]=1\)。把这三只正变量按指数 \(2/5,2/5,1/5\)
相乘并用 Hölder，得到
\[
 E\exp[(L_f-2L_n-2L_n')/5]\le1,\qquad
 \Pr_F(L_f>4h+5k)\le2\Pr_N(L_n>h)+e^{-k}.                          \tag{T5}
\]
公式在每个锚点内成立，可再按真实起点律积分。
中段为零时取 \(W=V\)，仍成立。

## 3　低窗强迫的是高置信度正票

取 [LOCAL](../physical-poweraudit94/LOCAL.md) 的
\(g_1<(3/2-\alpha)/C\)，并令 \(\beta=3-2\alpha-2Cg_1>0\)。
按 (L4)–(L6) 及该页第 5 节的同一个带内事件 \(E\)，
将命中率较大的一边称正号。其负号概率保留切比雪夫给出的速率
\[
 \Pr_-(E)\le O\!\left(\frac{(1+\ell)^3 e^{2g_1\ell}}{R^3\delta^2}\right)
              \le R^{-\beta+o(1)},\qquad
       \Pr_+(E)\ge p_0-o(1),\qquad p_0>0 .
\]
因此
\(\Pr_+(E,L_{\rm move}\le(\beta/2)\log R)
   \le R^{\beta/2}\Pr_-(E)=o(1)\)。
先取 \(k\) 为足够大的常数，再把 (T4)、(T5) 各用一次，
就有 (T1)，例如可取 \(\sigma=\beta/32\)。
这一步使用原整个空间上乘积预测的二矩精度，单有 \(T_{\rm move}\)
的常数下端不能给出这一结论。

## 4　只对两张片积分一次截断对数

写 \(w(z,x)=\log[K_{\ell+\delta}(z,x)/K_\ell(z,x)]\)，
正序远票 \(F(z,x,y)\) 先列短臂端片 \(x\)，再列长臂端片 \(y\)。
所以 \(L_f=w(z,y)-w(z,x)\)，两片边缘分别是 \(p=p_\ell,\ q=p_{\ell+\delta}\)。
对每个 \(z\) 选单调不减的有界函数 \(\phi_z\)，则
\[
 \int \phi_z(w)\,(q-p)=
 E_F\!\left[{\bf1}_{L_f>0}(1-e^{-L_f})
                   (\phi_z(w(z,y))-\phi_z(w(z,x)))\right].          \tag{T6}
\]
这是将 \(L_f<0\) 部分交换 \(x,y\) 后的恒等式。

取实数 \(k>0\)，令
\[
 a=-\log[Z(R-\delta)/Z(R)]-k,\qquad b=\log[Z(R+\delta)/Z(R)]+k .
\]
因 \(E_p e^w=Z(R+\delta)/Z(R)\)，\(E_q e^{-w}=Z(R-\delta)/Z(R)\)，
有 \(\Pr_F\{w(z,x)>b\}+\Pr_F\{w(z,y)<a\}\le2e^{-k}\)。
在其余 \(L_f>h\) 的点上，两个对数间的线段与 \([a,b]\) 相交，
在 \([a-h,b+h]\) 内的长度至少 \(h\)。
把 \(\phi_z\) 取为到后一闭区间的截断，(T6) 给
\[
 \boxed{\quad
 \Pr_F(L_f>h)\le 2e^{-k}+
       \frac{J+2k+2h}{h(1-e^{-h})}v .\quad}                         \tag{T7}
\]
用 \(h=\sigma\log R\)，再取足够大的固定 \(k\) 即得 (T2)。
此处利用的是增长的阈值，直接对 \(T_f\) 做固定阈值截断会损失这个对数。

## 5　两片试核只要控制到对数量级

若给每个起点 \(z\) 任取实数 \(c(z)\)，将 (T6) 中的函数改为
截在 \([c(z)-M,c(z)+M+h]\)，则
\[
 \Pr_F(L_f>h)\le
   \Pr_p(|w-c(z)|>M)+\frac{2M+h}{h(1-e^{-h})}v .                   \tag{T8}
\]
两片的锚点边缘相同，故允许逐个锚点平移截断区间。
所以只要 \(v\to0\)，且 \((w-c(z))/\log R\) 在 \(p\) 下紧，
便和 (T1) 矛盾。这里所需宽度可比 [CONTRAST (O5)](../physical-orderaudit94/CONTRAST.md)
的固定尺度大一个 \(\log R\)。

还可不用任何真核比。回到 [PAIR (P1)](PAIR.md) 的
\(s=\ell/R,\ u=(\ell+\delta)/R\)，用严格正的试核
\(L_s,C_s,L_u,C_u\)，满足该页的四个范数条件，
且 \(L_u(z,x)/L_s(z,x)=m(z)\) 与 \(x\) 无关。置
\[
 D_* = D(p\Vert L_s\odot C_s)+D(q\Vert L_u\odot C_u) .
\]
按非归一的第二参数定义 \(D(p\Vert r)=\int p\log(p/r)\)，试表质量至多一。
在 \(p\) 下，
\[
 E_p|\log(U_s/L_s)|\le D(p\Vert L_s\odot C_s)+2 .
\]
确实 \(E_p(L_s/U_s)\le1\) 控制负部，\(E_p(C_s/U_{1-s})\le1\)
与 Jensen 给 \(E_p\log(U_{1-s}/C_s)\ge0\)。\(q\) 下同理。
取 \(c(z)=\log m(z)+(u-s)\log Z(R)\)，则
\(\int |w-c(z)|\,d(p\wedge q)\le D_*+4\)，其中 \(p\wedge q\) 取密度最小值。
故 (T8) 的第一项至多 \(v+(D_*+4)/M\)。优化 \(M\) 得
\[
 \Pr_F(L_f>h)\le
 v\left(1+\frac1{1-e^{-h}}\right)
       +2\sqrt{\frac{2v(D_*+4)}{h(1-e^{-h})}} .                    \tag{T9}
\]
这给出只用原两片律的充分条件
\[
 \boxed{\quad
 \liminf_R\liminf_N v\left(1+\frac{D_*}{\log R}\right)=0
 \quad\Longrightarrow\quad
        \Delta_\xi\ge(3/2-\alpha)/C\ \text{对每个指定支撑相}.\quad} \tag{T10}
\]
特别地，允许 \(D_*=O(\log R)\) 及任意慢的 \(v\to0\)。
对有限格的阶梯试核，若用 [PAIR §5](PAIR.md) 的 \(h_{ij}\) 控制胞内对数振幅，
则每项相对熵都以
\(\sum p_{ij}[\log(p_{ij}/(L_{ij}C_{ij}))+h_{ij}]\) 上控。
直接删去振幅只能给下界，这与亲和度的费用方向相反。
上证不要求解出真核，尚没有在实际提取上得到 (T10) 的输入。

## 6　粗报告上保留极小的错报率

固定 \(\delta=1\)，取 [COARSE3 §2](../physical-poweraudit94/COARSE3.md)
给定的层和原粗化前提，各栏读锥保持分离。
对正负两票 \(P,Q\) 定义
\[
 A_t(P,Q)=\int(P-e^t Q)_+
     =\sup_E [P(E)-e^t Q(E)] .
\]
\(A_t\) 是有界的。若 \(P(\log(P/Q)>2t)\ge c\)，
则 \(A_t\ge(1-e^{-t})c\)。由 (T1)，低窗必使两种原换序各自
在某个 \(t=\gamma\log R,\ \gamma>0\) 上有常数下端。

具体地，投公平符号 \(J_0\)，在混合律下记
\(r_{\mathcal F}=E[J_0\mid\mathcal F]\)。
则 \(A_t=E[(1-e^t+(1+e^t)r_{\mathcal F})_+]\)。
逐栏替换时先在粗读数上增读同一栏的细读数。
按 [COARSE (101)](../physical-speed94/COARSE.md) 的证明，
增读前后的后验差二矩至多 \(2\eta_j\)，再忘掉粗读数只会降低 \(A_t\)。
故三栏的总损失至多
\[
      3(1+e^t)\sum_{j>m}\sqrt{2\eta_j}=o(1).
\]
这里按 (B9) 先开根求和有
\(\sum_{j>m}\sqrt{\eta_j}
 \le\sum_{k>m}(k-m)3^{(k-m-1)/2}\sqrt{D_k^{\rm rec}}\)，
再用 (C3) 所用的 \(D_k^{\rm rec}\le e^{-c_0(b_k+\log(2R))^2}\)。
因此若在同一子列上对每个固定 \(\gamma>0\)，
某一种粗换序的 \(A_{\gamma\log R}\) 趋零，也有 \(\Delta_\xi\ge3/(2C)\)。
该试验允许后验平方本身不趋零。

两片的总变差就是 \(A_0\)。只换两栏，损失是 \(o(R^{-b})\)
对每个固定 \(b>0\) 都成立。因此 (T2) 在固定 \(\delta=1\) 下
可直接把 \(v\) 换成两个距离的粗带总变差。
(T10) 的试核分解仍指真实原片；没有断言粗带满足相同的乘核形式。
