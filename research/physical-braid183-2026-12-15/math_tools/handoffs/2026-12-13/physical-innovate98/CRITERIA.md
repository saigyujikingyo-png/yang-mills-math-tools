# 四片条件相关的二阶上端

[GUARDS (G2)](GUARDS.md) 用到一对外片 \(U,V\) 给内片 \(A=x,B=y\) 后的 Pearson 散度。本页给两种逐格上端，分别适用离散的少量变化与连续的线性指数矩。最后在两类正热圆上计算新旧费用。均未从 Wilson 裸参数推得相应的物理尺度输入。

## 1　只需独立的两次单端积分

固定 \(x,y\)。设
\[
  \log U_t(u,v)=a(u)+b_0(v)+F(u,v),\qquad
  d\mu(u)\propto U_\ell(x,u)e^{a(u)}du,\qquad
  d\nu(v)\propto U_\ell(v,y)e^{b_0(v)}dv .
\]
两单端函数可依 \(x,y\) 变动，均各自归一为概率。于是 \(p_{xy}\) 相对 \(\mu\otimes\nu\) 正比于 \(e^F\)。令 \(Z_1(u)=E_\nu e^{F(u,V)}\)，\(Z_2(v)=E_\mu e^{F(U,v)}\)。代入两边缘得到精确式
\[
 \begin{split}
 1+\chi^2(p_{xy}\Vert p^1_{xy}p^2_{xy})
   &=E_{\mu\otimes\nu}\frac{e^{2F(U,V)}}{Z_1(U)Z_2(V)}\\
   &\le (E e^{4F})^{1/2}(E e^{-4F})^{1/2}.                        \tag{A1}
 \end{split}
\]
不等式先用 \(1/Z_1(U)\le E_{\nu}e^{-F(U,V')}\)，另一边同理，再对独立的 \(U,V,U',V'\) 用指数 \(2,4,4\) 的 Hölder。全局归一在等式中严格消掉。
还可在 Jensen 处改用 \(1/Z_1(U)\le \exp[-E_\nu F(U,V')]\)。若 \(F\) 在两端各自的均值均为零，直接得到
\[
 \boxed{\qquad 1+\chi^2(p_{xy}\Vert p^1_{xy}p^2_{xy})
                      \le E_{\mu\otimes\nu} e^{2F}.\qquad}          \tag{A2}
\]
两式都只取指定内端后的单端分布。原格若只有逐点有界的连续核，选择 \(a,b_0\) 及计算上端无需作谱级数收敛假设。

## 2　少量局部变化

选 \(a(u)=\log U_t(u,y)\)，\(b_0(v)=\log U_t(x,v)-\log U_t(x,y)\)，则
\[
 F(u,v)=\log\frac{U_t(u,v)U_t(x,y)}{U_t(u,y)U_t(x,v)}.
\]
假设在一张有限二分图 \(\mathcal E\) 上有非负函数 \(0\le D_i(u),E_j(v)\le1\) 与 \(J\ge0\)，满足
\[
 |F(u,v)|\le J\sum_{ij\in\mathcal E}D_i(u)E_j(v),\qquad
 E_\mu\prod_{i\in I}D_i\le p^{|I|},\qquad E_\nu\prod_{j\in I'}E_j\le q^{|I'|}.
                                                                    \tag{A3}
\]
最后两式对任意子集要求，允许同一边内部有相关。将边分为 \(k\ge1\) 个匹配，最大度为 \(\Delta>0\) 时逐边贪心可取 \(2\Delta-1\)。在一个匹配的 \(n\) 条边上展开
\(\prod_{ij}[1+(e^{4kJ}-1)D_iE_j]\)，由两边独立及 (A3)，其期望至多 \([1+(e^{4kJ}-1)pq]^n\)。这也上控该匹配的指数矩，因为指数函数在 \([0,1]\) 不高于端点连线。合并匹配用 Hölder，按 (A1) 得
\[
 \log(1+\chi^2)\le
       \frac{|\mathcal E|}{k}\log[1+(e^{4kJ}-1)pq].                \tag{A4}
\]
例如 \(J,k=O(1)\)，\(|\mathcal E|\le R^{\alpha+o(1)},\ p,q\le R^{-1+o(1)}\) 在所需内片上一致，则 \(\log(1+\zeta)\le R^{\alpha-2+o(1)}\)。按内端给不同上端 \(B_{xy}\) 时，(G2) 只给
\(\log(1+\zeta)\le\log E_{\pi_{AB}} e^{B_{xy}}\)。没有用 \(E B_{xy}\) 替换这份指数平均。

## 3　连续特征的二次费用

设在上述单端分布下 \(F(u,v)=f(u)\cdot g(v)\)，其中两组有限维实特征分别居中，并有半正定矩阵 \(A_0,B_0\) 使
\[
 \log E_\mu e^{w\cdot f}\le\tfrac12 w^\top A_0 w,\qquad
 \log E_\nu e^{w\cdot g}\le\tfrac12 w^\top B_0 w .
\]
令 \(C_0=A_0^{1/2} B_0 A_0^{1/2}\)。当 \(4\|C_0\|<1\) 时
\[
 \boxed{\quad
 \log(1+\chi^2)\le-\tfrac12\log\det(I-4C_0)
                  \le\frac{2\,{\rm Tr}\, C_0}{1-4\|C_0\|}.\quad}    \tag{A5}
\]
用 (A2) 后先给 \(g\)，上端为 \(E_\nu e^{2g^\top A_0 g}\)。以标准实高斯 \(N\) 写成 \(E e^{2N^\top A_0^{1/2}g}\)，再用第二个矩界，逐坐标积高斯得第一式。第二式按本征值积分即可。\(F\) 在所写内积外有绝对值不超过 \(u_*\) 的误差时，(A5) 右边加 \(4u_*\) 即可，由 (A1) 的第一行分别估分子与两分母。

无须两侧特征相同，逐点对数核的正负方向可在一端变号。对有限个状态，若先选
\(\log U_t=a_0+b_1+f_0\cdot g_0\)，则可取一个中心化的分解使 \(F\) 两端在选定单端分布下居中。事实上在所有乘积律中最小化 \({\rm KL}(\mu\otimes\nu\Vert p_{xy})\)，有限正表上有最优点。分别固定另一边最小化，必有
\[
 d\mu\propto U_\ell(x,u)e^{a_0(u)+f_0(u)\cdot E_\nu g_0}du,\qquad
 d\nu\propto U_\ell(v,y)e^{b_1(v)+g_0(v)\cdot E_\mu f_0}dv .
\]
于是把 \(f_0,g_0\) 各减去自身均值，单端和常量归回 \(a,b_0\) 正好给所需分解。另需验证这两个分布的矩界。若两侧各有 \(n=O(R^\alpha)\) 个方向、协方差代理算子范数均 \(O(\ell/R)\)，则 (A5) 右边为 \(O(n\ell^2/R^2)\)。它按两个代理的乘积收费，在有此类局部矩界时比一笔 \(n\ell/R\) 的估计小一阶。

若 \(H\le R^{\alpha+o(1)}\)，上述任一种条件在同一指数 \(\alpha\) 上成立，且 \(d=\epsilon=0\)，则由 (G13) 有
\[
       \Delta_\xi\ge C^{-1}\min\{3-\alpha,(5-\alpha)/2\}.
\]
特别地 \(1\le\alpha<3\) 时为完整的 \((3-\alpha)/C\)。若 \(1\le\alpha<2\) 且改用近似生成，可按 (G5)–(G7) 支付 \(\epsilon+\sqrt d\) 的实际衰减。\(3/2\le\alpha<2\) 时只需该和趋零。\(1\le\alpha<3/2\) 时，例如它至多 \(R^{-(3/2-\alpha)+o(1)}\) 即可。\(2\le\alpha<3\) 时也可在 \(d=O(1),\epsilon\to0\) 下直接用 (G8)。

## 4　二态核的精确计算

取 \(P_s(a,b)=(1+ab e^{-\lambda s})/2\)，\(a,b=\pm1\)。写 \(p=e^{-\lambda\ell},q=e^{-\lambda t}\)。四片给内端 \(x,y\) 后，两个外端的未归一表为
\[
            w(u,v)=(1+p x u)(1+q u v)(1+p y v) .
\]
归一因子 \(4(1+p^2qxy)\)。其协方差为 \(q(1-p^2)^2/(1+p^2qxy)^2\)，每端方差为 \((1-p^2)(1-q^2p^2)/(1+p^2qxy)^2\)。二态表的 Pearson 散度等于相关系数的平方，逐格展开即得
\[
         \chi^2(p_{xy}\Vert p^1_{xy}p^2_{xy})
                  =\frac{q^2(1-p^2)^2}{(1-q^2p^2)^2}.             \tag{A6}
\]
与真内端、试内端都无关。多份独立坐标时 \(1+\chi^2\) 逐坐标相乘，这对任意试内端律都成立。若 \(n\) 份缓慢坐标各有 \(\lambda=c/R\)，\(c>0\) 固定，\(\ell=o(R)\)，右边单份等价于
\[
      \frac{4c^2 e^{-2c}}{(1-e^{-2c})^2}\,\frac{\ell^2}{R^2}.
\]
若另有 \(R^3\) 份固定率 \(\lambda_*>0\) 的快坐标，新增的对数费用仅
\(O(R^3 e^{-2\lambda_* t})\)。把慢坐标的第一片当作标记，快坐标用独立生成，得 \(H\le n\log2,d=0\)。当 \(C\lambda_*=3/2+\beta\)，\(\beta>0\)，[OVERLAP §5](OVERLAP.md) 给 \(\epsilon=O(R^{-\beta})\)。取 \(n=\lfloor R^\alpha\rfloor\) 且 \(0\le\alpha<2\)。若 \(3/2+\beta\le\min\{3-\alpha,(5-\alpha)/2\}\)，新判据可达到这个快率。实际正窗读数取快坐标符号，慢坐标的单份极限能量为零。此例用于标定指定的快窗，不把整列模型认作具有给定极限相结构的 Wilson 场。

## 5　实际补带费用达到一阶，改用单端因子后只余指数小量

给 [TESTS §1](TESTS.md) 的 \(m\) 枚重置字母，\(n=2^R\)，位置 \(b=\lceil\log_2 R\rceil\)。每坐标的标签是共享字母或星号。给星号时两端独立均匀，给共享字母时两端均等于该字母。取 [GUARDS §5](GUARDS.md) 的 \(r\)，在共享字母时取零，在星号时取
\[
 r=\log\frac{P_{R-b}(x,y)}{P_{R-b}({\rm off})}
            =(\log c) 1_{\{x=y\}},\qquad
 c=1+\frac{n2^{-(R-b)}}{1-2^{-(R-b)}} .
\]
这是所需的单端校正。共享字母时两个端点已钉住，只需减掉常量 \(\log P_{R-b}(x,x)\)。在条件支撑以外可按相同减数延拓。整表取各项的和。该候选 \(\epsilon=d=0\)，且
\[
     1\le E_{W_0} e^r \le(1+(c-1)/n)^m,\qquad
              E_{W_0}e^{-r}\le1 .
\]
故对多项式 \(m\)，(G10) 的根号内至多 \(O(m2^{b-R})\)。还可用 \(e^r\ge1\) 直接得总变差至多 \(1-1/E_{W_0}e^r=O(m2^{b-R})\)。同时真实补带相对独立向外生长的对数密度除以 \(m\) 在 \(m\to\infty\) 时依概率趋于 \(\tfrac32\log(4/3)\)，见 [RESET (27)](../physical-block97/RESET.md)。因此补带信息的一阶反例可以由新参考律避开。这个例子未检验四维空间见证。
