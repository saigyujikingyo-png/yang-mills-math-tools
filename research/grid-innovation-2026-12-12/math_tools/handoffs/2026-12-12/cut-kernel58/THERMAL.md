# 时间齐次电核上的真实半弧及有界远源

这里加强 [SPECTRAL](SPECTRAL.md) 的边界检验。构造**同一原热圆中时间齐次转移的真正半弧**，按两端同先验的对称电核取相邻双片条件算子 \(P_n\)。源可取固定的单环半迹及其时间差。对于任一 \(g>0\)，先固定充分大的物理周期 \(R\)，再沿 \(\beta/\log(1/a)\to11/(3\pi^2)\) 细化，得到真实双片预测 \(f\)，以及其条件算子谱窗
\[
          f_{\rm low}=\mathbf1_{[e^{-ga},1)}(P_n) f .
\]
对 \(h=f,f_{\rm low}\) 均有
\[
 \boxed{\quad
    \|h\|_2\gtrsim1,\qquad
    \langle h,(1-P_n^2)h\rangle\asymp a,\qquad
    \beta^{-1}E|\nabla P_n h|^2\gtrsim\sqrt\beta\,a .
 \quad}                                                               \tag{11}
\]
所以时间齐次、等长内外臂、真源的两次相邻预测和严格低频条件一起，仍不能推出无权梯度的统一上端。此模型有两个空间自环和指定的光滑空间势，**尚未处理四维各向同性方格的特殊 Wilson 磁作用**。辅助时间的热流也未被当作物理时间。

## 1　时间齐次模型

每个时刻放两个单位四元数 \(U_1,U_2\)，作为不同顶点的自环。每步两条时间键均按 Haar 积分，电作用严格为
\[
             \sum_{i=1}^2(1-U_i\cdot g_i U'_i g_i^{-1}).
\]
用角变量 \(x_i=\arcsin(\operatorname{Re} U_i)\in[-\pi/2,\pi/2]\)，记 \(x=(x_1,x_2)\)。角变量在各球面的梯度长度为一，端点零测。两顶点可独立作规范变换。空间势只读角变量。置
\[
 q=(\pi/3,\pi/3),\quad
 E(x,y)=\sum_{i=1}^2(1-\cos(x_i-y_i)),\quad
 E(0,q)=1,\quad E(q,-q)=3.
\]
取 \(\varepsilon=10^{-3}\)，\(K=10^8\)。在三只欧氏闭球
\(I_+,I_0,I_-\) 上，圆心 \(q,0,-q\)，半径 \(\varepsilon\)，分别令空间势为
\[
   W_b(x)=K|x-q|^2,\qquad
   W_b(x)=b+K|x|^2,\qquad
   W_b(x)=K|x+q|^2,\qquad 3/5\le b\le4/5 .
\]
在球外取 \(W_b\ge100\)，按坐标互换和同时取负对称地光滑延拓，并使其在角度方盒的边界邻域为常数。例如每个球到二倍球之间用固定光滑径向截断把原二次式过渡到 \(500\)，内外值均至少 \(100\)。这在原群上给出光滑规范不变势，其任意固定阶导数在所取 \(b\) 区间上一致有界。总 Boltzmann 作用为 \(\beta\) 乘每片 \(W_b\) 及每步电作用之和。每个截止使用的 \(b\) 在全部时间步相同。

积分时间键并把角度 Haar 密度的平方根吸入转移，忽略公共正数，得到在角度方盒 Lebesgue 二范数上的核
\[
 \begin{split}
 T(x,y)&=M(x)L_\beta(x,y)M(y),\qquad M=e^{-\beta W_b/2},\\
 L_\beta(x,y)&=e^{-\beta E(x,y)}
             \prod_{i=1}^2(1-e^{-2\beta\cos x_i\cos y_i}).           \tag{12}
 \end{split}
\]
事实上每个虚部方向平均给 \(\sinh u/u\)，\(u=\beta\cos x_i\cos y_i\)，Haar 密度正比于 \(\cos^2 x_i\)，两端平方根正好消去分母。\(T\) 自伴、核在内域严格正，且算子非负。最后一点可由原群 \(e^{\beta U\cdot U'}\) 的张量指数展开，再压缩到共轭不变子空间。记最大本征值为 \(\Lambda\)，归一正本征函数为 \(\psi\)，写
\[
     \alpha=M\psi,\quad B=L_\beta\alpha,\quad
     \psi=MB/\Lambda,\quad
     P(x,dy)=T(x,y)\psi(y)dy/(\Lambda\psi(x)),\quad \pi(dx)=\psi(x)^2dx.
\]
这一步只是分析单步转移。有限热圆的真实双片律在第 5 节恢复。

## 2　两个慢方向及其在井内的估计

以下各估计在 \(b\in[3/5,4/5]\) 上一致。将 \(T\) 限制到 \(I_+\) 或 \(I_-\)。经 \(u=\sqrt\beta(x\mp q)\) 的坐标酉变换，\(\beta T\) 的相应核在 Hilbert–Schmidt 范数中收敛到
\[
                \exp[-K(|u|^2+|v|^2)/2-|u-v|^2/2]
\]
在 \(\mathbb R^2\) 的正算子。逐点极限和高斯支配由 (12) 直接得到。单个极大特征值严格为正且单重。确实第一极值向量可取非负，正核使其严格正，任何与之正交的实向量同时取两种符号，取绝对值严格提高 Rayleigh 商。紧性给第二个特征值严格较小。

在 \(I_0\) 上的块范数至多 \(C e^{-\beta b}\)，涉及球外的块至多 \(Ce^{-50\beta}\)。由 \(E\) 的 Lipschitz 界，记 \(\delta=1/100\)，则在中心球和任一主球间 \(1-\delta<E<1+\delta\)，两主球之间 \(3-\delta<E<3+\delta\)。故
\[
  \Lambda\asymp\beta^{-1},\qquad
  \operatorname{spec}(T/\Lambda)=\{1,p\}\cup\Sigma,\qquad
           p\to1,\quad \Sigma\subset[0,\rho],\quad\rho<1.           \tag{13}
\]
归一正向量为偶，第二个为奇，分别由两主块基态的等权和、差逼近。第二个向量写作 \(\psi e\)，取符号使其在正井为正方向。它满足 \(Pe=pe,\ \|e\|_{L^2(\pi)}=1\)。

具体写出正向量所需误差。令 \(\widehat\psi_+\) 为正井限制算子的归一正向量，\(\widehat\alpha_+=M\widehat\psi_+\)。由 \(I_0\) 块的本征方程、主块向正交补的谱隙及前述块范数，
\[
 \begin{split}
 \|\psi\|_{I_0}&\le C\beta\,e^{-\beta(1-\delta+b/2)},\\
 \|\psi-a_\beta\widehat\psi_+\|_{I_+}&\le
                   C\beta e^{-\beta(1-\delta+b/2)},\qquad a_\beta\to1/\sqrt2 .
                                                                    \tag{14}
 \end{split}
\]
这里及下文局部范数为 Lebesgue 二范数。第一行将 \(\Lambda I-T_{00}\) 求逆，第二行在主井基态的正交补解同一线性方程，交叉块直接按上述上端即可。球外质量为 \(O(\beta e^{-50\beta})\)。缩放收敛还给
\(\int_{I_+}\widehat\alpha_+\asymp\beta^{-1/2}\)，由 \(L^2\) 收敛和高斯因子 \(M\) 得到。

把 \(B\) 中 \(y\in I_\pm\) 的贡献记作 \(B_\pm(x)\)。在 \(x\in I_0\) 上，
\[
 \begin{split}
 B_+(x)&=a_\beta\int_{I_+}L_\beta(x,y)\widehat\alpha_+(y)\,dy
                                           (1+O(e^{-c\beta})),\\
 B_-(x)&=B_+(-x),\qquad
 B(x)=(B_+(x)+B_-(x))(1+O(e^{-c\beta})),\\
   c'\beta^{-1/2}e^{-\beta(1+\delta)}
      &\le B_+(0)\le C'\beta^{-1/2}e^{-\beta(1-\delta)} .             \tag{15}
 \end{split}
\]
事实上主井中的 \(L_\beta\) 在此有 \(e^{-\beta(1\pm\delta)}\) 的上下端，反射因子充分大 \(\beta\) 时至少 \(1/2\)。而 \(\|\alpha\|_{I_0}\le C\beta e^{-\beta(1-\delta+b)}\) 来自 (14)。各余量都留有严格指数裕量。

## 3　总过渡量与中心薄层

为避免把粗的指数误差当作幂次估计，需要 \(B_+\) 在中心附近的二阶界。令
\[
 v_0=(1,1)/\sqrt2,\qquad r=x\cdot v_0,\qquad s(x)=\operatorname{sgn}r .
\]
存在 \(\ell_\beta\in[1,2]\)，使在 \(I_0\) 上
\[
 \left|\log\frac{B_\pm(x)}{B_+(0)}\mp\ell_\beta\beta r\right|
                 \le 2\beta|x|^2+C e^{-c\beta}.                       \tag{16}
\]

证明只需处理 (15) 第一行右端的主项。在 \(I_+\) 上从 \(a_0=e^{-\beta W_b}\) 开始迭代
\[
         a_{j+1}(x)=e^{-\beta W_b(x)}
                       \int_{I_+} L_\beta(x,y) a_j(y)\,dy .
\]
除以 \(M\) 后这是正井限制算子的幂，故按标量归一后趋向 \(\widehat\alpha_+\)。对固定 \(\beta\)，最后一步核积分把二范数收敛提升到含二阶导数的一致收敛。

在 \(x\in I_0\cup I_+,\ y\in I_+\) 上，\(\log L_\beta\) 的 \(xx,xy,yy\) 三个 Hessian 块的算子范数均至多 \(2\beta\)。这由 (12) 及余弦远离零得到。归纳设 \(-\nabla^2\log a_j\ge K\beta I\)，则概率密度 \(p_x(y)\propto L_\beta(x,y)a_j(y)\) 的负对数 Hessian 至少为 \((K-2)\beta I\)。若其均值为 \(\bar y\)，有
\[
   (K-2)\beta E_{p_x}|y-\bar y|^2
     \le E_{p_x}[(y-\bar y)\cdot\nabla(-\log p_x)(y)]\le 2 .
\]
第一步用凸性并减去均值处的常矢量，第二步积分散度，球面外法线与 \(y-\bar y\) 的内积非负。因而
\[
 \left\|\nabla_x^2\log\int_{I_+}L_\beta(x,y)a_j(y)\,dy\right\|
 \le 2\beta + (2\beta)^2 E_{p_x}|y-\bar y|^2 \le 3\beta .
\]
这里对数二阶导等于二阶导的期望加一阶导的协方差。由 \(\nabla^2 W_b=2KI\) 得下一步归纳，初值显然成立。取极限，主项的对数在零点的梯度由坐标交换对称性平行于 \(v_0\)，又 \(\nabla_x\log L_\beta(0,y)=\beta(\sin y_1,\sin y_2)\)。一次 Taylor 展开即得 (16)。

定义
\[
 F_\beta=(\pi P)\{s(x)\ne s(y)\},\qquad
 J_\beta=\Lambda^{-2}\beta^{-1}e^{-\beta b}B_+(0)^2 .
\]
则
\[
 \begin{split}
 F_\beta&\asymp J_\beta
    \asymp\int_{I_0}\pi(dx)\,P(x,I_+)P(x,I_-),\\
 c e^{-\beta(2+2\delta+b)}&\le J_\beta
                           \le C e^{-\beta(2-2\delta+b)}.               \tag{17}
 \end{split}
\]
实际上 \(P(x,dy)=L_\beta(x,y)\alpha(y)dy/B(x)\)，\(\pi(dx)=e^{-\beta W_b(x)}B(x)^2dx/\Lambda^2\)。从中心球 \(r>0\) 到负主井的概率正是
\[
      \Lambda^{-2}e^{-\beta b}
      \int_{I_0,\ r>0} e^{-\beta K|x|^2} B(x)B_-(x)\,dx .
\]
由 (15) 和 (16)，其中 \(B_+ B_-\) 在 \(B_+(0)^2\exp(\pm4\beta|x|^2\pm Ce^{-c\beta})\) 之间，\(B_-^2\) 在这个半球也服从同一上界。二维高斯积分遂给 \(\asymp J_\beta\)。条件积那一项把被积式直接换成 \(B_+ B_-\) 并积分整个中心球。剩余过渡经可逆性及中心反演对称性处理。两主井直达概率至多 \(C\beta e^{-\beta(3-\delta)}\)，中心球内互达至多 \(C\beta^3 e^{-2\beta(1-\delta+b)}\)，分别用 \(\pi(dx)P(x,dy)=\Lambda^{-1}\alpha(x)L_\beta(x,y)\alpha(y)\,dx\,dy\) 和 (14)。涉及三球外的概率由平稳性至多 \(C\beta^2 e^{-100\beta}\)。这些指数都严格大于 \(2+2\delta+b\)，最后一行由 (13)、(15) 得到。

薄层取
\[
       \mathcal B_\beta
       =\{ |r|\le1/\beta,\ |x-rv_0|\le 1/\sqrt{K\beta}\}.
\]
对充分大的 \(\beta\)，该层在中心球内，且有
\[
 \begin{split}
   \pi(\mathcal B_\beta)&\asymp F_\beta/\sqrt\beta,\\
   \inf_{x\in\mathcal B_\beta}P(x,I_\pm)&\ge c,\qquad
   \sup_{x\in\mathcal B_\beta}P(x,(I_+\cup I_-)^c)\le Ce^{-c\beta}.
                                                                         \tag{18}
 \end{split}
\]
这是因为 \(B_\pm(x)\asymp B_+(0)\)，\(e^{-\beta K|x|^2}\asymp1\)，薄层面积为 \(4K^{-1/2}\beta^{-3/2}\)。这里 \(K\) 为固定数，所有幂次结论为 \(\beta\to\infty\) 的断言。

## 4　精确慢本征值及长弧估计

由 \(s\) 的 Rayleigh 商、(13) 及对称性，
\[
             1-p\le2 F_\beta,\qquad \|e-s\|_{L^2(\pi)}^2\le C F_\beta .
\]
符号选取由两主井上的极限固定。对每个内域的 \(x\) 有
\[
 \left\|\frac{P(x,dy)}{\pi(dy)}\right\|_{L^2(\pi)}
    =\frac{\left(\int L_\beta(x,y)^2M(y)^2dy\right)^{1/2}}{B(x)}
    \le\frac C{B(x)} .                                                 \tag{19}
\]
若 \(x\in I_\pm\)，来自同一主井的积分给出 \(B(x)\ge c\beta^{-1/2}e^{-\beta\delta}\)，而异井、中心球、三球外的贡献均指数更小。故 \(P(x,I_\pm)=1-O(e^{-c\beta})\)，
\[
           e(x)=p^{-1}Pe(x)=\pm1+O(e^{-c\beta})\qquad (x\in I_\pm).
\]
由条件方差及 (17)，
\[
    1-p^2=\int\pi(dx)\operatorname{Var}_{P(x,\cdot)}e
       \ge c\int_{I_0}\pi(dx)P(x,I_+)P(x,I_-)\gtrsim F_\beta .
\]
综上 \(1-p\asymp F_\beta\)。

这里还需要全域估计。置 \(w(x)=\cos x_1\cos x_2\)。由 (12)，\(L_\beta(x,y)\le4\beta^2 w(x)\)，而 \(y\in I_+\) 时 \(L_\beta(x,y)\ge c w(x)e^{-4\beta}\)。后一式可用 \(1-e^{-u}\ge (1-e^{-1})\min(u,1)\)。于是 \(B(x)\ge c w(x)e^{-4\beta}\beta^{-1/2}\)，代入 (19) 未放缩的分子得
\[
      \sup_x\|P(x,dy)/\pi(dy)\|_{L^2(\pi)}\le C e^{C\beta}.
\]
所有上确界可取本质上确界。特别是 \(e\) 对每个 \(\beta\) 有界。令 \(D=(I_+\cup I_-)^c\)。压缩到 \(D\) 的 \(P\) 的算子范数为 \(\|1_DT1_D\|/\Lambda\le C\beta e^{-\beta b}\)。从任意 \(x\) 出发，最初 \(N\) 步均未到达主井的概率至多
\(Ce^{C\beta}(C\beta e^{-\beta b})^{N-1}\)，由第一步的密度界和压缩算子的幂得到。选充分大的固定整数 \(N\)，使此值指数小。将鞅 \(p^{-j}e(X_j)\) 停在首次到达主井或 \(N\)，用井内估计并把未到达项吸收至左侧，得到
\[
              \|e\|_\infty\le1+O(e^{-c\beta}).
\]
对任意 \(l\ge2\)，由 (13) 及首尾各一步的密度界，
\[
 k_l(x,y)=\frac{T^l(x,y)}{\Lambda^l\psi(x)\psi(y)}
        =1+p^l e(x)e(y)+O(e^{C\beta}\rho^{\,l-2})                      \tag{20}
\]
一致成立。具体地，余项为两端密度向量在 \(\{1,e\}^\perp\) 上与 \(P^{l-2}\) 的配对。

固定 \(g_0>0\)。在给定的截止轨道上 \(-\log a/\beta\to\gamma=3\pi^2/11\)。有
\[
              2+2\delta+3/5<\gamma<2-2\delta+4/5 .
\]
由 (17)，在 \(b=3/5\) 时 \(1-p\gg a\)，在 \(b=4/5\) 时 \(1-p=o(a)\)。对固定的充分大 \(\beta\) 两主本征值随 \(b\) 连续，因而可选 \(b=b_\beta\) 使
\[
                    p=e^{-g_0 a},\qquad F_\beta\asymp a .              \tag{21}
\]
这个调节仅用一个标量，并未预设单一固定 \(b\) 可适配任意给定的次主阶截止轨道。


## 5　恢复同一热圆及真实双片输入

给定 (11) 的 \(g>0\)，取 \(g_0=g/1000\)，固定 \(R>16\) 且 \(g_0 R\ge10\)。为简明取时间步数 \(L=R/a\) 为四的倍数，令 \(n=L/2-1\)。取内弧两端为时刻 \(0,n\)，紧邻外弧两端为 \(-1,n+1\)，两弧均长 \(n\)，余下两个单步正好跨两条缝。记内外端点分别为 \(X=(x_0,x_n),Y=(y_0,y_n)\)。

在原群变量上先将外端点用两缝的时间键平行移入内端点的标架。两弧内部的时间键积分使每条弧的核在两个端点独立共轭不变，变换保持 Haar。此时联合密度正比于
\[
          \Pi_n(X)\exp\!\left(\beta\sum_{j=0,n}\sum_{i=1}^2
                          U_{j,i}\cdot U'_{j,i}\right)\Pi_n(Y) .
\]
这里 \(\Pi_n\) 是原群上一步转移的 \(n\) 次核再乘两端各自的半个磁因子 \(M\)。两端输入完全相同。原条件算子 \(P_n h(X)=E[h(Y)\mid X]\) 因此自伴，张量指数展开给出非负性。它把只读角变量的函数映到同一子空间，因为同时独立共轭每对跨缝自环保持联合律。由自伴性，该子空间也约化全部谱投影。以下计算可在这个子空间内完成，所用梯度就是原群径向梯度。

积分虚部方向后，角变量上的联合密度正比于
\[
     T^n(x_0,x_n)\,T(x_0,y_0)\,T^n(y_0,y_n)\,T(x_n,y_n).
\]
写为 \(\mu_n(dX,dY)=\pi_n(dX)P_n(X,dY)\)。相对于两个独立平稳单步对的分布
\(\mu_*=(\pi P)(dx_0,dy_0)(\pi P)(dx_n,dy_n)\)，有精确比值
\[
           \frac{d\mu_n}{d\mu_*}
           =\frac{k_n(x_0,x_n) k_n(y_0,y_n)}
                   {E_{\mu_*}\,[k_n(x_0,x_n) k_n(y_0,y_n)]}.           \tag{22}
\]
由 (20)、(21) 及 \(g_0R\ge10\)，充分细时 \(3/4\le k_n\le5/4\)。因此联合律与边缘律的相应比值均在 \([1/3,3]\)，条件律相对于 \(P(x_0,dy_0)P(x_n,dy_n)\) 的比值在 \([1/9,9]\)。这里没有用无限热圆近似代替真实有限热圆。

取固定有界空间环函数
\[
           u(z)=\tfrac12(\sin z_1+\sin z_2)
\]
即两个自环的归一半迹平均。单取第一项的半迹也可。以固定物理距离 \(d_1=1,\ d_2=2\)，令 \(l_i a\to d_i\)，置
\[
       U=u(X_{l_1})-u(X_{l_2}),\qquad f(X)=E[U\mid X] .
\]
这里 \(X_t\) 表示时刻 \(t\) 的片。按热圆的条件独立性 \(P_n f(Y)=E[U\mid Y]\)，用到了两缝对换对称。令 \(m_\beta=\langle e,u\rangle_\pi\)，则 \(m_\beta\gtrsim1\)，因为两主井上 \(u=\pm\sqrt3/2+O(\varepsilon)\)，而由 (14) 和第 4 节，\(e=\pm1+o(1)\)，两井总质量趋向一。插入一次 \(u\) 的弧核为 \(T^{l_i}uT^{n-l_i}\)，除以 \(T^n\) 得桥条件均值。由 (20)，对每个固定 \(N\) 一致有
\[
 \begin{split}
  f(X)&=m_\beta\frac{A e(x_0)-B' e(x_n)}
                  {1+p^n e(x_0)e(x_n)}+O_N(a^N),\\
  A&=p^{l_1}-p^{l_2}\gtrsim1,\qquad
  B'=p^{n-l_2}-p^{n-l_1}>0 .                                        \tag{23}
 \end{split}
\]
其中 \(\int u\,d\pi=\int e^2u\,d\pi=0\) 由奇偶性消去常数项与双本征项。所有弧长均为固定正物理距离，故指数余量小于任意固定次 \(a^N\)。常数可依赖 \(g,R,d_1,d_2\)。

把 (23) 的主项看作第一、第二个本征函数值 \(t_1,t_2\) 的函数 \(H(t_1,t_2)\)。在整个取值方盒上其 Lipschitz 常数有界，而且
\[
      \partial_1 H(t_1,t_2)
        =m_\beta\frac{A+B'p^n t_2^2}{(1+p^n t_1t_2)^2}\gtrsim1 .     \tag{24}
\]
由总体反演 \(f\) 均值为零。用独立边缘比较，固定第二个端点，对第一变量作条件方差，(24) 与 \(\operatorname{Var}_\pi e=1\) 给 \(\|f\|_{L^2(\pi_n)}^2\gtrsim1\)。记 \(\mathcal E_n(v)=\langle v,(1-P_n)v\rangle_{\pi_n}\)。按 (22) 比较联合律，对 (23) 用 Lipschitz 界，得
\[
             \mathcal E_n(f)\le C(1-p)+O(a^2)=O(a).                 \tag{25}
\]

## 6　严格频带内的原群梯度

在径向子空间，按 (22)，\(P_n\) 的 Dirichlet 型及边缘二范数平方，与 \(P\otimes P\) 对应量的比值均介于 \(1/3\) 和 \(3\) 之间。因此 \(1-P_n\) 的升序极小极大值与 \(1-P\otimes P\) 的相应值相差至多九倍。后者前四项为
\[
                    0,\quad 1-p,\quad 1-p,\quad 1-p^2 ,
\]
第五项至少 \(1-\rho\)。故在径向子空间内，\(P_n\) 恰有三个非常数本征方向落入 \([e^{-ga},1)\)，其余非常数方向与 \(1\) 至少隔开 \((1-\rho)/9\)。这里用到 \(9(1-p^2)<1-e^{-ga}\) 以及 \(1-p>0\)。由 (25)，
\[
 \begin{split}
     \|f_{\rm low}-f\|_{L^2(\pi_n)}^2&\le C a,\\
     \|h\|_{L^2(\pi_n)}^2&\gtrsim1,\qquad
     \langle h,(1-P_n^2)h\rangle_{\pi_n}\asymp a
                           \qquad(h=f,f_{\rm low}).                    \tag{26}
 \end{split}
\]
后一行的下端用 \(1-P_n^2\ge1-P_n\) 及径向第一非常数隙至少 \((1-p)/9\)，上端用 \(1-P_n^2\le 2(1-P_n)\)。

取 \(X\in\mathcal A_\beta=\mathcal B_\beta\times I_+\)。由 (18)、(22)，
\[
      \pi_n(\mathcal A_\beta)\gtrsim F_\beta/\sqrt\beta .
\]
对每个这样的 \(X\)，两种分支 \(Y\in I_+\times I_+\) 和 \(Y\in I_-\times I_+\) 的条件概率都至少为固定正数，其余条件概率指数小。两分支上 \(f(Y)\) 分别为 \(H(1,1),H(-1,1)\) 加指数小的误差，由 (24) 前者比后者至少大固定常数。

对第一端点沿 \(v_0\) 微分。只有第一跨缝因子依赖这个变量，条件密度中的归一化产生减均值，故
\[
  \partial_{v_0,x_0} P_n h(X)
       =\beta\,\operatorname{Cov}_{Y\mid X}(h(Y),\zeta_X(Y)),\qquad
  \zeta_X(Y)=\beta^{-1}\partial_{v_0,x_0}\log L_\beta(x_0,y_0).
\]
在 \(\mathcal A_\beta\) 上，
\[
       \zeta_X(Y)=2^{-1/2}\sum_{i=1}^2\sin(y_{0,i}-x_{0,i})+O(1/\beta)
\]
对几乎处处 \(Y\) 一致。确实各反射项对 \(x_i\) 的对数导为
\(-\tan x_i\,u_i/(e^{u_i}-1)\)，\(u_i=2\beta\cos x_i\cos y_i\)。该分数在 \([0,1]\) 内，故 \(\zeta_X\) 一致有界，在上述正、负两分支上分别大于 \(1\)、小于 \(-1\)。从而
\(\operatorname{Cov}_{Y\mid X}(f(Y),\zeta_X(Y))\gtrsim1\)。这一点可按两个独立条件副本的差乘积除以二计算，异分支贡献有正下界，同分支中 \(f\) 的振幅指数小，坏集用 \(f\) 和 \(\zeta_X\) 的有界性。

对严格谱窗，须单独控制误差在薄层条件律上的放大。由 (19)、(22)、(26) 及两井的 \(B\) 下界，对 \(X\in\mathcal A_\beta\) 有
\[
 \begin{split}
 E[|f_{\rm low}(Y)-f(Y)|\mid X]
 &\le \frac{C\sqrt a}{B(x_0)B(x_n)}
 \le C\beta e^{(1+2\delta)\beta}\sqrt a=o(1).
 \end{split}
\]
最后利用 \(1+2\delta<\gamma/2\)。故两个 \(h\) 的条件协方差都有同样严格的正下界。径向梯度即原群梯度的一部分，得到
\[
 \beta^{-1}\int|\nabla P_n h|^2d\pi_n
      \ge c\beta\,\pi_n(\mathcal A_\beta)
      \gtrsim \sqrt\beta F_\beta\asymp\sqrt\beta\,a .
\]
这证明了 (11)。再将 \(f_{\rm low}\) 在三维谱窗中分解，Cauchy 不等式还给出其中至少一个归一本征向量 \(h_\beta\)，满足同一梯度下端，且其 \(1-P_n^2\) 费用为 \(\asymp a\)。有界真源的结论直接由 \(f\) 给出，无需宣称每个谱向量一致有界。


## 7　指定非零物理能量的单一本征投影

可以将 (11) 从低能整窗提高到任意窄的正能量带。令 \(t=p^n\)，写 \(e_0=e(x_0), e_n=e(x_n)\)，定义
\[
 V_\sigma=\frac{e_0+\sigma e_n}{1+t e_0 e_n},\qquad
 q_\sigma=p\frac{1+\sigma t}{1+\sigma t p^2},\qquad \sigma=\pm1 .
\]
由 (22) 的条件版本 \(P_n v=(P\otimes P)(k_n v)/[(P\otimes P)k_n]\) 及 (20)，有
\[
       P_n V_\sigma
        =\frac{p(e_0+\sigma e_n)}{1+t p^2 e_0 e_n}+O_N(a^N).
\]
因此 \(P_n V_\sigma-q_\sigma V_\sigma\) 的主项为
\[
     \frac{p\,t(1-p^2)(e_0+\sigma e_n)(e_0e_n-\sigma)}
       {(1+t e_0 e_n)(1+t p^2 e_0 e_n)(1+\sigma t p^2)} .
\]
分母远离零。若将 \(e_0,e_n\) 各换为 \(s(x_0),s(x_n)\)，分子为零，因为这两个符号的平方都是一。在 \(\|e-s\|_2=O(\sqrt a)\)、\(\|e\|_\infty\le1+o(1)\) 及 (22) 下，
\[
     \|(P_n-q_\sigma)V_\sigma\|_{2}\le C a^{3/2},\qquad
     \|(P_n-q_\sigma)V_\sigma\|_{\infty}\le C a .                     \tag{27}
\]
两种 \(V_\sigma\) 都在总体反演奇子空间内，且端点交换的符号为 \(\sigma\)。在各自扇区，\(P\otimes P\) 唯一趋近一的方向为 \(e_0+\sigma e_n\)，其余谱不超过 \(\rho\)。对该扇区使用第 6 节的比较，\(P_n\) 也只有一个慢方向，余谱与一至少隔开 \((1-\rho)/9\)。令 \(v_\sigma\) 为 \(V_\sigma\) 在该方向上的正交投影，\(\lambda_\sigma\) 为对应本征值。因为 \(\|V_\sigma\|_2\asymp1\)，由 (27)
\[
       \|V_\sigma-v_\sigma\|_2=O(a^{3/2}),\qquad
       \lambda_\sigma=q_\sigma+O(a^{3/2}).
\]
特别地，
\[
   \lim_{a\to0}\frac{-\log\lambda_+}{a}
         =g_0\tanh(g_0 R/4),\qquad
   \lim_{a\to0}\frac{-\log\lambda_-}{a}
         =g_0\coth(g_0 R/4).                                         \tag{28}
\]
这是有限热圆相邻双片条件算子的能量读数。单步转移的能量读数为 \(g_0\)。

两个本征方向都被第 5 节的同一个固定真源看见。由 (23)，
\[
       f=\tfrac{m_\beta}2\big[(A-B')V_++(A+B')V_-\big]+O_N(a^N).
\]
其中 \(B'/A=p^{n-l_1-l_2}\) 的极限严格介于零和一之间。两项在各自扇区的慢投影因而均有范数下界。薄层上把 \(H\) 换为 \((t_1+\sigma t_2)/(1+t t_1t_2)\)，其第一偏导为
\((1-\sigma t t_2^2)/(1+t t_1t_2)^2\gtrsim1\)。第 6 节的条件协方差论证及误差估计遂给
\[
       \beta^{-1}\|\nabla P_n v_\sigma\|_2^2\gtrsim\sqrt\beta\,a,
       \qquad
       \langle v_\sigma,(1-P_n^2)v_\sigma\rangle\asymp a .           \tag{29}
\]

具体给定目标 \(g_*>0\)，可取 \(R>\max(16,20/g_*)\)，再取 \(g_0\in(g_*/2,g_*)\) 使 \(g_0\coth(g_0R/4)=g_*\)。这是对 (21) 的另一种参数选择，仍有 \(g_0R\ge10\)。该方程有解由两端值及连续性即可。对任何包含 \(g_*\) 的开能量带，可在其中选更窄的固定开区间，保留 \(g_*\) 而排除 (28) 的另一个极限。充分细时，对 \(f\) 作这个物理带的谱投影，结果是 \(v_-\) 的标量倍数，标量绝对值有正下界。径向偶子空间中即使另有相同能量也不会混入。于是 (29) 既是单一本征结论，也是同一固定源的实际窄带投影结论。

还有一致有界性。置 \(G=(I_+\cup I_-)^2\)，在 \(G\) 上，(19)、(22) 给条件密度二范数至多 \(C\beta e^{2\delta\beta}\)，因此
\(\sup_G|P_n(V_\sigma-v_\sigma)|\le C\beta e^{2\delta\beta}a^{3/2}=o(a)\)。由 (27)，\(\sup_G|V_\sigma-v_\sigma|=O(a)\)。在全域，(19) 后的全域估计与 (22) 给 \(P_n\) 的条件密度二范数至多 \(C e^{C\beta}\)，故 \(v_\sigma\) 在每个截止有界。压缩到 \(G^c\) 的算子范数至多 \(C\beta e^{-\beta b}\)，因为乘以 \(\psi(x_0)\psi(x_n)\) 将独立对算子酉变换为 \(T\otimes T/\Lambda^2\)，在 \(G^c\) 任一端至少有一个磁因子至多 \(e^{-\beta b/2}\)。按联合律和边缘律的比值可将该上端乘固定常数转给 \(P_n\)，此处对双线性型先取被积函数的绝对值。于是固定足够大的步数内从任意点避开 \(G\) 的概率指数小。对 \(w=V_\sigma-v_\sigma\) 迭代
\(w=\lambda_\sigma^{-1}P_n w+O(a)\)，停在进入 \(G\) 或到达这个固定步数，吸收未进入项，得
\[
              \|V_\sigma-v_\sigma\|_\infty=O(a).
\]


## 8　损失的精确阶

本模型中 (11)、(29) 的梯度下端都可改为 \(\asymp\sqrt\beta\,a\)。先证任意 \(V_\sigma\) 的上端。记
\[
    d(x)=1_{(I_+\cup I_0\cup I_-)^c}(x),\qquad
    u_0(x)=1_{I_0}(x)P(x,I_+)P(x,I_-),\qquad
    V_e(x)=\operatorname{Var}_{P(x,\cdot)} e .
\]
由 (17) 和 (16) 有
\[
       \int u_0\,d\pi\asymp F_\beta,\qquad
       \int u_0^2\,d\pi\le C F_\beta/\sqrt\beta.                       \tag{30}
\]
第二式只需注意 \(B_+^2B_-^2/B^2\le\min(B_+,B_-)^2\)，故 (17) 的高斯积分在 \(r\) 方向额外获得 \(e^{-2\ell_\beta\beta|r|}\)，把 \(\beta^{-1/2}\) 换成 \(\beta^{-1}\)。由 (15) 及井内的 \(e=\pm1+O(e^{-c\beta})\)，
\[
      \int V_e\,d\pi=1-p^2\asymp F_\beta,\qquad
      V_e(x)\le C u_0(x)+Ce^{-c\beta}\quad (x\in I_0).
\]
对一端的两维角变量，取已减去只依赖 \(x\) 项的对数导
\[
           Z(x,y)=\beta^{-1}\nabla_x\log[L_\beta(x,y)/w(x)] .
\]
全域 \(|Z|\le C\)，因为 \(0\le1-u/(e^u-1)\le\min(1,u)\)，提出 \(w(x)\) 后恰好乘上 \(\tan x_i/\beta\)。对条件协方差，减去这样的确定项没有影响。还有
\[
         E_{P(x,\cdot)}|Z-E_{P(x,\cdot)} Z|^2
                      \le C(\beta^{-1}+u_0(x)+d(x)).                 \tag{31}
\]
确实对 \(x\in I_0\) 分解两主井，对 \(x\in I_\pm\) 只留同号主井，忽略的概率都指数小。在保留的每只井内，条件律与以 \(\widehat\alpha_\pm\) 代替 \(\alpha\) 的律的全变差距离指数小，由 (14)、(15) 的同一分子分母估计得到。后者的坐标方差不超过 \(2/[(K-2)\beta]\)，由第 3 节的强凸性论证。各井内 \(Z\) 关于 \(y\) 的 Lipschitz 常数至多 \(2\)，故分支内方差为 \(O(1/\beta)\)，分支间只增加 \(O(u_0)\)。球外直接用有界性。

由 (22) 的条件比较，(31) 在给定 \(X\) 的两片条件律下至多乘九，取独立律均值作为试常数即可。同理 \(V_\sigma(Y)\) 的条件方差至多
\(C[V_e(x_0)+V_e(x_n)]\)，使用 \(V_\sigma\) 关于两个本征函数值的统一 Lipschitz 界。对条件协方差用 Cauchy 不等式，得到
\[
 \begin{split}
 \beta^{-1}\|\nabla P_n V_\sigma\|_2^2
 &\le C\beta\,E_{\pi\otimes\pi}\!
   \left[(\beta^{-1}+\sum_{j=0,n}(u_0(x_j)+d(x_j)))
                       (V_e(x_0)+V_e(x_n))\right] \\
 &\le C\big(F_\beta+\sqrt\beta F_\beta+
              \beta F_\beta^2+\beta e^{-c\beta}F_\beta+
              \beta\pi(d)\big)
   \le C'\sqrt\beta F_\beta .
 \end{split}
\]
同端乘积用 (30) 和中心的 \(V_e\) 上界，异端乘积按独立性分开，\(\pi(d)\le C\beta^2e^{-100\beta}\)。最后对任意径向误差 \(z\)，有粗界 \(\beta^{-1}\|\nabla P_n z\|_2^2\le C\beta\|z\|_2^2\)，用 \(Z\) 的全域界和边缘平稳性。第 7 节 \(O(a^{3/2})\) 的二范数余量在此只花 \(O(\beta a^3)\)。故 (23) 的真预测、(11) 的整窗投影及 (29) 的单一本征投影均有同阶上端。

## 9　空间势的固定与截止轨道的选择

(21) 允许先固定任意满足主阶关系的 \(\beta(a)\)，再选择 \(b_\beta\)。也可将空间势完全固定，由 \(\beta(a)\) 吸收次主阶调整。以下证明这两种选择的量词。

只用正主井限制算子，定义
\[
    \widehat B_\beta(x)=\int_{I_+} L_\beta(x,y)\widehat\alpha_+(y)\,dy,
    \qquad
    H_\beta(x)=-\beta^{-1}\log\frac{\widehat B_\beta(x)}{\widehat B_\beta(q)}
                  \quad (x\in I_0\cup I_+).
\]
这里正井内部的势完全独立于 \(b\)。由 (12) 的一阶导界和主井的积分下界，\(H_\beta\) 一致有界且等度连续。对正井限制算子的本征值 \(\widehat\Lambda\asymp\beta^{-1}\)，有
\[
 \widehat\Lambda\, e^{-\beta H_\beta(x)}
       =\int_{I_+} L_\beta(x,y)
                   e^{-\beta(K|y-q|^2+H_\beta(y))}\,dy .
\]
任取一致收敛的子列，其极限 \(H\) 满足
\[
       H(x)=\min_{y\in I_+}
                \big(E(x,y)+K|y-q|^2+H(y)\big),\qquad H(q)=0.         \tag{32}
\]
这是直接的紧集指数积分极限。取最小点附近任意固定小邻域作下界，邻域与球的交有正面积，反射因子一致趋于一。反向用最小值乘球面积。应用条件不含额外的正则性假设。

(32) 的连续解唯一。从 \(x_0=x\) 开始逐步选最小点 \(x_j\in I_+\)，则
\[
          H(x)=\sum_{j=1}^m(E(x_{j-1},x_j)+K|x_j-q|^2)+H(x_m).
\]
有界性推出 \(\sum_{j\ge1}|x_j-q|^2<\infty\)，故 \(x_m\to q\)。这条路径的总费用恰好为 \(H(x)\)，任何趋于 \(q\) 的其他路径的总费用至少为 \(H(x)\)，由逐次代入不等式得到。因此路径下确界唯一确定 \(H\)，整个序列收敛。

记 \(h_*=H(0)\)，则 \(1-\delta\le h_*\le1\)，后者取第一步直达 \(q\)。由主井高斯缩放，\(\widehat B_\beta(q)\asymp\beta^{-1/2}\)，也可只对 \(y-q=O(\beta^{-1/2})\) 的球积分取下界。由 (15)、(17)、第 4 节，有一致极限
\[
          -\beta^{-1}\log(1-p)=b+2h_*+o(1).
\]
所以每个满足 (21) 的选择均有 \(b_\beta\to b_*=\gamma-2h_*\in(3/5,4/5)\)。反过来，先固定 \(W_{b_*}\)，给定 \(a=R/L\to0\)，令 \(\beta\) 在
\[
 \left[(1-\eta)\log(1/a)/\gamma,\ (1+\eta)\log(1/a)/\gamma\right]
\]
中变化，其中 \(0<\eta<1\) 固定。两个端点的 \(1-p\) 分别远大于和远小于 \(1-e^{-g_0 a}\)。连续性给满足 (21) 的 \(\beta\)，上式又强制所选 \(\beta/\log(1/a)\to1/\gamma\)。于是可用同一固定空间势及固定物理距离的源，保留 (11)、(28)、(29) 及第 8 节的精确阶。此处不声称同一固定势同时适配任意预先给定的次主阶关系。

