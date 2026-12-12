# 真四维 Wilson 作用的一个反向检验

这里取 \(G=U(1)\)，基本表示 \(z\mapsto z\)，每个无向基本面付一次 \(s(\theta)=1-\cos\theta\)，边 Haar 质量一。没有额外状态。设 \(L=R/a\) 为整数，三空间轴为 \(L\)，\(F(n)\) 为长度 \(n\) 格的原对数配分。沿任意
\[
                 L\to\infty,\qquad
            \liminf\beta/\log L>8                                  \tag{119}
\]
有绝对常数 \(\gamma>0\)，使得充分大时
\[
 \boxed{\quad
 \frac{F''(L)}{a^2}\ge\frac{\gamma^4}{R^2},\qquad
 \frac{F(L-2)+F(L)-2F(L-1)}{a^2}
                         \ge\frac{\gamma^4}{2R^2}.
 \quad}                                                            \tag{120}
\]
前式按格步对正谱求导后换物理单位。常数 8 是全盒小角事件的一项充分条件。结论只排除沿 (119) 仍覆盖此群的普适指数上端。十月半单群的局部动力学与这一条件均要另行处理。

## 1　从紧角度到实线性空间

在 \(n=L,L-1\) 两种周期分别证明。记 \(N=nL^3\)，方向长度 \(L_0=n,L_1=L_2=L_3=L\)。写 \(\theta_p\in(-\pi,\pi]\) 为基本面主角。选固定 \(0<\delta<\pi/3\) 使 \((1-\cos\delta)\liminf\beta/\log L>4\)，置 \(c=\cos\delta>1/2\)。

删去一张面 \(p\) 的作用，所得概率律下该面角的每个 Fourier 系数非负。事实上每个未删面权
\(e^{-\beta}\sum_{j,k\ge0}(\beta/2)^{j+k} e^{i(j-k)\theta}/(j!k!)\)
绝对收敛，乘上任一整数谐波再积边，只留下总边次数为零的非负项。故恢复该面作用的配分比至少为
\[
 z_\beta=\int_{-\pi}^{\pi}e^{-\beta(1-\cos x)}\,\frac{dx}{2\pi}
          \ge \frac{e^{-1/2}}{\pi\sqrt\beta}\quad(\beta\ge1).
\]
原律下 \(P(|\theta_p|\ge\delta)\le z_\beta^{-1}e^{-\beta(1-\cos\delta)}\)。对 \(6N\) 个面求和即知全部 \(|\theta_p|<\delta\) 的概率趋一。

记 \(D\) 为周期格的实上边缘算子，用通常的前差分和定向，\(\mathcal E=\operatorname{im}(D:C^1\to C^2)\)，内积用各正向胞元不加权求和。全部角小于 \(\delta\) 时，每个三胞边界的六个有向角之和为 \(2\pi\) 的整数倍且模小于 \(2\pi\)，所以 \(D\theta=0\)。任意方向对 \(\mu<\nu\) 的整张坐标二维面上角和是 \(2\pi k_{\mu\nu}\)，由闭性与周期性，该整数在平行面间相同。于是
\[
 \theta=x+h,\quad x\in\mathcal E,\qquad
          h_{\mu\nu}=\frac{2\pi k_{\mu\nu}}{L_\mu L_\nu},
                         \quad k\in\mathbb Z^6.                     \tag{121}
\]
在非零 Fourier 模，\(D\) 的符号为 \(\xi\wedge\)，\(\xi_\mu=e^{ip_\mu}-1\)，闭二形式由 \(\xi\wedge\iota_{\bar\xi}/|\xi|^2\) 原样重建，常值部分就是 \(h\perp\mathcal E\)。

原边 Haar 的面像是子环面 \(\exp(i\mathcal E)\) 上的 Haar 概率。这由群同态的平移不变性及任意边可选实角得到。在主角的开立方体内，每个出现的分支有相同的常密度乘 \(\mathcal E\) 上 Lebesgue 测度，理由是该指数图局部为平移、微分等距，且主角立方体内无坐标重叠。若某个 \(h\) 出现，则 \((h+\mathcal E)\) 在小角立方体内的整片都在像中。特别 \(h=0\) 的整片出现。上端可放开到所有 \(k\)。

## 2　凸扩张及所需的有限维估计

令偶函数 \(v(x)=1-\cos x\) 在 \(|x|\le\delta\)，两侧以二阶 Taylor 多项式继续。于是 \(v\in C^2\) 且
\[
     c\le v''(x)\le1,\qquad 1-v''(x)\le x^2/2 .
\]
下面给出所用的有限维 Brascamp–Lieb 方差不等式的证明，便于核对维数无关性。若 \(W\in C^2\)，\(mI\le Q=\nabla^2 W\le MI\) 且 \(m>0\)，对密度正比于 \(e^{-W}\) 的概率，
\[
          \operatorname{Var} f\le E\,\langle\nabla f,Q^{-1}\nabla f\rangle.
                                                                    \tag{122}
\]
取 \(L_W=\Delta-\nabla W\cdot\nabla\)，对紧支光滑 \(b\) 两次分部积分给
\(E(L_W b)^2=E\|\nabla^2 b\|_{\rm HS}^2+E Q[\nabla b]\)。
又 \(E f L_W b=-E\,\nabla f\cdot\nabla b\)。加权 Cauchy 后对 \(L_W b\) 的单位向量取上确界即得 (122)，只需值域在零均值空间稠密。确实若 \(u\in L^2(e^{-W})\) 与值域正交，则分布意义下
\(\Delta u=\operatorname{div}(u\nabla W)-u\Delta W\)。
乘任意光滑紧支截止 \(\chi\)，有
\[
 \Delta(\chi u)=\operatorname{div}(\chi u\nabla W+2u\nabla\chi)
        -u(\chi\Delta W+\nabla\chi\cdot\nabla W+\Delta\chi).
\]
右侧在 \(H^{-1}\)，故由 Fourier 变换 \(\chi u\in H^1\)。在原散度方程中以 \(\eta^2 u\) 测试得
\(E\eta^2|\nabla u|^2\le4 E u^2|\nabla\eta|^2\)，取半径趋无穷、梯度趋零的截止，得 \(u\) 为常数。这证明了稠密性。以下使用的线性函数和至多线性增长的导数都满足上述分部积分及可积要求。

把 \(W(x)=\beta\sum_p v(x_p)\) 限制到 \(h+\mathcal E\)，令
\(\Phi(h)=\log\int_{\mathcal E} e^{-W(h+x)}dx\)。
任取 \(z\perp\mathcal E\)，原环境 Hessian 记作 \(Q\)，正交投影为 \(\Pi\)。两次微分并对 \(\partial_zW\) 用 (122)，
\[
 \begin{split}
 -\partial_z^2\Phi(h)
   &= E Q[z]-\operatorname{Var}(\partial_z W)\\
   &\ge E\inf_{y\in\mathcal E} Q[z-y]\ge c\beta|z|^2 .
 \end{split}
\]
中间一步是从 \(Q[z]\) 减去
\(\langle\Pi Qz,(\Pi Q|_{\mathcal E})^{-1}\Pi Qz\rangle\)。
偶性给 \(\Phi(h)\le\Phi(0)-c\beta|h|^2/2\)。在 (121) 的两个盒上，
\(\|h\|^2=(2\pi)^2\sum_{\mu<\nu}N k_{\mu\nu}^2/(L_\mu L_\nu)^2\ge 2\pi^2|k|^2\)，故所有非零通量的总权除以 \(e^{\Phi(0)}\) 至多 \(\sum_{k\ne0}\exp(-c\pi^2\beta |k|^2)=o(1)\)。

在 \(h=0\) 的凸概率下，记 \(X=\sqrt\beta\,x\)。用 (122) 对任意线性倾斜后的概率取方差，Hessian 下端仍是 \(c\)，两次积分并用偶性可得
\[
 E e^{t\,b\cdot X}\le e^{t^2\|\Pi b\|^2/(2c)} .
\]
取坐标向量后求和，原角离开小立方体的概率至多 \(12N e^{-c\beta\delta^2/2}\)。这一步需另核指数，因 \(c\delta^2/2\) 可能小于 \(1-\cos\delta\)。以下改用单坐标的精确尾界。

固定一面 \(p\)，将 \(v(x_p)\) 从凸积分中提出，其余因子沿 \(\mathcal E\) 中 \(x_p=t\) 的纤维积分为偶函数 \(g(t)\)。若该坐标恒零无须处理。否则以 \(\ker(x_p|_{\mathcal E})\) 的正交补选代表。和上面 \(\Phi\) 的 Schur 补证明相同，只把 \(p\) 坐标的 Hessian 设为零。在纤维方向上仍有 \(c\beta I\) 下端，故 \(\log g\) 凹。于是 \(g\) 在 \(t\ge0\) 不增，\(|x_p|\) 的尾概率至多一维权 \(e^{-\beta v(t)}dt\) 的相应比值。此比较直接由内外两段以 \(g(\delta)\) 夹逼即得。利用 \(v(\delta)=1-\cos\delta\)、\(v'(\delta)>0\)，以及 \(v(t)\le t^2/2\)，得到
\[
 P(|x_p|\ge\delta)\le
    \frac{e^{1/2-\beta(1-\cos\delta)}}{\sqrt\beta\,\sin\delta}.
\]
故 \(h=0\) 立方体内权为 \((1-o(1))e^{\Phi(0)}\)。由第 1 节及通量和，原 Wilson 主角律与 \(h=0\) 的不截断凸律在总变差下距离趋零。此比较仅用于有界读数。

## 3　一张空间片上的动量模

在 \(\mathcal E\) 上，\(X\) 的势为 \(\sum_p\beta v(X_p/\sqrt\beta)\)，其 Hessian 记作 \(Q_0\)。由 (122)、\(Q_0^{-1}-I\preceq c^{-1}(I-Q_0)\)，及 \(E X_p^2\le c^{-1}\)，得
\[
 I_{\mathcal E}\preceq\operatorname{Cov} X
             \preceq (1+(2c^2\beta)^{-1})I_{\mathcal E}.             \tag{123}
\]
下端来自分部积分。对 \(b\in\mathcal E\)，\(E(b\cdot X)\partial_b W_0=\|b\|^2\)，
\(E(\partial_b W_0)^2=E Q_0[b]\le\|b\|^2\)，其中 \(W_0\) 是缩放后的势。故对两个环境向量，协方差与正交投影内积的误差至多 \(\|\Pi b_1\|\|\Pi b_2\|/(2c^2\beta)\)。

在时间片 \(t\) 上取
\[
 b_t\cdot X=
   \frac{\sqrt2}{L}\sum_{x\in(\mathbb Z/L)^3}
        \cos(2\pi x_1/L)\,X_{12}(t,x),\qquad
 U_t=\frac1{64}\operatorname{clip}(b_t\cdot X,-64,64).
\]
在原模型中以 \(X_p=\sqrt\beta\,\theta_p\) 定义相同的 \(U_t\)。它是规范不变、有界且只读单片磁面的一次观测。对应 \(\Pi\) 的 \(12,12\) 元素在动量 \((2\pi j/n,\pm2\pi/L,0,0)\) 处等于
\(\sin^2(\pi/L)/(\sin^2(\pi/L)+\sin^2(\pi j/n))\)，由 (121) 的重建算子即得。两空间频率的归一平方和为 \(L\)，从而
\[
 \langle\Pi b_0,\Pi b_k\rangle
 =\frac{L}{n}\sum_{-n/2<j\le n/2}
   \frac{\sin^2(\pi/L)\cos(2\pi j k/n)}
        {\sin^2(\pi/L)+\sin^2(\pi j/n)}
 \ \longrightarrow\
 G(u)=\frac{\pi\cosh(\pi(1-2u))}{\sinh\pi},\quad k/n\to u\in[0,1].
                                                                    \tag{124}
\]
求和被 \(2/(1+4j^2/\pi^2)\) 支配，特别 \(\|\Pi b_t\|^2\le 2(1+\pi^4/12)<20\)。极限函数的整数 Fourier 系数为 \((1+j^2)^{-1}\)，两次分部积分可直接验证。令
\[
 \Delta=G(1/4)-G(1/2)
       =\pi(\cosh(\pi/2)-1)/\sinh\pi,\qquad
                      \gamma=\Delta/(2\cdot64^2)>0 .
\]
凸概率下每个 \(b_t\cdot X\) 有方差代理 \(\sigma^2=40\) 的次高斯上端。剪裁到 \([-M,M]\) 的差的平方均值至多 \(4\sigma^2 e^{-M^2/(2\sigma^2)}\)，由尾积分。两时乘积的期望变化至多 \(4\sigma^2 e^{-M^2/(4\sigma^2)}\)，由 Cauchy。取 \(M=64\)，两处时距总误差小于 \(\Delta/4\)。先在凸律上应用 (123)–(124)，再将剪裁后的有界乘积转回原 Wilson 律，得到
\[
 E_n U_0 U_{\lceil n/4\rceil} -
    E_n U_0 U_{\lfloor n/2\rfloor}\ \ge\ \gamma
                    \qquad(n=L,L-1).                              \tag{125}
\]

## 4　用热权读取真实能量方差

记 \(e_i=-\log(\lambda_i/\lambda_0)\) 为格步能量，\(p_i=e^{-n e_i}/\sum_j e^{-n e_j}\) 只计正谱。单片 \(U_0\) 的实乘法算子为自伴压缩，\(b_{ij}=|(U_0)_{ij}|^2=b_{ji}\) 非负，行列和均至多一。令
\(C(u)=\sum b_{ij}p_i^{1-u}p_j^u\)。它在 \([0,1]\) 内凸且对称，整数时距给 (125) 中的两点函数。由所取的取整方向，
\(C(1/4)-C(1/2)\ge\gamma\)。
对 \(e_j>e_i\) 记 \(v=n(e_j-e_i)\)，\(z_i=n(e_i-E_p e)\)。配对 \(ij,ji\) 正好得
\[
 C(1/4)-C(1/2)
 =\sum_{e_i<e_j} b_{ij}p_i^{3/4}p_j^{1/4}(1-e^{-v/4})^2
 \ \le\ (E_p z_i^2)^{1/4}.                                       \tag{126}
\]
最后一步用 \((1-e^{-v/4})^2\le(v/4)^{1/2}\le
(|z_i|^{1/2}+|z_j|^{1/2})/2\)。对 \(j\) 项按 \(4/3,4\) 次 Hölder 及行列和，得 \((E_p z_j^2)^{1/4}\)。对 \(i\) 项得 \((E_p |z_i|^{2/3})^{3/4}\le (E_p z_i^2)^{1/4}\)。没有假定热均值靠近真空。

于是 \(F''(n)=\operatorname{Var}_p e\ge\gamma^4/n^2\)。取 \(n=L\) 即 (120) 第一式。取 \(n=L-1\)，两个独立的能量 \(e,e'\) 给
\[
 e^{F(n-1)+F(n+1)-2F(n)}=E\cosh(e-e')
            \ge 1+\operatorname{Var}_p e .
\]
用 \(\log(1+\gamma^4/n^2)\ge\gamma^4/(2n^2)\)，得第二式。证明只用原格的单一紧圆群、普通周期和完整热谱。若任意给定的半单群与此 \(U(1)\) 作直积并取两表示的直和，归一迹使两种有效耦合按各自维数比例缩放，配分分解，满足 (119) 的圆群因子同样阻止普适指数上端。这种直积仍有正维中心，不能代替给定的半单群。

